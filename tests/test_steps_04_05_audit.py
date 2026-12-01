"""Audit tests for Step 4 (scripts/04_carrier_screen.py) and Step 5 (scripts/05_annotate_candidates.py):
crashes, swallowed errors and rendering faults that tests/test_carrier_screen.py and
tests/test_annotate_candidates.py do not reach.

Every VCF/BED here is built in tmp_path from made-up positions; bcftools and the annotation API are
faked, so nothing runs an external tool or touches the network.
"""

from __future__ import annotations

import gzip
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import markdown
import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step4 = _load_script_module("04_carrier_screen.py", "step04_carrier_screen_audit")
step5 = _load_script_module("05_annotate_candidates.py", "step05_annotate_candidates_audit")

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar significance">',
    '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="ClinVar review status">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Site depth">',
    '##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping quality">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    "##contig=<ID=1,length=100000>",
]


def _write_vcf(path: Path, body: list[str], with_sample: bool = True, index: bool = True) -> Path:
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + ("\tFORMAT\tS1" if with_sample else "")
    raw = path.with_suffix("")
    raw.write_text("\n".join([*_HEADER, cols, *body]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    if index:
        pysam.tabix_index(str(path), preset="vcf", force=True)
    raw.unlink()
    return path


def _write_cds_bed(path: Path, rows: list[tuple[str, int, int, str]]) -> Path:
    with gzip.open(path, "wt", encoding="utf-8") as f:
        for chrom, start, end, gene in rows:
            f.write(f"{chrom}\t{start}\t{end}\t{gene}\n")
    return path


# ======================================================================== Step 4

_FMT = "GT:DP:GQ:AD"


def _personal_body() -> list[str]:
    return [
        f"1\t1000\t.\tA\tG\t50\tPASS\t.\t{_FMT}\t0/1:30:99:15,15",
        f"1\t2000\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t1/1:30:99:0,30",
        f"1\t3000\t.\tG\tA\t50\tPASS\t.\t{_FMT}\t0/0:30:99:30,0",   # reference call
    ]


def _clin(gene: str) -> dict[str, Any]:
    return {
        "clinvar_id": "1", "clinvar_category": "PLP", "clnsig": "Pathogenic", "clnsigconf": "",
        "clnrevstat": "criteria_provided,_single_submitter", "clinvar_stars": 1, "genes": [gene],
        "gene_primary": gene, "clndn": "Synthetic_disorder", "mc": "", "rsid_clinvar": "",
    }


_CLIN_INDEX = {("1", 1000, "A", "G"): _clin("GENEA"), ("1", 2000, "C", "T"): _clin("GENEB")}


def test_screen_snp_indels_says_why_the_bcftools_prefilter_was_skipped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A failing `bcftools view -T` used to be swallowed silently (stderr to /dev/null, bare except)."""
    personal = _write_vcf(tmp_path / "personal.vcf.gz", _personal_body())
    targets = _write_vcf(tmp_path / "targets.vcf.gz", [], with_sample=False)
    scratch = tmp_path / "scratch"
    scratch.mkdir()

    def failing_run(cmd: list[str], **_kw: Any) -> None:
        raise subprocess.CalledProcessError(1, cmd, stderr="[E::synthetic] targets file unreadable\n")

    monkeypatch.setattr(step4.shutil, "which", lambda _name: "/usr/bin/bcftools")
    monkeypatch.setattr(step4, "_bcftools_record_count", lambda _p: 3)
    monkeypatch.setattr(step4.subprocess, "run", failing_run)
    monkeypatch.setattr(step4.tempfile, "tempdir", str(scratch))

    hits, stats = step4.screen_snp_indels(personal, _CLIN_INDEX, {}, targets_vcf=targets)

    # Falls back to the full scan: same hits and counts as with no pre-filter at all
    assert sorted(h["variant_id"] for h in hits) == ["1-1000-A-G", "1-2000-C-T"]
    assert stats == {"total_variant_records": 3, "non_ref_calls": 2}
    err = capsys.readouterr().err
    assert "bcftools pre-filter failed" in err
    assert "targets file unreadable" in err
    assert list(scratch.iterdir()) == []  # the temp output is removed


@pytest.mark.xfail(
    reason="With the bcftools pre-filter on, non_ref_calls is set to the total record count, so reference "
    "calls in the input count as 'non-reference genotypes' in the report's run summary (the full scan "
    "counts them correctly). Changing it changes a reported number, so it is left for the owner.",
    strict=True,
)
def test_screen_snp_indels_prefilter_counts_only_non_ref_calls(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    personal = _write_vcf(tmp_path / "personal.vcf.gz", _personal_body())
    targets = _write_vcf(tmp_path / "targets.vcf.gz", [], with_sample=False)

    def copying_run(cmd: list[str], **_kw: Any) -> None:
        shutil.copyfile(personal, cmd[cmd.index("-o") + 1])  # stands in for bcftools view -T

    monkeypatch.setattr(step4.shutil, "which", lambda _name: "/usr/bin/bcftools")
    monkeypatch.setattr(step4, "_bcftools_record_count", lambda _p: 3)
    monkeypatch.setattr(step4.subprocess, "run", copying_run)

    _, stats = step4.screen_snp_indels(personal, _CLIN_INDEX, {}, targets_vcf=targets)
    assert stats["total_variant_records"] == 3
    assert stats["non_ref_calls"] == 2


@pytest.mark.xfail(
    reason="A 1/2 genotype (two different ALTs at one unsplit site) is called HOM_ALT, so each ALT is "
    "reported as homozygous. Inputs are bcftools-normalized (split), so this is latent; changing it "
    "changes zygosity and buckets, so it is left for the owner.",
    strict=True,
)
def test_evaluate_personal_call_two_different_alts_is_not_homozygous(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "one.vcf.gz", [f"1\t1000\t.\tA\tG,T\t50\tPASS\t.\t{_FMT}\t1/2:30:99:0,15,15"])
    with pysam.VariantFile(str(vcf)) as vf:
        rec = next(iter(vf))
    assert step4.evaluate_personal_call(rec)["zygosity"] != "HOM_ALT"


# ======================================================================== Step 5

class FakeAnnotationClient:
    """Stands in for CachedAnnotationClient: canned answers, no network."""

    def __init__(self, vep: dict[str, dict[str, Any]] | None = None) -> None:
        self.vep = vep or {}
        self.vep_calls: list[list[tuple[str, str, str, int, str, str]]] = []

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        return {"gnomad_af": None, "gnomad_popmax_af": None, "gnomad_popmax_pop": "",
                "gnomad_hom": None, "gnomad_status": "absent"}

    def query_ensembl_vep_batch(self, variants: list[tuple[str, str, str, int, str, str]]) -> dict[str, dict[str, Any]]:
        self.vep_calls.append(list(variants))
        return {v[0]: dict(self.vep.get(v[0], _HIGH)) for v in variants}


_HIGH = {"impact": "HIGH", "consequence": "stop_gained", "hgvsc": "c.1A>T", "hgvsp": "p.Syn1Ter", "vep_status": "ok"}
_VEP_ERROR = {"impact": "", "consequence": "", "hgvsc": "", "hgvsp": "", "vep_status": "api_error"}

# BRCA1 synthetic CDS: 1-based 1001-1100 on contig 1
_CDS = [("1", 1000, 1100, "BRCA1")]


def test_scan_novel_acmg_lof_tolerates_missing_allele_depths(tmp_path: Path) -> None:
    """AD of '.,.' or '5,.' reads as None per allele; adding them used to raise TypeError."""
    personal = _write_vcf(tmp_path / "personal.vcf.gz", [
        f"1\t1010\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:.,.",
        f"1\t1020\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:5,.",
        f"1\t1030\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:.",
        f"1\t1040\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:15,15",
    ])
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", _CDS)

    novel = step5.scan_novel_acmg_lof(personal, cds, set(), FakeAnnotationClient())

    by_vid = {r["variant_id"]: r for r in novel}
    assert set(by_vid) == {"1-1010-C-T", "1-1020-C-T", "1-1030-C-T", "1-1040-C-T"}
    assert [by_vid[v]["ab"] for v in ("1-1010-C-T", "1-1020-C-T", "1-1030-C-T")] == [None, None, None]
    assert by_vid["1-1040-C-T"]["ab"] == 0.5


def test_scan_novel_acmg_lof_skips_a_gene_on_a_contig_the_vcf_lacks(tmp_path: Path) -> None:
    """fetch() on a contig absent from the VCF raised ValueError and stopped Step 5."""
    personal = _write_vcf(tmp_path / "personal.vcf.gz", [f"1\t1040\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:15,15"])
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", [*_CDS, ("13", 5000, 5100, "BRCA2")])

    novel = step5.scan_novel_acmg_lof(personal, cds, set(), FakeAnnotationClient())

    assert [r["variant_id"] for r in novel] == ["1-1040-C-T"]


def test_scan_novel_acmg_lof_still_fails_on_an_unindexed_personal_vcf(tmp_path: Path) -> None:
    personal = _write_vcf(tmp_path / "personal.vcf.gz", [f"1\t1040\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:15,15"],
                          index=False)
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", _CDS)
    with pytest.raises(ValueError, match="index"):
        step5.scan_novel_acmg_lof(personal, cds, set(), FakeAnnotationClient())


def test_scan_novel_acmg_lof_warns_when_clinvar_has_no_index(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Without an index every Benign/LB lookup failed inside a swallowed ValueError, with no message."""
    personal = _write_vcf(tmp_path / "personal.vcf.gz", [f"1\t1040\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:15,15"])
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", _CDS)
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", [
        "1\t1040\t9\tC\tT\t.\t.\tCLNSIG=Benign;CLNREVSTAT=criteria_provided,_single_submitter",
    ], with_sample=False, index=False)

    step5.scan_novel_acmg_lof(personal, cds, set(), FakeAnnotationClient(), clinvar_vcf=clinvar)

    assert "clinvar.vcf.gz has no tabix index" in capsys.readouterr().err


def test_scan_novel_acmg_lof_no_warning_when_clinvar_is_indexed(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    personal = _write_vcf(tmp_path / "personal.vcf.gz", [f"1\t1040\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:15,15"])
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", _CDS)
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", [
        "1\t1040\t9\tC\tT\t.\t.\tCLNSIG=Benign;CLNREVSTAT=criteria_provided,_single_submitter",
    ], with_sample=False)

    novel = step5.scan_novel_acmg_lof(personal, cds, set(), FakeAnnotationClient(), clinvar_vcf=clinvar)

    assert novel == []  # the Benign call is excluded, as before
    assert capsys.readouterr().err == ""


def test_scan_novel_acmg_lof_warns_when_vep_fails(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A VEP api_error made candidates vanish from the scan with no message."""
    personal = _write_vcf(tmp_path / "personal.vcf.gz", [
        f"1\t1040\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:15,15",
        f"1\t1050\t.\tC\tT\t50\tPASS\t.\t{_FMT}\t0/1:30:99:15,15",
    ])
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", _CDS)
    api = FakeAnnotationClient(vep={"1-1040-C-T": _VEP_ERROR})

    novel = step5.scan_novel_acmg_lof(personal, cds, set(), api)

    assert [r["variant_id"] for r in novel] == ["1-1050-C-T"]
    assert "Ensembl VEP failed for 1 of 2 candidate call(s)" in capsys.readouterr().err


def _row(**over: Any) -> dict[str, Any]:
    row = {
        "gene": "GENEA", "variant_id": "1-1000-A-G", "chrom": "1", "pos": 1000, "ref": "A", "alt": "G",
        "rsid": ".", "gt": "0/1", "zygosity": "HET", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5,
        "clnsig": "Pathogenic", "clinvar_stars": 2, "moi": "AR", "clndn": "Synthetic_disorder_A",
        "acmg_sf": False, "potential_comphet": False, "clinvar_category": "PLP",
    }
    row.update(over)
    return row


def _cells(html_table: str) -> list[int]:
    rows = html_table.split("<tr>")[1:]
    return [r.count("<th") + r.count("<td") for r in rows]


@pytest.mark.parametrize("include_filter_reason", [False, True])
def test_render_variant_table_keeps_columns_when_clnsig_has_a_pipe(include_filter_reason: bool) -> None:
    """ClinVar joins significances with '|'; unescaped, it split the cell and shifted every later column."""
    out = step5.render_variant_table(
        [_row(clnsig="Pathogenic|risk_factor", artifact_reason="synthetic reason")],
        include_filter_reason=include_filter_reason,
    )
    html = markdown.markdown(out, extensions=["tables"])  # the renderer lib/pdf_render.py uses
    header_cells, *row_cells = _cells(html)
    assert row_cells == [header_cells]
    assert "Pathogenic|risk_factor (★★☆☆)" in html
