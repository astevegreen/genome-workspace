"""Synthetic-data tests for Step 5 (scripts/05_annotate_candidates.py): ClinVar benign lookup,
the novel ACMG loss-of-function scan, Markdown table rendering, and an end-to-end main() run.

Every VCF/BED here is built in tmp_path from made-up positions; the annotation API is a fake,
so nothing touches the network.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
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


step5 = _load_script_module("05_annotate_candidates.py", "step05_annotate_candidates_under_test")

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar significance">',
    '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="ClinVar review status">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Site depth">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    "##contig=<ID=1,length=100000>",
]


def _write_vcf(path: Path, body: list[str], with_sample: bool = True) -> Path:
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + ("\tFORMAT\tS1" if with_sample else "")
    raw = path.with_suffix("")
    raw.write_text("\n".join([*_HEADER, cols, *body]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    raw.unlink()
    return path


def _write_cds_bed(path: Path, rows: list[tuple[str, int, int, str]]) -> Path:
    with gzip.open(path, "wt", encoding="utf-8") as f:
        for chrom, start, end, gene in rows:
            f.write(f"{chrom}\t{start}\t{end}\t{gene}\n")
    return path


class FakeAnnotationClient:
    """Stands in for CachedAnnotationClient: canned answers, records every call, no network."""

    instances: list["FakeAnnotationClient"] = []

    def __init__(self, cache_path: Path | None = None, refresh: bool | None = None,
                 variants: dict[str, dict[str, Any]] | None = None,
                 vep: dict[str, dict[str, Any]] | None = None) -> None:
        self.cache_path = cache_path
        self.refresh = refresh
        self.variants = variants or {}
        self.vep = vep or {}
        self.variant_calls: list[str] = []
        self.gene_calls: list[str] = []
        self.vep_calls: list[list[tuple[str, str, str, int, str, str]]] = []
        self.saved = False
        FakeAnnotationClient.instances.append(self)

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        self.variant_calls.append(variant_id)
        return dict(self.variants.get(variant_id, {
            "gnomad_af": None, "gnomad_popmax_af": None, "gnomad_popmax_pop": "",
            "gnomad_hom": None, "gnomad_status": "absent",
        }))

    def query_gnomad_gene(self, gene_symbol: str) -> dict[str, Any]:
        self.gene_calls.append(gene_symbol)
        return {"gene_name": f"{gene_symbol} synthetic", "ensembl_id": "ENSG_SYN", "pLI": 0.5, "LOEUF": 0.9}

    def query_ensembl_vep_batch(self, variants: list[tuple[str, str, str, int, str, str]]) -> dict[str, dict[str, Any]]:
        self.vep_calls.append(list(variants))
        return {v[0]: dict(self.vep.get(v[0], {"impact": "", "consequence": "", "hgvsc": "", "hgvsp": "",
                                               "vep_status": "ok"})) for v in variants}

    def save(self) -> None:
        self.saved = True


def _high(consequence: str = "stop_gained") -> dict[str, Any]:
    return {"impact": "HIGH", "consequence": consequence, "hgvsc": "c.1A>T", "hgvsp": "p.Syn1Ter", "vep_status": "ok"}


def _af(af: float) -> dict[str, Any]:
    return {"gnomad_af": af, "gnomad_popmax_af": None, "gnomad_popmax_pop": "", "gnomad_hom": 0, "gnomad_status": "ok"}


# ---------------------------------------------------------------- _is_clinvar_benign

def test_is_clinvar_benign(tmp_path: Path) -> None:
    rev2 = "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
    rev0 = "CLNREVSTAT=no_assertion_criteria_provided"
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", [
        f"1\t100\t1\tA\tG\t.\t.\tCLNSIG=Benign;{rev2}",
        f"1\t200\t2\tC\tT\t.\t.\tCLNSIG=Likely_benign;{rev0}",
        f"1\t300\t3\tG\tA\t.\t.\tCLNSIG=Benign/Likely_benign;{rev2}",
        f"1\t400\t4\tT\tC\t.\t.\tCLNSIG=Conflicting_classifications_of_pathogenicity;{rev2}",
        f"1\t500\t5\tA\tG\t.\t.\tCLNSIG=Benign|risk_factor;{rev2}",
        f"1\t600\t6\tA\tG\t.\t.\tCLNSIG=Pathogenic;{rev2}",
        f"1\t700\t7\tA\tG,T\t.\t.\tCLNSIG=Benign;{rev2}",
    ], with_sample=False)

    assert step5._is_clinvar_benign(None, "1", 100, "A", "G") is False
    with pysam.VariantFile(str(clinvar)) as cvf:
        assert step5._is_clinvar_benign(cvf, "1", 100, "A", "G") is True
        assert step5._is_clinvar_benign(cvf, "1", 100, "A", "C") is False   # other allele
        assert step5._is_clinvar_benign(cvf, "1", 101, "A", "G") is False   # other position
        assert step5._is_clinvar_benign(cvf, "1", 200, "C", "T") is False   # 0 stars
        assert step5._is_clinvar_benign(cvf, "1", 300, "G", "A") is True
        assert step5._is_clinvar_benign(cvf, "1", 400, "T", "C") is False   # conflicting
        assert step5._is_clinvar_benign(cvf, "1", 500, "A", "G") is True
        assert step5._is_clinvar_benign(cvf, "1", 600, "A", "G") is False
        assert step5._is_clinvar_benign(cvf, "1", 700, "A", "T") is True    # multi-allelic record
        assert step5._is_clinvar_benign(cvf, "2", 100, "A", "G") is False   # contig absent: no crash


# ---------------------------------------------------------------- scan_novel_acmg_lof

# BED is 0-based half-open: BRCA1 synthetic CDS covers 1-based 1001-1100 and 2001-2050,
# so the +/-2 bp splice window spans 999-1102 and 1999-2052.
_CDS = [("1", 1000, 1100, "BRCA1"), ("1", 2000, 2050, "BRCA1"), ("1", 5000, 5100, "GENEZ")]


def _personal_lof_body() -> list[str]:
    fmt = "GT:DP:GQ:AD"
    ok = "0/1:30:99:15,15"
    return [
        f"1\t998\t.\tG\tA\t50\tPASS\t.\t{fmt}\t{ok}",               # outside the splice window
        f"1\t999\trs1\tG\tA\t50\tPASS\t.\t{fmt}\t{ok}",             # first splice base: kept
        f"1\t1050\t.\tC\tT\t50\tPASS\t.\t{fmt}\t{ok}",              # already a ClinVar P/LP hit
        f"1\t1060\t.\tC\tT\t50\tLowQual\t.\t{fmt}\t{ok}",           # non-PASS
        f"1\t1070\t.\tC\tT\t50\tPASS\t.\t{fmt}\t0/1:5:99:2,3",      # low depth
        f"1\t1075\t.\tC\tT\t50\tPASS\t.\t{fmt}\t0/1:30:10:15,15",   # low GQ
        f"1\t1080\t.\tC\tT\t50\tPASS\t.\t{fmt}\t0/1:30:99:27,3",    # allele balance < 0.20
        f"1\t1085\t.\tC\tT\t50\tPASS\t.\t{fmt}\t{ok}",              # ClinVar benign
        f"1\t1090\t.\tC\tT\t50\tPASS\t.\t{fmt}\t{ok}",              # VEP MODERATE
        f"1\t1102\t.\tC\tT\t50\tPASS\t.\t{fmt}\t1/1:30:99:0,30",    # last splice base, absent in gnomAD
        f"1\t1103\t.\tC\tT\t50\tPASS\t.\t{fmt}\t{ok}",              # outside the splice window
        f"1\t2010\t.\tC\tT\t50\tPASS\t.\t{fmt}\t{ok}",              # HIGH but common (AF 1%)
        f"1\t2020\t.\tC\tT\t50\tPASS\tDP=40\tGT:GQ:AD\t0/1:99:20,20",  # INFO/DP fallback, rare
        f"1\t2030\t.\tC\tT\t50\tPASS\t.\t{fmt}\t0/0:30:99:30,0",    # reference call
        f"1\t5050\t.\tC\tT\t50\tPASS\t.\t{fmt}\t{ok}",              # non-ACMG gene: never scanned
    ]


def test_scan_novel_acmg_lof_filters_and_keeps_rare_high_impact(tmp_path: Path) -> None:
    personal = _write_vcf(tmp_path / "personal.vcf.gz", _personal_lof_body())
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", _CDS)
    clinvar = _write_vcf(tmp_path / "clinvar.vcf.gz", [
        "1\t1085\t9\tC\tT\t.\t.\tCLNSIG=Benign;CLNREVSTAT=criteria_provided,_single_submitter",
    ], with_sample=False)
    api = FakeAnnotationClient(
        vep={vid: _high() for vid in ("1-999-G-A", "1-1102-C-T", "1-2010-C-T", "1-2020-C-T")}
        | {"1-1090-C-T": {**_high(), "impact": "MODERATE"}},
        variants={"1-2010-C-T": _af(0.01), "1-2020-C-T": _af(0.0005)},
    )

    novel = step5.scan_novel_acmg_lof(personal, cds, {"1-1050-C-T"}, api, clinvar_vcf=clinvar)

    assert len(api.vep_calls) == 1
    sent = {v[0] for v in api.vep_calls[0]}
    assert sent == {"1-999-G-A", "1-1090-C-T", "1-1102-C-T", "1-2010-C-T", "1-2020-C-T"}
    assert all(v[1] == "BRCA1" for v in api.vep_calls[0])
    # gnomAD is only queried for HIGH-impact calls
    assert sorted(api.variant_calls) == ["1-1102-C-T", "1-2010-C-T", "1-2020-C-T", "1-999-G-A"]

    by_vid = {r["variant_id"]: r for r in novel}
    assert set(by_vid) == {"1-999-G-A", "1-1102-C-T", "1-2020-C-T"}
    first = by_vid["1-999-G-A"]
    assert first["gene"] == "BRCA1"
    assert first["rsid"] == "rs1"
    assert (first["gt"], first["dp"], first["gq"], first["ab"], first["filter"]) == ("0/1", 30, 99, 0.5, "PASS")
    assert first["impact"] == "HIGH" and first["consequence"] == "stop_gained"
    assert first["gnomad_status"] == "absent"
    assert by_vid["1-1102-C-T"]["gt"] == "1/1"
    assert by_vid["1-2020-C-T"]["dp"] == 40
    assert by_vid["1-2020-C-T"]["gnomad_af"] == 0.0005


def test_scan_novel_acmg_lof_missing_inputs_return_empty(tmp_path: Path) -> None:
    api = FakeAnnotationClient()
    personal = _write_vcf(tmp_path / "personal.vcf.gz", _personal_lof_body())
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", _CDS)
    assert step5.scan_novel_acmg_lof(tmp_path / "absent.vcf.gz", cds, set(), api) == []
    assert step5.scan_novel_acmg_lof(personal, tmp_path / "absent.bed.gz", set(), api) == []
    assert api.vep_calls == [] and api.variant_calls == []


def test_scan_novel_acmg_lof_skips_vep_when_no_candidates(tmp_path: Path) -> None:
    api = FakeAnnotationClient()
    personal = _write_vcf(tmp_path / "personal.vcf.gz", ["1\t5050\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15"])
    cds = _write_cds_bed(tmp_path / "cds.bed.gz", _CDS)
    # Missing ClinVar path is tolerated
    assert step5.scan_novel_acmg_lof(personal, cds, set(), api, clinvar_vcf=tmp_path / "absent.vcf.gz") == []
    assert api.vep_calls == []


# ---------------------------------------------------------------- render_variant_table

def _row(**over: Any) -> dict[str, Any]:
    row = {
        "gene": "GENEA", "variant_id": "1-1000-A-G", "chrom": "1", "pos": 1000, "ref": "A", "alt": "G",
        "rsid": ".", "gt": "0/1", "zygosity": "HET", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5,
        "clnsig": "Pathogenic", "clinvar_stars": 2, "moi": "AR", "clndn": "Synthetic_disorder_A",
        "acmg_sf": False, "potential_comphet": False, "clinvar_category": "PLP",
    }
    row.update(over)
    return row


def test_render_variant_table_empty() -> None:
    assert step5.render_variant_table([]) == "_None identified._\n"


def test_render_variant_table_row_formatting() -> None:
    rows = [
        _row(),
        _row(gene="BRCA1", acmg_sf=True, potential_comphet=True, clinvar_stars=4,
             gnomad_af=0.00002, gnomad_status="ok", gnomad_popmax_af=0.0012, gnomad_popmax_pop="syn"),
        _row(gene="", clndn="Synthetic_" + "x" * 100 + "|Other_condition", ref="A" * 30, alt="G",
             gnomad_af=None, gnomad_status="api_error"),
    ]
    out = step5.render_variant_table(rows)
    lines = out.rstrip("\n").split("\n")
    assert len(lines) == 5
    assert lines[0].startswith("| Gene |") and "Filter Reason" not in lines[0]

    assert "**GENEA** |" in lines[2]
    assert "`1:1000 A>G`" in lines[2]
    assert "**HIGH** (30/99/0.5)" in lines[2]
    assert "Pathogenic (★★☆☆)" in lines[2]
    assert "not queried" in lines[2]
    assert "Synthetic disorder A" in lines[2]

    assert "**BRCA1** **[ACMG]** **[CompHet?]**" in lines[3]
    assert "(★★★★)" in lines[3]
    assert "2.00e-05 (syn: 0.1200%)" in lines[3]

    assert lines[4].startswith("| **.** |")
    assert "`1:1000 AAAAAAAA..>G..`" in lines[4]
    assert "API error" in lines[4]
    cond = lines[4].rstrip(" |").rsplit("| ", 1)[1]
    assert cond == "Synthetic " + "x" * 100 + " (+1 more)" and "..." not in cond


def test_render_variant_table_clinvar_id_column() -> None:
    out = step5.render_variant_table([
        _row(clinvar_id="12345"), _row(clinvar_id=None), _row(clinvar_id="."), _row(clinvar_id="9|8"), _row(),
    ])
    lines = out.rstrip("\n").split("\n")
    header = [c.strip() for c in lines[0].strip("|").split("|")]
    assert header[2:4] == ["rsID", "ClinVar ID"]
    assert lines[1].count("---") == len(header)
    cells = [[c.strip() for c in ln.strip("|").split("|")] for ln in lines[2:3]]
    assert cells[0][3] == "12345"
    assert " | . | - | `0/1`" in lines[3] and " | . | - | `0/1`" in lines[4]
    assert " | . | - | `0/1`" in lines[6]
    assert "9\\|8" in lines[5]


def test_render_variant_table_filter_reason_column() -> None:
    out = step5.render_variant_table([_row(artifact_reason="BA1 common AF")], include_filter_reason=True)
    lines = out.rstrip("\n").split("\n")
    assert lines[0].endswith("Filter Reason |")
    assert lines[1].endswith("---|---|")
    assert lines[2].endswith(" BA1 common AF |")


# ---------------------------------------------------------------- render_cnv_sv_table

def _cnv(i: int, length: int = 1500, acmg: str = "") -> dict[str, Any]:
    return {
        "source": "Canvas_CNV", "svtype": "CNV", "chrom": "1", "start": 10_000 + i, "end": 10_000 + i + length,
        "length_bp": length, "cn_or_gt": "CN=1", "filter": "PASS", "sample_ft": "PASS",
        "acmg_genes": acmg, "genes_preview": "GENEA", "n_clinvar_genes": 1, "artifact_flag": "OK",
    }


def test_render_cnv_sv_table() -> None:
    assert step5.render_cnv_sv_table([]) == "_None identified._\n"

    out = step5.render_cnv_sv_table([_cnv(0), _cnv(1, length=500, acmg="BRCA1")])
    lines = out.rstrip("\n").split("\n")
    assert len(lines) == 4
    assert "`1:10,000-11,500`" in lines[2] and "1.5 kb" in lines[2] and "**-**" in lines[2]
    assert "500 bp" in lines[3] and "**BRCA1**" in lines[3]
    assert "Showing top" not in out

    many = step5.render_cnv_sv_table([_cnv(i) for i in range(5)], max_rows=3)
    assert many.count("| Canvas_CNV |") == 3
    assert "_Showing top 3 of 5 entries" in many


# ---------------------------------------------------------------- main() end to end

def _raw_summary() -> dict[str, Any]:
    shared = _row(gene="GENEAD", variant_id="1-1000-A-G", moi="AD", acmg_sf=False)
    carrier = _row(gene="GENEAR", variant_id="1-3000-C-T", pos=3000, ref="C", alt="T")
    common = _row(gene="GENEAR2", variant_id="1-4000-G-A", pos=4000, ref="G", alt="A")
    conflicting = _row(gene="GENECF", variant_id="1-5000-T-C", pos=5000, ref="T", alt="C",
                       clinvar_category="CONFLICTING_PLP", clnsig="Conflicting_classifications_of_pathogenicity")
    cnv_ok = {**_cnv(0), "artifact_flag": "OK"}
    cnv_flagged = {**_cnv(1), "artifact_flag": "LOH_BLOCK"}
    return {
        "sample": "synthetic_sample",
        "reference_metadata": {
            "run_date": "2026-01-01", "clinvar_date": "20260101", "gencc_date": "2026-01-01",
            "gencode_release": "v46", "acmg_sf_version": "v3.3 (84 genes)",
        },
        "personal_stats": {"total_variant_records": 1234, "non_ref_calls": 1000},
        "counts": {"incidental_ad_acmg": 1, "hom_hemi_comphet": 1, "carrier_ar_xl": 2,
                   "plp_unknown_moi": 0, "conflicting_plp": 1, "risk_or_drug": 0},
        "buckets": {
            "incidental_ad_acmg": [shared],
            # The same variant can sit in two buckets; it is enriched and reported once
            "hom_hemi_comphet": [{**shared, "zygosity": "HOM_ALT", "gt": "1/1"}],
            "carrier_ar_xl": [carrier, common],
            "plp_unknown_moi": [],
            "conflicting_plp": [conflicting],
            "risk_or_drug": [],
        },
        "cnv_sv_overlaps": [cnv_ok, cnv_flagged],
    }


@pytest.mark.parametrize("refresh_flag", [False, True])
def test_main_end_to_end_renders_report(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, refresh_flag: bool) -> None:
    sample = "synthetic_sample"
    ref_dir = tmp_path / "data" / "reference"
    reports = tmp_path / "results" / "reports" / sample
    proc = tmp_path / "data" / "processed" / sample
    for d in (ref_dir, reports, proc):
        d.mkdir(parents=True)
    (reports / "carrier_screen_raw.json").write_text(json.dumps(_raw_summary()), encoding="utf-8")
    _write_vcf(proc / "snp_indel.variants.norm.vcf.gz", [
        "1\t1050\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
        "1\t5000\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",  # the conflicting-P/LP hit: not in 2b
    ])
    _write_cds_bed(ref_dir / "gencode.v46.cds.nochr.bed.gz", [("1", 1000, 1100, "BRCA1"), ("1", 4990, 5010, "BRCA2")])

    FakeAnnotationClient.instances = []

    def make_client(cache_path: Path, refresh: bool | None = None) -> FakeAnnotationClient:
        return FakeAnnotationClient(
            cache_path, refresh,
            variants={"1-4000-G-A": _af(0.08)},       # common: demoted to the audit-trail section
            vep={"1-1050-C-T": _high("frameshift_variant"), "1-5000-T-C": _high()},
        )

    monkeypatch.setattr(step5, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step5, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(step5, "CachedAnnotationClient", make_client)
    argv = ["05_annotate_candidates.py", "--sample", sample] + (["--refresh-cache"] if refresh_flag else [])
    monkeypatch.setattr(sys, "argv", argv)

    step5.main()

    (api,) = FakeAnnotationClient.instances
    assert api.cache_path == ref_dir / "api_cache.json"
    assert api.refresh is (True if refresh_flag else None)
    assert api.saved
    assert sorted(api.gene_calls) == ["GENEAD", "GENEAR", "GENEAR2", "GENECF"]
    assert set(api.variant_calls) >= {"1-1000-A-G", "1-3000-C-T", "1-4000-G-A", "1-5000-T-C"}

    enriched = pd.read_csv(reports / "carrier_screening_plp_enriched.tsv", sep="\t")
    assert list(enriched["variant_id"]) == ["1-1000-A-G", "1-3000-C-T", "1-4000-G-A"]
    assert list(enriched["primary_bucket"]) == ["incidental_ad_acmg", "carrier_ar_xl", "carrier_ar_xl"]
    assert list(enriched["artifact_flag"]) == ["OK", "OK", "LIKELY_ARTIFACT_OR_COMMON"]
    assert enriched.loc[0, "pLI"] == 0.5

    data = json.loads((reports / "carrier_screen_enriched.json").read_text(encoding="utf-8"))
    assert [r["variant_id"] for r in data["novel_acmg_lof"]] == ["1-1050-C-T"]
    assert data["buckets"]["conflicting_plp"][0]["artifact_flag"] == "OK"

    md = (reports / "carrier_screening_report.md").read_text(encoding="utf-8")
    assert md.startswith("# Personal 30x WGS Carrier Screening & Clinical Variant Report (Synthetic_Sample)")
    assert "**ClinVar:** 20260101" in md
    assert "1,234 (1,000 non-reference genotypes)" in md
    assert "(after artifact filter):** 1 *(raw: 2)*" in md          # carrier bucket: one demoted
    assert "Filtered likely artifacts / common polymorphisms (BA1/BS1 or 0★ legacy):** 1" in md
    assert "1 non-artifact (1 flagged LOH/mega-SV artifacts" in md
    for heading in ("## 1. Run Summary", "### 2b.", "## 3.", "## 4.", "## 5.", "## 6.", "## 7.", "## 8."):
        assert heading in md

    sec4 = md.split("## 4.")[1].split("## 5.")[0]
    sec6 = md.split("## 6.")[1].split("## 7.")[0]
    assert "GENEAR**" in sec4 and "GENEAR2" not in sec4
    assert "GENEAR2" in sec6 and "BA1 common AF" in sec6
    sec2b = md.split("### 2b.")[1].split("## 3.")[0]
    assert "**BRCA1**" in sec2b and "frameshift_variant" in sec2b and "p.Syn1Ter" in sec2b
