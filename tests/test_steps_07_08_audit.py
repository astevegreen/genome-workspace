"""Audit tests for Step 7 (scripts/07_deep_analysis.py) and Step 8 (scripts/08_couple_carrier_screen.py).

They cover edge cases the main test files miss. Every sample label (sampleA = male partner, sampleB =
female partner), genotype and finding below is synthetic; the annotation API is always faked.
Tests marked `xfail(strict=True)` pin behaviour that changes what a report says; they are left to the
owner and flip to a pass when fixed.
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

from lib.constants import TARGETED_MARKERS  # noqa: E402
from lib.genomics import compute_gene_gvcf_coverage  # noqa: E402


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step7 = _load_script_module("07_deep_analysis.py", "step7_audit_under_test")
step8 = _load_script_module("08_couple_carrier_screen.py", "step8_audit_under_test")

_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
    '##FORMAT=<ID=QS,Number=1,Type=Float,Description="Quality score">',
    '##FORMAT=<ID=BC,Number=1,Type=Integer,Description="Bin count">',
    '##FORMAT=<ID=RC,Number=1,Type=Integer,Description="Read count">',
]
_CONTIGS = {"1": 10_000_000, "6": 50_000_000, "19": 50_000_000, "X": 160_000_000, "Y": 60_000_000,
            "MT": 16_569}


def _write_vcf(path: Path, body: list[str], contigs: dict[str, int] | None = None) -> Path:
    contigs = contigs or _CONTIGS
    order = {c: i for i, c in enumerate(contigs)}
    body = sorted(body, key=lambda ln: (order[ln.split("\t")[0]], int(ln.split("\t")[1])))
    head = list(_HEADER) + [f"##contig=<ID={c},length={n}>" for c, n in contigs.items()]
    head.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample")
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


def _marker(rsid: str) -> tuple:
    return next(m for m in TARGETED_MARKERS if m[2] == rsid)


class FakeApi:
    """Stands in for CachedAnnotationClient: no network, canned answers, records save()."""

    def __init__(self) -> None:
        self.saved = False

    def query_ensembl_vep_batch(self, inputs):
        return {}

    def query_gnomad_variant(self, variant_id: str) -> dict[str, Any]:
        return {"gnomad_af": None, "gnomad_status": "absent"}

    def save(self) -> None:
        self.saved = True


def _hit(vid: str, gene: str, chrom: str, **kw: Any) -> dict[str, Any]:
    row = {
        "variant_id": vid, "gene": gene, "chrom": chrom, "rsid": ".", "moi": "AR",
        "clnsig": "Pathogenic", "clnsigconf": "", "clinvar_stars": 2, "artifact_flag": "OK",
        "artifact_reason": "", "gt": "0/1", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5,
        "mq": 60, "gnomad_af": None, "gnomad_status": "absent", "clndn": "synthetic_condition",
        "acmg_sf": False,
    }
    row.update(kw)
    return row


# ---------------------------------------------------------------------------
# Step 7
# ---------------------------------------------------------------------------

def _setup_step7(root: Path, risk_rows: list[dict[str, Any]]) -> Path:
    ref_dir = root / "data" / "reference"
    proc = root / "data" / "processed" / "sampleA"
    reports = root / "results" / "reports" / "sampleA"
    for d in (ref_dir, proc, reports, root / "config"):
        d.mkdir(parents=True)
    with gzip.open(ref_dir / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1200\tBRCA1\n")
    _write_vcf(proc / "cnv.vcf.gz", [])
    _write_vcf(proc / "sv.vcf.gz", [])
    _write_vcf(proc / "snp_indel.genome.vcf.gz", ["1\t1001\t.\tA\t.\t.\tPASS\tEND=1200;MinDP=30\tGT:DP\t0/0:30"])
    _write_vcf(proc / "snp_indel.variants.norm.vcf.gz", [])
    (reports / "carrier_screen_enriched.json").write_text(json.dumps({
        "clinvar_plp_genes": ["BRCA1"], "buckets": {},
    }), encoding="utf-8")
    pd.DataFrame(risk_rows).to_csv(reports / "snp_indel_risk_or_drug.tsv", sep="\t", index=False)
    (root / "config" / "samples.tsv").write_text("label\tsex\nsampleA\tM\n", encoding="utf-8")
    return reports


def test_step7_risk_and_drug_tables_print_blank_cells_not_nan(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Step 4 writes blank cells for an intergenic gene, an empty CLNDN and a missing allele balance
    reports = _setup_step7(tmp_path, [
        {"gene": "", "rsid": "rs1", "gt": "0/1", "clnsig": "drug_response", "clinvar_stars": "2",
         "clndn": "", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": ""},
        {"gene": "GENEB", "rsid": "", "gt": "0/1", "clnsig": "risk_factor", "clinvar_stars": "1",
         "clndn": "", "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5},
    ])
    drug, risk = step7.summarize_risk_and_drug(reports / "snp_indel_risk_or_drug.tsv")
    assert not drug.isna().any().any() and not risk.isna().any().any()

    monkeypatch.setattr(step7, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step7, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(sys, "argv", ["07_deep_analysis.py", "--sample", "sampleA"])
    step7.main()
    md = (reports / "deep_dive_report.md").read_text(encoding="utf-8")
    sections = md.split("## 4. ClinVar Drug-Response Hits", 1)[1]
    assert "nan" not in sections
    assert "| **.** | rs1 | `0/1` | HIGH (30/99/) | 2★ |  |" in sections
    assert "| **GENEB** | . | `0/1` | risk_factor | 1★ |  |" in sections


def test_step7_coverage_audit_gene_on_contig_missing_from_gvcf_header(tmp_path: Path) -> None:
    # The gVCF header has no MT contig at all (pysam raises only then; a listed contig without
    # records just yields nothing)
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", ["1\t1001\t.\tA\t.\t.\tPASS\tEND=1200;MinDP=30\tGT:DP\t0/0:30"],
                      contigs={"1": 10_000_000})
    with pysam.VariantFile(str(gvcf)) as gvf, pytest.raises(ValueError):
        compute_gene_gvcf_coverage(gvf, "MT", [(100, 200)])  # the crash the audit used to hit

    cds_by_gene = {"MT-GENEQ": ("MT", [(100, 200), (300, 350)]), "BRCA1": ("1", [(1000, 1200)])}
    rows = step7.run_gvcf_coverage_audit(gvcf, cds_by_gene, {"MT-GENEQ"})
    mt = next(r for r in rows if r["gene"] == "MT-GENEQ")
    assert mt == {
        "gene": "MT-GENEQ", "panel": "Sample_Carrier_Hit", "chrom": "MT", "n_cds_exons": 2,
        "cds_bp": 150, "pct_ge_10x": 0.0, "pct_ge_1x": 0.0, "pct_0x_nocall": 100.0,
    }
    assert next(r for r in rows if r["gene"] == "BRCA1")["pct_ge_10x"] == 100.0


def test_step7_marker_site_with_a_different_alt_is_not_ref_confirmed(tmp_path: Path) -> None:
    _, _, _, chrom, pos, ref, alt, _ = _marker("rs7412")
    other = next(b for b in "ACGT" if b not in (ref, alt))
    norm = _write_vcf(tmp_path / "s.norm.vcf.gz", [
        f"{chrom}\t{pos}\t.\t{ref}\t{other}\t99\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
    ])
    gvcf = _write_vcf(tmp_path / "s.genome.vcf.gz", [
        f"{chrom}\t{pos}\t.\t{ref}\t{other}\t99\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
    ])
    rows, _ = step7.run_targeted_marker_genotyping(gvcf, norm)
    row = next(r for r in rows if r["rsid"] == "rs7412")
    assert (row["status"], row["gt"]) == ("DIFFERENT_ALT", "./.")
    assert next(r for r in rows if r["rsid"] == "rs429358")["status"] == "NOT_COVERED"  # no record at all


def test_step7_low_depth_apoe_reference_is_no_call(tmp_path: Path) -> None:
    def genotype(depth: int) -> str:
        body = []
        for rs in ("rs429358", "rs7412"):
            _, _, _, chrom, pos, ref, _, _ = _marker(rs)
            body.append(f"{chrom}\t{pos}\t.\t{ref}\t.\t.\tPASS\tEND={pos};MinDP={depth}\tGT:DP\t0/0:{depth}")
        gvcf = _write_vcf(tmp_path / f"g{depth}.vcf.gz", sorted(body, key=lambda b: int(b.split("\t")[1])))
        norm = _write_vcf(tmp_path / f"n{depth}.vcf.gz", ["1\t100\t.\tA\tG\t99\tPASS\t.\tGT\t0/1"])
        return step7.run_targeted_marker_genotyping(gvcf, norm)[1]

    assert genotype(5).startswith("Unresolved")
    assert genotype(30).startswith("ε3/ε3")


# ---------------------------------------------------------------------------
# Step 8
# ---------------------------------------------------------------------------

def _write_markers(path: Path, dp_rs12: Any) -> None:
    pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": "rs429358", "locus": "19:1 T>C",
         "description": "apoe4", "gt": "0/0 (REF)", "dp": 30, "status": "x"},
        {"category": "clinical", "gene": "APOE", "rsid": "rs7412", "locus": "19:2 C>T",
         "description": "apoe2", "gt": "0/0 (REF)", "dp": 30, "status": "x"},
        {"category": "pgx", "gene": "DPYD", "rsid": "rs12", "locus": "1:12 C>T",
         "description": "dpyd-row", "gt": "./." if dp_rs12 is None else "0/0 (REF)", "dp": dp_rs12,
         "status": "x"},
    ]).to_csv(path, sep="\t", index=False)


def _setup_step8(root: Path) -> None:
    ref = root / "data" / "reference"
    ref.mkdir(parents=True)
    with gzip.open(ref / "gencode.v46.cds.nochr.bed.gz", "wt", encoding="utf-8") as f:
        f.write("1\t1000\t1100\tGENEAR\n")
    for lbl in ("sampleA", "sampleB"):
        rep = root / "results" / "reports" / lbl
        rep.mkdir(parents=True)
        _write_vcf(root / f"data/processed/{lbl}/snp_indel.variants.norm.vcf.gz", [
            "X\t10000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
            "X\t20000000\t.\tA\tG\t99\tPASS\t.\tGT\t1/1",
        ])
        _write_vcf(root / f"data/processed/{lbl}/snp_indel.genome.vcf.gz", [
            "1\t1001\t.\tA\t.\t.\tPASS\tEND=1100;MinDP=30\tGT:DP\t0/0:30",
        ])
        pd.DataFrame([]).to_csv(rep / "cnv_sv_exonic_clinical.tsv", sep="\t", index=False)
    (root / "results/reports/sampleA/carrier_screen_enriched.json").write_text(json.dumps({"buckets": {
        "carrier_ar_xl": [_hit("1-1050-A-G", "GENEAR", "1")],
    }}), encoding="utf-8")
    (root / "results/reports/sampleB/carrier_screen_enriched.json").write_text(
        json.dumps({"buckets": {}}), encoding="utf-8")
    _write_markers(root / "results/reports/sampleA/targeted_markers.tsv", 31)
    _write_markers(root / "results/reports/sampleB/targeted_markers.tsv", None)  # not covered


def _patch_step8(monkeypatch: pytest.MonkeyPatch, root: Path, api: Any, *extra: str) -> None:
    monkeypatch.setattr(step8, "REPO_ROOT", root)
    monkeypatch.setattr(step8, "REFERENCE_DIR", root / "data" / "reference")
    monkeypatch.setattr(step8, "CachedAnnotationClient", lambda *a, **k: api)
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", *extra])


def test_step8_from_existing_json_without_json_is_an_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # Used to fall through to a full fresh run (VEP/gnomAD queries, then a crash on the absent VCFs)
    _patch_step8(monkeypatch, tmp_path, None, "--from-existing-json")
    monkeypatch.setattr(step8, "CachedAnnotationClient", lambda *a, **k: pytest.fail("no fresh run"))
    with pytest.raises(SystemExit) as exc:
        step8.main()
    assert exc.value.code == 2
    assert "couple_carrier_screen.json does not exist" in capsys.readouterr().err


def test_step8_annotation_cache_saved_when_partner_scan_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup_step8(tmp_path)
    api = FakeApi()
    _patch_step8(monkeypatch, tmp_path, api)

    def boom(*a: Any, **k: Any) -> list[dict[str, Any]]:
        raise RuntimeError("synthetic scan failure")

    monkeypatch.setattr(step8, "scan_partner_gene_for_rare_coding_variants", boom)
    with pytest.raises(RuntimeError, match="synthetic scan failure"):
        step8.main()
    assert api.saved


def test_step8_marker_depths_print_dash_and_whole_numbers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup_step8(tmp_path)
    api = FakeApi()
    _patch_step8(monkeypatch, tmp_path, api)
    step8.main()
    assert api.saved
    report = (tmp_path / "results/reports/couple/couple_carrier_screening_report.md").read_text(encoding="utf-8")
    section7 = report.split("## 7. Side-by-Side", 1)[1]
    assert "| pgx | **DPYD** | rs12 | `0/0 (REF)` (31) | `./.` (-) | dpyd-row |" in section7
    assert "nan" not in section7 and ".0)" not in section7


def test_step8_fmt_dp() -> None:
    assert step8._fmt_dp(None) == "-"
    assert step8._fmt_dp(float("nan")) == "-"
    assert step8._fmt_dp(30.0) == "30"
    assert step8._fmt_dp(30) == "30"
    assert step8._fmt_dp(12.5) == "12.5"
    assert step8._fmt_dp("n/a") == "n/a"


_REF_META = {"run_date": "2000-01-01", "clinvar_date": "c-date", "gencc_date": "g-date",
             "acmg_sf_version": "v3.3 (84 genes)", "gencode_release": "v46"}


def _tm_merged() -> pd.DataFrame:
    return pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": r, "locus": "19:1 T>C", "description": "apoe",
         "gt_sampleA": "0/0 (REF)", "dp_sampleA": 30, "gt_sampleB": "0/0 (REF)", "dp_sampleB": 30}
        for r in ("rs429358", "rs7412")
    ])


def _summary(**overrides: Any) -> str:
    kwargs: dict[str, Any] = dict(
        male_lbl="sampleA", fem_lbl="sampleB", ref_meta=_REF_META,
        shared_snv_matches=[], shared_sv_only=[], partner_rescue_rows=[],
        maternal_x_snv=[], maternal_x_sv=[], maternal_mt_snv=[], ad_acmg_hits=[],
        novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=_tm_merged(),
    )
    kwargs.update(overrides)
    return step8.render_plain_language_summary(**kwargs)


@pytest.mark.xfail(
    strict=True,
    reason="Wording left to the owner: the plain summary labels a partner gene 'Cleared' from zero rare "
    "variants and zero SVs alone, even when much of its coding sequence lacks >=10x PASS coverage.",
)
def test_step8_partner_gene_with_poor_coverage_is_not_cleared() -> None:
    md = _summary(partner_rescue_rows=[{
        "carrier_partner": "sampleA", "checked_partner": "sampleB", "gene": "GENEAR", "moi": "AR",
        "carrier_variant": "1-100-A-G", "carrier_rsid": ".", "carrier_evidence": "CLINVAR_PLP (Pathogenic)",
        "partner_pct_ge_10x": 40.0, "partner_rare_coding_count": 0, "partner_exonic_sv_count": 0,
    }])
    assert "**Cleared**" not in md


def test_step8_plain_summary_with_one_partner_bam_does_not_say_both() -> None:
    md = _summary(male_bam={"smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False,
                                     "interpretation": "typical"}}, fem_bam=None)
    assert "run on both" not in md


def test_step8_sex_qc_without_non_par_x_calls_is_not_inferred_male(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "x.vcf.gz", ["X\t1000000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1"])  # PAR1 only
    assert step8.check_sex_qc(vcf, "F")["inferred_sex"] != "M"


@pytest.mark.parametrize(("alts", "gt", "expected"), [
    (".", "0/0", True), ("<NON_REF>", "0/0", True), ("G", "0/0", True),
    ("G", "0/1", False), ("G", "./.", False), ("G,T", "0/2", False),
])
def test_step7_only_reference_records_count_as_ref(tmp_path: Path, alts: str, gt: str, expected: bool) -> None:
    vcf = _write_vcf(tmp_path / "r.vcf.gz", [f"1\t100\t.\tA\t{alts}\t.\tPASS\t.\tGT\t{gt}"])
    with pysam.VariantFile(str(vcf)) as vf:
        rec = next(iter(vf))
        assert step7._is_reference_record(rec, rec.samples[0]) is expected


def test_step8_sex_qc_without_any_x_contig_is_unknown(tmp_path: Path) -> None:
    vcf = _write_vcf(tmp_path / "x.vcf.gz", ["1\t100\t.\tA\tG\t99\tPASS\t.\tGT\t0/1"])
    qc = step8.check_sex_qc(vcf, "F")
    assert (qc["inferred_sex"], qc["concordant"]) == ("UNKNOWN", None)


def test_step8_plain_summary_names_the_partner_with_bam_results() -> None:
    bam = {"smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False, "interpretation": "typical"}}
    md = _summary(male_bam=None, fem_bam=bam)
    assert "run on Sampleb's 30x WGS alignment only (no BAM results for Samplea)" in md
    assert "only Sampleb's calls have been audited" in md
    both = _summary(male_bam=bam, fem_bam=bam)
    assert "run on both 30x WGS alignments" in both and "all have now been audited" in both


def test_step8_carrier_gene_without_cds_entry_gets_a_not_checked_row(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup_step8(tmp_path)
    (tmp_path / "results/reports/sampleA/carrier_screen_enriched.json").write_text(json.dumps({"buckets": {
        "carrier_ar_xl": [_hit("1-5000-A-G", "GENENOCDS", "1")],
    }}), encoding="utf-8")
    _patch_step8(monkeypatch, tmp_path, FakeApi())
    step8.main()
    couple = tmp_path / "results/reports/couple"
    for name in ("couple_carrier_screening_report.md", "plain_language_summary.md"):
        (row,) = [ln for ln in (couple / name).read_text(encoding="utf-8").splitlines() if "**GENENOCDS**" in ln]
        assert "ot checked" in row and "no GENCODE CDS entry" in row and "Cleared" not in row
    # The re-render from JSON prints the same row
    _patch_step8(monkeypatch, tmp_path, None, "--from-existing-json")
    step8.main()
    assert "no GENCODE CDS entry" in (couple / "plain_language_summary.md").read_text(encoding="utf-8")


def test_step8_low_depth_apoe_reference_is_no_call() -> None:
    tm = _tm_merged().assign(status_sampleA="REF_LOW_DP", status_sampleB="REF_CONFIRMED")
    md = _summary(tm_merged=tm)
    assert "- **Samplea:** `Unresolved" in md and "- **Sampleb:** `ε3/ε3" in md


def test_step8_partner_without_bam_still_needs_fmr1_and_smn1_tests() -> None:
    bam = {"smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False, "interpretation": "typical"}}
    note = "has no BAM results, so still needs the *FMR1* and *SMN1* tests."
    assert _summary(male_bam=bam).count(f"**Sampleb** {note}") == 2
    assert note not in _summary(male_bam=bam, fem_bam=bam)


def test_step8_reports_name_a_failed_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _setup_step8(tmp_path)
    out = tmp_path / "results" / "reports" / "couple"
    # The second pass re-renders from the JSON without the flag and must keep the note
    for extra in (("--run-failed", "sampleB"), ("--from-existing-json",)):
        _patch_step8(monkeypatch, tmp_path, FakeApi(), *extra)
        step8.main()
        for name in ("couple_carrier_screening_report.md", "plain_language_summary.md"):
            md = (out / name).read_text(encoding="utf-8")
            assert "the latest run for Sampleb did not finish cleanly" in md
    assert "Pipeline run failed" not in _summary()
