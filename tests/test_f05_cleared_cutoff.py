"""F-05: Step 8 "Cleared" needs >= 95% of coding bases at the depth cutoff; a male's hemizygous chrX gene is
judged at 5x (half the diploid 10x) in Step 7 and Step 8. Synthetic coverage data only."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import pysam
import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.genomics import compute_gene_gvcf_coverage


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step7 = _load_script_module("07_deep_analysis.py", "step7_f05_under_test")
step8 = _load_script_module("08_couple_carrier_screen.py", "step8_f05_under_test")

CLEARED = "**Cleared** (0 rare coding, 0 exonic SVs)"

# Synthetic CDS (0-based, half-open): one gene in chrX non-PAR, one inside PAR1, one autosomal
NON_PAR_X = ("X", [(3_000_000, 3_000_100)])
PAR1_X = ("X", [(1_000_000, 1_000_100)])
AUTOSOMAL = ("1", [(1_000, 1_100)])


def _write_gvcf(path: Path, body: list[str]) -> Path:
    head = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        "##contig=<ID=1,length=10000>",
        "##contig=<ID=X,length=156040895>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsampleA",
    ]
    raw = path.with_suffix("")
    raw.write_text("\n".join(head + body) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


@pytest.fixture
def gvcf_6x(tmp_path: Path) -> Path:
    """Every synthetic CDS base PASS at 6x: enough for a hemizygous gene (5x), not for a diploid one (10x)."""
    return _write_gvcf(tmp_path / "s.genome.vcf.gz", [
        "1\t1001\t.\tA\t.\t.\tPASS\tEND=1100;MinDP=6\tGT:DP\t0/0:6",
        "X\t1000001\t.\tA\t.\t.\tPASS\tEND=1000100;MinDP=6\tGT:DP\t0/0:6",
        "X\t3000001\t.\tA\t.\t.\tPASS\tEND=3000100;MinDP=6\tGT:DP\t0:6",
    ])


def _row(pct: float, **extra: Any) -> dict[str, Any]:
    return {
        "carrier_partner": "sampleA", "checked_partner": "partnerB", "gene": "GENEAR", "moi": "AR",
        "carrier_variant": "1-100-A-G", "carrier_rsid": ".", "carrier_evidence": "CLINVAR_PLP (Pathogenic)",
        "partner_cds_bp": 100, "partner_pct_ge_10x": pct, "partner_rare_coding_count": 0,
        "partner_exonic_sv_count": 0, **extra,
    }


def _summary_with(row: dict[str, Any]) -> str:
    tm = pd.DataFrame([{
        "category": "clinical", "gene": "APOE", "rsid": rs, "locus": "19:1 T>C", "description": "apoe",
        "gt_sampleA": "0/0 (REF)", "dp_sampleA": 30, "gt_partnerB": "0/0 (REF)", "dp_partnerB": 30,
    } for rs in ("rs429358", "rs7412")])
    return step8.render_plain_language_summary(
        male_lbl="sampleA", fem_lbl="partnerB",
        ref_meta={"run_date": "2000-01-01", "clinvar_date": "c", "gencc_date": "g",
                  "acmg_sf_version": "v3.3 (84 genes)", "gencode_release": "v46"},
        shared_snv_matches=[], shared_sv_only=[], partner_rescue_rows=[row],
        maternal_x_snv=[], maternal_x_sv=[], maternal_mt_snv=[], ad_acmg_hits=[],
        novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=tm,
    )


def test_step8_reuses_step7_reduced_sensitivity_cutoff() -> None:
    assert step8._step7.REDUCED_SENSITIVITY_PCT == 95.0


def test_cleared_at_95_percent() -> None:
    md = _summary_with(_row(95.0))
    assert CLEARED in md
    assert "Not cleared" not in md


def test_not_cleared_at_94_9_percent_exact_text() -> None:
    md = _summary_with(_row(94.9))
    assert "| **Not cleared: low coverage** (94.9% of coding bases at >= 10x) |" in md
    assert CLEARED not in md


def test_not_cleared_just_under_cutoff_never_reads_95() -> None:
    assert step8._cleared_or_low_coverage(_row(94.97)) == (
        "**Not cleared: low coverage** (94.9% of coding bases at >= 10x)"
    )


def test_found_variants_still_read_review_at_low_coverage() -> None:
    md = _summary_with(_row(50.0, partner_rare_coding_count=1))
    assert "**Review:** 1 rare coding, 0 exonic SV(s)" in md
    assert "Not cleared" not in md


def test_min_pass_dp_by_sex_and_par() -> None:
    assert step7.coverage_min_pass_dp(*NON_PAR_X, "M") == 5
    assert step7.coverage_min_pass_dp("chrX", NON_PAR_X[1], "M") == 5
    assert step7.coverage_min_pass_dp(*NON_PAR_X, "F") == 10
    assert step7.coverage_min_pass_dp(*NON_PAR_X, "") == 10  # unknown sex: judged as diploid
    assert step7.coverage_min_pass_dp(*PAR1_X, "M") == 10
    assert step7.coverage_min_pass_dp(*AUTOSOMAL, "M") == 10
    # A gene with any CDS base inside a PAR is judged as diploid
    assert step7.coverage_min_pass_dp("X", [(2_781_000, 2_782_000)], "M") == 10


def test_step7_audit_male_chrx_gene_cleared_at_5x(gvcf_6x: Path) -> None:
    cds = {"GENEXH": NON_PAR_X, "GENEPAR": PAR1_X, "GENEAUTO": AUTOSOMAL}
    male = {r["gene"]: r for r in step7.run_gvcf_coverage_audit(gvcf_6x, cds, set(cds), sex="M")}
    female = {r["gene"]: r for r in step7.run_gvcf_coverage_audit(gvcf_6x, cds, set(cds), sex="F")}
    assert male["GENEXH"]["pct_ge_10x"] == 100.0  # judged at 5x
    assert female["GENEXH"]["pct_ge_10x"] == 0.0  # judged at 10x
    assert male["GENEPAR"]["pct_ge_10x"] == 0.0  # PAR: diploid, 10x
    assert male["GENEAUTO"]["pct_ge_10x"] == 0.0


def _step8_status(gvcf: Path, gene: tuple[str, list[tuple[int, int]]], sex: str) -> str:
    """Step 8's partner check for one gene: the depth cutoff Step 8 picks, the coverage, then the status."""
    chrom, exons = gene
    min_dp = step8._step7.coverage_min_pass_dp(chrom, exons, sex)
    with pysam.VariantFile(str(gvcf)) as gvf:
        cov = compute_gene_gvcf_coverage(gvf, chrom, exons, min_pass_dp=min_dp)
    return step8._cleared_or_low_coverage(_row(cov["pct_ge_10x"], partner_min_pass_dp=min_dp))


def test_step8_male_chrx_gene_cleared_at_5x(gvcf_6x: Path) -> None:
    assert _step8_status(gvcf_6x, NON_PAR_X, "M") == CLEARED


def test_step8_female_chrx_gene_still_needs_10x(gvcf_6x: Path) -> None:
    assert _step8_status(gvcf_6x, NON_PAR_X, "F") == (
        "**Not cleared: low coverage** (0.0% of coding bases at >= 10x)"
    )


def test_step8_par_gene_treated_as_diploid(gvcf_6x: Path) -> None:
    assert _step8_status(gvcf_6x, PAR1_X, "M") == (
        "**Not cleared: low coverage** (0.0% of coding bases at >= 10x)"
    )


def test_step8_row_from_older_json_without_cutoff_reads_10x() -> None:
    assert step8._cleared_or_low_coverage(_row(80.0)).endswith("(80.0% of coding bases at >= 10x)")
