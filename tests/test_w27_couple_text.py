"""Step 8 couple report text fixes (W-27).

The original analysis date on a --from-existing-json re-render (REP-25), the repeat row titles' locus count and
title-case labels (REP-28), LOW_CONFIDENCE calls in shared-gene lines (S0308-6), and Step 10's current SV verdict
names and borderline repeat calls (F-07 follow-ups).

Sample labels are generic (sampleA = male partner, sampleB = female partner); every result below is
synthetic, and nothing calls the annotation services.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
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


step8 = _load_script_module("08_couple_carrier_screen.py", "step8_w27_under_test")
step10 = _load_script_module("10_bam_blind_spots.py", "step10_w27_under_test")

_REF_META = {"run_date": "2000-01-01", "clinvar_date": "c-date", "gencc_date": "g-date",
             "acmg_sf_version": "v3.3 (84 genes)", "gencode_release": "v46"}


def _locus(locus: str, cls: str, **over: Any) -> dict[str, Any]:
    r: dict[str, Any] = {"locus": locus, "genotype": "20/60", "ci": "19-21/55-65", "classification": cls,
                         "condition": "synthetic condition", "moi": "AD", "alleles_expanded": 1}
    r.update(over)
    return r


def _bam(n_loci: int = 5, flagged: list[dict[str, Any]] | None = None, fmr1: dict[str, Any] | None = None,
         **over: Any) -> dict[str, Any]:
    flagged = flagged or []
    b: dict[str, Any] = {
        "smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False, "interpretation": "typical",
                "g27134tg": False},
        "expansion_hunter": {"status": "OK", "n_loci": n_loci, "n_flagged": len(flagged), "n_no_call": 0,
                             "no_call": [], "flagged": flagged, "loci": list(flagged),
                             "fmr1": fmr1 or {"genotype": "30/30", "ci": "29-31/29-31", "classification": "Normal"}},
        "cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*1", "filter": "PASS", "cpic_phenotype": "Normal"},
    }
    b.update(over)
    return b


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
        male_bam=_bam(), fem_bam=_bam(), male_x_snv=[],
    )
    kwargs.update(overrides)
    return step8.render_plain_language_summary(**kwargs)


# --- REP-28: report titles keep a label's own case ---------------------------------------------------------------

@pytest.mark.parametrize(("label", "shown"), [
    ("sampleA", "sampleA"), ("SAMPLE1", "SAMPLE1"), ("sample_a", "Sample_A"), ("partnerb", "Partnerb"),
])
def test_title_label(label: str, shown: str) -> None:
    assert step8.title_label(label) == shown


def test_plain_summary_title_keeps_label_case() -> None:
    assert _summary().startswith("# Genetic Carrier Screening & Genome Comparison Summary (sampleA & sampleB)")


# --- REP-28: the repeat row title counts the loci ExpansionHunter tested ------------------------------------------

def test_eh_loci_title_counts() -> None:
    assert step8._eh_loci_title("Other Repeat Expansions", _bam(5), _bam(5)) == "Other Repeat Expansions (5 Loci)"
    # One partner without results: the other partner's count
    assert step8._eh_loci_title("T", _bam(7), None, "GRCh38 Loci") == "T (7 GRCh38 Loci)"
    # Counts that differ, or none at all: the bare title (each cell gives its own count)
    assert step8._eh_loci_title("T", _bam(5), _bam(6)) == "T"
    assert step8._eh_loci_title("T", None, _bam(expansion_hunter={"status": "FAILED"})) == "T"


def test_plain_summary_repeat_row_uses_n_loci() -> None:
    md = _summary(male_bam=_bam(12), fem_bam=_bam(12))
    assert "| **Other Repeat Expansions (12 Loci)** |" in md
    assert "31 Loci" not in md


# --- F-07 follow-up (b): borderline repeat calls ------------------------------------------------------------------

def test_repeat_class_borderline() -> None:
    assert step8._repeat_class(_locus("LOCUSQ", "PREMUTATION", borderline=True)) == "PREMUTATION (borderline)"
    assert step8._repeat_class(_locus("LOCUSQ", "PREMUTATION", borderline=False)) == "PREMUTATION"
    # A payload stored before Step 10 wrote the key: not borderline
    assert step8._repeat_class(_locus("LOCUSQ", "PREMUTATION")) == "PREMUTATION"
    # Inside the caller's own parentheses the marker joins with a comma, so the cell has no nested parentheses
    assert step8._repeat_class(_locus("LOCUSQ", "PREMUTATION", borderline=True), in_parens=True) == (
        "PREMUTATION, borderline")
    assert step8._repeat_class(_locus("LOCUSQ", "PREMUTATION", borderline=False), in_parens=True) == "PREMUTATION"


def test_plain_summary_repeat_lines_show_borderline() -> None:
    fmr1 = {"genotype": "30/55", "ci": "29-31/50-60", "classification": "PREMUTATION", "borderline": True}
    flagged = [_locus("LOCUSQ", "INTERMEDIATE", borderline=True), _locus("LOCUSR", "FULL_MUTATION")]
    md = _summary(male_bam=_bam(5, flagged=flagged, fmr1=fmr1), fem_bam=_bam(5))
    assert "2/5 flagged: LOCUSQ `20/60` (INTERMEDIATE, borderline), LOCUSR `20/60` (FULL_MUTATION)" in md
    assert "(CI `29-31/50-60` — **PREMUTATION (borderline)**)" in md


# --- F-07 follow-up (a): Step 10's current SV verdict names -------------------------------------------------------

def test_sv_verdict_uses_step10_current_wording() -> None:
    out = step8._sv_bam_verdict_by_gene({"sv_verification": [
        {"svtype": "DEL", "depth_ratio": 0.012, "bam_verdict": "CONFIRMED_HOM_DEL", "cds_genes": "GENEA"},
        {"svtype": "DUP", "depth_ratio": 1.6, "bam_verdict": "DEPTH_SUPPORTS_DUP_GAIN", "cds_genes": "GENEA"},
        {"svtype": "DEL", "depth_ratio": 1.0, "bam_verdict": "NOT_SUPPORTED", "cds_genes": "GENEB"},
    ]})
    assert out == {
        "GENEA": ["DEL ratio=0.01 (DEPTH_SUPPORTS_HOM_DEL)", "DUP ratio=1.60 (DEPTH_SUPPORTS_DUP_GAIN)"],
        "GENEB": ["DEL ratio=1.00 (NOT_SUPPORTED)"],
    }
    # Imported from Step 10, not a copy
    assert step8._step10.current_sv_verdict("CONFIRMED_HET_DEL") == step10.current_sv_verdict("CONFIRMED_HET_DEL")


# --- S0308-6: LOW_CONFIDENCE calls in shared-gene lines -----------------------------------------------------------

def test_snv_count_marks_low_confidence() -> None:
    m = {"sampleA_snv": [{"qc_tier": "LOW_CONFIDENCE"}, {"qc_tier": "HIGH"}], "sampleB_snv": [{"qc_tier": "MODERATE"}]}
    assert step8._snv_count(m, "sampleA") == "2 SNV (1 LOW_CONFIDENCE)"
    assert step8._snv_count(m, "sampleB") == "1 SNV"
    assert step8._snv_count({}, "sampleA") == "0 SNV"


# --- REP-25, and the technical report end to end ------------------------------------------------------------------

def _hit(gene: str, qc_tier: str, moi: str = "AR") -> dict[str, Any]:
    return {"gene": gene, "chrom": "1", "variant_id": "1-1000-A-G", "rsid": ".", "moi": moi, "clndn": "synthetic",
            "clnsig": "Pathogenic", "clinvar_stars": 2, "evidence_tier": "CLINVAR_PLP", "qc_tier": qc_tier,
            "gt": "0/1", "dp": 30, "gq": 99, "ab": 0.5}


def test_rerender_keeps_original_date_and_marks_tiers(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    out = tmp_path / "results" / "reports" / "couple"
    out.mkdir(parents=True)
    sex = {"expected_sex": "M", "inferred_sex": "M", "concordant": True, "non_par_x_het": 0,
           "non_par_x_hom_hemi": 10, "non_par_x_het_ratio": 0.0, "y_variant_count": 5}
    payload = {
        "reference_metadata": dict(_REF_META), "failed_runs": [],
        "sex_qc": {"sampleA": sex, "sampleB": {**sex, "expected_sex": "F", "inferred_sex": "F"}},
        "shared_clinical_matches": [
            {"gene": "GENEAR", "sampleA_snv": [_hit("GENEAR", "LOW_CONFIDENCE")], "sampleA_sv": [],
             "sampleB_snv": [_hit("GENEAR", "HIGH")], "sampleB_sv": []},
            {"gene": "GENEAD", "sampleA_snv": [_hit("GENEAD", "HIGH", "AD")], "sampleA_sv": [],
             "sampleB_snv": [_hit("GENEAD", "LOW_CONFIDENCE", "AD")], "sampleB_sv": []},
        ],
        "shared_sv_only_matches": [], "partner_rescue": [],
        "maternal_x_snv": [], "maternal_x_sv": [], "maternal_mt_snv": [], "ad_acmg_hits": [],
        "novel_acmg_lofs": [], "filtered_artifacts": [],
    }
    (out / "couple_carrier_screen.json").write_text(json.dumps(payload), encoding="utf-8")
    _tm_merged().to_csv(out / "couple_targeted_markers.tsv", sep="\t", index=False)
    monkeypatch.setattr(step8, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step8, "_load_bam_summary", lambda rep_dir: _bam(9))
    monkeypatch.setattr(step8, "CachedAnnotationClient", lambda *a, **k: pytest.fail("API must not be built"))
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", "--from-existing-json"])
    step8.main()

    stored = json.loads((out / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert stored["reference_metadata"]["run_date"] == "2000-01-01"
    plain = (out / "plain_language_summary.md").read_text(encoding="utf-8")
    assert "**Analysis Date:** 2000-01-01" in plain
    report = (out / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    assert "**Run Date:** 2000-01-01 |" in report
    assert "Couple Reproductive Carrier Screening Report (sampleA + sampleB)" in report.splitlines()[0]
    assert "- **`GENEAR`**: sampleA=1 SNV (1 LOW_CONFIDENCE) / 0 SV; sampleB=1 SNV / 0 SV" in report
    assert "- **`GENEAD`** (AD): sampleA=1 SNV / 0 SV; sampleB=1 SNV (1 LOW_CONFIDENCE) / 0 SV" in report
    assert "| **Other Repeat Expansions (9 GRCh38 Loci)** |" in report
    # One case for each partner throughout both reports
    assert "Samplea" not in report + plain and "Sampleb" not in report + plain
    assert "| **sampleA** | M | M | PASS |" in report
