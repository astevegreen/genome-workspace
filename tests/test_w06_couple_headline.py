"""Step 8 plain summary: the overall headline appears only when every section was assessed (W-06).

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


step8 = _load_script_module("08_couple_carrier_screen.py", "step8_w06_under_test")

# The all-clear headline (owner decision D-5a, F-04)
POSITIVE = ("No shared carrier gene, X-linked, mitochondrial or new ACMG finding in what this screen could check. "
            "This lowers the risk but does not rule it out; section 5 lists what the screen cannot see.")
NEW_LINE = "Some sections could not be fully assessed (listed below), so no overall statement is made."

_REF_META = {"run_date": "2000-01-01", "clinvar_date": "c-date", "gencc_date": "g-date",
             "acmg_sf_version": "v3.3 (84 genes)", "gencode_release": "v46"}


def _bam(**over: Any) -> dict[str, Any]:
    """BAM results with every offspring-relevant assay run and called."""
    b: dict[str, Any] = {
        "smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False, "interpretation": "typical",
                "g27134tg": False},
        "expansion_hunter": {"status": "OK", "n_loci": 31, "n_flagged": 0, "n_no_call": 0, "no_call": [],
                             "flagged": [], "fmr1": {"genotype": "30/30", "ci": "29-31/29-31",
                                                     "classification": "Normal"}},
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


def _rescue_row(**over: Any) -> dict[str, Any]:
    r: dict[str, Any] = {
        "carrier_partner": "sampleA", "checked_partner": "sampleB", "gene": "GENEAR", "moi": "AR",
        "carrier_variant": "1-1050-A-G", "carrier_rsid": ".", "carrier_evidence": "CLINVAR_PLP (Pathogenic)",
        "partner_cds_bp": 100, "partner_pct_ge_10x": 100.0, "partner_rare_coding_count": 0,
        "partner_rare_coding_variants": [], "partner_exonic_sv_count": 0,
    }
    r.update(over)
    return r


def _not_checked_row() -> dict[str, Any]:
    return _rescue_row(gene="GENENOCDS", partner_cds_bp=None, partner_pct_ge_10x=None,
                       partner_rare_coding_count=None, partner_exonic_sv_count=None,
                       not_checked="no GENCODE CDS entry")


def _summary(**overrides: Any) -> str:
    kwargs: dict[str, Any] = dict(
        male_lbl="sampleA", fem_lbl="sampleB", ref_meta=_REF_META,
        shared_snv_matches=[], shared_sv_only=[], partner_rescue_rows=[_rescue_row()],
        maternal_x_snv=[], maternal_x_sv=[], maternal_mt_snv=[], ad_acmg_hits=[],
        novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=_tm_merged(),
        male_bam=_bam(), fem_bam=_bam(),
    )
    kwargs.update(overrides)
    return step8.render_plain_language_summary(**kwargs)


def _block_after_headline(md: str) -> list[str]:
    """The lines from the headline to the first numbered section line."""
    lines = md.splitlines()
    start = lines.index("## Executive Summary (The Bottom Line)") + 2
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("1. "))
    return [ln for ln in lines[start:end] if ln]


def test_new_line_is_the_owner_approved_text() -> None:
    assert step8.NOT_ASSESSED_HEADLINE == NEW_LINE


def test_fully_assessed_with_no_findings_keeps_the_positive_headline() -> None:
    md = _summary()
    assert POSITIVE in md and NEW_LINE not in md
    assert step8.unassessed_sections("sampleA", "sampleB", [_rescue_row()], _bam(), _bam()) == []


def test_findings_with_every_section_assessed_keep_the_neutral_headline() -> None:
    md = _summary(shared_snv_matches=[{"gene": "GENEAR"}])
    assert "Summary of the joint comparison" in md and POSITIVE not in md and NEW_LINE not in md


def test_not_checked_partner_gene_withholds_the_headline_and_is_listed() -> None:
    md = _summary(partner_rescue_rows=[_rescue_row(), _not_checked_row()])
    assert POSITIVE not in md
    assert _block_after_headline(md) == [
        NEW_LINE, "- Partner check: GENENOCDS in Sampleb (no GENCODE CDS entry)",
    ]


@pytest.mark.parametrize(("male_bam", "fem_bam", "item"), [
    (_bam(), None, "- Fragile X, SMA and repeat expansions: Sampleb (no BAM results)"),
    (_bam(smn={"status": "FAILED"}), _bam(), "- SMA (SMN1/SMN2): Samplea (not run)"),
    (_bam(), _bam(expansion_hunter={"status": "SKIPPED"}), "- Fragile X and repeat expansions: Sampleb (not run)"),
    (_bam(), _bam(expansion_hunter={**_bam()["expansion_hunter"], "fmr1": None}),
     "- Fragile X (FMR1): Sampleb (not called)"),
    (_bam(expansion_hunter={**_bam()["expansion_hunter"], "n_no_call": 1, "no_call": [{"locus": "LOCUSN"}]}),
     _bam(), "- Repeat expansions: Samplea (no call at LOCUSN)"),
])
def test_unassessed_bam_screen_withholds_the_headline(
    male_bam: dict[str, Any] | None, fem_bam: dict[str, Any] | None, item: str
) -> None:
    md = _summary(male_bam=male_bam, fem_bam=fem_bam)
    assert POSITIVE not in md
    assert _block_after_headline(md) == [NEW_LINE, item]


def test_pgx_only_bam_no_call_does_not_withhold_the_headline() -> None:
    # CYP2D6 is a medication result, not an offspring-risk section
    md = _summary(male_bam=_bam(cyrius_cyp2d6={"status": "OK", "genotype": "None", "total_cn_raw": 2.4}))
    assert POSITIVE in md and NEW_LINE not in md


def test_new_line_replaces_the_neutral_headline_too() -> None:
    md = _summary(shared_snv_matches=[{"gene": "GENEAR"}], fem_bam=None)
    assert NEW_LINE in md and "Summary of the joint comparison" not in md
    assert "**1** shared SNV/indel" in md


def test_later_checks_append_through_the_extra_hook() -> None:
    md = _summary(not_assessed_extra=["Partner coding scan: Sampleb (2 variants not annotated)"])
    assert POSITIVE not in md
    assert _block_after_headline(md) == [NEW_LINE, "- Partner coding scan: Sampleb (2 variants not annotated)"]
    both = step8.unassessed_sections("sampleA", "sampleB", [_not_checked_row()], _bam(), _bam(), ["X"])
    assert both == ["Partner check: GENENOCDS in Sampleb (no GENCODE CDS entry)", "X"]


# ---------------------------------------------------------------------------
# main() re-render from a synthetic couple JSON
# ---------------------------------------------------------------------------

def _write_couple_json(root: Path, rescue_rows: list[dict[str, Any]]) -> Path:
    out = root / "results" / "reports" / "couple"
    out.mkdir(parents=True)
    sex = {"expected_sex": "M", "inferred_sex": "M", "concordant": True, "non_par_x_het": 0,
           "non_par_x_hom_hemi": 10, "non_par_x_het_ratio": 0.0, "y_variant_count": 5}
    payload = {
        "reference_metadata": dict(_REF_META), "failed_runs": [],
        "sex_qc": {"sampleA": sex, "sampleB": {**sex, "expected_sex": "F", "inferred_sex": "F"}},
        "shared_clinical_matches": [], "shared_sv_only_matches": [], "partner_rescue": rescue_rows,
        "maternal_x_snv": [], "maternal_x_sv": [], "maternal_mt_snv": [], "ad_acmg_hits": [],
        "novel_acmg_lofs": [], "filtered_artifacts": [],
    }
    (out / "couple_carrier_screen.json").write_text(json.dumps(payload), encoding="utf-8")
    _tm_merged().to_csv(out / "couple_targeted_markers.tsv", sep="\t", index=False)
    return out / "plain_language_summary.md"


def _rerender(root: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(step8, "REPO_ROOT", root)
    monkeypatch.setattr(step8, "_load_bam_summary", lambda rep_dir: _bam())
    monkeypatch.setattr(sys, "argv", ["08", "--male", "sampleA", "--female", "sampleB", "--from-existing-json"])
    step8.main()


def test_main_couple_json_with_an_unassessed_section_gives_no_headline(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    plain = _write_couple_json(tmp_path, [_rescue_row(), _not_checked_row()])
    _rerender(tmp_path, monkeypatch)
    md = plain.read_text(encoding="utf-8")
    assert POSITIVE not in md
    assert _block_after_headline(md) == [NEW_LINE, "- Partner check: GENENOCDS in Sampleb (no GENCODE CDS entry)"]


def test_main_fully_assessed_couple_json_keeps_the_headline(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    plain = _write_couple_json(tmp_path, [_rescue_row()])
    _rerender(tmp_path, monkeypatch)
    md = plain.read_text(encoding="utf-8")
    assert POSITIVE in md and NEW_LINE not in md
