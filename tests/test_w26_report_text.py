"""W-26: carrier (Step 5) and deep-dive (Step 7) report text fixes.

- REP-23: an empty or capped Step 7 table says why it is empty or how many rows were cut.
- REP-24: a missing DP, GQ or AB prints "-", not "None"; condition names are not cut mid-name.
- REP-27: carrier report section 8 points to Step 10's report, and the ATXN wildcard renders.
- REP-17: strong conflicting P/LP hits get their own carrier-report section.
- S0308-9: ClinVar `association` rows are shown in the Step 7 risk table.
- DEC-4: Step 5's LoF scan uses Step 4's GQ rule (no GQ counts as below the minimum).

All data is synthetic.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pytest

TESTS_DIR = Path(__file__).resolve().parent
SCRIPT_DIR = TESTS_DIR.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# The Step 5 and Step 7 test modules already build synthetic inputs; reuse their helpers
t5 = _load(TESTS_DIR / "test_annotate_candidates.py", "w26_t5_base")
t7 = _load(TESTS_DIR / "test_steps_07_08_audit.py", "w26_t7_base")
step4 = t5.step5._step4
step5 = t5.step5
step7 = t7.step7

from lib import report_md  # noqa: E402


# ---------------------------------------------------------------- DEC-4

def test_step4_and_step5_share_the_gq_rule() -> None:
    assert step4.gq_below_min(None) and step4.gq_below_min(step4.MIN_GQ - 1)
    assert not step4.gq_below_min(step4.MIN_GQ)


def test_lof_scan_drops_a_call_with_no_gq(tmp_path: Path) -> None:
    personal = t5._write_vcf(tmp_path / "personal.vcf.gz", [
        "1\t1010\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15",
        "1\t1020\t.\tC\tT\t50\tPASS\t.\tGT:DP:AD\t0/1:30:15,15",  # no GQ: below Step 4's minimum
    ])
    cds = t5._write_cds_bed(tmp_path / "cds.bed.gz", [("1", 1000, 1100, "BRCA1")])
    api = t5.FakeAnnotationClient(vep={"1-1010-C-T": t5._high(), "1-1020-C-T": t5._high()})
    novel = step5.scan_novel_acmg_lof(personal, cds, set(), api)
    assert {v[0] for v in api.vep_calls[0]} == {"1-1010-C-T"}
    assert [r["variant_id"] for r in novel] == ["1-1010-C-T"]


# ---------------------------------------------------------------- REP-24

def test_qc_cell_prints_dash_for_missing_values() -> None:
    out = step5.render_variant_table([t5._row(dp=None, gq=None, ab=None)])
    assert "None" not in out
    assert "**HIGH** (-/-/-)" in out
    assert step5.qc_triplet({"dp": 30, "gq": None, "ab": float("nan")}) == "30/-/-"


def test_steps_5_and_7_use_the_shared_helpers() -> None:
    assert step5.condition_cell is report_md.condition_cell is step7.condition_cell
    assert step5.qc_triplet is report_md.qc_triplet is step7.qc_triplet
    # Step 7 reads its rows from a TSV, where a missing value is a blank cell
    assert report_md.qc_triplet({"dp": "30", "gq": "99", "ab": ""}) == "30/99/-"


def test_condition_cell_keeps_an_overlong_name_whole() -> None:
    long_name = "Synthetic_" + "y" * 120
    assert report_md.condition_cell(long_name) == "Synthetic " + "y" * 120
    assert report_md.condition_cell(long_name + "|Other") == "Synthetic " + "y" * 120 + " (+1 more)"
    assert report_md.condition_cell("") == ""


@pytest.mark.parametrize("limit", [80, 90])
def test_condition_cell_keeps_names_whole(limit: int) -> None:
    def cell(v: str) -> str:
        return report_md.condition_cell(v, limit=limit)

    assert cell("Synthetic_disorder_A|Synthetic_disorder_B") == "Synthetic disorder A; Synthetic disorder B"
    names = [f"Synthetic_disorder_{c}_with_a_long_name" for c in "ABCDE"]
    out = cell("|".join(names))
    assert out.endswith(" more)")
    shown, more = out.rsplit(" (+", 1)
    kept = shown.split("; ")
    # every shown name is a whole name, and the count covers the rest
    assert all(n.replace(" ", "_") in names for n in kept)
    assert int(more.split(" ")[0]) == len(names) - len(kept)
    assert "..." not in out


# ---------------------------------------------------------------- Step 5 report: REP-17, REP-24, REP-27

def _run_step5(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, identity_fail: bool = False) -> str:
    sample = "synthetic_sample"
    ref_dir = tmp_path / "data" / "reference"
    reports = tmp_path / "results" / "reports" / sample
    proc = tmp_path / "data" / "processed" / sample
    for d in (ref_dir, reports, proc):
        d.mkdir(parents=True)
    raw = t5._raw_summary()
    strong = t5._row(gene="GENECS", variant_id="1-6000-T-C", pos=6000, ref="T", alt="C",
                     clinvar_category="CONFLICTING_PLP", clnsig="Conflicting_classifications_of_pathogenicity",
                     clnsigconf="Pathogenic_(2)|Uncertain_significance_(1)")
    weak = raw["buckets"]["conflicting_plp"][0]
    weak["clnsigconf"] = "Pathogenic_(1)|Uncertain_significance_(3)"
    raw["buckets"]["conflicting_plp"] = [strong, weak]
    raw["counts"]["conflicting_plp"] = 2
    raw["buckets"]["carrier_ar_xl"][0].update(gq=None, ab=None)
    (reports / "carrier_screen_raw.json").write_text(json.dumps(raw), encoding="utf-8")
    if identity_fail:
        (reports / "sample_identity_qc.json").write_text(json.dumps({"status": "FAIL"}), encoding="utf-8")
    t5._write_vcf(proc / "snp_indel.variants.norm.vcf.gz", ["1\t1050\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:99:15,15"])
    t5._write_cds_bed(ref_dir / "gencode.v46.cds.nochr.bed.gz", [("1", 1000, 1100, "BRCA1")])

    monkeypatch.setattr(step5, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step5, "REFERENCE_DIR", ref_dir)
    monkeypatch.setattr(step5, "CachedAnnotationClient",
                        lambda path, refresh=None: t5.FakeAnnotationClient(path, refresh))
    monkeypatch.setattr(sys, "argv", ["05_annotate_candidates.py", "--sample", sample])
    step5.main()
    return (reports / "carrier_screening_report.md").read_text(encoding="utf-8")


def test_carrier_report_shows_strong_conflicting_and_points_to_bam_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    md = _run_step5(tmp_path, monkeypatch)
    assert "None/" not in md and "/None" not in md
    assert "(1 with P/LP from ≥2 submitters listed in Section 5b; all in `snp_indel_conflicting_plp.tsv`)" in md
    assert "(tabled in `deep_dive_report.md` sections 4 and 5; all in `snp_indel_risk_or_drug.tsv`)" in md

    sec5b = md.split("### 5b.")[1].split("## 6.")[0]
    assert "not counted as a finding" in sec5b
    assert "**GENECS**" in sec5b and "GENECF" not in sec5b
    assert "The other 1 conflicting-interpretation hit(s) are only in `snp_indel_conflicting_plp.tsv`." in sec5b

    sec8 = md.split("## 8.")[1]
    assert "*ATXN* genes" in sec8 and "*ATXN**" not in sec8
    assert "see `bam_blind_spots_report.md`" in sec8


def test_carrier_report_drops_bam_pointer_when_identity_qc_failed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    md = _run_step5(tmp_path, monkeypatch, identity_fail=True)
    assert "bam_blind_spots_report.md" not in md.split("## 8.")[1]


# ---------------------------------------------------------------- Step 7: REP-23, S0308-9

def _risk(gene: str, clnsig: str, stars: str = "1", clndn: str = "synthetic_trait") -> dict[str, Any]:
    return {"gene": gene, "rsid": "rs1", "gt": "0/1", "clnsig": clnsig, "clinvar_stars": stars,
            "clndn": clndn, "qc_tier": "HIGH", "dp": 30, "gq": 99, "ab": 0.5}


def _run_step7(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, rows: list[dict[str, Any]]) -> str:
    reports = t7._setup_step7(tmp_path, rows)
    monkeypatch.setattr(step7, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step7, "REFERENCE_DIR", tmp_path / "data" / "reference")
    monkeypatch.setattr(sys, "argv", ["07_deep_analysis.py", "--sample", "sampleA"])
    step7.main()
    return (reports / "deep_dive_report.md").read_text(encoding="utf-8")


def test_deep_dive_shows_association_rows(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    md = _run_step7(tmp_path, monkeypatch, [_risk("GENEASSOC", "association"), _risk("GENERF", "risk_factor")])
    sec5 = md.split("## 5.")[1]
    assert "(`2` total; showing ≥1★)" in sec5
    assert "**GENEASSOC**" in sec5 and "**GENERF**" in sec5
    assert "_Includes ClinVar `association` records._" in sec5


def test_deep_dive_empty_tables_say_none(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # Every audited gene well covered, so the low-coverage table of section 2 is empty
    well_covered = [{"gene": "BRCA1", "panel": "ACMG_SF", "chrom": "1", "n_cds_exons": 1, "cds_bp": 200,
                     "pct_ge_10x": 100.0, "pct_ge_1x": 100.0, "pct_0x_nocall": 0.0}]
    monkeypatch.setattr(step7, "run_gvcf_coverage_audit", lambda *a, **k: well_covered)
    md = _run_step7(tmp_path, monkeypatch, [_risk("GENERF", "risk_factor", stars="0")])
    sec2 = md.split("## 2.")[1].split("## 3.")[0]
    assert "_None: every audited gene has ≥95% of its CDS at ≥10x (`PASS`)._" in sec2
    assert "| Gene | Panel |" not in sec2
    sec4 = md.split("## 4.")[1].split("## 5.")[0]
    assert "_None._" in sec4 and "| Gene |" not in sec4
    sec5 = md.split("## 5.")[1]
    assert "_None with ≥1★; the 1 with 0★ are in `snp_indel_risk_or_drug.tsv`._" in sec5
    assert "| Gene |" not in sec5
    assert "results/reports/" not in md


def test_deep_dive_capped_tables_say_how_many_were_cut(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    cap = step7.RISK_TABLE_MAX_ROWS
    rows = [_risk(f"GENED{i:02d}", "drug_response") for i in range(cap + 3)]
    rows += [_risk(f"GENER{i:02d}", "risk_factor") for i in range(cap + 1)]
    md = _run_step7(tmp_path, monkeypatch, rows)
    sec4 = md.split("## 4.")[1].split("## 5.")[0]
    assert sec4.count("| **GENED") == cap
    assert f"_Showing the first {cap} of {cap + 3}; the full list is in `snp_indel_risk_or_drug.tsv`._" in sec4
    sec5 = md.split("## 5.")[1]
    assert sec5.count("| **GENER") == cap
    assert f"_Showing the first {cap} of {cap + 1}; the full list is in `snp_indel_risk_or_drug.tsv`._" in sec5


def test_table_rows_note() -> None:
    assert step7.table_rows_note(0, 0, "x.tsv") == ["_None._"]
    assert step7.table_rows_note(5, 5, "x.tsv") == []
    assert step7.table_rows_note(30, 40, "x.tsv")[-1] == "_Showing the first 30 of 40; the full list is in `x.tsv`._"
