"""Step 10 repeat table shows inheritance and alleles expanded; Step 8 lists a shared recessive repeat locus (W-18).

Everything here is synthetic: generic labels (sample_a = male partner, partner_b = female partner), made-up
ExpansionHunter outputs, and no annotation-service calls.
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


step10 = _load_script_module("10_bam_blind_spots.py", "step10_w18_under_test")
step8 = _load_script_module("08_couple_carrier_screen.py", "step8_w18_under_test")

MALE, FEMALE = "sample_a", "partner_b"
POSITIVE = "No shared carrier gene, X-linked, mitochondrial or new ACMG finding in what this screen could check."
SNAPSHOT_ROW = "| **Shared Autosomal Recessive Repeat Expansions** |"
_REF_META = {"run_date": "2000-01-01", "clinvar_date": "c-date", "gencc_date": "g-date",
             "acmg_sf_version": "v3.3 (84 genes)", "gencode_release": "v46"}


# ---------------------------------------------------------------------------
# Synthetic ExpansionHunter outputs -> Step 10 results
# ---------------------------------------------------------------------------

def _eh_raw(calls: dict[str, str], sex: str) -> dict[str, Any]:
    """An ExpansionHunter output JSON with one repeat variant per locus (locus -> allele sizes)."""
    return {
        "SampleParameters": {"Sex": sex},
        "LocusResults": {
            locus: {"Coverage": 30.0, "Variants": {locus: {
                "Genotype": sizes, "GenotypeConfidenceInterval": sizes, "RepeatUnit": "GAA",
                "ReferenceRegion": "9:1000-1030",
            }}}
            for locus, sizes in calls.items()
        },
    }


def _eh(calls: dict[str, str], sex: str = "Female") -> dict[str, Any]:
    return step10.parse_expansion_hunter(_eh_raw(calls, sex), sex[0], Path("synthetic.json"))


def _rows(eh: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {r["locus"]: r for r in eh["loci"]}


def _table_row(md: str, locus: str) -> list[str]:
    line = next(ln for ln in md.splitlines() if ln.startswith(f"| **{locus}** |"))
    return [c.strip() for c in line.strip("|").split("|")]


def _report(eh: dict[str, Any]) -> str:
    return step10.render_bam_report("synthetic", Path("synthetic.bam"), eh, {}, {}, [], [])


# Recessive FXN (pathogenic from 66) with one expanded allele; dominant HTT (from 36) with one expanded allele
ONE_EXPANDED = {"FXN": "9/700", "HTT": "17/42", "DMPK": "5/12"}


def test_step10_payload_stores_moi_and_alleles_expanded() -> None:
    rows = _rows(_eh(ONE_EXPANDED))
    assert (rows["FXN"]["moi"], rows["FXN"]["alleles_expanded"]) == ("AR", 1)
    assert (rows["HTT"]["moi"], rows["HTT"]["alleles_expanded"]) == ("AD", 1)
    assert (rows["DMPK"]["moi"], rows["DMPK"]["alleles_expanded"]) == ("AD", 0)
    assert _rows(_eh({"FXN": "700/800"}))["FXN"]["alleles_expanded"] == 2
    # Existing keys keep their names and meaning
    assert rows["FXN"]["classification"] == "EXPANDED_PATHOGENIC_RANGE" and rows["FXN"]["max_repeat"] == 700


def test_step10_table_has_moi_and_alleles_expanded_columns() -> None:
    md = _report(_eh(ONE_EXPANDED))
    header = next(ln for ln in md.splitlines() if ln.startswith("| Locus |"))
    assert header == ("| Locus | Condition | Repeat Unit | Genotype (Units) | 95% CI | Normal Max | Classification | "
                      "MOI | Alleles expanded | Depth | Note |")
    fxn = _table_row(md, "FXN")
    assert len(fxn) == len(header.strip("|").split("|"))
    assert fxn[6:9] == ["**EXPANDED_PATHOGENIC_RANGE**", "AR", "1"]


def test_dominant_locus_with_one_expanded_allele_reads_as_today() -> None:
    htt = _table_row(_report(_eh(ONE_EXPANDED)), "HTT")
    assert htt[6:9] == ["**EXPANDED_PATHOGENIC_RANGE**", "AD", "1"]


def test_male_x_linked_locus_counts_at_most_one_allele() -> None:
    rows = _rows(_eh({"AR": "40", "FMR1": "250", "AFF2": "250/250"}, sex="Male"))
    assert rows["AR"]["alleles_expanded"] == 1 and rows["FMR1"]["alleles_expanded"] == 1
    assert rows["AFF2"]["alleles_expanded"] == 1  # never 2 on a male's single X
    assert _rows(_eh({"AFF2": "250/250"}, sex="Female"))["AFF2"]["alleles_expanded"] == 2
    assert step10.count_expanded_alleles("AR", "20", male=True) == 0


def test_no_call_and_locus_without_thresholds() -> None:
    eh = _eh({"FXN": "./.", "NOT_IN_TABLE": "3/4"})
    rows = _rows(eh)
    assert rows["FXN"]["alleles_expanded"] is None and rows["NOT_IN_TABLE"]["alleles_expanded"] is None
    assert _table_row(_report(eh), "FXN")[6:9] == ["**NO_CALL**", "AR", "-"]


def test_step10_table_from_a_payload_stored_before_the_new_keys() -> None:
    eh = _eh(ONE_EXPANDED)
    for r in eh["loci"]:  # the flagged rows are these same dicts
        r.pop("alleles_expanded")
        r.pop("moi")
    eh["loci"].append({"locus": "NOT_IN_TABLE", "condition": "", "repeat_unit": "GAA", "genotype": "3/4",
                       "ci": "", "normal_max": None, "classification": "EXPANDED_PATHOGENIC_RANGE",
                       "coverage": 30.0})
    eh["flagged"].append(eh["loci"][-1])
    md = _report(eh)
    assert _table_row(md, "FXN")[7:9] == ["AR", "1"]
    assert _table_row(md, "NOT_IN_TABLE")[7:9] == ["unknown", "-"]


# ---------------------------------------------------------------------------
# Step 8: a shared recessive repeat locus
# ---------------------------------------------------------------------------

def _bam(eh: dict[str, Any]) -> dict[str, Any]:
    """Step 10 results with every offspring-relevant assay run; the repeat results are the given ones."""
    return {
        "smn": {"status": "OK", "smn1_cn": 2, "smn2_cn": 2, "is_carrier": False, "interpretation": "typical",
                "g27134tg": False},
        "expansion_hunter": eh,
        "cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*1", "filter": "PASS", "cpic_phenotype": "Normal"},
    }


def _both_partners(male_calls: dict[str, str], fem_calls: dict[str, str]) -> tuple[dict[str, Any], dict[str, Any]]:
    # FMR1 is always called so the BAM screens count as assessed (W-06)
    return (_bam(_eh({"FMR1": "30", **male_calls}, sex="Male")),
            _bam(_eh({"FMR1": "30/31", **fem_calls}, sex="Female")))


def _tm_merged() -> pd.DataFrame:
    return pd.DataFrame([
        {"category": "clinical", "gene": "APOE", "rsid": r, "locus": "19:1 T>C", "description": "apoe",
         f"gt_{MALE}": "0/0 (REF)", f"dp_{MALE}": 30, f"gt_{FEMALE}": "0/0 (REF)", f"dp_{FEMALE}": 30}
        for r in ("rs429358", "rs7412")
    ])


def _summary(male_bam: dict[str, Any] | None, fem_bam: dict[str, Any] | None) -> str:
    return step8.render_plain_language_summary(
        male_lbl=MALE, fem_lbl=FEMALE, ref_meta=_REF_META, shared_snv_matches=[], shared_sv_only=[],
        partner_rescue_rows=[], maternal_x_snv=[], maternal_x_sv=[], maternal_mt_snv=[], ad_acmg_hits=[],
        novel_acmg_lofs=[], filtered_artifacts=[], tm_merged=_tm_merged(), male_bam=male_bam, fem_bam=fem_bam,
    )


def test_both_partners_one_expanded_allele_at_a_recessive_locus_is_shared() -> None:
    male_bam, fem_bam = _both_partners({"FXN": "9/700"}, {"FXN": "800/12"})
    shared = step8.shared_recessive_repeat_loci(MALE, FEMALE, male_bam, fem_bam)
    assert shared == [{"gene": "FXN", "variant_type": "repeat_expansion", "moi": "AR",
                       f"{MALE}_alleles_expanded": 1, f"{FEMALE}_alleles_expanded": 1}]
    md = _summary(male_bam, fem_bam)
    assert POSITIVE not in md
    assert ("found. **1** shared recessive repeat-expansion locus/loci found (*FXN*, Sample_A and Partner_B: Friedreich Ataxia): both partners have at least "
            "one expanded allele.") in md
    assert (f"{SNAPSHOT_ROW} **1 shared locus/loci** (*FXN*) | A child has a 25% risk only if *both* parents carry "
            "an expanded allele at the same recessive repeat locus. |") in md


def test_one_partner_only_raises_no_couple_level_line() -> None:
    male_bam, fem_bam = _both_partners({"FXN": "9/700"}, {"FXN": "9/12"})
    assert step8.shared_recessive_repeat_loci(MALE, FEMALE, male_bam, fem_bam) == []
    md = _summary(male_bam, fem_bam)
    assert SNAPSHOT_ROW not in md and "repeat-expansion locus" not in md


def test_shared_dominant_locus_is_not_listed_as_recessive() -> None:
    male_bam, fem_bam = _both_partners({"HTT": "17/42"}, {"HTT": "17/40"})
    assert step8.shared_recessive_repeat_loci(MALE, FEMALE, male_bam, fem_bam) == []
    assert SNAPSHOT_ROW not in _summary(male_bam, fem_bam)


def test_no_partner_repeat_results_behaves_as_today() -> None:
    male_bam, _ = _both_partners({"FXN": "9/700"}, {})
    assert step8.shared_recessive_repeat_loci(MALE, FEMALE, male_bam, None) == []
    not_run = _bam({"status": "TOOL_NOT_FOUND", "error": "x"})
    assert step8.shared_recessive_repeat_loci(MALE, FEMALE, male_bam, not_run) == []
    assert SNAPSHOT_ROW not in _summary(male_bam, None)


def test_step10_payload_from_before_the_count_is_counted_from_the_genotype() -> None:
    male_bam, fem_bam = _both_partners({"FXN": "9/700"}, {"FXN": "700/800"})
    for b in (male_bam, fem_bam):
        for r in b["expansion_hunter"]["loci"]:
            r.pop("alleles_expanded")
    shared = step8.shared_recessive_repeat_loci(MALE, FEMALE, male_bam, fem_bam)
    assert [(m["gene"], m[f"{MALE}_alleles_expanded"], m[f"{FEMALE}_alleles_expanded"]) for m in shared] == [
        ("FXN", 1, 2)]


# main() re-render from a synthetic couple JSON: the technical report's 25% section and the couple JSON

def _write_couple_json(root: Path) -> Path:
    out = root / "results" / "reports" / "couple"
    out.mkdir(parents=True)
    sex = {"expected_sex": "M", "inferred_sex": "M", "concordant": True, "non_par_x_het": 0,
           "non_par_x_hom_hemi": 10, "non_par_x_het_ratio": 0.0, "y_variant_count": 5}
    payload = {
        "reference_metadata": dict(_REF_META), "failed_runs": [],
        "sex_qc": {MALE: sex, FEMALE: {**sex, "expected_sex": "F", "inferred_sex": "F"}},
        "shared_clinical_matches": [], "shared_sv_only_matches": [], "partner_rescue": [],
        "maternal_x_snv": [], "maternal_x_sv": [], "maternal_mt_snv": [], "ad_acmg_hits": [],
        "novel_acmg_lofs": [], "filtered_artifacts": [],
    }
    (out / "couple_carrier_screen.json").write_text(json.dumps(payload), encoding="utf-8")
    _tm_merged().to_csv(out / "couple_targeted_markers.tsv", sep="\t", index=False)
    return out


def _rerender(root: Path, monkeypatch: pytest.MonkeyPatch, fem_calls: dict[str, str]) -> Path:
    out = _write_couple_json(root)
    male_bam, fem_bam = _both_partners({"FXN": "9/700", "HTT": "17/42"}, fem_calls)
    bams = {MALE: male_bam, FEMALE: fem_bam}
    monkeypatch.setattr(step8, "REPO_ROOT", root)
    monkeypatch.setattr(step8, "_load_bam_summary", lambda rep_dir: bams[rep_dir.name])
    monkeypatch.setattr(sys, "argv", ["08", "--male", MALE, "--female", FEMALE, "--from-existing-json"])
    step8.main()
    return out


def _section_2a(md: str) -> list[str]:
    lines = md.splitlines()
    start = lines.index("### 2a. Shared SNV/Indel or SNV/Indel + Exonic SV Matches")
    end = lines.index("### 2b. Shared Exonic CNV/SV-Only Overlaps (Transparency & BAM/IGV Audit)")
    return [ln for ln in lines[start + 1:end] if ln]


def test_main_lists_the_shared_recessive_repeat_locus_in_the_25_percent_section(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    out = _rerender(tmp_path, monkeypatch, {"FXN": "9/700", "HTT": "17/40"})
    tech = (out / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    assert _section_2a(tech) == [
        "_Genes where both partners carry a non-artifact ClinVar P/LP, strong Conflicting P/LP, or SNV + exonic SV call._",
        "_Also autosomal recessive repeat loci where both partners have at least one expanded allele "
        "(ExpansionHunter, Step 10)._",
        f"- **`FXN`** (repeat expansion): {MALE}=1 expanded allele; {FEMALE}=1 expanded allele",
    ]
    couple = json.loads((out / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert [m["gene"] for m in couple["shared_repeat_matches"]] == ["FXN"]
    assert SNAPSHOT_ROW in (out / "plain_language_summary.md").read_text(encoding="utf-8")


def test_main_one_partner_expanded_keeps_the_25_percent_section_as_today(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    out = _rerender(tmp_path, monkeypatch, {"FXN": "9/12"})
    tech = (out / "couple_carrier_screening_report.md").read_text(encoding="utf-8")
    assert _section_2a(tech) == [
        "_Genes where both partners carry a non-artifact ClinVar P/LP, strong Conflicting P/LP, or SNV + exonic SV call._",
        "**None identified (0 shared AR carrier genes across non-artifact ClinVar P/LP, strong Conflicting P/LP, and "
        "SNV+SV pairs).**",
    ]
    couple = json.loads((out / "couple_carrier_screen.json").read_text(encoding="utf-8"))
    assert couple["shared_repeat_matches"] == []
    plain = (out / "plain_language_summary.md").read_text(encoding="utf-8")
    assert SNAPSHOT_ROW not in plain and POSITIVE in plain
