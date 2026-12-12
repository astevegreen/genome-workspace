"""Audit tests for scripts/lib/pgx.py and scripts/lib/hla_traits.py. All genotypes are synthetic.

Covers parsing fixes (malformed Cyrius diplotypes, malformed HLA alleles, genes saved as null),
and pins untested branches as they stand.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.hla_traits import interpret_hla_associations  # noqa: E402
from lib.pgx import (  # noqa: E402
    _alt_dosage,
    _cyp2d6_haplotype_av,
    hla_slots,
    interpret_cyp2d6_cyrius,
    interpret_hla_typing,
    interpret_pgx_profile,
    normalize_hla_allele,
    render_pgx_medication_card,
)

REF = ("REF_CONFIRMED", "0/0 (REF)")
HET = ("VARIANT_PRESENT", "0/1")
HOM = ("VARIANT_PRESENT", "1/1")
PGX_RSIDS = (
    "rs4244285", "rs4986893", "rs28399504", "rs12248560",  # CYP2C19
    "rs4149056",  # SLCO1B1
    "rs1799853", "rs1057910", "rs9923231", "rs2108622",  # CYP2C9, VKORC1, CYP4F2
    "rs3918290", "rs55886062", "rs67376798", "rs75017182",  # DPYD
    "rs1800462", "rs1800460", "rs1142345", "rs116855232",  # TPMT, NUDT15
    "rs776746", "rs3745274", "rs4148323",  # CYP3A5, CYP2B6, UGT1A1
    "rs1803274", "rs1799807", "rs3892097",  # BCHE, CYP2D6 *4
)
G6PD_MT_RSIDS = (
    "rs1050828", "rs1050829", "rs137852328", "rs76723693", "rs5030868", "rs72554665", "rs72554664",
    "rs267606617", "rs267606619", "rs267606618",
)


def _markers(overrides: dict[str, tuple] | None = None, rsids: tuple[str, ...] = PGX_RSIDS) -> list[dict[str, Any]]:
    """Synthetic marker rows, reference everywhere except `overrides` (rsid -> (status, gt[, ab]))."""
    rows = []
    for rs in rsids:
        status, gt, *rest = (overrides or {}).get(rs, REF)
        rows.append({"rsid": rs, "status": status, "gt": gt, "ab": rest[0] if rest else None, "dp": 30})
    return rows


def _profile(overrides: dict[str, tuple] | None = None, **kwargs: Any) -> dict[str, dict[str, Any]]:
    return {e["gene"]: e for e in interpret_pgx_profile(_markers(overrides), **kwargs)}


def _hla(genotypes: dict[str, Any], qualities: dict[str, list[float]] | None = None) -> dict[str, Any]:
    return {"status": "OK", "genotypes": genotypes, "qualities": qualities or {}}


# =========================================================================== fixes: CYP2D6 Cyrius parsing


@pytest.mark.parametrize("genotype", ["/", "*1/", "/*4", "*1+/*2", "*1", "*1/*2/*4"])
def test_cyrius_malformed_diplotype_is_not_scored(genotype: str) -> None:
    # Before the fix an empty haplotype scored 0.0 (no function): '/' read as a Poor Metabolizer,
    # and a single haplotype was scored as if it were a whole diplotype.
    res = interpret_cyp2d6_cyrius(genotype, "PASS")
    assert res["activity_score"] is None
    assert res["phenotype"] == "Indeterminate / Uncertain Function"
    assert res["tier"] == "MODERATE"


def test_cyp2d6_haplotype_av_parsing() -> None:
    assert _cyp2d6_haplotype_av("") is None
    assert _cyp2d6_haplotype_av("*68+") is None
    assert _cyp2d6_haplotype_av(" *36+*10 ") == 0.25
    assert _cyp2d6_haplotype_av("*1x3") == 3.0
    assert _cyp2d6_haplotype_av("*999") is None  # uncurated
    assert _cyp2d6_haplotype_av("*4N") is None  # not a star-allele token


def test_cyrius_well_formed_calls_unchanged() -> None:
    assert interpret_cyp2d6_cyrius(" *1 / *2 ", "PASS")["activity_score"] == 2.0
    # AS boundaries: 1.25 and 2.25 are Normal, 0.5 is Intermediate (*10 = 0.25)
    assert interpret_cyp2d6_cyrius("*1/*10", "PASS")["phenotype"].startswith("Normal Metabolizer (NM, AS=1.25)")
    assert interpret_cyp2d6_cyrius("*1x2/*10", "PASS")["tier"] == "NORMAL"
    assert interpret_cyp2d6_cyrius("*10/*10", "PASS")["phenotype"].startswith("Intermediate Metabolizer (IM, AS=0.5)")
    # Alternative calls with the same activity score resolve; differing scores stay ambiguous
    same = interpret_cyp2d6_cyrius("*1/*2;*1/*34", "PASS")
    assert same["activity_score"] == 2.0 and same["tier"] == "NORMAL"
    assert interpret_cyp2d6_cyrius("*1/*4;*4/*4", "PASS")["activity_score"] is None
    assert interpret_cyp2d6_cyrius("*1/*999", "PASS")["activity_score"] is None


def test_cyrius_no_call_and_filtered() -> None:
    empty = interpret_cyp2d6_cyrius(None)
    assert empty["tier"] == "INCOMPLETE" and empty["diplotype"] == "No call (Cyrius uncalled)"
    filtered = interpret_cyp2d6_cyrius("*1/*2", "More_than_one_possible_genotype")
    assert filtered["tier"] == "INCOMPLETE" and filtered["activity_score"] is None
    assert interpret_cyp2d6_cyrius("NONE", "PASS")["tier"] == "INCOMPLETE"


def test_cyrius_alternative_with_uncurated_allele_is_ambiguous() -> None:
    # An alternative that cannot be scored keeps the whole call Indeterminate
    assert interpret_cyp2d6_cyrius("*1/*2;*1/*999", "PASS")["activity_score"] is None


# =========================================================================== fixes: HLA allele parsing


def test_normalize_hla_allele_edge_cases() -> None:
    assert normalize_hla_allele("A*02:N") is None  # fix: used to return 'HLA-A*02:'
    assert normalize_hla_allele(None) is None
    assert normalize_hla_allele("") is None
    assert normalize_hla_allele("B57:01") is None
    assert normalize_hla_allele(" B*57:01:01:02 ") == "HLA-B*57:01"
    assert normalize_hla_allele("HLA-DQB1*02:01:01") == "HLA-DQB1*02:01"


def test_gene_saved_as_null_does_not_crash() -> None:
    # A gene whose genotype list was saved as JSON null used to raise TypeError in hla_slots
    hla = _hla({"HLA-A": None, "HLA-B": None, "HLA-DQA1": None, "HLA-DQB1": None}, {"HLA-A": None})
    assert hla_slots(hla, "HLA-A") == []
    assert [e["tier"] for e in interpret_hla_typing(hla)] == ["INCOMPLETE", "INCOMPLETE"]
    assert [e["tier"] for e in interpret_hla_associations(hla)] == ["INCOMPLETE", "INCOMPLETE"]


# =========================================================================== HLA CPIC risk alleles


def test_hla_homozygous_and_double_risk_alleles() -> None:
    homo = {e["gene"]: e for e in interpret_hla_typing(_hla({"HLA-A": ["A*01:01", "A*02:01"], "HLA-B": ["B*57:01"]}))}
    assert homo["HLA-B"]["diplotype"] == "B*57:01/B*57:01 (BAM T1K)"
    assert homo["HLA-B"]["phenotype"] == "Positive for B*57:01"

    both = {e["gene"]: e for e in interpret_hla_typing(_hla({"HLA-A": [], "HLA-B": ["B*57:01", "B*58:01"]}))}
    assert both["HLA-B"]["drugs"] == "Abacavir; Allopurinol"
    assert both["HLA-A"]["drugs"] == "Carbamazepine" and both["HLA-A"]["tier"] == "INCOMPLETE"


def test_hla_low_quality_on_actionable_call_is_flagged() -> None:
    res = {e["gene"]: e for e in interpret_hla_typing(_hla(
        {"HLA-A": ["A*01:01", "A*02:01"], "HLA-B": ["B*57:01", "B*44:02"]},
        {"HLA-B": [3.0, 40.0]},
    ))}
    assert res["HLA-B"]["diplotype"].startswith("B*57:01?/B*44:02")
    assert "Low-confidence call for B*57:01" in res["HLA-B"]["guidance"]
    assert res["HLA-B"]["tier"] == "ACTIONABLE"


# =========================================================================== marker dosage


def test_alt_dosage_genotype_forms() -> None:
    assert _alt_dosage(None) is None
    assert _alt_dosage({"status": "VARIANT_PRESENT", "gt": "1|0"}) == 1  # phased
    assert _alt_dosage({"status": "VARIANT_PRESENT", "gt": "1/2"}) is None  # multi-allelic
    assert _alt_dosage({"status": "VARIANT_PRESENT", "gt": "./1"}) is None
    assert _alt_dosage({"status": "VARIANT_LOW_CONFIDENCE", "gt": "1/1"}) is None
    assert _alt_dosage({"status": "NOT_COVERED", "gt": "./."}) is None
    assert _alt_dosage({"status": "VARIANT_PRESENT", "gt": None}) is None


def test_low_depth_reference_is_indeterminate() -> None:
    # The INCOMPLETE guidance says 'lacked PASS >=10x coverage', so REF_LOW_DP rows are no call
    res = _profile({"rs4244285": ("REF_LOW_DP", "0/0 (REF)")})
    assert res["CYP2C19"]["tier"] == "INCOMPLETE"


# =========================================================================== gene branches (pinned as they stand)


def test_cyp2c19_branches() -> None:
    assert _profile()["CYP2C19"]["phenotype"] == "Normal Metabolizer (NM)"
    pm = _profile({"rs4244285": HOM})["CYP2C19"]
    assert pm["diplotype"] == "*2/*2" and pm["phenotype"] == "Poor Metabolizer (PM)"
    assert _profile({"rs12248560": HOM})["CYP2C19"]["phenotype"] == "Ultrarapid Metabolizer (UM)"
    rm = _profile({"rs12248560": HET})["CYP2C19"]
    assert rm["diplotype"] == "*1/*17" and rm["tier"] == "MODERATE"
    assert _profile({"rs4986893": HET})["CYP2C19"]["phenotype"] == "Intermediate Metabolizer (IM)"
    assert _profile({"rs28399504": ("NOT_COVERED", "./.")})["CYP2C19"]["tier"] == "INCOMPLETE"
    assert _profile({"rs4244285": ("VARIANT_LOW_CONFIDENCE", "0/1")})["CYP2C19"]["tier"] == "INCOMPLETE"


def test_cyp2c19_diplotype_star_order() -> None:
    assert _profile({"rs4244285": HET, "rs12248560": HET})["CYP2C19"]["diplotype"] == "*2/*17"


def test_slco1b1_and_warfarin_branches() -> None:
    assert _profile({"rs4149056": HOM})["SLCO1B1"]["phenotype"] == "Poor Function"
    assert _profile()["SLCO1B1"]["tier"] == "NORMAL"
    assert _profile({"rs4149056": ("NOT_COVERED", "./.")})["SLCO1B1"]["tier"] == "INCOMPLETE"

    c9 = _profile({"rs1799853": HET})["CYP2C9"]
    assert (c9["diplotype"], c9["phenotype"], c9["tier"]) == ("*1/*2", "Intermediate Metabolizer (AS=1.5)", "MODERATE")
    assert _profile({"rs1057910": HET})["CYP2C9"]["tier"] == "ACTIONABLE"  # AS 1.0
    assert _profile({"rs1057910": HOM})["CYP2C9"]["phenotype"] == "Poor Metabolizer (AS=0.0)"
    assert _profile({"rs1799853": ("NOT_COVERED", "./.")})["CYP2C9"]["tier"] == "INCOMPLETE"

    assert _profile({"rs9923231": HOM})["VKORC1"]["phenotype"] == "High Warfarin Sensitivity"
    assert _profile({"rs9923231": HET})["VKORC1"]["tier"] == "MODERATE"
    assert _profile()["VKORC1"]["tier"] == "NORMAL"
    assert _profile({"rs2108622": HOM})["CYP4F2"]["diplotype"] == "*3/*3"
    assert _profile()["CYP4F2"]["diplotype"] == "*1/*1"
    # A marker without a call keeps the gene on the card
    gone = _profile({"rs9923231": ("NOT_COVERED", "./."), "rs2108622": ("NOT_COVERED", "./.")})
    assert gone["VKORC1"]["tier"] == gone["CYP4F2"]["tier"] == "INCOMPLETE"


def test_dpyd_tpmt_nudt15_branches() -> None:
    pm = _profile({"rs3918290": HOM})["DPYD"]
    assert (pm["diplotype"], pm["phenotype"]) == ("*2A/*2A", "Poor Metabolizer (AS=0.0)")
    assert _profile({"rs3918290": HET, "rs67376798": HET})["DPYD"]["phenotype"] == "Poor Metabolizer (AS=0.5)"
    hapb3 = _profile({"rs75017182": HET})["DPYD"]
    assert (hapb3["diplotype"], hapb3["tier"]) == ("Normal/HapB3", "ACTIONABLE")
    assert _profile()["DPYD"]["diplotype"] == "Normal/Normal"
    assert _profile({"rs55886062": ("NOT_COVERED", "./.")})["DPYD"]["tier"] == "INCOMPLETE"

    assert _profile({"rs1800460": HOM, "rs1142345": HOM})["TPMT"]["diplotype"] == "*3A/*3A"
    assert _profile({"rs1800462": HET})["TPMT"]["phenotype"] == "Intermediate Metabolizer (IM)"
    assert _profile()["TPMT"]["tier"] == "NORMAL"

    assert _profile({"rs116855232": HOM})["NUDT15"]["diplotype"] == "*3/*3"
    assert _profile({"rs116855232": HET})["NUDT15"]["tier"] == "ACTIONABLE"
    assert _profile()["NUDT15"]["tier"] == "NORMAL"


def test_cyp3a5_cyp2b6_bche_branches() -> None:
    assert _profile()["CYP3A5"]["tier"] == "ACTIONABLE"  # *1/*1 expressor
    assert _profile({"rs776746": HET})["CYP3A5"]["diplotype"] == "*1/*3"
    assert _profile({"rs3745274": HOM})["CYP2B6"]["tier"] == "ACTIONABLE"
    assert _profile({"rs3745274": HET})["CYP2B6"]["tier"] == "MODERATE"
    assert _profile()["CYP2B6"]["tier"] == "NORMAL"

    assert _profile({"rs1799807": HET, "rs1803274": HET})["BCHE"]["tier"] == "ACTIONABLE"
    assert _profile({"rs1803274": HOM})["BCHE"]["tier"] == "MODERATE"
    k_only = _profile({"rs1803274": HET})["BCHE"]
    assert (k_only["diplotype"], k_only["tier"]) == ("Normal (K-var=1, A-var=0)", "NORMAL")
    bche = _profile({"rs1799807": HOM, "rs1803274": ("REF_LOW_DP", "0/0 (REF)")})["BCHE"]
    assert (bche["diplotype"], bche["tier"]) == ("A-var(2) / K-var(no call)", "ACTIONABLE")
    assert "K-variant marker had no usable call (REF_LOW_DP)" in bche["guidance"]
    one_a = _profile({"rs1799807": HET, "rs1803274": ("REF_LOW_DP", "0/0 (REF)")})["BCHE"]
    assert (one_a["diplotype"], one_a["tier"]) == ("Indeterminate: A-var(1) / K-var(no call)", "INCOMPLETE")


def test_ugt1a1_vcf_path_with_undecided_ta_count() -> None:
    ta = {"status": "LOW_DEPTH", "counts": {6: 3}, "spanning_fragments": 3}
    u = _profile({"rs4148323": HET}, ugt1a1_ta=ta)["UGT1A1"]
    assert (u["diplotype"], u["tier"]) == ("*1/*6 (*28 unassessed)", "MODERATE")
    assert "too few spanning read pairs: TA6 x3 over 3 read pairs." in u["guidance"]
    assert _profile({"rs4148323": HOM})["UGT1A1"]["tier"] == "ACTIONABLE"
    none = _profile({"rs4148323": ("NOT_COVERED", "./.")}, ugt1a1_ta=ta)["UGT1A1"]
    assert none["tier"] == "INCOMPLETE" and "too few spanning read pairs" in none["guidance"]


def test_cyp2d6_vcf_fallback_and_cyrius_source() -> None:
    no_call = {"status": "OK", "genotype": "None", "filter": "Not_assigned_to_haplotypes", "total_cn_raw": 2.1}
    fb = _profile({"rs3892097": HET}, cyrius_cyp2d6=no_call)["CYP2D6"]
    assert fb["diplotype"] == "*1/*4 (partial)"
    assert "(BAM Cyrius returned no-call, Total_CN_raw=2.1; confirm CNVs/hybrids clinically)" in fb["guidance"]
    assert _profile({"rs3892097": HOM})["CYP2D6"]["phenotype"] == "Poor Metabolizer (at least)"

    resolved = _profile(cyrius_cyp2d6={"status": "OK", "genotype": "*1/*2", "filter": "PASS"})["CYP2D6"]
    assert resolved["source"] == "BAM_CYRIUS" and resolved["activity_score"] == 2.0
    gone = _profile({"rs3892097": ("NOT_COVERED", "./.")}, cyrius_cyp2d6=no_call)["CYP2D6"]
    assert gone["phenotype"] == "Indeterminate" and "Total_CN_raw=2.1" in gone["guidance"]


@pytest.mark.parametrize(("gene", "rsid"), [
    ("VKORC1", "rs9923231"), ("CYP4F2", "rs2108622"), ("NUDT15", "rs116855232"), ("CYP3A5", "rs776746"),
    ("CYP2B6", "rs3745274"), ("UGT1A1", "rs4148323"), ("BCHE", "rs1803274"), ("CYP2D6", "rs3892097"),
])
@pytest.mark.parametrize("marker", [("REF_LOW_DP", "0/0 (REF)"), ("DIFFERENT_ALT", "./.")])
def test_gene_without_a_usable_marker_call_reads_indeterminate(gene: str, rsid: str, marker: tuple) -> None:
    entry = _profile({rsid: marker})[gene]
    assert (entry["phenotype"], entry["tier"]) == ("Indeterminate", "INCOMPLETE")
    assert f"{rsid} ({marker[0]})" in entry["guidance"]


def test_lowercase_cyrius_no_call_falls_back_to_vcf() -> None:
    res = _profile({"rs3892097": HET}, cyrius_cyp2d6={"status": "OK", "genotype": "none", "filter": "PASS"})
    assert res["CYP2D6"]["diplotype"] == "*1/*4 (partial)"


def test_profile_is_sorted_by_tier_then_gene() -> None:
    order = {"ACTIONABLE": 0, "MODERATE": 1, "PARTIAL": 2, "INCOMPLETE": 3, "NORMAL": 4}
    entries = interpret_pgx_profile(_markers({"rs12248560": HET, "rs4149056": HET, "rs4148323": ("NOT_COVERED", "./.")}))
    keys = [(order[e["tier"]], e["gene"]) for e in entries]
    assert keys == sorted(keys)


# =========================================================================== G6PD / MT-RNR1


def _g6pd(overrides: dict[str, tuple], sex: str) -> dict[str, dict[str, Any]]:
    return {e["gene"]: e for e in interpret_pgx_profile(_markers(overrides, G6PD_MT_RSIDS), sex=sex)}


def test_g6pd_compound_female_and_unknown_sex() -> None:
    compound = _g6pd({"rs1050828": HET, "rs1050829": HET, "rs5030868": HET}, "F")["G6PD"]
    assert compound["diplotype"] == "A- (c.202A)/Mediterranean"
    assert compound["phenotype"].startswith("Deficient (assumes the two deficient alleles are on different X")
    homo = _g6pd({"rs1050828": HOM, "rs1050829": HOM}, "f")["G6PD"]  # sex is case-insensitive
    assert homo["phenotype"] == "Deficient"

    unknown = _g6pd({"rs1050828": HET, "rs1050829": HET}, "")["G6PD"]
    assert (unknown["phenotype"], unknown["tier"]) == ("Indeterminate (sample sex unknown)", "MODERATE")
    # A diploid ALT call in a male counts once
    male = _g6pd({"rs5030868": HOM}, "M")["G6PD"]
    assert male["diplotype"] == "Mediterranean (hemizygous)"


def test_g6pd_low_depth_without_dp_is_indeterminate() -> None:
    rows = _markers({}, G6PD_MT_RSIDS)
    rows[0].update(status="REF_LOW_DP", dp=None)
    assert {e["gene"]: e for e in interpret_pgx_profile(rows, sex="M")}["G6PD"]["tier"] == "INCOMPLETE"


def test_mt_rnr1_homoplasmic_and_indeterminate() -> None:
    homo = _g6pd({"rs267606617": ("VARIANT_PRESENT", "1", 0.98)}, "F")["MT-RNR1"]
    assert homo["diplotype"] == "m.1555A>G (homoplasmic, AF=0.98)"
    no_ab = _g6pd({"rs267606619": ("VARIANT_PRESENT", "0/1", "nan")}, "F")["MT-RNR1"]
    assert no_ab["diplotype"] == "m.1494C>T (heteroplasmic)"
    inc = _g6pd({"rs267606618": ("NOT_COVERED", "./.")}, "F")["MT-RNR1"]
    assert inc["tier"] == "INCOMPLETE"


# =========================================================================== medication card


def test_card_without_alerts_or_bam_calls() -> None:
    entry = {"gene": "TESTG", "tier": "NORMAL", "diplotype": "*1/*1", "phenotype": "Normal", "drugs": "None", "guidance": "None"}
    md = render_pgx_medication_card("synthetic sample", {}, [entry])
    assert "— Synthetic Sample" in md
    assert "_No actionable or moderate CPIC variants were found in the genes that could be fully called._" in md
    assert "| **NORMAL** | **TESTG** | `*1/*1` |" in md
    assert "Uploading BAM/CRAM files unlocks" in md
    assert "run `scripts/setup_bam_tools.sh` (installs T1K)" in md
    assert md.endswith("\n")


def test_card_lists_moderate_and_bam_limitations() -> None:
    entries = interpret_pgx_profile(
        _markers({"rs12248560": HET}),
        cyrius_cyp2d6={"status": "OK", "genotype": "*1/*2", "filter": "PASS"},
    )
    md = render_pgx_medication_card("t", {"run_date": "2000-01-01"}, entries)
    assert "- **[MODERATE] `CYP2C19` — Rapid Metabolizer (RM) (`*1/*17`):**" in md
    assert "BAM-resolved via Cyrius" in md


# =========================================================================== HLA disease associations


def _traits(hla: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {e["trait"].split(" ")[0]: e for e in interpret_hla_associations(hla)}


def test_celiac_dq22_half_chains_and_incomplete() -> None:
    dq22 = _traits(_hla({"HLA-DQA1": ["DQA1*02:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:02", "DQB1*06:02"]}))
    assert dq22["Celiac"]["result"] == "Carries DQ2.2"

    alpha = _traits(_hla({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*06:02", "DQB1*03:01"]}))
    assert alpha["Celiac"]["result"] == "Half of DQ2 only: DQA1*05 (DQ2.5 alpha chain)"

    tied = _traits(_hla({"HLA-DQA1": ["DQA1*01:02", "DQA1*01:03"], "HLA-DQB1": ["DQB1*06:02,DQB1*02:02", "DQB1*06:03"]}))
    assert tied["Celiac"]["tier"] == "PARTIAL"
    assert tied["Celiac"]["result"] == "Half of DQ2 only: possible DQB1*02 (DQ2 beta chain) (tied call)"

    half_typed = _traits(_hla({"HLA-DQA1": ["DQA1*05:01"], "HLA-DQB1": []}))
    assert half_typed["Celiac"]["genotype"] == "DQA1*05:01/DQA1*05:01"
    assert "could not type HLA-DQB1" in half_typed["Celiac"]["meaning"]
    assert _traits(_hla({}))["Celiac"]["genotype"] == "No confident call"


def test_b27_low_quality_note() -> None:
    b27 = _traits(_hla({"HLA-B": ["B*27:05", "B*44:02"]}, {"HLA-B": [30.0, 2.0]}))["HLA-B27"]
    assert b27["genotype"] == "B*27:05/B*44:02?"
    assert "Low-confidence call for B*44:02" in b27["meaning"]


def test_b27_tied_low_association_subtype_is_marked() -> None:
    b27 = _traits(_hla({"HLA-B": ["B*44:02,B*27:06", "B*15:01"]}))["HLA-B27"]
    assert "possible B*27:06 (tied call)" in b27["result"]


def test_low_depth_reference_is_no_call_in_every_gene() -> None:
    every = {rs: ("REF_LOW_DP", "0/0 (REF)") for rs in PGX_RSIDS}
    entries = _profile(every)
    assert entries and {e["tier"] for e in entries.values()} == {"INCOMPLETE"}
    mt = _g6pd({"rs267606617": ("REF_LOW_DP", "0/0 (REF)")}, "F")["MT-RNR1"]
    assert mt["tier"] == "INCOMPLETE"


def test_g6pd_male_low_depth_exception_needs_pass() -> None:
    rows = _markers({}, G6PD_MT_RSIDS)
    rows[0].update(status="REF_LOW_DP", dp=7, filter="PASS")
    assert {e["gene"]: e for e in interpret_pgx_profile(rows, sex="M")}["G6PD"]["phenotype"] == "Normal"
    rows[0].update(dp=30, filter="LowGQX")
    assert {e["gene"]: e for e in interpret_pgx_profile(rows, sex="M")}["G6PD"]["tier"] == "INCOMPLETE"
