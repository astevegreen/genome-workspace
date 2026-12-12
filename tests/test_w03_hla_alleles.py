"""W-03: a T1K second allele dropped for low quality is not read as homozygous, and null (N) alleles never match.

All allele calls, abundances and qualities below are synthetic.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.hla_traits import hla_dropped, interpret_hla_associations, normalize_hla_allele  # noqa: E402
from lib.pgx import interpret_hla_typing, render_pgx_medication_card  # noqa: E402
from lib.pharmcat import build_outside_calls, hla_to_outside  # noqa: E402

DROPPED = "/? (second allele below T1K's quality floor)"
NULL = " (null allele called, not counted)"

# Synthetic T1K *_genotype.tsv bodies: gene, n alleles, allele 1, abundance, quality, allele 2, abundance, quality, secondary
PAYLOADS = {
    "low_q_second": (
        "HLA-A\t2\tHLA-A*02:01\t40.0\t60\tHLA-A*03:01\t35.0\t55\t.\n"
        "HLA-B\t2\tHLA-B*44:02\t30.0\t25\tHLA-B*08:01\t4.0\t0\t.\n"
        "HLA-DQA1\t2\tHLA-DQA1*05:01\t30.0\t40\tHLA-DQA1*01:02\t20.0\t35\t.\n"
        "HLA-DQB1\t2\tHLA-DQB1*06:02\t30.0\t40\tHLA-DQB1*02:01\t3.0\t-1\t.\n"
    ),
    "null_risk": (
        "HLA-A\t2\tHLA-A*02:01\t40.0\t60\tHLA-A*31:01N\t35.0\t55\t.\n"
        "HLA-B\t2\tHLA-B*27:05N\t30.0\t40\tHLA-B*44:02\t28.0\t38\t.\n"
        "HLA-DQA1\t2\tHLA-DQA1*05:01\t30.0\t40\tHLA-DQA1*01:02\t20.0\t35\t.\n"
        "HLA-DQB1\t2\tHLA-DQB1*02:01N\t30.0\t40\tHLA-DQB1*06:02\t20.0\t35\t.\n"
    ),
    "normal_het": (
        "HLA-A\t2\tHLA-A*02:01\t40.0\t60\tHLA-A*31:01\t35.0\t55\t.\n"
        "HLA-B\t2\tHLA-B*27:05\t30.0\t40\tHLA-B*44:02\t28.0\t38\t.\n"
        "HLA-C\t1\tHLA-C*07:02\t50.0\t60\t.\t0\t-1\t.\n"
        "HLA-DQA1\t2\tHLA-DQA1*05:01\t30.0\t40\tHLA-DQA1*01:02\t20.0\t35\t.\n"
        "HLA-DQB1\t2\tHLA-DQB1*02:01\t30.0\t40\tHLA-DQB1*06:02\t20.0\t35\t.\n"
    ),
}


def _load_script_module(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def step10():
    return _load_script_module("10_bam_blind_spots.py", "step10_w03_mod")


def _typed(step10, tmp_path: Path, key: str) -> dict[str, Any]:
    tsv = tmp_path / f"{key}_genotype.tsv"
    tsv.write_text(PAYLOADS[key], encoding="utf-8")
    return step10.t1k_result(tsv)


def _hla(calls: dict[str, list[str]], dropped: dict[str, list[str]] | None = None) -> dict[str, Any]:
    return {"status": "OK", "genotypes": calls, "qualities": {}, "dropped": dropped or {}}


def _cpic(hla: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {e["gene"]: e for e in interpret_hla_typing(hla)}


def _traits(hla: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {e["trait"].split(" ")[0]: e for e in interpret_hla_associations(hla)}


# =========================================================================== (1) low-quality second allele


def test_parse_records_the_dropped_second_allele(step10, tmp_path: Path) -> None:
    res = _typed(step10, tmp_path, "low_q_second")
    assert res["genotypes"]["HLA-B"] == ["HLA-B*44:02"]
    assert res["dropped"] == {"HLA-B": ["HLA-B*08:01"], "HLA-DQB1": ["HLA-DQB1*02:01"]}
    assert hla_dropped(res, "HLA-B") and not hla_dropped(res, "HLA-A")


def test_dropped_second_allele_is_not_homozygous_on_card_and_hla_line(step10, tmp_path: Path) -> None:
    res = _typed(step10, tmp_path, "low_q_second")
    cpic = _cpic(res)
    assert cpic["HLA-B"]["diplotype"] == f"B*44:02{DROPPED} (BAM T1K)"
    assert cpic["HLA-B"]["tier"] == "INCOMPLETE"  # the unknown allele could be a risk allele
    assert cpic["HLA-B"]["phenotype"] == "Indeterminate (BAM T1K)"
    assert "second allele of this gene" in cpic["HLA-B"]["guidance"]
    assert cpic["HLA-A"]["diplotype"] == "A*02:01/A*03:01 (BAM T1K)"

    traits = _traits(res)
    assert traits["HLA-B27"]["genotype"] == f"B*44:02{DROPPED}"
    assert traits["HLA-B27"]["tier"] == "INCOMPLETE"
    assert "second HLA-B allele" in traits["HLA-B27"]["meaning"]
    # DQA1*05 is present, so a dropped DQB1*02:01 would complete DQ2.5: the celiac call cannot stand
    assert traits["Celiac"]["genotype"] == f"DQA1*05:01/DQA1*01:02; DQB1*06:02{DROPPED}"
    assert traits["Celiac"]["tier"] == "INCOMPLETE"
    assert "second HLA-DQB1 allele" in traits["Celiac"]["meaning"]

    card = render_pgx_medication_card("sample_a", {"run_date": "2026-12-12"}, list(cpic.values()))
    assert f"B*44:02{DROPPED}" in card
    md = step10.render_bam_report("sample_a", tmp_path / "s.bam", {}, {}, {}, [], [], res)
    assert f"DQB1*06:02{DROPPED}" in md


def test_dropped_second_allele_withholds_the_outside_call(step10, tmp_path: Path) -> None:
    res = _typed(step10, tmp_path, "low_q_second")
    assert hla_to_outside(res, "HLA-B") is None
    assert build_outside_calls({"hla_t1k": res}) == {"HLA-A": "*02:01/*03:01"}


def test_risk_call_stands_when_the_kept_allele_carries_it() -> None:
    hla = _hla({"HLA-B": ["B*57:01"]}, {"HLA-B": ["B*08:01"]})
    b = _cpic(hla)["HLA-B"]
    assert b["tier"] == "ACTIONABLE" and b["phenotype"] == "Positive for B*57:01"
    assert b["diplotype"] == f"B*57:01{DROPPED} (BAM T1K)"
    assert hla_to_outside(hla, "HLA-B") is None

    b27 = _traits(_hla({"HLA-B": ["B*27:05"]}, {"HLA-B": ["B*44:02"]}))["HLA-B27"]
    assert b27["tier"] == "PRESENT" and b27["result"] == "HLA-B27 positive: B*27:05"
    # A low-association subtype alone cannot rule out an associated one in the unknown slot
    assert _traits(_hla({"HLA-B": ["B*27:06"]}, {"HLA-B": ["B*44:02"]}))["HLA-B27"]["tier"] == "INCOMPLETE"


def test_celiac_with_a_dropped_allele() -> None:
    # Full DQ2.5 from the kept alleles stands, but one DQB1*02 is not counted twice
    dq25 = _traits(_hla({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:01"]}, {"HLA-DQB1": ["DQB1*06:02"]}))
    assert dq25["Celiac"]["tier"] == "PRESENT"
    assert dq25["Celiac"]["result"] == "Carries DQ2.5"
    assert "highest-risk" not in dq25["Celiac"]["meaning"]

    # No DQB1 risk chain: an unknown DQA1 can add half-DQ2 at most, so a half-DQ2 call stands
    half = _traits(_hla({"HLA-DQA1": ["DQA1*05:01"], "HLA-DQB1": ["DQB1*06:02", "DQB1*03:01"]}, {"HLA-DQA1": ["DQA1*01:02"]}))
    assert half["Celiac"]["tier"] == "PARTIAL"
    assert half["Celiac"]["genotype"] == f"DQA1*05:01{DROPPED}; DQB1*06:02/DQB1*03:01"

    # ...but an absent call does not: the unknown DQA1 could be DQA1*05
    absent = _traits(_hla({"HLA-DQA1": ["DQA1*01:02"], "HLA-DQB1": ["DQB1*06:02", "DQB1*03:01"]}, {"HLA-DQA1": ["DQA1*01:03"]}))
    assert absent["Celiac"]["tier"] == "INCOMPLETE"


# =========================================================================== (2) N-suffixed risk allele


def test_null_alleles_keep_their_suffix_and_others_are_stripped() -> None:
    assert normalize_hla_allele("HLA-B*27:05N") == "HLA-B*27:05N"
    assert normalize_hla_allele("B*57:01:01:02N") == "HLA-B*57:01N"
    for suffix in ("L", "S", "Q"):  # expressed proteins: still matched
        assert normalize_hla_allele(f"HLA-B*57:01{suffix}") == "HLA-B*57:01"


def test_null_risk_allele_never_matches(step10, tmp_path: Path) -> None:
    res = _typed(step10, tmp_path, "null_risk")
    assert res["dropped"] == {}

    cpic = _cpic(res)
    assert cpic["HLA-A"]["tier"] == "NORMAL"
    assert cpic["HLA-A"]["diplotype"] == f"A*02:01/A*31:01N{NULL} (BAM T1K)"
    assert cpic["HLA-A"]["phenotype"] == "Negative for A*31:01"

    traits = _traits(res)
    assert traits["HLA-B27"]["tier"] == "ABSENT"
    assert traits["HLA-B27"]["genotype"] == f"B*27:05N{NULL}/B*44:02"
    # DQB1*02:01N is not a DQ2 beta chain: only the DQA1*05 half remains
    assert traits["Celiac"]["tier"] == "PARTIAL"
    assert traits["Celiac"]["result"] == "Half of DQ2 only: DQA1*05 (DQ2.5 alpha chain)"
    assert f"DQB1*02:01N{NULL}/DQB1*06:02" in traits["Celiac"]["genotype"]

    card = render_pgx_medication_card("sample_a", {"run_date": "2026-12-12"}, list(cpic.values()))
    assert f"A*31:01N{NULL}" in card
    # A null allele is not passed to PharmCAT as an expressed one
    assert build_outside_calls({"hla_t1k": res}) == {}


def test_null_risk_allele_on_the_card() -> None:
    b = _cpic(_hla({"HLA-B": ["B*57:01N", "B*44:02"]}))["HLA-B"]
    assert b["tier"] == "NORMAL"
    assert b["diplotype"] == f"B*57:01N{NULL}/B*44:02 (BAM T1K)"


# =========================================================================== (3) normal calls unchanged


def test_normal_heterozygous_and_homozygous_calls_unchanged(step10, tmp_path: Path) -> None:
    res = _typed(step10, tmp_path, "normal_het")
    assert res["dropped"] == {}  # HLA-C's '.' second slot is homozygous, not dropped

    cpic = _cpic(res)
    assert cpic["HLA-A"]["diplotype"] == "A*02:01/A*31:01 (BAM T1K)"
    assert cpic["HLA-A"]["tier"] == "ACTIONABLE"
    assert cpic["HLA-B"]["diplotype"] == "B*27:05/B*44:02 (BAM T1K)"
    assert cpic["HLA-B"]["guidance"] == "No CPIC HLA risk allele found; standard prescribing for the listed drugs."

    traits = _traits(res)
    assert traits["HLA-B27"]["genotype"] == "B*27:05/B*44:02"
    assert traits["HLA-B27"]["result"] == "HLA-B27 positive: B*27:05"
    assert traits["Celiac"]["genotype"] == "DQA1*05:01/DQA1*01:02; DQB1*02:01/DQB1*06:02"
    assert traits["Celiac"]["result"] == "Carries DQ2.5"

    assert build_outside_calls({"hla_t1k": res}) == {"HLA-A": "*02:01/*31:01", "HLA-B": "*27:05/*44:02"}
    homo = _hla({"HLA-B": ["B*44:02"]})
    assert _cpic(homo)["HLA-B"]["diplotype"] == "B*44:02/B*44:02 (BAM T1K)"
    assert hla_to_outside(homo, "HLA-B") == "*44:02/*44:02"


# =========================================================================== Step 10 JSON and offline re-render


def test_dropped_info_survives_json_and_cached_reparse(step10, tmp_path: Path) -> None:
    tsv = tmp_path / "low_q_second_genotype.tsv"
    tsv.write_text(PAYLOADS["low_q_second"], encoding="utf-8")
    reparsed = step10.reparse_cached_callers({"hla_t1k": tsv}, "F")["hla_t1k"]
    assert reparsed["dropped"]["HLA-B"] == ["HLA-B*08:01"]

    stored = json.loads(json.dumps(reparsed))
    assert _cpic(stored)["HLA-B"]["diplotype"] == f"B*44:02{DROPPED} (BAM T1K)"

    # A result saved before W-03 has no 'dropped' key and reads as before
    legacy = {k: v for k, v in stored.items() if k != "dropped"}
    assert _cpic(legacy)["HLA-B"]["diplotype"] == "B*44:02/B*44:02 (BAM T1K)"
