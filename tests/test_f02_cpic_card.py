"""F-02: CPIC card lines for thiopurines, metoprolol, ondansetron, sertraline and methadone (synthetic calls only)."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from lib.pgx import (  # noqa: E402
    interpret_cyp2d6_cyrius,
    interpret_pgx_profile,
    render_pgx_medication_card,
)

COMBINED = "Reduced TPMT and NUDT15: start at 20-50% of the normal thiopurine dose (CPIC 2025 update)."
METOPROLOL = (
    "Metoprolol: use the lowest recommended starting dose and increase slowly; watch for a slow heart rate (CPIC 2024)."
)
ONDANSETRON = (
    "Ondansetron, tropisetron: choose an alternative not broken down mainly by CYP2D6, such as granisetron (CPIC)."
)
SERTRALINE = "see the CPIC SSRI guideline (CYP2C19 together with CYP2B6)"
METHADONE = "No dose change from CYP2B6 (CPIC 2024)"
OLD_METHADONE = "monitor methadone QTc/sedation"

TPMT_RS = ("rs1800462", "rs1800460", "rs1142345")
DOSE_STATUS = {0: ("REF_CONFIRMED", "0/0 (REF)"), 1: ("VARIANT_PRESENT", "0/1"), 2: ("VARIANT_PRESENT", "1/1")}


def _rows(doses: dict[str, int]) -> list[dict[str, Any]]:
    out = []
    for rsid, dose in doses.items():
        status, call = DOSE_STATUS[dose]
        out.append({"rsid": rsid, "status": status, "gt": call})
    return out


def _profile(doses: dict[str, int]) -> dict[str, dict[str, Any]]:
    return {e["gene"]: e for e in interpret_pgx_profile(_rows(doses))}


def _all_text(entries: dict[str, dict[str, Any]]) -> str:
    return " ".join(f"{e['drugs']} {e['guidance']}" for e in entries.values())


# (a) TPMT + NUDT15 combined

@pytest.mark.parametrize(
    ("tpmt", "nudt15", "expected"),
    [
        ((0, 0, 1), 1, True),   # TPMT *1/*3C IM + NUDT15 *1/*3 IM
        ((0, 0, 1), 0, False),  # TPMT IM only
        ((0, 0, 0), 1, False),  # NUDT15 IM only
        ((0, 0, 0), 0, False),  # both normal
        ((0, 0, 2), 1, False),  # TPMT PM + NUDT15 IM
        ((0, 0, 1), 2, False),  # TPMT IM + NUDT15 PM
    ],
)
def test_combined_thiopurine_line_only_when_both_intermediate(tpmt: tuple[int, int, int], nudt15: int,
                                                              expected: bool) -> None:
    doses = dict(zip(TPMT_RS, tpmt))
    doses["rs116855232"] = nudt15
    entries = _profile(doses)
    for gene in ("TPMT", "NUDT15"):
        assert (COMBINED in entries[gene]["guidance"]) is expected
    others = {g: e for g, e in entries.items() if g not in ("TPMT", "NUDT15")}
    assert COMBINED not in _all_text(others)


def test_combined_case_keeps_single_gene_text() -> None:
    doses = dict(zip(TPMT_RS, (0, 0, 1)))
    doses["rs116855232"] = 1
    entries = _profile(doses)
    assert entries["TPMT"]["guidance"].startswith(
        "Start thiopurines at 30-80% of standard dose per CPIC to prevent myelosuppression.")
    assert entries["NUDT15"]["guidance"].startswith("Start at 30-80% of standard thiopurine dose per CPIC.")


def test_combined_line_absent_when_tpmt_not_called() -> None:
    entries = _profile({"rs116855232": 1})
    assert entries["TPMT"]["tier"] == "INCOMPLETE"
    assert COMBINED not in _all_text(entries)


# (b) metoprolol for CYP2D6 poor metabolizers; (c) ondansetron/tropisetron for ultrarapid

@pytest.mark.parametrize(
    ("diplotype", "metoprolol", "ondansetron"),
    [
        ("*4/*4", True, False),       # PM
        ("*5/*4", True, False),       # PM
        ("*1/*4", False, False),      # IM
        ("*1/*1", False, False),      # NM
        ("*1/*1x2", False, True),     # UM
        ("*1x2/*2", False, True),     # UM
    ],
)
def test_cyrius_cyp2d6_lines_follow_phenotype(diplotype: str, metoprolol: bool, ondansetron: bool) -> None:
    call = interpret_cyp2d6_cyrius(diplotype, "PASS")
    assert (METOPROLOL in call["guidance"]) is metoprolol
    assert (ONDANSETRON in call["guidance"]) is ondansetron


def test_cyrius_no_call_has_neither_line() -> None:
    call = interpret_cyp2d6_cyrius(None, None)
    assert METOPROLOL not in call["guidance"]
    assert ONDANSETRON not in call["guidance"]


@pytest.mark.parametrize(("dose", "expected"), [(2, True), (1, False), (0, False)])
def test_vcf_star4_metoprolol_only_for_homozygous(dose: int, expected: bool) -> None:
    entries = _profile({"rs3892097": dose})
    assert (METOPROLOL in entries["CYP2D6"]["guidance"]) is expected
    assert ONDANSETRON not in entries["CYP2D6"]["guidance"]


def test_ondansetron_line_names_no_other_5ht3_drug() -> None:
    guidance = interpret_cyp2d6_cyrius("*1/*1x2", "PASS")["guidance"].lower()
    for other in ("palonosetron", "dolasetron", "ramosetron", "alosetron"):
        assert other not in guidance


# (d) sertraline and (e) methadone on the CYP2B6 row

@pytest.mark.parametrize("dose", [0, 1, 2])
def test_cyp2b6_row_has_sertraline_and_methadone_lines(dose: int) -> None:
    entries = _profile({"rs3745274": dose})
    row = entries["CYP2B6"]
    assert "sertraline" in row["drugs"]
    assert SERTRALINE in row["guidance"]
    assert METHADONE in row["guidance"]
    assert OLD_METHADONE not in row["guidance"]
    others = {g: e for g, e in entries.items() if g != "CYP2B6"}
    assert SERTRALINE not in _all_text(others)
    assert METHADONE not in _all_text(others)


def test_cyp2b6_no_call_lists_sertraline() -> None:
    entries = _profile({})
    assert entries["CYP2B6"]["tier"] == "INCOMPLETE"
    assert entries["CYP2B6"]["drugs"] == "Efavirenz, methadone, sertraline"


def test_cyp2b6_poor_metabolizer_keeps_efavirenz_line_and_drops_qtc() -> None:
    row = _profile({"rs3745274": 2})["CYP2B6"]
    assert row["guidance"].startswith(
        "Increased CNS toxicity risk on standard efavirenz 600 mg (CPIC: consider 400 mg or alternative).")
    assert "QTc" not in row["guidance"]


def test_rendered_card_carries_new_lines_and_not_old_methadone_line() -> None:
    doses = dict(zip(TPMT_RS, (0, 0, 1)))
    doses.update({"rs116855232": 1, "rs3745274": 2, "rs3892097": 2})
    entries = interpret_pgx_profile(_rows(doses))
    card = render_pgx_medication_card("sample_a", {"run_date": "2026-12-12"}, entries)
    for line in (COMBINED, METOPROLOL, SERTRALINE, METHADONE):
        assert line in card
    assert OLD_METHADONE not in card
    assert "QTc" not in card
