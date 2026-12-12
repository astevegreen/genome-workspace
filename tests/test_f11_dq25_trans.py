"""F-11 (D-12): DQA1*05 with any DQB1*02 counts as DQ2.5, marked as possibly in trans. Synthetic alleles only."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.hla_traits import DQ25_TRANS, interpret_celiac_hla  # noqa: E402

TRANS_RESULT = "Carries DQ2.5 (possibly in trans: the two chains on different chromosomes form the same molecule)"


def _celiac(calls: dict[str, list[str]], dropped: dict[str, list[str]] | None = None) -> dict[str, Any]:
    return interpret_celiac_hla({"status": "OK", "genotypes": calls, "qualities": {}, "dropped": dropped or {}})


def test_trans_label_is_the_approved_text() -> None:
    assert "Carries " + DQ25_TRANS == TRANS_RESULT


def test_dr5_dr7_reads_dq25_in_trans_alongside_dq22() -> None:
    # DQA1*05 on one chromosome, DQB1*02:02 (with DQA1*02:01) on the other: previously DQ2.2 only
    c = _celiac({"HLA-DQA1": ["DQA1*05:05", "DQA1*02:01"], "HLA-DQB1": ["DQB1*03:01", "DQB1*02:02"]})
    assert c["tier"] == "PRESENT"
    assert c["result"] == TRANS_RESULT + ", DQ2.2"


def test_dqa1_05_with_dqb1_02_02_alone_is_dq25_in_trans_not_half_dq2() -> None:
    c = _celiac({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:02", "DQB1*06:02"]})
    assert c["tier"] == "PRESENT"
    assert c["result"] == TRANS_RESULT


def test_classic_dq25_keeps_its_wording() -> None:
    c = _celiac({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:01", "DQB1*06:02"]})
    assert c["result"] == "Carries DQ2.5"
    both = _celiac({"HLA-DQA1": ["DQA1*05:01", "DQA1*02:01"], "HLA-DQB1": ["DQB1*02:01", "DQB1*02:02"]})
    assert both["result"] == "Carries DQ2.5, DQ2.2 (two DQB1*02 copies)"


def test_other_calls_unchanged() -> None:
    dq22 = _celiac({"HLA-DQA1": ["DQA1*02:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:02", "DQB1*06:02"]})
    assert dq22["result"] == "Carries DQ2.2"
    alpha = _celiac({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*06:02", "DQB1*03:01"]})
    assert alpha["result"] == "Half of DQ2 only: DQA1*05 (DQ2.5 alpha chain)"
    dq8 = _celiac({"HLA-DQA1": ["DQA1*03:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*03:02", "DQB1*06:02"]})
    assert dq8["result"] == "Carries DQ8"
    # A null DQB1*02 allele is not a beta chain, so it cannot form DQ2.5 in trans
    null = _celiac({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:02N", "DQB1*06:02"]})
    assert null["result"] == "Half of DQ2 only: DQA1*05 (DQ2.5 alpha chain)"


def test_tied_dqb1_02_gives_a_possible_dq25_in_trans() -> None:
    c = _celiac({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*06:02,DQB1*02:02", "DQB1*06:03"]})
    assert c["tier"] == "PRESENT"
    assert c["result"] == f"Carries possible {DQ25_TRANS} (tied call)"


def test_one_dq25_label_when_a_tie_would_add_the_other_form() -> None:
    # Confirmed DQB1*02:02 gives DQ2.5 in trans; a tied DQB1*02:01 must not add a second DQ2.5 label
    c = _celiac({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:02", "DQB1*06:02,DQB1*02:01"]})
    assert c["result"] == TRANS_RESULT


def test_dq25_in_trans_call_stands_with_a_dropped_dqb1() -> None:
    # The unknown DQB1 cannot raise the tier above PRESENT, so the call stands
    c = _celiac({"HLA-DQA1": ["DQA1*05:01", "DQA1*01:02"], "HLA-DQB1": ["DQB1*02:02"]}, {"HLA-DQB1": ["DQB1*06:02"]})
    assert c["tier"] == "PRESENT"
    assert c["result"] == TRANS_RESULT
