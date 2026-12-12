"""F-01: CYP2D6 activity values follow CPIC's current allele functionality table (synthetic diplotypes only)."""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from lib.cyp2d6_cpic import CYP2D6_ALLELE_AV, CYP2D6_AV_LABEL, CYP2D6_AV_RETRIEVED, CYP2D6_AV_SOURCE  # noqa: E402
from lib.pgx import _cyp2d6_haplotype_av, interpret_cyp2d6_cyrius, render_pgx_medication_card  # noqa: E402

ADDED = {
    "*32": 0.25, "*52": 0.25, "*60": 0.0, "*81": 0.0, "*91": 0.25, "*96": 0.0,
    "*109": 0.25, "*119": 0.25, "*120": 0.0, "*124": 0.0, "*129": 0.0, "*132": 0.25,
}


@pytest.mark.parametrize("star", ["*9", "*41"])
def test_star9_and_star41_are_quarter_function(star: str) -> None:
    assert CYP2D6_ALLELE_AV[star] == 0.25
    assert _cyp2d6_haplotype_av(star) == 0.25
    assert _cyp2d6_haplotype_av(f"{star}x2") == 0.5


def test_star57_legacy_name_stays_no_function() -> None:
    assert CYP2D6_ALLELE_AV["*57"] == 0.0
    assert CYP2D6_ALLELE_AV["*57"] == CYP2D6_ALLELE_AV["*36"]


@pytest.mark.parametrize(("star", "value"), sorted(ADDED.items()))
def test_added_cyrius_alleles_present(star: str, value: float) -> None:
    assert CYP2D6_ALLELE_AV[star] == value
    call = interpret_cyp2d6_cyrius(f"*1/{star}", "PASS")
    assert call["activity_score"] == 1.0 + value
    assert "Indeterminate" not in call["phenotype"]


def test_uncurated_allele_still_indeterminate() -> None:
    # CPIC lists no activity value for an uncertain-function allele; it must not be scored
    call = interpret_cyp2d6_cyrius("*1/*22", "PASS")
    assert call["activity_score"] is None
    assert "Indeterminate" in call["phenotype"]


def test_card_text_names_cpic_allele_function_with_retrieval_date() -> None:
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", CYP2D6_AV_RETRIEVED)
    assert CYP2D6_AV_LABEL == f"CPIC allele function (retrieved {CYP2D6_AV_RETRIEVED})"
    assert "PharmCAT" in CYP2D6_AV_SOURCE
    im = interpret_cyp2d6_cyrius("*1/*4", "PASS")
    assert CYP2D6_AV_LABEL in im["guidance"]
    assert "CPIC 2019" not in im["guidance"]
    card = render_pgx_medication_card("sample_a", {"run_date": "2026-12-12"}, [im])
    assert CYP2D6_AV_LABEL in card
    assert "CPIC 2019" not in card


@pytest.mark.parametrize(
    ("diplotype", "score", "phenotype"),
    [
        ("*10/*41x2", 0.75, "Intermediate Metabolizer"),  # was AS 1.25, Normal
        ("*2x2/*41", 2.25, "Normal Metabolizer"),  # was AS 2.5, Ultrarapid
        ("*1/*32", 1.25, "Normal Metabolizer"),  # was Indeterminate (allele not in the table)
        ("*4/*9", 0.25, "Intermediate Metabolizer"),  # same phenotype, lower score (was 0.5)
    ],
)
def test_phenotype_under_new_values(diplotype: str, score: float, phenotype: str) -> None:
    call = interpret_cyp2d6_cyrius(diplotype, "PASS")
    assert call["activity_score"] == score
    assert phenotype in call["phenotype"]
