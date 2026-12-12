"""W-05: medication card section 1 names the genes that could not be fully called. Synthetic entries only."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.pgx import interpret_pgx_profile, render_pgx_medication_card  # noqa: E402

FIRST = "No actionable or moderate CPIC variants were found in the genes that could be fully called."
OLD = "No actionable or moderate CPIC Tier-1 variants identified"


def _entry(gene: str, tier: str) -> dict[str, Any]:
    return {"gene": gene, "tier": tier, "diplotype": "*1/*1", "phenotype": "Synthetic", "drugs": "Drug X", "guidance": "None"}


def _section1(md: str) -> str:
    return md.split("## 1. Key Actionable & Moderate Medication Alerts", 1)[1].split("## 2.", 1)[0]


def _card(entries: list[dict[str, Any]]) -> str:
    return render_pgx_medication_card("sample_a", {"run_date": "2000-01-01"}, entries)


def test_one_incomplete_gene_is_named() -> None:
    md = _card([_entry("GENEB", "INCOMPLETE"), _entry("GENEA", "NORMAL"), _entry("GENEC", "NORMAL")])
    assert f"_{FIRST} Not fully called: `GENEB` (see section 2)._" in _section1(md)
    assert OLD not in md
    # Section 2 is where the gene's status is shown.
    assert "## 2. CPIC guideline genes (plus BCHE, which has no CPIC guideline)" in md
    assert "| **INCOMPLETE** | **GENEB** |" in md.split("## 2.", 1)[1]


def test_partial_and_incomplete_listed_in_card_order() -> None:
    entries = [_entry("GENEZ", "PARTIAL"), _entry("GENEB", "INCOMPLETE"), _entry("GENEA", "INCOMPLETE"), _entry("GENEN", "NORMAL")]
    md = _card(entries)
    assert "Not fully called: `GENEZ`, `GENEB`, `GENEA` (see section 2)._" in _section1(md)
    assert "GENEN" not in _section1(md)


def test_all_normal_gives_first_sentence_only() -> None:
    md = _card([_entry("GENEA", "NORMAL"), _entry("GENEB", "NORMAL")])
    assert f"_{FIRST}_" in _section1(md)
    assert "Not fully called" not in md


def test_actionable_row_unchanged() -> None:
    entries = [
        {"gene": "GENEA", "tier": "ACTIONABLE", "diplotype": "*2/*2", "phenotype": "Poor Metabolizer",
         "drugs": "Drug X", "guidance": "Avoid drug X."},
        _entry("GENEB", "INCOMPLETE"),
    ]
    sec1 = _section1(_card(entries))
    assert "- **[ACTIONABLE] `GENEA` — Poor Metabolizer (`*2/*2`):** *Drug X* — Avoid drug X." in sec1
    assert FIRST not in sec1
    assert "Not fully called" not in sec1


def test_no_markers_names_every_gene() -> None:
    entries = interpret_pgx_profile([])
    assert entries and all(e["tier"] == "INCOMPLETE" for e in entries)
    sec1 = _section1(_card(entries))
    assert "Not fully called: " + ", ".join(f"`{e['gene']}`" for e in entries) + " (see section 2)._" in sec1
