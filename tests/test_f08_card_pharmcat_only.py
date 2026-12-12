"""F-08 (D-9): the medication card's section 1b (genes only PharmCAT calls), status legend and section 2 header.

Synthetic data only: sample_a, made-up card rows and made-up PharmCAT phenotypes. PharmCAT itself never runs.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.pgx import (  # noqa: E402
    CARD_GENES_HEADING,
    CARD_STATUS_LEGEND,
    MALIGNANT_HYPERTHERMIA_NOTE,
    PHARMCAT_ONLY_GENES,
    render_pgx_medication_card,
)
from lib.pharmcat import compare_card_with_pharmcat, pharmcat_only_phenotypes  # noqa: E402

_spec = importlib.util.spec_from_file_location("step11_f08_under_test", SCRIPT_DIR / "11_pharmcat_crosscheck.py")
assert _spec and _spec.loader
step11 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(step11)

LABEL = "sample_a"
RUN_DATE = "2000-01-02"
MH = "Linked to malignant hyperthermia under some anaesthetics: if PharmCAT reports a variant, tell your anaesthetist."
LEGEND = (
    "ACTIONABLE: CPIC advises changing the drug or dose. MODERATE: caution or monitoring. "
    "PARTIAL: only some of the gene's variants could be checked. INCOMPLETE: not called. NORMAL: standard prescribing."
)


def _entries() -> list[dict[str, Any]]:
    return [
        {"gene": "GENEA", "tier": "NORMAL", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "drugs": "Drug X",
         "guidance": "Standard dosing."},
        {"gene": "BCHE", "tier": "NORMAL", "diplotype": "Ref", "phenotype": "Normal Activity", "drugs": "Drug Y",
         "guidance": "Standard dosing."},
    ]


def _card(**kw: Any) -> str:
    return render_pgx_medication_card(LABEL, {"run_date": RUN_DATE}, _entries(), **kw)


def _section_1b(md: str) -> dict[str, list[str]]:
    """{gene: [phenotype, note]} from section 1b."""
    part = md.split("## 1b. Genes only PharmCAT calls", 1)[1].split("## 2.", 1)[0]
    rows = {}
    for line in part.splitlines():
        if line.startswith("| **"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            rows[cells[0].strip("*")] = cells[1:]
    return rows


# --------------------------------------------------------------------------- approved wording (D-9)


def test_approved_wording_is_verbatim() -> None:
    assert CARD_GENES_HEADING == "CPIC guideline genes (plus BCHE, which has no CPIC guideline)"
    assert CARD_STATUS_LEGEND == LEGEND
    assert MALIGNANT_HYPERTHERMIA_NOTE == MH
    assert PHARMCAT_ONLY_GENES == ("ABCG2", "CACNA1S", "CFTR", "CYP3A4", "IFNL3", "NAT2", "RYR1")


def test_header_and_legend_replace_tier1() -> None:
    md = _card()
    assert "Tier-1" not in md
    assert "## 2. CPIC guideline genes (plus BCHE, which has no CPIC guideline)\n" in md
    section2 = md.split("## 2.", 1)[1].split("## 3.", 1)[0]
    assert f"_Status: {LEGEND}_" in section2
    # the legend sits above the table, which keeps its rows
    assert section2.index(LEGEND) < section2.index("| Status | Gene |")
    assert "| **NORMAL** | **BCHE** |" in section2


# --------------------------------------------------------------------------- section 1b


def test_section_1b_before_pharmcat_has_run() -> None:
    md = _card()
    assert md.index("## 1. ") < md.index("## 1b. Genes only PharmCAT calls") < md.index("## 2. ")
    rows = _section_1b(md)
    assert list(rows) == list(PHARMCAT_ONLY_GENES)
    assert all(cells[0] == "PharmCAT not run" for cells in rows.values())
    assert rows["RYR1"][1] == MH and rows["CACNA1S"][1] == MH
    assert "Hydralazine, isoniazid" in rows["NAT2"][1] and "`pharmcat/`" in rows["NAT2"][1]
    assert all(rows[g][1] == "" for g in ("ABCG2", "CFTR", "CYP3A4", "IFNL3"))
    # the section 1b genes are not card rows: section 2 and section 1's alerts do not list them
    section2 = md.split("## 2.", 1)[1]
    assert not any(f"**{g}**" in section2 for g in PHARMCAT_ONLY_GENES)


def test_section_1b_shows_pharmcats_phenotype() -> None:
    md = _card(pharmcat={"GENEA": "agrees"}, pharmcat_only={"RYR1": "Synthetic Susceptibility", "NAT2": "Pheno|X",
                                                             "CFTR": ""})
    rows = _section_1b(md)
    assert rows["RYR1"] == ["Synthetic Susceptibility", MH]
    assert rows["NAT2"][0] == "Pheno/X"  # a pipe would break the table
    assert rows["CFTR"][0] == "not called"  # PharmCAT ran but gave no phenotype
    assert rows["ABCG2"][0] == "not called"  # PharmCAT ran without reporting the gene
    assert rows["CACNA1S"][1] == MH


def test_pharmcat_only_phenotypes_from_cross_check_rows() -> None:
    card_rows = [{"gene": "GENEA", "tier": "NORMAL", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer"}]
    pc_rows = {
        "GENEA": {"Gene": "GENEA", "Source Diplotype": "*1/*1", "Phenotype": "Normal Metabolizer"},
        "RYR1": {"Gene": "RYR1", "Source Diplotype": "Reference/Reference", "Phenotype": "Synthetic Susceptibility"},
        "NAT2": {"Gene": "NAT2", "Source Diplotype": "", "Phenotype": "No Result"},
        "GENEZ": {"Gene": "GENEZ", "Source Diplotype": "*1/*1", "Phenotype": "Synthetic"},
    }
    rows = compare_card_with_pharmcat(card_rows, pc_rows, {})
    assert pharmcat_only_phenotypes(rows) == {"RYR1": "Synthetic Susceptibility", "NAT2": ""}
    # rows without the PharmCAT columns (as other callers build them) are read safely
    assert pharmcat_only_phenotypes([{"gene": "CFTR", "status": "PHARMCAT_ONLY"}]) == {"CFTR": ""}


# --------------------------------------------------------------------------- Step 11 re-render


def test_step11_refresh_fills_section_1b_and_none_restores_step7(tmp_path: Path) -> None:
    entries = _entries()
    original = render_pgx_medication_card(LABEL, {"run_date": RUN_DATE}, entries)  # what Step 7 writes
    (tmp_path / "pgx_medication_card.md").write_text(original, encoding="utf-8")
    pd.DataFrame(entries).to_csv(tmp_path / "pgx_medication_card.tsv", sep="\t", index=False)
    rows = [
        {"gene": "GENEA", "status": "AGREE", "pharmcat_phenotype": "Normal Metabolizer"},
        {"gene": "CYP3A4", "status": "PHARMCAT_ONLY", "pharmcat_phenotype": "Synthetic Metabolizer"},
    ]

    assert step11.refresh_card(LABEL, tmp_path, rows)
    refreshed = (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8")
    one_b = _section_1b(refreshed)
    assert one_b["CYP3A4"][0] == "Synthetic Metabolizer"
    assert one_b["RYR1"] == ["not called", MH]
    assert "PharmCAT not run" not in refreshed

    # PharmCAT failed (rows=None): back to Step 7's card byte for byte
    assert step11.refresh_card(LABEL, tmp_path, None)
    assert (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8") == original
