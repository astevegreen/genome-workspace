"""W-14: the medication card dates its BAM-derived rows and names withheld BAM results.

Synthetic data only: sample_a, reference markers everywhere, a made-up Step 10 payload (bam_blind_spots.json shape)
from an old BAM run. No caller, BAM or report is read.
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
    BAM_WITHHELD_IDENTITY_QC,
    bam_run_date_of,
    interpret_pgx_profile,
    render_pgx_medication_card,
)

_spec = importlib.util.spec_from_file_location("step11_w14_under_test", SCRIPT_DIR / "11_pharmcat_crosscheck.py")
assert _spec and _spec.loader
step11 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(step11)

LABEL = "sample_a"
TODAY = "2000-06-30"  # the card's Generated date (this run)
OLD = "2000-01-02"  # the BAM run the stored results come from
RSIDS = (
    "rs4244285", "rs4986893", "rs28399504", "rs12248560", "rs4149056", "rs1799853", "rs1057910", "rs9923231",
    "rs2108622", "rs3918290", "rs55886062", "rs67376798", "rs75017182", "rs1800462", "rs1800460", "rs1142345",
    "rs116855232", "rs776746", "rs3745274", "rs4148323", "rs1803274", "rs1799807", "rs3892097",
)
WITHHELD = f"withheld: {BAM_WITHHELD_IDENTITY_QC}"


def _markers() -> list[dict[str, Any]]:
    return [{"rsid": rs, "status": "REF_CONFIRMED", "gt": "0/0 (REF)", "ab": None, "dp": 30} for rs in RSIDS]


def _payload(**changes: Any) -> dict[str, Any]:
    """A Step 10 payload re-rendered offline today from an earlier BAM run."""
    p: dict[str, Any] = {
        "sample": LABEL,
        "run_date": TODAY,
        "bam_run_date": OLD,
        "rerendered_from_cache": True,
        "cyrius_cyp2d6": {"status": "OK", "genotype": "*1/*2", "filter": "PASS"},
        "hla_t1k": {"status": "OK", "genotypes": {"HLA-A": ["HLA-A*02:01", "HLA-A*03:01"], "HLA-B": ["HLA-B*07:02"]},
                    "qualities": {}},
        "ugt1a1_ta_repeat": {"status": "OK", "alleles": [6, 7], "spanning_fragments": 20, "counts": {6: 11, 7: 9}},
    }
    p.update(changes)
    return p


def _entries(payload: dict[str, Any] | None, medium: bool = False) -> list[dict[str, Any]]:
    """What Step 7 builds from the stored payload, once it passes the BAM run's date."""
    p = payload or {}
    return interpret_pgx_profile(
        _markers(), cyrius_cyp2d6=p.get("cyrius_cyp2d6"), sex="F", hla=p.get("hla_t1k"),
        ugt1a1_ta=p.get("ugt1a1_ta_repeat"), bam_run_date=bam_run_date_of(p), bam_medium_confidence=medium,
    )


def _card(entries: list[dict[str, Any]], **kwargs: Any) -> str:
    return render_pgx_medication_card(LABEL, {"run_date": TODAY}, entries, **kwargs)


def _table(md: str) -> dict[str, list[str]]:
    """{gene: cells} from the section 2 table."""
    table = md.split("## 2. CPIC guideline genes (plus BCHE, which has no CPIC guideline)", 1)[1].split("## 3.", 1)[0]
    rows = {}
    for line in table.splitlines():
        if line.startswith("| **"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            rows[cells[1].strip("*")] = cells
    return rows


# --------------------------------------------------------------------------- the BAM run's date


def test_bam_run_date_prefers_bam_run_date_then_run_date() -> None:
    assert bam_run_date_of(_payload()) == OLD
    assert bam_run_date_of({"run_date": OLD}) == OLD  # a payload from before bam_run_date existed
    assert bam_run_date_of({"run_date": "not a date"}) is None
    assert bam_run_date_of(None) is None and bam_run_date_of({}) is None


def test_old_payload_dates_every_bam_row_and_keeps_the_generated_line() -> None:
    entries = _entries(_payload())
    md = _card(entries)
    rows = _table(md)
    assert f"**Generated:** {TODAY} |" in md
    assert rows["CYP2D6"][2] == f"`*1/*2 (BAM Cyrius, from the {OLD} BAM run)`"
    assert rows["HLA-A"][2] == f"`A*02:01/A*03:01 (BAM T1K, from the {OLD} BAM run)`"
    assert rows["HLA-B"][2].endswith(f"(BAM T1K, from the {OLD} BAM run)`")
    assert rows["UGT1A1"][2] == f"`*1/*28 (BAM TA-repeat count, from the {OLD} BAM run)`"
    # Rows from the VCF carry no BAM date
    assert all("BAM run" not in cells[2] for g, cells in rows.items() if g not in ("CYP2D6", "HLA-A", "HLA-B", "UGT1A1"))
    # Table shape unchanged: six cells per row
    assert {len(cells) for cells in rows.values()} == {6}
    # The stored diplotype is unchanged, so the annual snapshot does not see a change
    by_gene = {e["gene"]: e for e in entries}
    assert by_gene["CYP2D6"]["diplotype"] == "*1/*2 (BAM Cyrius)" and by_gene["CYP2D6"]["bam_run_date"] == OLD
    assert "medium" not in md


def test_section1_alert_is_dated_too() -> None:
    # UGT1A1 *1/*28 is a MODERATE row, so it is listed in section 1
    md = _card(_entries(_payload()))
    section1 = md.split("## 1.", 1)[1].split("## 2.", 1)[0]
    assert f"(`*1/*28 (BAM TA-repeat count, from the {OLD} BAM run)`)" in section1


def test_bam_no_calls_are_dated_in_their_notes() -> None:
    payload = _payload(
        cyrius_cyp2d6={"status": "OK", "genotype": "None", "filter": "No_call", "total_cn_raw": 2.1},
        hla_t1k={"status": "OK", "genotypes": {}, "qualities": {}},
        ugt1a1_ta_repeat={"status": "LOW_DEPTH", "alleles": None, "spanning_fragments": 3, "counts": {6: 3}},
    )
    entries = {e["gene"]: e for e in _entries(payload)}
    assert (f"(BAM Cyrius returned no-call, Total_CN_raw=2.1, from the {OLD} BAM run; confirm CNVs/hybrids clinically)"
            in entries["CYP2D6"]["guidance"])
    assert entries["UGT1A1"]["guidance"].endswith(f"over 3 read pairs, from the {OLD} BAM run.")
    rows = _table(_card(list(entries.values())))
    assert rows["HLA-A"][2] == f"`No confident call (BAM T1K, from the {OLD} BAM run)`"


def test_swapped_alignment_target_is_medium_confidence_not_withheld() -> None:
    md = _card(_entries(_payload(), medium=True))
    rows = _table(md)
    assert rows["CYP2D6"][2] == f"`*1/*2 (BAM Cyrius, from the {OLD} BAM run, medium confidence)`"
    assert rows["HLA-A"][2] == f"`A*02:01/A*03:01 (BAM T1K, from the {OLD} BAM run, medium confidence)`"
    assert rows["CYP2D6"][0] == "**NORMAL**"  # the call is still used
    assert "withheld" not in md


# --------------------------------------------------------------------------- withheld results


def test_withheld_results_are_named() -> None:
    # Identity QC failed: Step 7 gets no payload, and says why
    entries = _entries(None)
    before = [dict(e) for e in entries]
    md = _card(entries, bam_withheld=BAM_WITHHELD_IDENTITY_QC)
    rows = _table(md)
    assert rows["HLA-A"][2] == f"`{WITHHELD}`" and rows["HLA-B"][2] == f"`{WITHHELD}`"
    assert rows["HLA-A"][0] == "**INCOMPLETE**"
    assert f"BAM Cyrius call {WITHHELD}." in rows["CYP2D6"][5]
    assert f"BAM TA-repeat count {WITHHELD}." in rows["UGT1A1"][5]
    assert "BAM run" not in md
    assert entries == before  # rendering does not change the entries the TSV is written from


def test_withheld_hla_is_listed_as_not_fully_called_in_section1() -> None:
    # CYP3A5 *3/*3 (the only reference-marker ACTIONABLE row is *1/*1), so no actionable or moderate rows
    markers = [m if m["rsid"] != "rs776746" else {**m, "status": "VARIANT", "gt": "1/1"} for m in _markers()]
    md = _card(interpret_pgx_profile(markers, sex="F"), bam_withheld=BAM_WITHHELD_IDENTITY_QC)
    section1 = md.split("## 1.", 1)[1].split("## 2.", 1)[0]
    assert "Not fully called:" in section1 and "`HLA-A`" in section1 and "`HLA-B`" in section1


def test_withheld_hla_limitation_names_the_qc_not_the_install() -> None:
    # Identity QC failed: installing T1K would not help, so section 3 says why HLA is missing instead
    md = _card(_entries(None), bam_withheld=BAM_WITHHELD_IDENTITY_QC)
    hla_line = next(ln for ln in md.splitlines() if ln.startswith("- ***HLA-A* / *HLA-B*"))
    assert "BAM results withheld: sample identity QC failed" in hla_line
    assert "clinical HLA testing" in hla_line
    assert "setup_bam_tools.sh" not in hla_line
    # with no BAM results at all, the install hint stays
    plain_line = next(ln for ln in _card(_entries(None)).splitlines() if ln.startswith("- ***HLA-A* / *HLA-B*"))
    assert "setup_bam_tools.sh" in plain_line and "withheld" not in plain_line


def test_withheld_rows_get_the_pharmcat_column() -> None:
    md = _card(_entries(None), pharmcat={"CYP2C19": "agrees"}, bam_withheld=BAM_WITHHELD_IDENTITY_QC)
    rows = _table(md)
    assert rows["HLA-A"][-1] == "not called" and len(rows["HLA-A"]) == 7


# --------------------------------------------------------------------------- no BAM payload


def test_no_bam_payload_leaves_the_card_as_today() -> None:
    plain = render_pgx_medication_card(LABEL, {"run_date": TODAY}, interpret_pgx_profile(_markers(), sex="F"))
    assert _card(_entries(None)) == plain
    assert f"**Generated:** {TODAY} |" in plain
    assert "BAM run" not in plain and "withheld" not in plain and "medium confidence" not in plain


def test_card_no_longer_mentions_aldy() -> None:
    for md in (_card(_entries(None)), _card(_entries(_payload())), _card(_entries(None), bam_withheld="x")):
        assert "Aldy" not in md
    # The VCF-only CYP2D6 *4 carrier row named Aldy in its guidance
    markers = [m if m["rsid"] != "rs3892097" else {**m, "status": "VARIANT", "gt": "0/1"} for m in _markers()]
    cyp2d6 = {e["gene"]: e for e in interpret_pgx_profile(markers)}["CYP2D6"]
    assert "Aldy" not in cyp2d6["guidance"] and "via BAM Cyrius or clinical PGx" in cyp2d6["guidance"]


# --------------------------------------------------------------------------- Step 11 re-render


def test_step11_refresh_keeps_the_dates(tmp_path: Path) -> None:
    entries = _entries(_payload(), medium=True)
    original = _card(entries)
    (tmp_path / "pgx_medication_card.md").write_text(original, encoding="utf-8")
    pd.DataFrame(entries).to_csv(tmp_path / "pgx_medication_card.tsv", sep="\t", index=False)
    assert step11.refresh_card(LABEL, tmp_path, None)
    assert (tmp_path / "pgx_medication_card.md").read_text(encoding="utf-8") == original
