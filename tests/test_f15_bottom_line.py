"""A "Bottom line" block opens the carrier report, the deep dive and the Step 10 report (F-15, D-16).

Synthetic only: counts and caller results are made up; no sample data is read.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.report_md import bottom_line, count_phrase, sections_ref  # noqa: E402


def _load(filename: str, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, SCRIPT_DIR / filename)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step5 = _load("05_annotate_candidates.py", "step5_f15_under_test")
step7 = _load("07_deep_analysis.py", "step7_f15_under_test")
step10 = _load("10_bam_blind_spots.py", "step10_f15_under_test")

VERSIONS: dict[str, Any] = {
    "pipeline_commit": "abc1234",
    "tools": {},
    "conda": {},
    "reference": {},
}


# ------------------------------------------------------------------------------------------------ helpers

def test_helpers() -> None:
    assert count_phrase(0, "area", "areas") == "0 areas"
    assert count_phrase(1, "area", "areas") == "1 area"
    assert count_phrase(2, "area", "areas") == "2 areas"
    assert sections_ref(["8"]) == "(section 8)"
    assert sections_ref(["1", "3", "1"]) == "(sections 1, 3)"
    assert bottom_line(["a", "b"]) == ["**Bottom line:** a; b.", ""]


# ------------------------------------------------------------------------------------------- carrier report

def test_carrier_bottom_line_text() -> None:
    (line, blank) = step5.carrier_bottom_line(2, 0, 3)
    assert blank == ""
    assert line == (
        "**Bottom line:** 2 findings to discuss with a clinician (section 2); "
        "0 homozygous, hemizygous or possible compound-het results (section 3); "
        "3 carrier results (section 4); 9 areas not fully checked (section 8)."
    )


def test_carrier_bottom_line_singular_and_lof_gap() -> None:
    line = step5.carrier_bottom_line(1, 1, 1, lof_status="not_assessed")[0]
    assert "1 finding to discuss with a clinician (section 2)" in line
    assert "1 homozygous, hemizygous or possible compound-het result (section 3)" in line
    assert "1 carrier result (section 4)" in line
    # A 2b scan VEP could not finish is one more area not fully checked
    assert "10 areas not fully checked (sections 8, 2b)" in line
    assert "10 areas" in step5.carrier_bottom_line(0, 0, 0, lof_status="partial")[0]


def test_section8_list_is_what_the_count_counts() -> None:
    text = step5.blind_spot_areas_text()
    assert text == (
        "**SMN1/SMN2**, **FMR1**, **HBA1/HBA2**, **CYP21A2**, **GBA1**, **PMS2**, **PKD1**, **CYP2D6**, and "
        "**Repeat Expansions** (*HTT*, *DMPK*, *FXN*, *C9orf72*, *ATXN* genes)"
    )
    assert text.count("**") // 2 == len(step5.BLIND_SPOT_AREAS) == 9


def test_carrier_report_opens_with_bottom_line() -> None:
    """In Step 5's report the bottom line sits under the disclaimer, above section 1."""
    src = (SCRIPT_DIR / "05_annotate_candidates.py").read_text(encoding="utf-8")
    body = src.split("md = [", 1)[1]
    assert body.index("Disclaimer") < body.index("*carrier_bottom_line(") < body.index('"## 1. Run Summary"')


# ------------------------------------------------------------------------------------------------ deep dive

def test_deep_dive_bottom_line_text() -> None:
    line = step7.deep_dive_bottom_line(1, 4, 0, 12)[0]
    assert line == (
        "**Bottom line:** 1 coding-exon CNV/SV overlap in clinical genes (section 1); "
        "4 genes not fully checked (section 2); 0 ClinVar drug-response hits (section 4); "
        "12 ClinVar risk-factor or protective hits (section 5)."
    )
    assert "1 gene not fully checked" in step7.deep_dive_bottom_line(0, 1, 1, 1)[0]
    assert "1 ClinVar drug-response hit (section 4)" in step7.deep_dive_bottom_line(0, 1, 1, 1)[0]


def test_deep_dive_opens_with_bottom_line() -> None:
    src = (SCRIPT_DIR / "07_deep_analysis.py").read_text(encoding="utf-8")
    body = src.split("md = [", 1)[1]
    assert body.index("**Run Date:**") < body.index("*deep_dive_bottom_line(") < body.index("## 1. Coding-Exon")


# ---------------------------------------------------------------------------------------------- Step 10

OK = {"status": "OK"}


def _eh(n_flagged: int, n_no_call: int = 0) -> dict[str, Any]:
    return {"status": "OK", "n_flagged": n_flagged, "n_no_call": n_no_call}


def test_step10_bottom_line_all_ok() -> None:
    line = step10.step10_bottom_line(_eh(1), OK, OK, OK, OK)[0]
    assert line == "**Bottom line:** 1 repeat locus outside the normal range (section 3); 0 areas not fully checked."


def test_step10_bottom_line_counts_unavailable_sections_and_no_calls() -> None:
    line = step10.step10_bottom_line(_eh(0, n_no_call=2), {"status": "ERROR"}, OK, None, {"status": "LOW_DEPTH"})[0]
    assert line == (
        "**Bottom line:** 0 repeat loci outside the normal range (section 3); "
        "5 areas not fully checked (sections 1, 3, 6, 8)."
    )


def test_step10_bottom_line_without_expansionhunter() -> None:
    line = step10.step10_bottom_line({"status": "TOOL_NOT_FOUND"}, OK, OK, OK, OK)[0]
    assert line == "**Bottom line:** 1 area not fully checked (section 3)."


def test_step10_report_opens_with_bottom_line(tmp_path: Path) -> None:
    md = step10.render_bam_report(
        "sample_a", tmp_path / "x.bam",
        {"status": "TOOL_NOT_FOUND", "error": "synthetic"}, {"status": "ERROR"}, {"status": "MISSING_INDEX"},
        [], [], {"status": "ERROR"}, versions=VERSIONS,
    )
    assert md.index("Clinical Disclaimer") < md.index("**Bottom line:** 5 areas not fully checked (sections 1, 2, 3, 6, 8).")
    assert md.index("**Bottom line:**") < md.index("## 1. Spinal")
