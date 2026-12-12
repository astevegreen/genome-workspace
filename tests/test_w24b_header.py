"""W-24b: the Step 10 report opens with the versions and identity header (synthetic data; fake versions, no tool runs)."""

from __future__ import annotations

import datetime
import importlib.util
import sys
from pathlib import Path
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

FAKE_VERSIONS: dict[str, Any] = {
    "pipeline_commit": "abc1234",
    "tools": {"bcftools": "1.99", "samtools": "1.98", "ExpansionHunter": "v9.9.9"},
    "conda": {"t1k": "1.0.9"},
    "reference": {"clinvar_date": "2099-01-01", "gencc_date": "2099-01-02", "gencode_release": "99"},
    "hla_database": "IPD-IMGT/HLA 9.99.0",
    "pgs_files": {},
}
TITLE = "BAM-Based Blind-Spot & Read-Level Verification Report — Sample_A"


@pytest.fixture()
def step10():
    spec = importlib.util.spec_from_file_location("step10_w24b_mod", SCRIPT_DIR / "10_bam_blind_spots.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _render(step10, qc: dict[str, Any] | None, rerender: dict[str, Any] | None = None) -> str:
    not_run = {"status": "NOT_RUN", "error": "synthetic"}
    return step10.render_bam_report(
        "sample_a", Path("synthetic.bam"), not_run, not_run, not_run, [], [], None, None, qc,
        rerender=rerender, versions=FAKE_VERSIONS,
    )


def _qc(status: str = "PASS", vcf_sex: str = "MATCH") -> dict[str, Any]:
    return {"status": status, "summary": "synthetic summary", "sex_check": {"vcf": {"status": vcf_sex}}}


def test_header_sits_under_the_title(step10):
    lines = [ln.rstrip() for ln in _render(step10, _qc()).splitlines()]
    today = datetime.date.today().isoformat()
    assert lines[0] == f"# {TITLE}"
    assert lines[1] == ""
    assert lines[2] == "**Sample:** sample_a"
    assert lines[3] == f"**Run date:** {today} | **Pipeline commit:** abc1234"
    assert lines[4].startswith("**Tools:** bcftools 1.99 | samtools 1.98")
    assert "T1K 1.0.9" in lines[4] and "ExpansionHunter v9.9.9" in lines[4]
    assert lines[5].startswith("**Data:** ClinVar 2099-01-01 | GenCC 2099-01-02 | GENCODE 99")
    assert lines[6] == ("**Identity check:** Sample identity QC: **PASS** — synthetic summary "
                        "(details: `sample_identity_qc.md`)")
    # The existing run line follows, with the same date as the header
    assert f"**Run Date:** {today} | **Alignment:** `synthetic.bam`" in lines[8]


@pytest.mark.parametrize("qc", [_qc(), _qc("FAIL", "MATCH"), None])
def test_identity_shown_once(step10, qc):
    md = _render(step10, qc)
    assert md.count("Sample identity QC:") == 1
    assert md.count("sample_identity_qc.md") == 1


def test_rerender_keeps_header_and_note(step10):
    md = _render(step10, _qc(), rerender={"bam_run_date": "2099-03-04", "stored": []})
    lines = [ln.rstrip() for ln in md.splitlines()]
    assert lines[0] == f"# {TITLE}" and lines[2] == "**Sample:** sample_a"
    assert "results from the 2099-03-04 BAM run" in md
    assert md.count("Sample identity QC:") == 1


def test_prefix_on_vcf_sex_mismatch(step10):
    md = _render(step10, _qc("FAIL", "MISMATCH"))
    assert md.splitlines()[0] == f"# IDENTITY CHECK FAILED - {TITLE}"


@pytest.mark.parametrize("qc", [
    None,
    {},
    _qc("PASS", "MATCH"),
    _qc("FAIL", "MATCH"),          # a failed BAM-vs-VCF match alone does not prefix the title
    _qc("WARN", "NOT_CHECKED"),
    _qc("FAIL", "UNKNOWN"),
    {"status": "FAIL", "sex_check": {"bam": {"status": "MISMATCH"}}},  # BAM sex mismatch only
    {"status": "FAIL", "sex_check": None},
])
def test_no_prefix_otherwise(step10, qc):
    first = _render(step10, qc).splitlines()[0]
    assert first == f"# {TITLE}"
    assert "IDENTITY CHECK FAILED" not in _render(step10, qc)
