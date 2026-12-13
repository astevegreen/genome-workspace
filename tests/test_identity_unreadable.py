"""W-2a: an identity QC file that exists but cannot be read reads FAIL in every report, not "not run".
Synthetic data only."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.identity import (  # noqa: E402
    bam_results_usable, bam_verified, identity_line, identity_title_prefix, load_identity_qc,
)
from test_step_scripts import _qc, _run, _touch, s3, step3  # noqa: E402,F401

QC = "sample_identity_qc.json"
UNREADABLE_LINE = ("Sample identity QC: **FAIL** — the identity QC file could not be read; "
                   "BAM-derived results are withheld.")


def test_missing_file_reads_not_run_and_stays_usable(tmp_path):
    assert load_identity_qc(tmp_path) is None
    assert identity_line(load_identity_qc(tmp_path)) == "Sample identity QC: not run."
    assert bam_results_usable(tmp_path) is True


@pytest.mark.parametrize("text", ["{not json", "", "[1, 2]", "null", '"text"'])
def test_unreadable_file_reads_fail(tmp_path, text):
    (tmp_path / QC).write_text(text, encoding="utf-8")
    qc = load_identity_qc(tmp_path)
    assert qc is not None and qc["status"] == "FAIL" and qc["unreadable"] is True
    assert identity_line(qc) == UNREADABLE_LINE
    assert bam_results_usable(tmp_path) is False
    assert identity_title_prefix(qc) == ""  # the title prefix stays keyed on a sex-check mismatch only


def test_undecodable_bytes_read_fail(tmp_path):
    (tmp_path / QC).write_bytes(b"\xff\xfe\x00bad")
    assert load_identity_qc(tmp_path)["status"] == "FAIL"
    assert bam_results_usable(tmp_path) is False


def test_readable_results_are_unchanged(tmp_path):
    (tmp_path / QC).write_text(json.dumps({"status": "FAIL", "summary": "s"}), encoding="utf-8")
    assert bam_results_usable(tmp_path) is False
    (tmp_path / QC).write_text(json.dumps({"status": "PASS", "summary": "s"}), encoding="utf-8")
    assert bam_results_usable(tmp_path) is True


def test_bam_verified_refuses_an_unreadable_file(tmp_path):
    (tmp_path / QC).write_text("{not json", encoding="utf-8")
    ok, why = bam_verified(tmp_path, tmp_path / "x.bam")
    assert ok is False and "failed" in why


def test_step3_does_not_carry_over_from_the_synthetic_record(s3, monkeypatch, tmp_path):
    bam = _touch(tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam")
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    assert _qc(s3)["bam_check"]["status"] == "MATCH"
    (s3["rep"] / QC).write_text("{not json", encoding="utf-8")
    bam.unlink()
    monkeypatch.setattr(step3, "find_alignment", lambda label: bam)
    _run(monkeypatch, step3, "--sample", "sampleA")
    bam_check = _qc(s3)["bam_check"]
    assert bam_check["status"] == "NOT_CHECKED"
    assert "carried_over" not in bam_check
