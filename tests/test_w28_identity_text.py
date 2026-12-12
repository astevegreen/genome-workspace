"""W-28: identity report Method line, carried-over BAM sex check, Cyrius filter-failure wording. Synthetic data only."""

from __future__ import annotations

import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.identity import render_identity_report  # noqa: E402
from test_pgx_hla_audit import _profile, HET  # noqa: E402
from test_step_scripts import _qc, _run, _samples_tsv, _touch, s3, step3  # noqa: E402,F401


def test_method_line_only_when_the_bam_was_compared():
    base = {"status": "PASS", "summary": "s", "sex_check": {"declared": "F"}}
    for bam in ({"status": "NOT_CHECKED", "reason": "no BAM"}, {"status": "ERROR", "error": "boom"}):
        assert "_Method:" not in render_identity_report("t", {**base, "bam_check": bam})
    md = render_identity_report("t", {**base, "bam_check": {"status": "MATCH", "sites": 1500, "matching": 9,
                                                              "compared": 10, "discordance": 0.1}})
    assert "_Method: 1,500 autosomal SNVs" in md


def test_carried_over_bam_sex_is_judged_against_the_current_declared_sex(s3, monkeypatch, tmp_path):
    bam = _touch(tmp_path / "data" / "alignments" / "sampleA" / "sampleA.bam")
    assert _run(monkeypatch, step3, "--sample", "sampleA") == 0
    assert _qc(s3)["sex_check"]["bam"]["status"] == "MATCH"
    bam.unlink()
    monkeypatch.setattr(step3, "find_alignment", lambda label: bam)
    _samples_tsv(tmp_path, [("sampleA", "SID_A", "F"), ("sampleB", "SID_B", "F")])  # declared sex changed
    _run(monkeypatch, step3, "--sample", "sampleA")
    qc = _qc(s3)
    assert qc["sex_check"]["bam"]["inferred"] == "M"
    assert qc["sex_check"]["bam"]["status"] == "MISMATCH"
    assert qc["status"] == "FAIL"


def test_cyrius_filter_failure_is_not_called_a_no_call():
    failed = {"status": "OK", "genotype": "*1/*2", "filter": "LowQ_high_CN", "total_cn_raw": 2.0}
    g = _profile({"rs3892097": HET}, cyrius_cyp2d6=failed)["CYP2D6"]["guidance"]
    assert "no-call" not in g
    assert "returned a genotype that failed its filter (LowQ_high_CN), Total_CN_raw=2.0" in g
    empty = {"status": "OK", "genotype": "None", "filter": "x"}
    assert "BAM Cyrius returned no-call" in _profile({"rs3892097": HET}, cyrius_cyp2d6=empty)["CYP2D6"]["guidance"]
