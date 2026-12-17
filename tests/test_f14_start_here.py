"""F-14 (D-15): Step 12 writes a 00_start_here.md front page in each report directory. Synthetic data only."""

from __future__ import annotations

import importlib.util
import json
import os
import sys
from pathlib import Path
from typing import Any

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPT_DIR))

_spec = importlib.util.spec_from_file_location("step12_start_here_under_test", SCRIPT_DIR / "12_render_pdfs.py")
assert _spec and _spec.loader
step12 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(step12)

VERSIONS: dict[str, Any] = {"pipeline_commit": "abc1234", "tools": {}, "conda": {}, "reference": {}}
STARTED = 1_700_000_000  # synthetic run start (epoch seconds)


def _md(path: Path, text: str, mtime: float) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    os.utime(path, (mtime, mtime))
    return path


def _json(path: Path, payload: dict, mtime: float | None = None) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload), encoding="utf-8")
    if mtime is not None:
        os.utime(path, (mtime, mtime))
    return path


@pytest.fixture
def tree(tmp_path, monkeypatch):
    reports = tmp_path / "results" / "reports"
    monkeypatch.setattr(step12, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(step12, "REPORTS_DIR", reports)
    return reports


def _sample_dir(reports: Path, label: str = "sample_a", status_written: float = STARTED + 500,
                steps: dict | None = None) -> Path:
    d = reports / label
    for name in ("sample_identity_qc.md", "deep_dive_report.md", "pgx_medication_card.md",
                 "carrier_screening_report.md", "extra_notes.md"):
        _md(d / name, f"# {name}\n\n**Run date:** 2030-01-02\n", STARTED + 100)
    _json(d / "sample_identity_qc.json", {"status": "PASS", "summary": "synthetic summary"})
    _json(reports.parent / label / "run_status.json",
          {"label": label, "run_date": "2030-01-02", "started_at": STARTED, "exit_code": 0, "steps": steps or {}},
          mtime=status_written)
    return d


def _page(reports: Path, label: str) -> str:
    d = reports / label
    return step12.start_here_markdown(d, reports.parent / label / "run_status.json", VERSIONS)


def test_sample_page_lists_reports_in_reading_order_with_header(tree):
    _sample_dir(tree)
    page = _page(tree, "sample_a")
    assert page.startswith("# Start here — Sample_A\n")
    assert "**Run date:** 2030-01-02 | **Pipeline commit:** abc1234" in page
    assert "**Identity check:** Sample identity QC: **PASS** — synthetic summary" in page
    assert "Read the reports in the order listed below, starting with `carrier_screening_report.md`." in page
    listed = [ln for ln in page.splitlines() if ln[:1].isdigit()]
    assert listed == [
        "1. `carrier_screening_report.md`: Carrier screening report (Step 4)",
        "2. `pgx_medication_card.md`: Medication card, pharmacogenomics (Step 7)",
        "3. `deep_dive_report.md`: Deep-dive report (Step 7)",
        "4. `sample_identity_qc.md`: Sample identity check (Step 3)",
        "5. `extra_notes.md`",
    ]
    assert "Nothing set aside or left over from an earlier run." in page


def test_sample_page_names_stale_offline_and_set_aside_results(tree):
    d = _sample_dir(tree, steps={"step_09": {"state": "skipped", "reason": "synthetic reason"},
                                 "step_10": {"state": "ok", "reason": ""},
                                 "step_11": {"state": "failed", "reason": ""}})
    _md(d / "polygenic_risk_report.md", "# old\n", STARTED - 86_400 * 30)  # from before this run started
    _md(d / "bam_blind_spots_report.md", "# bam\n", STARTED + 100)
    _json(d / "bam_blind_spots.json", {"rerendered_from_cache": True, "bam_run_date": "2029-05-06"})
    _md(d / "pharmcat_crosscheck.md.stale", "# old cross-check\n", STARTED - 10)
    _md(d / "superseded" / "old_report.md", "# old\n", STARTED - 10)
    page = _page(tree, "sample_a")
    section = page.split("## Not current in this run", 1)[1]
    assert "- `polygenic_risk_report.md`: Not refreshed in this run: this report's source is from " in section
    assert ("- `bam_blind_spots_report.md`: the alignment was not available in this run; re-rendered from the "
            "results of the 2029-05-06 BAM run.") in section
    assert "- Step 9 skipped in this run: synthetic reason." in section
    assert "- Step 11 failed in this run." in section
    assert "Step 10" not in section
    assert "- `pharmcat_crosscheck.md.stale`: set aside by an earlier step; not a current result." in section
    assert "- `superseded/old_report.md`: moved aside because its step did not run; not a current result." in section
    assert "Nothing set aside" not in section


def test_previous_runs_status_is_not_used(tree):
    """A run_status.json older than a report (a step run on its own since) does not describe that report's run."""
    d = _sample_dir(tree, status_written=STARTED - 50, steps={"step_09": {"state": "skipped", "reason": "old run"}})
    _md(d / "carrier_screening_report.md", "# c\n\n**Run date:** 2030-02-03\n", STARTED + 100)
    page = _page(tree, "sample_a")
    assert "**Run date:** 2030-02-03" in page
    assert "old run" not in page
    assert ("Which reports the latest run refreshed is not known: a report here is newer than `run_status.json`"
            in page)


def test_sample_page_without_run_status(tree):
    _sample_dir(tree)
    (tree.parent / "sample_a" / "run_status.json").unlink()
    page = _page(tree, "sample_a")
    assert "`run_sample.sh` has written no `run_status.json` for this sample." in page


def test_status_written_during_the_run_lists_its_steps(tree):
    """run_sample.sh rewrites run_status.json after each step, so during its own Step 12 it is newer than the
    reports and still "in_progress": the page lists this run's skipped and failed steps."""
    _sample_dir(tree, steps={"step_10": {"state": "failed", "reason": "synthetic failure"}})
    status = tree.parent / "sample_a" / "run_status.json"
    _json(status, {**json.loads(status.read_text(encoding="utf-8")), "in_progress": True, "exit_code": None},
          mtime=STARTED + 500)
    page = _page(tree, "sample_a")
    assert "- Step 10 failed in this run: synthetic failure." in page
    assert "not known" not in page


def test_step13_report_written_after_run_status_keeps_it_current(tree):
    d = _sample_dir(tree, steps={"step_09": {"state": "skipped", "reason": "synthetic reason"}})
    _md(d / "changes_since_last_run.md", "# what changed\n", STARTED + 900)  # Step 13 runs after run_sample.sh
    page = _page(tree, "sample_a")
    assert "- Step 9 skipped in this run: synthetic reason." in page
    assert "4. `changes_since_last_run.md`: What changed since the last run (Step 13)" in page


def test_identity_failure_prefixes_the_title(tree):
    d = _sample_dir(tree)
    _json(d / "sample_identity_qc.json", {"status": "FAIL", "summary": "s", "sex_check": {"vcf": {"status": "MISMATCH"}}})
    assert _page(tree, "sample_a").startswith("# IDENTITY CHECK FAILED - Start here — Sample_A\n")


def test_couple_page_has_one_identity_line_per_partner(tree):
    _sample_dir(tree, "sample_a")
    _sample_dir(tree, "partner_b")
    c = tree / "couple"
    _md(c / "couple_carrier_screening_report.md", "# t\n", STARTED + 200)
    _md(c / "plain_language_summary.md", "# p\n", STARTED + 200)
    _json(c / "couple_carrier_screen.json", {"reference_metadata": {"run_date": "2030-01-03"},
                                              "sex_qc": {"sample_a": {}, "partner_b": {}},
                                              "failed_runs": ["partner_b"]})
    page = _page(tree, "couple")
    assert page.startswith("# Start here — couple reports\n")
    assert "**Run date:** 2030-01-03" in page
    assert "**Identity check (Sample_A):** Sample identity QC: **PASS** — synthetic summary" in page
    assert "**Identity check (Partner_B):** Sample identity QC: **PASS**" in page
    assert "starting with `plain_language_summary.md`" in page
    assert "2. `couple_carrier_screening_report.md`: Couple carrier screening report, technical (Step 8)" in page
    assert ("- The latest run for Partner_B did not finish cleanly, so the couple reports may use results from an "
            "earlier run for Partner_B.") in page


def test_couple_page_without_step8_json(tree):
    _md(tree / "couple" / "plain_language_summary.md", "# p\n\n**Run date:** 2030-01-04\n", STARTED)
    page = _page(tree, "couple")
    assert "**Identity check:** partners not recorded (no readable couple_carrier_screen.json)." in page
    assert "**Run date:** 2030-01-04" in page


def test_empty_directory(tree):
    (tree / "sample_a").mkdir(parents=True)
    page = _page(tree, "sample_a")
    assert "This folder holds no reports yet." in page and "PDF copy" not in page


def _run_main(monkeypatch, *argv: str) -> int:
    monkeypatch.setattr(sys, "argv", ["12_render_pdfs.py", *argv])
    try:
        step12.main()
    except SystemExit as exc:
        return int(exc.code or 0)
    return 0


def test_main_writes_and_renders_the_front_page_first(tree, monkeypatch):
    _sample_dir(tree)
    calls: list[str] = []
    lookups: list[int] = []
    monkeypatch.setattr(step12, "find_browser", lambda: "/fake/chrome")
    monkeypatch.setattr(step12, "collect_versions", lambda: lookups.append(1) or VERSIONS)

    def fake_render(md, pdf, browser, work_dir, footer="", banner=""):
        calls.append(md.name)
        pdf.write_bytes(b"%PDF-1.4 synthetic")

    monkeypatch.setattr(step12, "render_pdf", fake_render)
    _sample_dir(tree, "partner_b")
    assert _run_main(monkeypatch) == 0
    assert calls[0] == "00_start_here.md" and calls.count("00_start_here.md") == 2
    assert (tree / "sample_a" / "00_start_here.pdf").exists()
    assert lookups == [1]  # one versions lookup for every directory


def test_main_without_browser_still_writes_the_front_page(tree, monkeypatch, capsys):
    _sample_dir(tree)
    monkeypatch.setattr(step12, "find_browser", lambda: None)
    monkeypatch.setattr(step12, "collect_versions", lambda: VERSIONS)
    assert _run_main(monkeypatch, "sample_a") == 1
    assert (tree / "sample_a" / "00_start_here.md").exists()
    # the count of PDFs behind their Markdown is taken before the front page is written
    assert "5 existing PDF(s) are older than their Markdown report" in capsys.readouterr().err
