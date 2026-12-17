#!/usr/bin/env python3
"""
Step 12: render every report .md to PDF.
  For each results/reports/<label>/*.md (all report directories, or the labels given), converts the Markdown to
  print-styled HTML (landscape when a table has 7+ columns) and prints it with headless Chrome, Edge or Chromium
  to a .pdf beside the .md. Set $CHROME to choose the browser; under WSL the Windows Chrome / Edge builds work.
  Intermediate HTML goes to data/tmp/ and is removed afterwards. First, each directory gets a front page,
  00_start_here.md (rendered with the rest): run date, identity check, its reports in reading order, which of them are
  not current (not refreshed, re-rendered offline, set aside), and where to start. Each PDF's footer gives the
  report's own date and the render date; a report older than results/<label>/run_status.json gets a "Not refreshed"
  banner. With no browser found nothing is rendered (the front pages are still written): the step says so on
  stderr, names the PDFs now older than their .md, and exits 1.
"""

from __future__ import annotations

import argparse
import datetime
import json
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.identity import identity_line, identity_title_prefix, load_identity_qc
from lib.pdf_render import find_browser, footer_text, render_pdf, report_date, report_markdown_files, stale_banner
from lib.versions import collect_versions, header_block, report_heading

REPO_ROOT = SCRIPT_DIR.parent
REPORTS_DIR = REPO_ROOT / "results" / "reports"

# --- 00_start_here: the front page of each report directory (F-14, D-15) -------------------------------------------

START_HERE = "00_start_here.md"
COUPLE_DIR = "couple"

# Reading order and short names of the reports each directory can hold. Reports not listed here follow, by name.
SAMPLE_READING_ORDER = (
    ("carrier_screening_report.md", "Carrier screening report (Step 4)"),
    ("pgx_medication_card.md", "Medication card, pharmacogenomics (Step 7)"),
    ("deep_dive_report.md", "Deep-dive report (Step 7)"),
    ("changes_since_last_run.md", "What changed since the last run (Step 13)"),
    ("bam_blind_spots_report.md", "BAM blind-spot report (Step 10)"),
    ("pharmcat_crosscheck.md", "PharmCAT cross-check of the medication card (Step 11)"),
    ("polygenic_risk_report.md", "Polygenic risk report (Step 9)"),
    ("sample_identity_qc.md", "Sample identity check (Step 3)"),
)
COUPLE_READING_ORDER = (
    ("plain_language_summary.md", "Plain-language couple summary (Step 8)"),
    ("couple_carrier_screening_report.md", "Couple carrier screening report, technical (Step 8)"),
)


def _title_label(lbl: str) -> str:
    """A partner label as Step 8's reports show it: a label with capitals keeps its case, else it is title-cased."""
    return lbl if any(c.isupper() for c in lbl) else lbl.title()


def _load_json(path: Path) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _reports_in_reading_order(rep_dir: Path, order: tuple[tuple[str, str], ...]) -> list[tuple[str, str]]:
    """(file name, short name) of every report .md in the directory: the known ones in reading order, then the rest."""
    present = {p.name for p in report_markdown_files(rep_dir)} - {START_HERE}
    known = [(name, desc) for name, desc in order if name in present]
    named = {name for name, _ in order}
    return known + [(name, "") for name in sorted(present - named)]


def _set_aside_lines(rep_dir: Path) -> list[str]:
    """Files the pipeline has set aside in this directory: Step 11's <name>.stale and run_sample.sh's superseded/."""
    lines = [f"- `{p.name}`: set aside by an earlier step; not a current result."
             for p in sorted(rep_dir.glob("*.stale"))]
    sup = rep_dir / "superseded"
    if sup.is_dir():
        lines += [f"- `superseded/{p.name}`: moved aside because its step did not run; not a current result."
                  for p in sorted(sup.iterdir())]
    return lines


# Written after run_sample.sh exits (Step 13), so newer than that run's run_status.json
WRITTEN_AFTER_RUN_STATUS = frozenset({START_HERE, "changes_since_last_run.md"})


def run_status_is_current(rep_dir: Path, status_path: Path) -> bool:
    """Whether run_status.json belongs to the run that wrote these reports.

    run_sample.sh rewrites it after every step, so during its own Step 12 it is newer than every report of the run.
    A report newer than it was written by a step run on its own since; Step 13's report is written later and does
    not count.
    """
    try:
        written = status_path.stat().st_mtime
    except OSError:
        return False
    return all(p.stat().st_mtime <= written for p in report_markdown_files(rep_dir)
               if p.name not in WRITTEN_AFTER_RUN_STATUS)


def _sample_status_lines(rep_dir: Path, status_path: Path, reports: list[tuple[str, str]]) -> list[str]:
    if not run_status_is_current(rep_dir, status_path):
        why = ("a report here is newer than `run_status.json`, so a step was run on its own after `run_sample.sh`"
               if status_path.exists() else "`run_sample.sh` has written no `run_status.json` for this sample")
        lines = [f"- Which reports the latest run refreshed is not known: {why}."]
        return lines + _rerender_lines(rep_dir) + _set_aside_lines(rep_dir)
    lines = []
    for name, _ in reports:
        banner = stale_banner(rep_dir / name, status_path)
        if banner:
            lines.append(f"- `{name}`: {banner}")
    lines += _rerender_lines(rep_dir)
    steps = _load_json(status_path).get("steps")
    for key, step in sorted(steps.items()) if isinstance(steps, dict) else []:
        if isinstance(step, dict) and step.get("state") in ("skipped", "failed"):
            reason = f": {step['reason']}" if step.get("reason") else ""
            lines.append(f"- {key.replace('step_', 'Step ').replace(' 0', ' ')} {step['state']} in this run{reason}.")
    return lines + _set_aside_lines(rep_dir)


def _rerender_lines(rep_dir: Path) -> list[str]:
    """Step 10 re-rendered offline (alignment not readable): its JSON says so and keeps the BAM run's date."""
    bam = _load_json(rep_dir / "bam_blind_spots.json")
    if bam.get("rerendered_from_cache") is not True or not (rep_dir / "bam_blind_spots_report.md").exists():
        return []
    return ["- `bam_blind_spots_report.md`: the alignment was not available in this run; re-rendered from the "
            f"results of the {bam.get('bam_run_date') or 'earlier'} BAM run."]


def _couple_status_lines(rep_dir: Path, couple: dict[str, Any]) -> list[str]:
    lines = []
    failed = couple.get("failed_runs")
    if isinstance(failed, list) and failed:
        names = " and ".join(_title_label(str(lbl)) for lbl in failed)
        lines.append(f"- The latest run for {names} did not finish cleanly, so the couple reports may use results "
                     f"from an earlier run for {names}.")
    return lines + _set_aside_lines(rep_dir)


def start_here_markdown(rep_dir: Path, status_path: Path, versions: dict[str, Any]) -> str:
    """The front page of one report directory: run date and identity check, the reports in reading order, which are
    not current, and where to start. Couple directory: one identity line per partner (partners from Step 8's JSON)."""
    label = rep_dir.name
    is_couple = label == COUPLE_DIR
    reports = _reports_in_reading_order(rep_dir, COUPLE_READING_ORDER if is_couple else SAMPLE_READING_ORDER)

    if is_couple:
        couple = _load_json(rep_dir / "couple_carrier_screen.json")
        meta, sex_qc = couple.get("reference_metadata"), couple.get("sex_qc")
        run_date = meta.get("run_date") if isinstance(meta, dict) else None
        partners = [str(lbl) for lbl in sex_qc] if isinstance(sex_qc, dict) else []  # Step 8 keys it by partner
        qcs = [(lbl, load_identity_qc(rep_dir.parent / lbl)) for lbl in partners]
        partner_lines = [f"**Identity check ({_title_label(lbl)}):** {identity_line(qc)}" for lbl, qc in qcs]
        if not partner_lines:
            partner_lines = ["**Identity check:** partners not recorded (no readable couple_carrier_screen.json)."]
        prefix = next((p for p in (identity_title_prefix(qc) for _, qc in qcs) if p), "")
        run_date = run_date or _latest_report_date(rep_dir, reports)
        header = header_block("", versions=versions, run_date=run_date, extra_lines=partner_lines).rstrip("\n")
        md = [f"# {prefix}Start here — couple reports", "", *header.split("\n")]
        status = _couple_status_lines(rep_dir, couple)
    else:
        current = run_status_is_current(rep_dir, status_path)
        run_date = _load_json(status_path).get("run_date") if current else None
        run_date = run_date or _latest_report_date(rep_dir, reports)
        md = report_heading(f"Start here — {label.title()}", label, rep_dir, run_date, versions=versions)
        status = _sample_status_lines(rep_dir, status_path, reports)

    md += ["", "## Where to start", ""]
    if reports:
        md.append(f"Read the reports in the order listed below, starting with `{reports[0][0]}`.")
    else:
        md.append("This folder holds no reports yet.")
    md += ["", "## Reports in this folder", ""]
    md += [f"{i}. `{name}`" + (f": {desc}" if desc else "") for i, (name, desc) in enumerate(reports, 1)]
    if reports:
        md += ["", "Each report has a PDF copy of the same name beside it once Step 12 has rendered it."]
    md += ["", "## Not current in this run", ""]
    md += status or ["Nothing set aside or left over from an earlier run."]
    return "\n".join(md) + "\n"


def _latest_report_date(rep_dir: Path, reports: list[tuple[str, str]]) -> str | None:
    dates = [report_date(rep_dir / name) for name, _ in reports]
    return max(dates) if dates else None


def write_start_here(rep_dir: Path, versions: dict[str, Any]) -> Path:
    path = rep_dir / START_HERE
    status_path = REPORTS_DIR.parent / rep_dir.name / "run_status.json"
    path.write_text(start_here_markdown(rep_dir, status_path, versions), encoding="utf-8", newline="\n")
    return path


def _pdfs_behind_markdown(labels: list[str]) -> int:
    """How many report PDFs are missing or older than their .md (what a skipped render leaves behind)."""
    dirs = [REPORTS_DIR / x for x in labels] if labels else (
        sorted(d for d in REPORTS_DIR.iterdir() if d.is_dir()) if REPORTS_DIR.is_dir() else [])
    count = 0
    for d in dirs:
        for md in report_markdown_files(d) if d.is_dir() else []:
            pdf = md.with_suffix(".pdf")
            if not pdf.exists() or pdf.stat().st_mtime < md.stat().st_mtime:
                count += 1
    return count


def write_start_pages(dirs: list[Path]) -> None:
    """Write 00_start_here.md in each report directory (one versions lookup for all of them)."""
    versions: dict[str, Any] | None = None
    for d in dirs:
        if not d.is_dir():
            continue
        versions = versions if versions is not None else collect_versions()
        try:
            print(f"[{d.name}] {write_start_here(d, versions).name} written")
        except OSError as exc:  # the front page must not stop the PDFs
            print(f"[{d.name}] FAILED {START_HERE}: {exc}", file=sys.stderr)


def main() -> None:
    parser = argparse.ArgumentParser(description="Render report Markdown files to PDF")
    parser.add_argument("labels", nargs="*", help="Report directories under results/reports/ (default: all)")
    args = parser.parse_args()

    browser = find_browser()
    if not browser:
        print("Step 12 skipped: no Chrome, Edge or Chromium found (set $CHROME to a browser executable).")
        stale = _pdfs_behind_markdown(args.labels)
        # the front pages are Markdown, so they are still written, after the count of PDFs behind their .md
        write_start_pages([REPORTS_DIR / x for x in args.labels] if args.labels else (
            sorted(d for d in REPORTS_DIR.iterdir() if d.is_dir()) if REPORTS_DIR.is_dir() else []))
        print(
            "WARNING: no PDFs were rendered or refreshed"
            + (f"; {stale} existing PDF(s) are older than their Markdown report." if stale else "."),
            file=sys.stderr,
        )
        sys.exit(1)

    if args.labels:
        dirs = [REPORTS_DIR / label for label in args.labels]
        missing = [d.name for d in dirs if not d.is_dir()]
        if missing:
            print(f"ERROR: no report directory for {', '.join(missing)} under {REPORTS_DIR}", file=sys.stderr)
            sys.exit(1)
    else:
        dirs = sorted(d for d in REPORTS_DIR.iterdir() if d.is_dir()) if REPORTS_DIR.is_dir() else []

    write_start_pages(dirs)
    work_dir = REPO_ROOT / "data" / "tmp"
    stamp = datetime.date.today().isoformat()
    failures = 0
    for d in dirs:
        for md in report_markdown_files(d):
            pdf = md.with_suffix(".pdf")
            footer = f"{footer_text(md, stamp)} \u00b7 from {d.name}/{md.name}"
            banner = stale_banner(md, REPORTS_DIR.parent / d.name / "run_status.json")
            try:
                render_pdf(md, pdf, browser, work_dir, footer=footer, banner=banner)
                print(f"[{d.name}] {pdf.name} ({pdf.stat().st_size // 1024} KB)")
            except Exception as exc:  # one bad report must not stop the others
                failures += 1
                print(f"[{d.name}] FAILED {md.name}: {exc}", file=sys.stderr)
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
