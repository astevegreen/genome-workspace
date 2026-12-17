"""Markdown report -> print-styled HTML -> PDF (headless Chrome / Edge / Chromium), used by Step 12."""

from __future__ import annotations

import datetime
import html
import json
import os
import re
import shutil
import subprocess
import tempfile
import urllib.parse
from pathlib import Path

import markdown

# A report whose widest table has at least this many columns prints in landscape (the hand-made 22 Nov PDFs
# used landscape for the 9-column Step 10 and couple reports and portrait for the 6-column card and summary).
LANDSCAPE_MIN_COLUMNS = 7

_TABLE_ROW = re.compile(r"^\s*\|")
_TABLE_SEP = re.compile(r"^\s*\|?\s*:?-{3,}:?\s*(\|\s*:?-{3,}:?\s*)*\|?\s*$")
_LIST_ITEM = re.compile(r"^\s*([-*+]|\d+[.)])\s+")
_FENCE = re.compile(r"^\s*(```|~~~)")

# Browsers tried in order when $CHROME is unset: Linux builds first, then Windows builds through WSL interop.
BROWSER_CANDIDATES = (
    "chromium",
    "chromium-browser",
    "google-chrome",
    "google-chrome-stable",
    "microsoft-edge",
    "/mnt/c/Program Files/Google/Chrome/Application/chrome.exe",
    "/mnt/c/Program Files (x86)/Google/Chrome/Application/chrome.exe",
    "/mnt/c/Program Files (x86)/Microsoft/Edge/Application/msedge.exe",
    "/mnt/c/Program Files/Microsoft/Edge/Application/msedge.exe",
)


_UNESCAPED_PIPE = re.compile(r"(?<!\\)\|")


def _split_cells(line: str) -> list[str]:
    """Cells of one Markdown table row (unescaped pipes split; the outer pipes are not cells)."""
    return _UNESCAPED_PIPE.split(line.strip().removeprefix("|").removesuffix("|"))


def merge_extra_table_cells(text: str) -> str:
    """Fold a body row's surplus cells into its last column, so no cell is dropped.

    Python-Markdown silently drops the cells of a row that has more than the header's; a stray unescaped '|'
    inside a cell would lose text. The merged cells are re-joined with an escaped pipe. Fenced code is untouched.
    """
    lines = text.splitlines()
    out: list[str] = []
    in_fence = False
    ncols = 0
    for i, line in enumerate(lines):
        if _FENCE.match(line):
            in_fence = not in_fence
            out.append(line)
            continue
        if in_fence:
            out.append(line)
            continue
        if _TABLE_SEP.match(line) and "|" in line and i > 0 and _TABLE_ROW.match(lines[i - 1]):
            ncols = len(_split_cells(line))
        elif not _TABLE_ROW.match(line):
            ncols = 0
        elif ncols and not (i + 1 < len(lines) and _TABLE_SEP.match(lines[i + 1]) and "|" in lines[i + 1]):
            cells = _split_cells(line)
            if len(cells) > ncols:
                merged = " \\| ".join(c.strip() for c in cells[ncols - 1:])
                line = "| " + " | ".join([c.strip() for c in cells[: ncols - 1]] + [merged]) + " |"
        out.append(line)
    return "\n".join(out) + "\n"


def normalize_markdown(text: str) -> str:
    """Insert the blank line Python-Markdown needs before a list or table that follows a paragraph line.

    The pipeline writes GitHub-style Markdown, where "**Label:**" directly followed by "- item" or "| a | b |"
    still starts a list or table; Python-Markdown would fold those lines into the paragraph instead.
    Fenced code blocks are left untouched.
    """
    out: list[str] = []
    in_fence = False
    prev = ""
    for line in merge_extra_table_cells(text).splitlines():
        if _FENCE.match(line):
            if not in_fence and prev.strip():
                out.append("")
            in_fence = not in_fence
            out.append(line)
            prev = line
            continue
        if not in_fence and prev.strip() and not prev.startswith((" ", "\t")):
            starts_list = bool(_LIST_ITEM.match(line)) and not _LIST_ITEM.match(prev)
            starts_table = bool(_TABLE_ROW.match(line)) and not _TABLE_ROW.match(prev)
            if (starts_list or starts_table) and not prev.lstrip().startswith(">"):
                out.append("")
        out.append(line if in_fence else escape_star_alleles(escape_raw_html(line)))
        prev = line
    return "\n".join(out) + "\n"


_STAR_ALLELE = re.compile(r"(?<![*\\])\*(?=\d)")


def escape_star_alleles(line: str) -> str:
    """Escape the '*' of star-allele names (X*99:01, *9/*99) outside code spans so they are not read as italics.

    A '*' directly before a digit is never emphasis in the pipeline's reports; '**' (bold) is left alone.
    """
    parts = line.split("`")
    if len(parts) % 2 == 0:  # unbalanced backticks: leave the line as written
        return line
    return "`".join(_STAR_ALLELE.sub(r"\\*", p) if i % 2 == 0 else p for i, p in enumerate(parts))


_TAG_START = re.compile(r"<(?=[A-Za-z/!?])")


def escape_raw_html(line: str) -> str:
    """Escape a '<' that would open an HTML tag ('<DEL>', 'data/<label>/') outside code spans.

    The reports carry no HTML of their own, but Python-Markdown passes tag-like text through as raw HTML, so
    the browser would drop it from the PDF. Code spans already escape their content. With unbalanced backticks
    no code span exists, so the whole line is escaped.
    """
    parts = line.split("`")
    if len(parts) % 2 == 0:
        return _TAG_START.sub("&lt;", line)
    return "`".join(_TAG_START.sub("&lt;", p) if i % 2 == 0 else p for i, p in enumerate(parts))


def max_table_columns(text: str) -> int:
    """Widest Markdown table in the text (columns counted on each table's separator row)."""
    widest = 0
    for line in text.splitlines():
        if _TABLE_SEP.match(line) and "|" in line:
            cells = line.strip().strip("|").split("|")
            widest = max(widest, len(cells))
    return widest


def page_orientation(text: str) -> str:
    return "landscape" if max_table_columns(text) >= LANDSCAPE_MIN_COLUMNS else "portrait"


def markdown_to_html_body(text: str) -> str:
    return markdown.markdown(normalize_markdown(text), extensions=["tables", "fenced_code", "sane_lists"])


_DATE_LINE = re.compile(r"^\*{0,2}(?:Generated|Run date):?\*{0,2}:?\s*\*{0,2}\s*(\d{4}-\d{2}-\d{2})", re.MULTILINE)


def report_date(md_path: Path, text: str | None = None) -> str:
    """The report's own run date: the first '**Generated:**' / '**Run date:**' date in the .md, else its mtime date."""
    text = md_path.read_text(encoding="utf-8") if text is None else text
    m = _DATE_LINE.search(text)
    if m:
        return m.group(1)
    return datetime.date.fromtimestamp(md_path.stat().st_mtime).isoformat()


def footer_text(md_path: Path, rendered: str | None = None, text: str | None = None) -> str:
    rendered = rendered or datetime.date.today().isoformat()
    return f"Report generated {report_date(md_path, text)} \u00b7 PDF rendered {rendered}"


def stale_banner(md_path: Path, status_path: Path) -> str:
    """Banner text when the .md is older than this run's start (run_status.json "started_at", epoch seconds).

    Empty when the .md is current, the status file is absent or unreadable, or it has no started_at (older files).
    run_status.json's own mtime is not used: run_sample.sh rewrites it after every step, so it is always newer.
    """
    try:
        started = float(json.loads(status_path.read_text(encoding="utf-8"))["started_at"])
    except (OSError, ValueError, KeyError, TypeError):
        return ""
    if md_path.stat().st_mtime >= started:
        return ""
    day = datetime.date.fromtimestamp(md_path.stat().st_mtime).isoformat()
    return f"Not refreshed in this run: this report's source is from {day}."


def _css_string(value: str) -> str:
    return '"' + value.replace("\\", "\\\\").replace('"', '\\"').replace("\n", " ") + '"'


_CSS = """
  @page { size: letter %(orientation)s; margin: 0.55in 0.55in 0.7in 0.55in;
          @bottom-left { content: %(page_title)s; font: 7.5pt "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
                         color: #64748b; }
          @bottom-right { content: "Page " counter(page) " of " counter(pages);
                          font: 7.5pt "Segoe UI", Roboto, Helvetica, Arial, sans-serif; color: #64748b; } }
  body { font-family: "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: %(font)s; line-height: 1.42;
         color: #1f2937; margin: 0; }
  h1 { font-size: 16pt; color: #0f172a; border-bottom: 2px solid #2563eb; padding-bottom: 5px; margin: 0 0 10px; }
  h2 { font-size: 12pt; color: #1e3a8a; border-bottom: 1px solid #cbd5e1; padding-bottom: 3px; margin: 16px 0 8px; }
  h3 { font-size: 10.2pt; color: #334155; margin: 12px 0 5px; }
  h4 { font-size: 9.6pt; color: #334155; margin: 10px 0 4px; }
  h1, h2, h3, h4 { break-after: avoid; }
  p { margin: 5px 0 8px; }
  ul, ol { margin: 4px 0 8px; padding-left: 20px; }
  li { margin-bottom: 3px; }
  blockquote { margin: 8px 0 12px; padding: 6px 12px; background: #eff6ff; border-left: 4px solid #2563eb;
               color: #1e3a8a; break-inside: avoid; }
  blockquote p { margin: 3px 0; }
  code { font-family: Consolas, "Courier New", monospace; font-size: 0.9em; background: #f1f5f9; padding: 1px 4px;
         border-radius: 3px; color: #0f172a; overflow-wrap: break-word; }
  pre { background: #f8fafc; border: 1px solid #e2e8f0; border-radius: 4px; padding: 8px 10px; font-size: 8pt;
        white-space: pre-wrap; break-inside: avoid; }
  pre code { background: none; padding: 0; }
  hr { border: none; border-top: 1px solid #e2e8f0; margin: 12px 0; }
  table { width: 100%%; border-collapse: collapse; margin: 6px 0 12px; font-size: %(table_font)s; }
  thead { display: table-header-group; }
  tr { break-inside: avoid; }
  th, td { border: 1px solid #cbd5e1; padding: 3px 5px; vertical-align: top; overflow-wrap: break-word; }
  th { background: #f1f5f9; color: #0f172a; font-weight: 600; }
  tbody tr:nth-child(even) { background: #f8fafc; }
  .stale-banner { margin: 0 0 10px; padding: 6px 10px; background: #fef3c7; border: 1px solid #d97706;
                  color: #78350f; font-weight: 600; }
  .footer { margin-top: 18px; padding-top: 4px; border-top: 1px solid #e2e8f0; color: #64748b; font-size: 7.5pt; }
"""


def build_html_document(title: str, text: str, footer: str = "", banner: str = "") -> str:
    """Full HTML page for one Markdown report, with print CSS sized for its orientation.

    Every page carries the report title (bottom left) and "Page N of M" (bottom right) as @page margin boxes.
    """
    orientation = page_orientation(text)
    h1 = re.search(r"^#\s+(.+?)\s*#*\s*$", text, re.MULTILINE)
    css = _CSS % {
        "page_title": _css_string((h1.group(1) if h1 else title).replace("*", "").replace("`", "")),
        "orientation": orientation,
        "font": "8.5pt" if orientation == "landscape" else "9.5pt",
        "table_font": "7.4pt" if orientation == "landscape" else "8.2pt",
    }
    foot = f'<div class="footer">{html.escape(footer)}</div>' if footer else ""
    top = f'<div class="stale-banner">{html.escape(banner)}</div>\n' if banner else ""
    return (
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n"
        f"<title>{html.escape(title)}</title>\n<style>{css}</style>\n</head>\n<body>\n"
        f"{top}{markdown_to_html_body(text)}\n{foot}\n</body>\n</html>\n"
    )


def report_markdown_files(report_dir: Path) -> list[Path]:
    """The report .md files directly in one results/reports/<label>/ directory (PharmCAT's own output is HTML)."""
    return sorted(p for p in report_dir.glob("*.md") if p.is_file())


def find_browser(env: dict[str, str] | None = None) -> str | None:
    """$CHROME if set, else the first Chromium-family browser found (Linux, then Windows through WSL)."""
    env = os.environ if env is None else env
    if env.get("CHROME"):
        return env["CHROME"]
    for cand in BROWSER_CANDIDATES:
        if cand.startswith("/"):
            if Path(cand).exists():
                return cand
        elif shutil.which(cand):
            return shutil.which(cand)
    return None


def _is_windows_exe(browser: str) -> bool:
    return browser.lower().endswith(".exe")


def _browser_path(path: Path, browser: str) -> str:
    """Path as the browser sees it: Windows builds run through WSL interop need a Windows path."""
    if _is_windows_exe(browser) and shutil.which("wslpath"):
        return subprocess.run(["wslpath", "-w", str(path)], capture_output=True, text=True, check=True).stdout.strip()
    return str(path)


def _file_url(path: Path, browser: str) -> str:
    if _is_windows_exe(browser):
        p = _browser_path(path, browser).replace("\\", "/")
        if p.startswith("//"):  # UNC path (\\wsl.localhost\...): the server goes in the URL's host part
            return "file:" + urllib.parse.quote(p, safe="/:")
        return "file:///" + urllib.parse.quote(p.lstrip("/"), safe="/:")
    return path.resolve().as_uri()


def chrome_print_command(browser: str, html_path: Path, pdf_path: Path, profile_dir: Path) -> list[str]:
    return [
        browser,
        "--headless",
        "--disable-gpu",
        "--no-first-run",
        "--no-default-browser-check",
        "--disable-extensions",
        "--no-pdf-header-footer",
        f"--user-data-dir={_browser_path(profile_dir, browser)}",
        f"--print-to-pdf={_browser_path(pdf_path, browser)}",
        _file_url(html_path, browser),
    ]


def render_pdf(md_path: Path, pdf_path: Path, browser: str, work_dir: Path, footer: str = "", banner: str = "", timeout: int = 120) -> None:
    """Render one Markdown report to PDF. The PDF is written to a temp file and moved into place only when valid."""
    text = md_path.read_text(encoding="utf-8")
    work_dir.mkdir(parents=True, exist_ok=True)
    # a Windows browser can hold its profile files open for a moment after exiting, so cleanup must not fail the run
    with tempfile.TemporaryDirectory(dir=work_dir, prefix="pdf_", ignore_cleanup_errors=True) as tmp:
        tmp_dir = Path(tmp)
        html_path = tmp_dir / f"{md_path.stem}.html"
        with open(html_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(build_html_document(md_path.stem, text, footer, banner))
        tmp_pdf = tmp_dir / f"{md_path.stem}.pdf"
        cmd = chrome_print_command(browser, html_path, tmp_pdf, tmp_dir / "profile")
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        if not tmp_pdf.exists() or tmp_pdf.stat().st_size == 0 or tmp_pdf.read_bytes()[:5] != b"%PDF-":
            tail = (proc.stderr or proc.stdout or f"exit {proc.returncode}").strip()[-800:]
            raise RuntimeError(f"browser did not write a PDF for {md_path.name}: {tail}")
        shutil.move(str(tmp_pdf), str(pdf_path))
