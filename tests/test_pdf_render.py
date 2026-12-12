"""Unit tests for Step 12 Markdown -> HTML -> PDF rendering (synthetic reports only)."""

from __future__ import annotations

import os
import stat
import sys
from pathlib import Path

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.pdf_render import (
    build_html_document,
    chrome_print_command,
    escape_star_alleles,
    find_browser,
    footer_text,
    markdown_to_html_body,
    max_table_columns,
    normalize_markdown,
    merge_extra_table_cells,
    page_orientation,
    render_pdf,
    report_date,
    report_markdown_files,
    stale_banner,
)


def _table(cols: int, rows: int = 1) -> str:
    head = "| " + " | ".join(f"H{i}" for i in range(cols)) + " |"
    sep = "|" + "|".join("---" for _ in range(cols)) + "|"
    body = ["| " + " | ".join(f"r{r}c{i}" for i in range(cols)) + " |" for r in range(rows)]
    return "\n".join([head, sep, *body])


def test_normalize_inserts_blank_line_before_list_and_table_after_paragraph():
    text = "**Findings:**\n- one\n- two\nIntro line\n" + _table(2)
    out = normalize_markdown(text).splitlines()
    assert out[:4] == ["**Findings:**", "", "- one", "- two"]
    assert out[4:6] == ["Intro line", ""]
    assert out[6].startswith("| H0")


def test_normalize_leaves_consecutive_items_fences_and_quotes_alone():
    text = "- a\n- b\n\n```\nplain\n- not a list\n| not | a table |\n```\n> quote\n> - quoted item\n"
    out = normalize_markdown(text)
    assert "- a\n- b\n" in out
    assert "plain\n- not a list\n| not | a table |\n```" in out
    assert "> quote\n> - quoted item" in out


def test_lists_and_tables_render_after_paragraph_line():
    body = markdown_to_html_body("**Label:**\n- first\n- second\n\nText\n" + _table(3, 2))
    assert "<ul>" in body and body.count("<li>") == 2
    assert "<table>" in body and body.count("<tr>") == 3


def test_escape_star_alleles_outside_code_only():
    assert escape_star_alleles("Gene X*9/*99 and Y*77:01") == r"Gene X\*9/\*99 and Y\*77:01"
    assert escape_star_alleles("`*9/*99` kept, *9 escaped") == r"`*9/*99` kept, \*9 escaped"
    assert escape_star_alleles("**1. Heading** and *italic*") == "**1. Heading** and *italic*"
    assert escape_star_alleles("odd ` backtick *9") == "odd ` backtick *9"


def test_star_alleles_are_not_italicised():
    body = markdown_to_html_body("Negative for Z*90:01, Z*91:01, Z*92:01\n")
    assert "<em>" not in body
    assert "Z*90:01, Z*91:01, Z*92:01" in body


def test_orientation_follows_widest_table():
    assert max_table_columns("no tables here") == 0
    assert max_table_columns(_table(3) + "\n\n" + _table(9)) == 9
    assert page_orientation(_table(6)) == "portrait"
    assert page_orientation(_table(7)) == "landscape"


def test_build_html_document_escapes_title_and_sets_page_size():
    doc = build_html_document("a<b", "# Title\n\n" + _table(8), footer="Rendered from x/y.md")
    assert "<title>a&lt;b</title>" in doc
    assert "size: letter landscape" in doc
    assert "<h1>Title</h1>" in doc
    assert 'class="footer">Rendered from x/y.md<' in doc
    assert "size: letter portrait" in build_html_document("t", "plain")


def test_report_markdown_files_lists_top_level_md_only(tmp_path):
    (tmp_path / "b_report.md").write_text("x", encoding="utf-8")
    (tmp_path / "a_card.md").write_text("x", encoding="utf-8")
    (tmp_path / "data.tsv").write_text("x", encoding="utf-8")
    (tmp_path / "pharmcat").mkdir()
    (tmp_path / "pharmcat" / "nested.md").write_text("x", encoding="utf-8")
    assert [p.name for p in report_markdown_files(tmp_path)] == ["a_card.md", "b_report.md"]


def test_find_browser_prefers_env_override():
    assert find_browser({"CHROME": "/opt/custom/chrome"}) == "/opt/custom/chrome"


def test_chrome_print_command_for_native_browser(tmp_path):
    cmd = chrome_print_command("/usr/bin/chromium", tmp_path / "r.html", tmp_path / "r.pdf", tmp_path / "prof")
    assert cmd[0] == "/usr/bin/chromium"
    assert "--headless" in cmd and "--no-pdf-header-footer" in cmd
    assert f"--print-to-pdf={tmp_path / 'r.pdf'}" in cmd
    assert cmd[-1] == (tmp_path / "r.html").resolve().as_uri()


FAKE_BROWSER = """#!{python}
import sys
args = sys.argv[1:]
out = next(a.split("=", 1)[1] for a in args if a.startswith("--print-to-pdf="))
html_url = args[-1]
assert html_url.startswith("file://"), html_url
if "{mode}" == "ok":
    open(out, "wb").write(b"%PDF-1.4 synthetic")
elif "{mode}" == "junk":
    open(out, "wb").write(b"<html>not a pdf")
sys.exit(0 if "{mode}" == "ok" else 3)
"""


def _fake_browser(tmp_path: Path, mode: str) -> str:
    exe = tmp_path / f"fakebrowser_{mode}"
    exe.write_text(FAKE_BROWSER.format(python=sys.executable, mode=mode), encoding="utf-8")
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    return str(exe)


@pytest.mark.skipif(sys.platform == "win32", reason="fake browser is a shebang script")
def test_render_pdf_moves_valid_pdf_into_place(tmp_path):
    md = tmp_path / "card.md"
    md.write_text("# Card\n\n" + _table(2), encoding="utf-8")
    pdf = tmp_path / "card.pdf"
    render_pdf(md, pdf, _fake_browser(tmp_path, "ok"), tmp_path / "work")
    assert pdf.read_bytes().startswith(b"%PDF-")
    assert list((tmp_path / "work").iterdir()) == []  # temp HTML and profile cleaned up


@pytest.mark.skipif(sys.platform == "win32", reason="fake browser is a shebang script")
@pytest.mark.parametrize("mode", ["junk", "none"])
def test_render_pdf_keeps_old_pdf_when_browser_fails(tmp_path, mode):
    md = tmp_path / "card.md"
    md.write_text("# Card\n", encoding="utf-8")
    pdf = tmp_path / "card.pdf"
    pdf.write_bytes(b"%PDF-old")
    with pytest.raises(RuntimeError, match="did not write a PDF"):
        render_pdf(md, pdf, _fake_browser(tmp_path, mode), tmp_path / "work")
    assert pdf.read_bytes() == b"%PDF-old"


def _set_mtime(path: Path, iso_day: str) -> None:
    import datetime

    ts = datetime.datetime.fromisoformat(iso_day + "T12:00:00").timestamp()
    os.utime(path, (ts, ts))


def test_report_date_prefers_the_reports_own_date_line(tmp_path):
    md = tmp_path / "pgx.md"
    md.write_text("# Card\n\n**Generated:** 2026-03-04 | **Reference Basis:** x\n", encoding="utf-8")
    _set_mtime(md, "2026-12-01")
    assert report_date(md) == "2026-03-04"
    md.write_text("# QC\n\n**Run date:** 2026-05-06 | **Result:** ok\n", encoding="utf-8")
    assert report_date(md) == "2026-05-06"


def test_report_date_falls_back_to_mtime(tmp_path):
    md = tmp_path / "plain.md"
    md.write_text("# No date line\n", encoding="utf-8")
    _set_mtime(md, "2026-11-20")
    assert report_date(md) == "2026-11-20"


def test_footer_gives_report_date_and_render_date(tmp_path):
    md = tmp_path / "plain.md"
    md.write_text("# T\n", encoding="utf-8")
    _set_mtime(md, "2026-11-20")
    assert footer_text(md, "2026-12-12") == "Report generated 2026-11-20 \u00b7 PDF rendered 2026-12-12"
    assert "Report generated 2026-11-20" in build_html_document("t", "# T\n", footer_text(md, "2026-12-12"))


def _status_file(tmp_path: Path, started_day: str | None, status_day: str = "2026-12-12") -> Path:
    import datetime
    import json

    status = tmp_path / "run_status.json"
    body = {} if started_day is None else {"started_at": int(datetime.datetime.fromisoformat(started_day + "T12:00:00").timestamp())}
    status.write_text(json.dumps(body), encoding="utf-8")
    _set_mtime(status, status_day)
    return status


def test_stale_banner_when_md_older_than_run_start(tmp_path):
    md = tmp_path / "card.md"
    md.write_text("# Card\n", encoding="utf-8")
    _set_mtime(md, "2026-11-20")
    msg = stale_banner(md, _status_file(tmp_path, "2026-12-10"))
    assert msg == "Not refreshed in this run: this report's source is from 2026-11-20."
    doc = build_html_document("card", "# Card\n", banner=msg)
    assert '<div class="stale-banner">Not refreshed in this run: this report&#x27;s source is from 2026-11-20.</div>' in doc
    assert doc.index('stale-banner">') < doc.index("<h1>")


def test_no_banner_for_md_written_after_start_but_before_status_file(tmp_path):
    md = tmp_path / "card.md"
    md.write_text("# Card\n", encoding="utf-8")
    _set_mtime(md, "2026-12-11")  # the annual case: status file is written last, at exit
    assert stale_banner(md, _status_file(tmp_path, "2026-12-10", status_day="2026-12-12")) == ""


def test_no_banner_without_started_at_status_file_or_valid_json(tmp_path):
    md = tmp_path / "card.md"
    md.write_text("# Card\n", encoding="utf-8")
    _set_mtime(md, "2026-11-20")
    assert stale_banner(md, tmp_path / "run_status.json") == ""  # absent
    assert stale_banner(md, _status_file(tmp_path, None)) == ""  # older file without started_at
    (tmp_path / "run_status.json").write_text("{not json", encoding="utf-8")
    assert stale_banner(md, tmp_path / "run_status.json") == ""
    assert '<div class="stale-banner">' not in build_html_document("card", "# Card\n", banner="")


def test_extra_cells_are_merged_into_the_last_column_not_dropped():
    text = "| A | B |\n|---|---|\n| one | two | three |\n| ok | fine |\n"
    assert "| one | two \\| three |" in merge_extra_table_cells(text)
    body = markdown_to_html_body(text)
    assert body.count("<tr>") == 3 and "three" in body and "fine" in body
    assert body.count("<td>") == 4


def test_extra_cell_guard_ignores_fences_and_other_tables():
    text = "```\n| A | B |\n|---|---|\n| x | y | z |\n```\n\n" + _table(3) + "\n"
    assert merge_extra_table_cells(text).strip() == text.strip()


def test_every_page_carries_title_and_page_numbers():
    doc = build_html_document("fallback", "# Carrier Screening Report\n\ntext\n")
    assert '@bottom-left { content: "Carrier Screening Report"' in doc
    assert 'content: "Page " counter(page) " of " counter(pages)' in doc
    assert 'content: "fallback"' in build_html_document("fallback", "no heading\n")
    assert 'content: "a \\"q\\""' in build_html_document("t", '# a "q"\n')
