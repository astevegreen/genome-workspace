"""Small helpers for the Markdown tables the report steps write."""

from __future__ import annotations

from typing import Any


def md_cell(value: Any) -> str:
    """Make a value safe to place in one Markdown table cell.

    ClinVar joins several values with '|' (e.g. a CLNSIG of 'Pathogenic|risk_factor'), which would end the cell
    and shift every later column. The pipe is escaped as '\\|', which GitHub-flavoured Markdown and the PDF
    renderer (Python-Markdown's tables extension) both show as a literal '|' in a plain cell. A newline would end
    the row, so it becomes a space. Everything else, other Markdown included, is left as written.

    Python-Markdown keeps the backslash inside a code span, so do not wrap the result in backticks.
    """
    return str(value).replace("|", "\\|").replace("\r\n", " ").replace("\n", " ").replace("\r", " ")
