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


def qc_value(v: Any) -> str:
    """One DP, GQ or AB value for a QC cell: "-" when the call has none (None, NaN or a blank TSV cell)."""
    if v is None or (isinstance(v, float) and v != v) or (isinstance(v, str) and not v.strip()):
        return "-"
    return str(v)


def qc_triplet(r: Any) -> str:
    """The DP/GQ/AB part of a QC cell, from a row dict or a pandas row."""
    return "/".join(qc_value(r.get(k)) for k in ("dp", "gq", "ab"))


def condition_cell(clndn: Any, limit: int = 80) -> str:
    """ClinVar condition names (CLNDN, "|"-separated) for a table cell, joined with "; ".

    Names are always kept whole: when they do not all fit in `limit` characters, the names that fit are shown and
    the cell ends with "(+N more)". The first name is always shown, however long.
    """
    names = [n.replace("_", " ").strip() for n in str(clndn or "").split("|")]
    names = [n for n in names if n]
    if not names:
        return ""
    shown = [names[0]]
    for n in names[1:]:
        if len("; ".join(shown + [n])) > limit:
            break
        shown.append(n)
    more = len(names) - len(shown)
    return "; ".join(shown) + (f" (+{more} more)" if more else "")
