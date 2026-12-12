"""Tool and data versions for report headers and the snapshot meta (W-23).

collect_versions() gathers cheap sources only and never raises: a missing tool or file reads "not found". Sources:
  - git commit (short) and a dirty flag for this repo and for any tool checkout under the tools folder
  - `<tool> --version` for tools on PATH or in ~/.local/bin (bcftools, samtools, plink2, vep, ExpansionHunter,
    run-t1k, pharmcat_pipeline), each with a short timeout
  - conda-meta package records of the tool environments (T1K, PharmCAT, VEP, ...)
  - the IPD-IMGT/HLA .dat header line behind T1K's index, and the header lines of the PGS scoring files
  - the ClinVar and GenCC dates Step 13 already reads (lib.genomics.get_reference_metadata)
The result is cached per process, so one run of a step shells out once however many reports it writes.
"""

from __future__ import annotations

import datetime
import gzip
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any, Callable

NOT_FOUND = "not found"
TIMEOUT_S = 5
# A dotted version number with an optional pre-release tail; dates and times (dashes, colons) do not match
VERSION_RE = re.compile(r"(?<![\w.])v?(\d+(?:\.\d+)+(?:-[0-9A-Za-z]+(?:\.[0-9A-Za-z]+)*)?)")

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_TOOLS_DIR = Path.home() / ".local" / "opt" / "wgs_tools"  # as Steps 10 and 11 and the setup scripts
DEFAULT_BIN_DIR = Path.home() / ".local" / "bin"

# Tool name -> arguments that print its version.
VERSION_TOOLS: dict[str, tuple[str, ...]] = {
    "bcftools": ("--version",),
    "samtools": ("--version",),
    "plink2": ("--version",),
    "vep": ("--help",),  # `vep --version` is not accepted by every release; --help prints the ensembl-vep line
    "ExpansionHunter": ("--version",),
    "run-t1k": ("--version",),
    "pharmcat_pipeline": ("--version",),
}
# Packages worth reporting from conda-meta records.
CONDA_PACKAGES = frozenset({"t1k", "pharmcat", "ensembl-vep", "bcftools", "samtools", "plink2", "expansionhunter"})

_cache: dict[tuple, dict[str, Any]] = {}


def _safe(fn: Callable[[], Any], default: Any = NOT_FOUND) -> Any:
    """Run one source; any failure yields the default so a missing tool never stops a run."""
    try:
        value = fn()
    except Exception:
        return default
    return default if value in (None, "") else value


def _run(cmd: list[str], cwd: Path | None = None) -> str:
    # errors="replace": some tools print non-UTF-8 bytes in their banners, which must not hide the version
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, encoding="utf-8", errors="replace",
                          timeout=TIMEOUT_S, check=False)
    return (proc.stdout or proc.stderr or "").strip() if proc.returncode == 0 else ""


def git_state(path: Path) -> str:
    """'<short sha>' or '<short sha> (dirty)' for a git checkout; '' when path is not one."""
    if not path.exists():
        return ""
    sha = _run(["git", "rev-parse", "--short", "HEAD"], cwd=path)
    if not sha:
        return ""
    dirty = _run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=path)
    return f"{sha} (dirty)" if dirty else sha


def _find_executable(name: str, bin_dir: Path) -> str | None:
    found = shutil.which(name)
    if found:
        return found
    candidate = bin_dir / name
    return str(candidate) if candidate.exists() and os.access(candidate, os.X_OK) else None


def tool_version(name: str, bin_dir: Path = DEFAULT_BIN_DIR) -> str:
    """The first dotted version number in `<tool> --version` (e.g. "1.22.1", "2.0.0-a.5"); else its first informative
    line; or 'not found'. Banners differ: ExpansionHunter prints a timestamped log line, PharmCAT its own name."""
    exe = _find_executable(name, bin_dir)
    if not exe:
        return NOT_FOUND
    out = _run([exe, *VERSION_TOOLS.get(name, ("--version",))])
    if name == "vep":
        m = re.search(r"ensembl-vep\s*:\s*(\S+)", out)
        return m.group(1) if m else NOT_FOUND
    m = VERSION_RE.search(out)
    if m:
        return m.group(1)
    for line in out.splitlines():
        if line.strip():
            return re.sub(rf"^{re.escape(name)}\s+", "", line.strip(), flags=re.IGNORECASE)[:80]
    return NOT_FOUND


def conda_packages(tools_dir: Path) -> dict[str, str]:
    """{package: version} from conda-meta records (<name>-<version>-<build>.json) of the environments in tools_dir."""
    found: dict[str, str] = {}
    for meta_dir in sorted(tools_dir.glob("*/conda-meta")):
        for rec in sorted(meta_dir.glob("*.json")):
            parts = rec.stem.rsplit("-", 2)
            if len(parts) == 3 and parts[0].lower() in CONDA_PACKAGES:
                found.setdefault(parts[0].lower(), parts[1])
    return found


def tool_checkouts(tools_dir: Path) -> dict[str, str]:
    """{folder name: git state} for every git checkout directly under the tools folder."""
    out: dict[str, str] = {}
    for sub in sorted(p for p in tools_dir.iterdir() if p.is_dir()):
        if (sub / ".git").exists():
            state = _safe(lambda sub=sub: git_state(sub), "")
            if state:
                out[sub.name] = state
    return out


def hla_database(tools_dir: Path) -> str:
    """The IPD-IMGT/HLA .dat header line (the 'ID' line is not it; the release is in the first comment lines)."""
    idx = tools_dir / "t1k_hlaidx"
    for dat in sorted(idx.glob("hlaidx/*.dat")) + sorted(idx.glob("*.dat")):
        with open(dat, encoding="utf-8", errors="replace") as fh:
            for _ in range(20):
                line = fh.readline()
                if not line:
                    break
                m = re.search(r"release\s+([\d.]+)", line, re.IGNORECASE)
                if m:
                    return f"IPD-IMGT/HLA {m.group(1)}"
                if line.startswith("CC") and "IPD" in line:
                    return line[2:].strip()[:80]
    return ""


def pgs_headers(scores_dir: Path) -> dict[str, str]:
    """{PGS id: '#pgs_name / #genome_build / #format_version' header summary} from the harmonized scoring files."""
    out: dict[str, str] = {}
    for f in sorted(scores_dir.glob("PGS*_hmPOS_GRCh38.txt.gz")):
        keys = {"#pgs_name": "", "#genome_build": "", "#format_version": ""}
        with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line.startswith("#"):
                    break
                k, _, v = line.strip().partition("=")
                if k in keys:
                    keys[k] = v.strip()
        out[f.name.split("_")[0]] = " / ".join(v for v in keys.values() if v) or NOT_FOUND
    return out


def reference_dates(reference_dir: Path) -> dict[str, str]:
    from lib.genomics import get_reference_metadata

    meta = get_reference_metadata(reference_dir)
    return {k: str(meta.get(k, "")) for k in ("clinvar_date", "gencc_date", "gencode_release", "acmg_sf_version")}


def _collect(repo_root: Path, tools_dir: Path, bin_dir: Path, reference_dir: Path) -> dict[str, Any]:
    tools = {name: _safe(lambda n=name: tool_version(n, bin_dir)) for name in VERSION_TOOLS}
    return {
        "pipeline_commit": _safe(lambda: git_state(repo_root)),
        "tool_checkouts": _safe(lambda: tool_checkouts(tools_dir), {}),
        "tools": tools,
        "conda": _safe(lambda: conda_packages(tools_dir), {}),
        "hla_database": _safe(lambda: hla_database(tools_dir)),
        "pgs_files": _safe(lambda: pgs_headers(reference_dir / "prs" / "scores"), {}),
        "reference": _safe(lambda: reference_dates(reference_dir), {}),
    }


def collect_versions(
    repo_root: Path | None = None,
    tools_dir: Path | None = None,
    bin_dir: Path | None = None,
    reference_dir: Path | None = None,
    refresh: bool = False,
) -> dict[str, Any]:
    """All version sources as one JSON-safe dict; cached per process for the same folders (refresh=True re-collects)."""
    repo = repo_root or REPO_ROOT
    tools = tools_dir or Path(os.environ.get("WGS_TOOLS_DIR", str(DEFAULT_TOOLS_DIR)))
    key = (str(repo), str(tools), str(bin_dir or DEFAULT_BIN_DIR), str(reference_dir or repo / "data" / "reference"))
    if refresh or key not in _cache:
        _cache[key] = _collect(repo, tools, bin_dir or DEFAULT_BIN_DIR, reference_dir or repo / "data" / "reference")
    return _cache[key]


def _word(value: Any) -> str:
    return str(value) if value else NOT_FOUND


def header_block(
    label: str = "",
    identity_line: str | None = None,
    versions: dict[str, Any] | None = None,
    run_date: str | None = None,
    extra_lines: list[str] | None = None,
) -> str:
    """Markdown lines for the top of a report: run date, pipeline commit, tool and data versions, identity line.

    `label` is shown only when given. `identity_line` is Step 3's one-line result, filled in by the caller (W-24);
    None leaves the identity line out. `extra_lines` go last, as given (the couple reports' one identity line per
    partner). `versions` defaults to collect_versions(); pass a stored snapshot meta "versions" dict to head a
    re-render with the versions of the run it shows. Every line but the last ends in a markdown line break.
    """
    v = versions if versions is not None else collect_versions()
    tools = v.get("tools", {})
    conda = v.get("conda", {})
    ref = v.get("reference", {})

    def tool(name: str, conda_name: str = "") -> str:
        got = tools.get(name, NOT_FOUND)
        return got if got != NOT_FOUND else conda.get(conda_name or name.lower(), NOT_FOUND)

    lines = []
    if label:
        lines.append(f"**Sample:** {label}")
    lines.append(f"**Run date:** {run_date or datetime.date.today().isoformat()} | "
                 f"**Pipeline commit:** {_word(v.get('pipeline_commit'))}")
    lines.append(f"**Tools:** bcftools {tool('bcftools')} | samtools {tool('samtools')} | plink2 {tool('plink2')} | "
                 f"VEP {tool('vep', 'ensembl-vep')} | PharmCAT {tool('pharmcat_pipeline', 'pharmcat')} | "
                 f"T1K {tool('run-t1k', 't1k')} | ExpansionHunter {tool('ExpansionHunter', 'expansionhunter')}")
    pgs = v.get("pgs_files") or {}
    lines.append(f"**Data:** ClinVar {ref.get('clinvar_date') or NOT_FOUND} | GenCC {ref.get('gencc_date') or NOT_FOUND} | "
                 f"GENCODE {ref.get('gencode_release') or NOT_FOUND} | HLA database {_word(v.get('hla_database'))} | "
                 f"{len(pgs)} PGS score file(s)")
    if identity_line:
        lines.append(f"**Identity check:** {identity_line}")
    lines.extend(extra_lines or [])
    # Two trailing spaces are a markdown line break: without them a viewer runs the lines into one paragraph
    return "  \n".join(lines) + "\n"


def report_heading(
    title: str, label: str, reports_dir: Path, run_date: str | None, versions: dict[str, Any] | None = None
) -> list[str]:
    """A one-sample report's opening lines: its title (prefixed when the VCF sex check failed) and header_block with
    that sample's Step 3 identity line."""
    from .identity import identity_line, identity_title_prefix, load_identity_qc

    qc = load_identity_qc(reports_dir)
    header = header_block(label, identity_line=identity_line(qc), versions=versions, run_date=run_date)
    return [f"# {identity_title_prefix(qc)}{title}", "", header.rstrip("\n")]
