#!/usr/bin/env python3
"""
Step 11: PharmCAT cross-check of the medication card.
  1. Builds a PharmCAT input VCF: the sample's variants near PharmCAT's defining positions, plus explicit
     0/0 calls where the gVCF shows a well-covered reference block (absent positions stay no-calls).
  2. Passes Step 10's Cyrius CYP2D6 and untied T1K HLA-A / HLA-B calls as PharmCAT outside calls.
  3. Runs pharmcat_pipeline (installed by scripts/setup_pharmcat.sh).
  4. Compares PharmCAT gene by gene with pgx_medication_card.tsv and writes
     results/reports/<label>/pharmcat_crosscheck.{md,tsv}, with PharmCAT's own reports in pharmcat/.
  5. Re-renders pgx_medication_card.md from the card TSV with a "PharmCAT" column in the section 2 table
     and PharmCAT's phenotypes in section 1b (genes only PharmCAT calls); the TSV is left as it is.
     If PharmCAT fails, the card is re-rendered without either, as Step 7 wrote it.
Skips cleanly when PharmCAT is not installed or Step 7 has not written the card yet.
"""

from __future__ import annotations

import argparse
import datetime
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.genomics import read_sample_sex
from lib.identity import bam_results_usable, load_bam_results, load_identity_qc
from lib.pgx import BAM_WITHHELD_IDENTITY_QC, render_pgx_medication_card
from lib.pharmcat import (
    REF_BLOCK_MIN_DP,
    build_outside_calls,
    card_pharmcat_labels,
    compare_card_with_pharmcat,
    describe_input_at,
    parse_calls_only_tsv,
    parse_phenotype_json,
    pharmcat_only_phenotypes,
    render_crosscheck_report,
    write_outside_calls,
    write_pharmcat_input,
)

REPO_ROOT = SCRIPT_DIR.parent
DEFAULT_TOOLS_DIR = Path.home() / ".local" / "opt" / "wgs_tools"


def find_pharmcat() -> tuple[str | None, Path | None]:
    """Return (pharmcat_pipeline path, positions VCF) or Nones when setup_pharmcat.sh has not run."""
    exe = shutil.which("pharmcat_pipeline") or str(Path.home() / ".local" / "bin" / "pharmcat_pipeline")
    if not Path(exe).exists():
        return None, None
    pc_dir = Path(os.environ.get("WGS_TOOLS_DIR", str(DEFAULT_TOOLS_DIR))) / "pharmcat"
    positions = [p for p in pc_dir.glob("pharmcat_positions_*.vcf.bgz") if "uniallelic" not in p.name]
    positions.sort(key=positions_sort_key)
    return exe, (positions[-1] if positions else None)


def positions_sort_key(path: Path) -> tuple[tuple[int, ...], str]:
    """Order positions files by the parsed version number (3.10 after 3.9), then by name."""
    version = path.name.removeprefix("pharmcat_positions_").removesuffix(".vcf.bgz")
    return tuple(int(n) for n in re.findall(r"\d+", version)), path.name


def set_aside_previous(rep_dir: Path) -> list[Path]:
    """Rename the last run's cross-check to <name>.stale, so a failed run can't leave it looking current.

    Step 12 and Step 13 ignore the .stale names. main() removes them once the new report is written.
    """
    stale: list[Path] = []
    for name in ("pharmcat_crosscheck.md", "pharmcat_crosscheck.tsv", "pharmcat_crosscheck.pdf", "pharmcat"):
        old, aside = rep_dir / name, rep_dir / f"{name}.stale"
        if old.exists():
            remove_path(aside)
            os.replace(old, aside)
        if aside.exists():
            stale.append(aside)
    return stale


# Columns of pgx_medication_card.tsv that render_pgx_medication_card reads (it also reads "source" when present)
CARD_RENDER_COLUMNS = ("tier", "gene", "diplotype", "phenotype", "drugs", "guidance")
_GENERATED = re.compile(r"^\*\*Generated:\*\* (.*?) \| \*\*Reference Basis:", re.MULTILINE)


def refresh_card(label: str, rep_dir: Path, rows: list[dict] | None, bam_withheld: bool = False) -> bool:
    """Re-render pgx_medication_card.md as Step 7 (or Step 10) last wrote it, plus the PharmCAT column and
    PharmCAT's phenotypes in section 1b.

    The inputs are the ones that render used: the entries in pgx_medication_card.tsv, which Steps 7 and 10 write
    from the same list in the same run (with each BAM-derived row's BAM run date and confidence), and the run date
    from the card's own "Generated" line. With rows=None the card goes back to its render without the column
    (section 1b then reads "PharmCAT not run").
    `bam_withheld` (the identity QC kept the BAM results out) names them withheld, as Step 7 does. The header's
    identity line comes from sample_identity_qc.json; with no such file the line is left out, as on a card rendered without
    it, so the re-render still matches Step 7's card apart from the column. Returns False,
    leaving the card alone, when either input is missing; the TSV is never rewritten.
    """
    card_md, card_tsv = rep_dir / "pgx_medication_card.md", rep_dir / "pgx_medication_card.tsv"
    if not card_md.exists() or not card_tsv.exists():
        print(f"[{label}] Medication card not updated: pgx_medication_card.md or .tsv is missing (run Step 7).")
        return False
    m = _GENERATED.search(card_md.read_text(encoding="utf-8"))
    df = pd.read_csv(card_tsv, sep="\t", dtype=str, keep_default_na=False)
    missing = [c for c in CARD_RENDER_COLUMNS if c not in df.columns]
    if m is None or missing:
        why = f"card TSV lacks {', '.join(missing)}" if missing else "card has no Generated line"
        print(f"[{label}] Medication card not updated: {why} (re-run Step 7).")
        return False
    entries = df.to_dict("records")
    labels = card_pharmcat_labels(rows) if rows is not None else None
    only = pharmcat_only_phenotypes(rows) if rows is not None else None
    withheld = BAM_WITHHELD_IDENTITY_QC if bam_withheld else None
    card_md.write_text(
        render_pgx_medication_card(label, {"run_date": m.group(1)}, entries, pharmcat=labels, bam_withheld=withheld,
                                   identity_qc=load_identity_qc(rep_dir), pharmcat_only=only),
        encoding="utf-8",
    )
    return True


def remove_path(path: Path) -> None:
    if path.is_dir():
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)


def set_aside_on_early_return(label: str, rep_dir: Path) -> None:
    """A run that cannot cross-check must not leave the last run's result looking current (Step 13 reads it).

    The old output is renamed to <name>.stale, as on the normal path, and the card goes back to its render
    without the PharmCAT column. Nothing is touched when there is no earlier cross-check.
    """
    if set_aside_previous(rep_dir):
        refresh_card(label, rep_dir, None)


def main() -> None:
    parser = argparse.ArgumentParser(description="Cross-check the medication card against PharmCAT")
    parser.add_argument("--sample", required=True, help="Sample label from config/samples.tsv")
    parser.add_argument("--min-ref-dp", type=int, default=REF_BLOCK_MIN_DP, help="Minimum gVCF reference-block depth for a 0/0 call")
    args = parser.parse_args()
    label = args.sample

    proc_dir = REPO_ROOT / "data" / "processed" / label
    rep_dir = REPO_ROOT / "results" / "reports" / label
    card_tsv = rep_dir / "pgx_medication_card.tsv"
    gvcf = proc_dir / "snp_indel.genome.vcf.gz"
    variants = proc_dir / "snp_indel.variants.norm.vcf.gz"

    exe, positions = find_pharmcat()
    if not exe or not positions:
        print(f"[{label}] PharmCAT not installed (run 'bash scripts/setup_pharmcat.sh' to enable Step 11).")
        set_aside_on_early_return(label, rep_dir)
        return
    missing = [p.name for p in (card_tsv, gvcf, variants) if not p.exists()]
    if missing:
        print(f"[{label}] Step 11 skipped: missing {', '.join(missing)} (run Steps 1-7 first).")
        set_aside_on_early_return(label, rep_dir)
        return

    stale = set_aside_previous(rep_dir)
    work = proc_dir / "pharmcat"
    if work.exists():
        shutil.rmtree(work)
    in_dir = work / "in"
    in_dir.mkdir(parents=True)
    input_vcf = in_dir / f"{label}.vcf.bgz"
    print(f"[{label}] Building PharmCAT input from the variants VCF and gVCF reference blocks...")
    male = read_sample_sex(REPO_ROOT / "config" / "samples.tsv", label) == "M"
    stats = write_pharmcat_input(variants, gvcf, positions, input_vcf, min_dp=args.min_ref_dp, male=male)

    bam = load_bam_results(rep_dir)
    bam_withheld = not bam_results_usable(rep_dir)
    if bam_withheld:
        print(f"[{label}] Sample identity QC failed: running PharmCAT without the BAM outside calls.")
    outside = build_outside_calls(bam)
    if outside:
        # pharmcat_pipeline copies *.outside.tsv only when its input is a directory, and pairs
        # <name>.outside.tsv with the VCF of the same base name
        write_outside_calls(in_dir / f"{label}.outside.tsv", outside)

    print(f"[{label}] Running PharmCAT (outside calls: {', '.join(sorted(outside)) or 'none'})...")
    out_dir = work / "out"
    cmd = [exe, str(in_dir), "-o", str(out_dir), "-bf", label, "-reporterJson", "-reporterHtml", "-reporterCallsOnlyTsv"]
    # PharmCAT's bundled logback.xml writes pharmcat.log (and daily rollovers) to a relative path, i.e. into the
    # working directory, so run it from the work dir: the log stays in data/processed/<label>/pharmcat/ instead
    # of the repo root. All paths in cmd are absolute, and pharmcat.jar is found next to the pipeline script.
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=work)
    tsvs = sorted(p for p in out_dir.glob("*.tsv") if not p.name.endswith(".outside.tsv")) if out_dir.exists() else []
    calls_tsv = tsvs[0] if tsvs else None
    if proc.returncode != 0 or calls_tsv is None:
        lines = [ln for ln in (proc.stdout + "\n" + proc.stderr).splitlines() if "bcf_hdr_check_sanity" not in ln]
        tail = "\n".join(lines)[-2500:].strip() or f"exit {proc.returncode}"
        print(f"[{label}] PharmCAT failed:\n{tail}", file=sys.stderr)
        # the earlier cross-check is set aside now, so the card must not point at it
        refresh_card(label, rep_dir, None, bam_withheld=bam_withheld)
        sys.exit(1)

    version = ""
    for line in (proc.stdout + "\n" + proc.stderr).splitlines():
        if "PharmCAT" in line and any(ch.isdigit() for ch in line):
            version = line.strip().removeprefix("PharmCAT version:").strip()
            break

    card_rows = pd.read_csv(card_tsv, sep="\t", dtype=str).fillna("").to_dict("records")
    tsv_rows = parse_calls_only_tsv(calls_tsv)
    pheno_json = out_dir / f"{label}.phenotype.json"
    pc_rows = parse_phenotype_json(pheno_json, tsv_rows) if pheno_json.exists() else tsv_rows
    rows = compare_card_with_pharmcat(
        card_rows, pc_rows, outside,
        ugt1a1_ta=(bam or {}).get("ugt1a1_ta_repeat"),
        ugt1a1_pharmcat_input=describe_input_at(input_vcf),
        bam_withheld=bam_withheld,
    )
    meta = {
        "run_date": datetime.date.today().isoformat(),
        "pharmcat_version": version or positions.name.removeprefix("pharmcat_positions_").removesuffix(".vcf.bgz"),
        "min_dp": args.min_ref_dp,
        **stats,
    }
    pd.DataFrame(rows).to_csv(rep_dir / "pharmcat_crosscheck.tsv", sep="\t", index=False)
    (rep_dir / "pharmcat_crosscheck.md").write_text(render_crosscheck_report(
        label, rows, meta, identity_qc=load_identity_qc(rep_dir) or {}), encoding="utf-8")

    keep = rep_dir / "pharmcat"
    if keep.exists():
        shutil.rmtree(keep)
    keep.mkdir()
    for f in out_dir.iterdir():
        if f.suffix in (".html", ".json", ".tsv") and not f.name.endswith(".outside.tsv"):
            shutil.copy2(f, keep / f.name)
    for p in stale:
        remove_path(p)
    if refresh_card(label, rep_dir, rows, bam_withheld=bam_withheld):
        print(f"[{label}] Medication card updated with the PharmCAT column and section 1b.")
    disagree = sum(1 for r in rows if r["status"] == "DISAGREE")
    print(f"[{label}] PharmCAT cross-check written to {rep_dir / 'pharmcat_crosscheck.md'} ({disagree} disagreement(s)).")


if __name__ == "__main__":
    main()
