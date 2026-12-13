# Personal 30x WGS Bioinformatics Workspace

Reproducible local workspace for annual personal & couple carrier screening, ACMG SF v3.3 actionable variant analysis, and pharmacogenomics (CPIC genes including *G6PD*, *MT-RNR1*, and BAM-based *CYP2D6* and HLA typing), plus HLA disease associations (celiac HLA-DQ2/DQ8, HLA-B27) and a PharmCAT cross-check of the medication card, on 30x Whole Genome Sequencing (GRCh38) data, with BAM/CRAM alignment support.

## Quick Start: Annual Checkup (WSL2 Ubuntu)

```bash
# Re-run the full pipeline with the latest ClinVar & GenCC databases:
bash scripts/run_annual_checkup.sh --refresh-refs

# Or re-run with currently downloaded local references:
bash scripts/run_annual_checkup.sh
```

Reports are written to `results/reports/<sample>/` and `results/reports/couple/` (including the auto-generated `plain_language_summary.md`). Each annual run also writes a per-sample snapshot to `data/snapshots/` and a `changes_since_last_run.md` report against the previous year (Step 13). Step 12 renders a `.pdf` beside every report `.md` with headless Chrome, Edge or Chromium (the Windows builds work from WSL).

## Privacy & Read-Only Policy
- Raw source directories configured in `config/samples.tsv` are treated as **strictly read-only**.
- `.gitignore` excludes `data/`, `results/`, `config/samples.tsv`, `config/paths.env`, all genomic/report file formats (`*.vcf*`, `*.bam*`, `*.cram*`, `*.fastq*`, PLINK files, `*.tsv`, `*.csv`, `*.pdf`, `*.html`), and the pipeline's report and result files by name wherever they land.
- Never commit personal variant data or clinical reports.

## Directory Structure
- `config/` — Sample registry (`samples.tsv.example` committed; `samples.tsv` gitignored).
- `data/processed/<sample>/` — `bgzip`-compressed, `tabix`-indexed, and normalized personal VCFs.
- `data/alignments/<sample>/` — BAM or CRAM + index (symlinks to the external drive). `scripts/bam_to_cram.sh` converts a BAM to a verified CRAM; see [docs/storage_backup.md](docs/storage_backup.md) for the conversion and backup checklist.
- `data/reference/` — ClinVar GRCh38, GenCC MOI, GRCh38 FASTA, GENCODE CDS BED (release set in `scripts/lib/constants.py`), and local API cache (`api_cache.json`).
- `scripts/` — Reproducible pipeline entry points (`run_annual_checkup.sh`, `run_sample.sh`), the numbered steps `03`–`13` (step list in [docs/pipeline.md](docs/pipeline.md) section 1), setup scripts (`setup_references.sh`, `setup_prs_references.sh`, and the tool installs `setup_bam_tools.sh` and `setup_pharmcat.sh`), and the shared Python library (`scripts/lib/`).
- `data/snapshots/<sample>/` — One JSON snapshot per annual run, which Step 13 diffs against the previous one.
- `tests/` — Automated unit tests (`pytest`).
- `results/qc/<sample>/` — Header snapshots and contig summaries.
- `results/reports/` — Per-sample and couple screening reports.
- `docs/` — Pipeline runbook ([docs/pipeline.md](docs/pipeline.md)), short-read WGS blind-spot guide ([docs/wgs_blind_spots.md](docs/wgs_blind_spots.md)), storage and backup checklist ([docs/storage_backup.md](docs/storage_backup.md)), and open build items ([docs/follow-ups.md](docs/follow-ups.md)).
- `tools/` — Node helpers for Claude Code handoff notes and hooks (tests: `node --test tools/`).

## Environment (WSL2 Ubuntu)
- Native bioinformatics tools: `bcftools`, `tabix` (`bgzip`/`tabix`), `samtools`, `bedtools`.
- Optional tools: PLINK 2.0 for Step 9 (`setup_prs_references.sh`), the Step 10 BAM callers (`setup_bam_tools.sh`: ExpansionHunter, SMNCopyNumberCaller, Cyrius, T1K), PharmCAT for Step 11 (`setup_pharmcat.sh`), and headless Chrome, Edge or Chromium for the Step 12 PDFs.
- Python environment: managed with `uv` (`.venv-wsl/`, Python 3.12 with `pysam`, `pandas`, `requests`, `markdown`, `pytest`).

To build it on a fresh checkout (CI does the same with `uv sync --frozen --python 3.12`; `.python-version` pins 3.12):

```bash
# From the repo root in WSL2 Ubuntu (needs `uv`): create the environment from the lock file
UV_PROJECT_ENVIRONMENT=.venv-wsl uv sync --frozen --python 3.12
.venv-wsl/bin/python -m pytest tests/ -q   # check it works
```
