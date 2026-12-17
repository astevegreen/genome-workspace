# Reproducible 30x WGS Annual Checkup & Carrier Screening Runbook

All commands run from the workspace root in **WSL2 Ubuntu** (or Linux).
Raw source directories configured in `config/samples.tsv` are treated as **strictly read-only**.

## 1. Annual Checkup (Recommended One-Command Workflow)

Once a year (or whenever you want to re-screen against newly curated clinical variants in NCBI ClinVar and GenCC):

```bash
bash scripts/run_annual_checkup.sh --refresh-refs
```

Add `--include-apoe` to also show both partners' *APOE* diplotypes in the couple plain summary; it is off by default (D-10).

What this does automatically:
1. **`scripts/setup_references.sh --refresh`** — Downloads fresh NCBI ClinVar GRCh38 (with MD5 verification) and GenCC Mode of Inheritance tables, re-normalizes ClinVar against the local GRCh38 FASTA, builds a compact clinical subset (`clinvar_clinical.norm.vcf.gz`) for fast C-level pre-filtering, and clears `api_cache.json` so gnomAD/Ensembl annotations refresh annually (reuses the static GRCh38 FASTA; builds the GENCODE CDS BED of the release named in `scripts/lib/constants.py`, now GENCODE 50 / Ensembl 116, and the same release's gene-bounds BED, which Step 4 uses for CNV/SV overlap so an SV touching only a UTR counts, if they are missing). A run without `--refresh` keeps the previous release's BED (GENCODE 46) when only that one is built; Steps 4, 5, 7 and 8 then use it, print a note, and their reports name the release used.
2. **`scripts/run_sample.sh <label>`** — For every sample in `config/samples.tsv`:
   - Compresses/indexes raw VCFs (`snp_indel.genome`, `cnv`, `sv`) if not already present in `data/processed/<label>/`, harmonizing `chr1` → `1` prefixes across all VCFs, and normalizes variants.
   - **Step 3 (`03_sample_identity_qc.py`):** Sample identity QC (`sample_identity_qc.md`). Re-genotypes about 2,700 of the VCF's own autosomal SNVs from the BAM (`bcftools mpileup | call`) and counts agreement: same person < 5% discordant, another person >= 20%; on a mismatch it also tries the BAM against the other samples' VCFs to name a swap. Checks genetic sex from chrX/chrY depth (BAM index) and the VCF's non-PAR chrX het/haploid calls against `config/samples.tsv`. On **FAIL**, Step 10 is skipped, earlier BAM results are kept off the Step 7/8/11 reports, and `run_sample.sh` exits 1 after the VCF-only steps. The BAM check is reused while the alignment link target and VCF are unchanged (`--force` re-runs it).
   - **Step 4 (`04_carrier_screen.py`):** Single-pass ClinVar GRCh38 (+ optional `custom_clinical.norm.vcf.gz`) indexing + `bcftools view -T` C-level pre-filtering + multi-gene GenCC MOI resolution + ACMG SF v3.3 (84 genes).
   - **Step 5 (`05_annotate_candidates.py`):** Cached gnomAD v4 + Ensembl enrichment (with retry/backoff and 365-day TTL) for P/LP and Conflicting P/LP hits, automated BA1/BS1 artifact & polymorphism flagging, and **unreported rare `HIGH`-impact LoF rescue** across all 84 ACMG SF v3.3 genes (with call-QC and ClinVar Benign/LB exclusion).
   - **Step 7 (`07_deep_analysis.py`):** GENCODE coding-exon CNV/SV filtering (reusing Step 4's ClinVar P/LP gene list and preserving full untruncated gene lists for couple matching), strict `FILTER == PASS` + conservative `MinDP`/`MIN_DP >= 10x` gVCF coverage audit, categorized Clinical / CPIC Tier-1 PGx / Common Trait genotyping (phased- and unphased-safe *APOE*; sex-aware X-linked *G6PD* using `sex` from `config/samples.tsv`; *MT-RNR1* aminoglycoside variants with heteroplasmy fraction), and **CPIC Medication Card** (`pgx_medication_card.md`).
   - **Step 9 (`09_polygenic_risk.py`, automatic once PRS references are built):** Gold-standard local Polygenic Risk Scores across 9 curated PGS Catalog GRCh38 traits, empirically calibrated against unrelated 1000 Genomes GRCh38 superpopulations via PLINK 2.0 (`polygenic_risk_report.md`). A failure doesn't stop the run; an earlier report then stays as it was. When `setup_prs_references.sh` is run again, it rebuilds the 1000G reference if its inputs or the build code changed.
   - **Step 10 (`10_bam_blind_spots.py`, only when `data/alignments/<label>/` holds a `.bam`/`.cram`):** BAM blind-spot callers: ExpansionHunter repeat expansions, SMNCopyNumberCaller (*SMN1*/*SMN2*), Cyrius (*CYP2D6*), T1K (HLA), the *UGT1A1* TA repeat and an SV/phasing check (`bam_blind_spots_report.md`; section 4). Skipped, keeping earlier BAM results, when Step 3 fails or no alignment link exists; with the link dangling (drive unplugged) it re-renders its report and card from cached caller results instead. It re-renders the medication card with this run's BAM results. A failure doesn't stop the run; earlier BAM results then stay as they were. Tools come from `scripts/setup_bam_tools.sh`.
   - **Step 11 (`11_pharmcat_crosscheck.py`):** PharmCAT cross-check of the medication card (`pharmcat_crosscheck.md`; section 5). Runs after Step 10 so it gets the Cyrius and T1K outside calls; skips itself when PharmCAT is not installed (`scripts/setup_pharmcat.sh`), and a failure leaves the medication card unaffected. The previous cross-check is then renamed to `.stale`, which Steps 12 and 13 ignore.
   - **Step 12 (`12_render_pdfs.py`):** renders every `results/reports/<label>/*.md` to a `.pdf` beside it (see section 6).
3. **`scripts/08_couple_carrier_screen.py`** — Runs sex-concordance QC, shared recessive SNV/indel and transparent SV+SV overlap checks (across full untruncated exonic SV gene lists), reciprocal partner coverage & Ensembl VEP novel-variant rescue, maternal X-linked/MT screening, AD/AD-AR & ACMG SF v3.3 screening, and **auto-generates `results/reports/couple/plain_language_summary.md`**.
4. **`scripts/13_annual_snapshot.py --sample <label>`** — For every sample, writes this run's snapshot and the "what changed since the last run" report (section 7).
5. **`scripts/12_render_pdfs.py`** — Renders every report `.md` to PDF, including the couple and Step 13 reports.

A sample whose run fails (a Step 3 failure included) doesn't stop the other samples or steps 3-5. The script then names
what failed and exits 1 at the end. That sample's reports may be from an earlier run, and the couple and Step 13 reports
say so.

`run_sample.sh` records each step's outcome (ok, skipped or failed, with a reason) in `results/<label>/run_status.json`
as the step finishes, so its own Step 12 front page (`00_start_here.md`) lists this run's skipped and failed steps. When
every sample ran, the annual run's last line lists the steps that failed or were skipped unexpectedly. Skips by design
are left out: Step 9 while the PRS references are not built, and Step 10 while no alignment file is linked.

## 2. Running Individual Steps

First-time setup of the Python environment (WSL2 Ubuntu; CI runs `uv sync --frozen --python 3.12`; `.python-version` pins 3.12):

```bash
# From the repo root in WSL2 Ubuntu (needs `uv`): create the environment from the lock file
UV_PROJECT_ENVIRONMENT=.venv-wsl uv sync --frozen --python 3.12
.venv-wsl/bin/python -m pytest tests/ -q   # check it works
```

```bash
# Refresh references only
bash scripts/setup_references.sh --refresh

# Run a single sample (e.g., partner_a or partner_b from config/samples.tsv)
bash scripts/run_sample.sh partner_a

# Run couple comparison + plain-language summary only
.venv-wsl/bin/python scripts/08_couple_carrier_screen.py --male partner_a --female partner_b

# One-time setup for Gold-Standard 1000G-calibrated Polygenic Risk Scores (~3.8 GB download)
bash scripts/setup_prs_references.sh

# One-time tool installs for Step 10 (BAM blind-spot callers) and Step 11 (PharmCAT)
bash scripts/setup_bam_tools.sh
bash scripts/setup_pharmcat.sh

# Single steps for one sample (run_sample.sh runs them in this order)
.venv-wsl/bin/python scripts/03_sample_identity_qc.py --sample partner_a
.venv-wsl/bin/python scripts/04_carrier_screen.py --sample partner_a
.venv-wsl/bin/python scripts/05_annotate_candidates.py --sample partner_a
.venv-wsl/bin/python scripts/07_deep_analysis.py --sample partner_a
.venv-wsl/bin/python scripts/09_polygenic_risk.py --sample partner_a
.venv-wsl/bin/python scripts/10_bam_blind_spots.py --sample partner_a --threads 4
.venv-wsl/bin/python scripts/11_pharmcat_crosscheck.py --sample partner_a
.venv-wsl/bin/python scripts/12_render_pdfs.py partner_a
.venv-wsl/bin/python scripts/13_annual_snapshot.py --sample partner_a

# Run automated unit tests
.venv-wsl/bin/python -m pytest tests/
```

## 3. Quality Control & Automated Artifact Filtering
- **Call QC Tiers (`04_carrier_screen.py`):**
  - **`HIGH`**: `FILTER == PASS`, `DP >= 10` (`>= 6` for a hemizygous call, i.e. a haploid `GT`), `GQ >= 20`, balanced `AB` (`0.25–0.75` for `HET`, `>= 0.85` for `HOM_ALT`/`HEMI_ALT`).
  - **`MODERATE`**: `FILTER == PASS` but any `HIGH` condition fails (including a missing `DP` or `GQ`) without a `LOW_CONFIDENCE` trigger.
  - **`LOW_CONFIDENCE`**: Failed caller `FILTER`, `DP < 6`, or severely skewed `AB < 0.20` (any zygosity). `GQ` never makes a call `LOW_CONFIDENCE`.
- **Automated BA1/BS1 Artifact Flagging (`scripts/lib/genomics.py`, applied in Step 5):**
  - Variants with gnomAD AF ≥ 5% (BA1), Autosomal Dominant hits with AF ≥ 1% (BS1), 0★ ClinVar entries with AF ≥ 0.5%, benign blood-group traits, or 0★ legacy somatic entries (a tumour condition and no curated MOI) are automatically demoted to a dedicated **Filtered Likely Artifacts & Common Polymorphisms** audit section rather than cluttering actionable tables.
- **Local API Cache (`data/reference/api_cache.json`):**
  - gnomAD v4 and Ensembl VEP responses are cached locally on disk so re-runs are fast and never confuse API timeouts with `"absent"`. Delete `data/reference/api_cache.json` if you ever want to force a fresh remote lookup.

## 4. BAM / CRAM Alignment Workflow
Place alignment files (or symlinks to them) in `data/alignments/<sample>/` (gitignored). Steps 3 and 10 use the
first `*.bam`, else the first `*.cram`:
- `data/alignments/partner_a/<sample>.cram` + `.cram.crai` (or `.bam` + `.bam.bai`)
- `data/alignments/partner_b/<sample>.cram` + `.cram.crai`

Having BAM/CRAM alignments locally will unlock:
1. **Repeat Expansions (*FMR1* Fragile X, *HTT*, *C9orf72*, *DMPK*, *FXN*, the *ATXN* loci and others; Step 10 classifies 32 loci):** `ExpansionHunter`
2. **Spinal Muscular Atrophy (*SMN1*/*SMN2* exon 7 & 2+0 carriers):** `SMNCopyNumberCaller`
3. **Full *CYP2D6* Star-Allele & CNV/Hybrid Calling:** `Cyrius` (the pipeline does not run Aldy)
4. **HLA Typing (*HLA-A*/*-B* CPIC hypersensitivity alleles `B*57:01`, `B*58:01`, `B*15:02`, `A*31:01`):** `T1K` (`--preset hla-wgs`), installed with its IPD-IMGT/HLA index by `bash scripts/setup_bam_tools.sh`. The same typing also gives celiac HLA-DQ2/DQ8 and HLA-B27 associations (Step 10 report, section 7).
5. ***UGT1A1\*28* Promoter TA Repeat (rs3064744; irinotecan, atazanavir):** counted in Step 10 (section 8) from read pairs that carry both flanking anchors (TA5 = \*36, TA6 = \*1, TA7 = \*28, TA8 = \*37). The diplotype is called only with >= 10 spanning read pairs and a log10 likelihood ratio >= 2 over the next-best pair (2% stutter model); the medication card combines it with the VCF's \*6, and Step 11 compares it with PharmCAT, whose UGT1A1 call otherwise rests on a gVCF reference block across the repeat.
6. **Visual Read-Level Verification & Cis/Trans Phasing:** `samtools tview` / IGV for any shared exonic SV calls (Section 2b of the couple report) or potential compound heterozygotes.

**CRAM input.** `scripts/bam_to_cram.sh <bam>` writes a no-reference CRAM 3.0 next to the BAM's real file and checks
it against the BAM (quickcheck, flagstat, idxstats, `samtools checksum -a`, region counts); it never changes the BAM.
Every Step 3 and Step 10 tool gives the same results on that CRAM as on the BAM. Two need workarounds
(`scripts/lib/alignment.py`):
- ExpansionHunter needs CRAM 3.0 rather than 3.1.
- T1K cannot read CRAM, so Step 10 passes it a temporary BAM of the HLA gene regions, every decoy, unplaced and EBV
  contig, and the unmapped reads.

Why the CRAM is not reference-based, and the backup checklist: [storage_backup.md](storage_backup.md).

## 5. PharmCAT Cross-Check of the Medication Card (Step 11)

One-time install (Java, bcftools 1.24 and PharmCAT 3.4.0 under `~/.local/opt/wgs_tools`):

```bash
bash scripts/setup_pharmcat.sh
```

Step 11 then runs at the end of `run_sample.sh` (or `.venv-wsl/bin/python scripts/11_pharmcat_crosscheck.py --sample <label>`). It:
- builds a PharmCAT input from the sample's variants plus explicit 0/0 calls where the gVCF has a PASS reference block of at least 10x (6x on male non-PAR chrX); every other absent position stays a no-call, never assumed reference;
- passes Step 10's Cyrius *CYP2D6* and untied T1K *HLA-A*/*HLA-B* calls as outside calls;
- compares PharmCAT gene by gene with `pgx_medication_card.tsv` and writes `results/reports/<label>/pharmcat_crosscheck.{md,tsv}`, with PharmCAT's own HTML/JSON/TSV reports in `pharmcat/`.

PharmCAT also reports genes the card lacks (for example *NAT2*, *IFNL3*, *RYR1*/*CACNA1S*, *CFTR*, *ABCG2*, *CYP3A4*).

PharmCAT runs from `data/processed/<label>/pharmcat/`, so its own `pharmcat.log` (it always writes the log to the
working directory) stays there and is replaced on every run. `pharmcat.log` is gitignored in case an older run left
one at the repo root.

## 6. PDF Copies of the Reports (Step 12)

`run_sample.sh` ends by rendering that sample's reports, and `run_annual_checkup.sh` ends by rendering every report
directory again, after Step 8 and Step 13, so the PDFs include the couple and "what changed" reports. To re-render by
hand:

```bash
.venv-wsl/bin/python scripts/12_render_pdfs.py            # every directory under results/reports/
.venv-wsl/bin/python scripts/12_render_pdfs.py partner_a couple # chosen directories only
```

Each `.md` is converted to print-styled HTML (Python-Markdown with tables; landscape US Letter when the report has a
table of 7 or more columns, portrait otherwise) and printed with headless Chrome, Edge or Chromium. The browser is
`$CHROME` if set, else the first of `chromium`, `chromium-browser`, `google-chrome`, `google-chrome-stable`,
`microsoft-edge`, or the Windows Chrome / Edge
install reached through WSL interop. The HTML and the browser profile live in a temporary folder under `data/tmp/`;
a PDF replaces the old one only once the browser has written a valid file. Each PDF ends with a "Rendered <date>
from <label>/<file>.md" line, so a stale copy is easy to spot.

## 7. What Changed Since the Last Annual Run (Step 13)

`run_annual_checkup.sh` ends each year by writing one snapshot per sample to `data/snapshots/<label>/<run_date>.json`
(gitignored under `data/`; back this folder up, since it is the only record of earlier years). A snapshot holds:
- run metadata: ClinVar release date, GenCC download date, PharmCAT version, pipeline git commit, identity QC status,
  and whether the sample's run or Step 11 failed;
- every carried variant that ClinVar classes P, LP, P/LP, conflicting or VUS at the time, found by looking the
  sample's normalized VCF up in the full ClinVar (not only Step 4's clinical subset), with VariationID, class,
  review status and stars, gene, condition, genotype and call QC (Step 4/5 QC tier and artifact flag when present);
- Step 5's unreported ACMG loss-of-function candidates;
- the medication card, the HLA disease associations and PharmCAT's calls, gene by gene.

Benign and likely benign variants are not tracked; one that turns P/LP shows up as a new finding. Because each
snapshot keeps the class ClinVar gave that year, `--refresh-refs` can keep replacing ClinVar in place.

It then diffs the snapshot against the latest earlier one and writes
`results/reports/<label>/changes_since_last_run.{md,tsv}` (and a PDF via Step 12):
- ClinVar reclassifications of carried variants, toward pathogenic first;
- new findings, and dropped findings with the reason: for a variant that is no longer tracked, the current ClinVar
  and VCF are checked, so it reads as a downgrade (e.g. now likely benign), "no longer in ClinVar", or "not called";
- review-status (star) changes without a class change;
- new or dropped loss-of-function candidates;
- medication-card, HLA and PharmCAT changes. A result missing because the identity QC or Step 11 failed says so instead of
  "removed".

With a single snapshot the report says there is nothing to compare yet. If ClinVar was not refreshed between the two
runs, the report says so. A snapshot is written once per run date (`--force` overwrites it). Two snapshot files can
be compared directly:

```bash
.venv-wsl/bin/python scripts/13_annual_snapshot.py --sample partner_a   --old data/snapshots/partner_a/2026-11-25.json --new data/snapshots/partner_a/2027-11-24.json --out-dir /tmp/diff
```
