#!/usr/bin/env bash
set -euo pipefail

# Reproducible end-to-end single-sample runner using config/samples.tsv
# Usage: bash scripts/run_sample.sh <sample_label> [--force-norm]

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 <sample_label> [--force-norm]" >&2
  exit 1
fi

LABEL="$1"
FORCE_NORM=0
for arg in "${@:2}"; do
  case "${arg}" in
    --force-norm) FORCE_NORM=1 ;;
    *) echo "Unknown option: ${arg} (use --force-norm)" >&2; exit 1 ;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

SAMPLES_TSV="config/samples.tsv"
if [[ ! -f "${SAMPLES_TSV}" ]]; then
  echo "ERROR: ${SAMPLES_TSV} not found. Copy config/samples.tsv.example first." >&2
  exit 1
fi

# awk joins the fields with the unit separator (0x1f), which is not IFS whitespace, so an empty field in samples.tsv
# stays empty and the later columns keep their place (a tab separator would collapse them).
# '|| true': read fails when the label is missing, and set -e would exit before the error message below.
# The awk strips a trailing CR, so a samples.tsv saved with Windows line endings still gives a clean SV_VCF path.
IFS=$'\x1f' read -r _lbl SAMPLE_ID SEX RAW_DIR SNP_VCF CNV_VCF SV_VCF < <(
  awk -F'\t' -v target="${LABEL}" '{sub(/\r$/, "")} NR>1 && $1==target {
    out = $1; for (i = 2; i <= 7; i++) out = out "\037" $i; print out; exit }' "${SAMPLES_TSV}"
) || true

if [[ -z "${SAMPLE_ID:-}" ]]; then
  echo "ERROR: Sample '${LABEL}' not found in ${SAMPLES_TSV}" >&2
  exit 1
fi

PROCESSED_DIR="data/processed/${LABEL}"
QC_DIR="results/qc/${LABEL}"
REFERENCE_DIR="data/reference"
FASTA_BGZ="${REFERENCE_DIR}/GRCh38.primary_assembly.fa.bgz"
CHR_MAP="${REFERENCE_DIR}/chr_to_nochr.map"
PRIMARY_CHROMS="1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,X,Y,MT"
THREADS="${THREADS:-4}"

mkdir -p "${PROCESSED_DIR}" "${QC_DIR}" "results/reports/${LABEL}" "data/alignments/${LABEL}"

# Per-step status for this run in results/<label>/run_status.json: ok, skipped or failed, with a short reason. A skip
# by design (no PRS references built, no alignment linked) also carries "expected": true, so the annual run's last
# line leaves it out. The file is rewritten (temp file + mv) at the start, after every step, so Step 12's front page
# reads this run's outcomes, and when the script exits, also after a fatal step: "in_progress" is true and
# "exit_code" null until then. Steps 9 and 10 stay non-fatal; this only records them.
RUN_STARTED_EPOCH="$(date +%s)"  # Step 12 compares each report's mtime with this to flag reports not refreshed in this run
STATUS_DIR="results/${LABEL}"
STATUS_FILE="${STATUS_DIR}/run_status.json"
STEP_STATUS=()
json_str() { printf '%s' "$1" | sed -e 's/\\/\\\\/g' -e 's/"/\\"/g'; }
write_status_file() {  # write_status_file <in_progress: true|false> <exit code, or null>
  mkdir -p "${STATUS_DIR}"
  local tmp="${STATUS_FILE}.tmp.$$" i
  {
    printf '{\n  "label": "%s",\n  "run_date": "%s",\n  "started_at": %d,\n  "in_progress": %s,\n  "exit_code": %s,\n  "steps": {\n' \
      "$(json_str "${LABEL}")" "$(date +%F)" "${RUN_STARTED_EPOCH}" "$1" "$2"
    for i in "${!STEP_STATUS[@]}"; do
      if [[ "${i}" -lt $((${#STEP_STATUS[@]} - 1)) ]]; then printf '%s,\n' "${STEP_STATUS[$i]}"; else printf '%s\n' "${STEP_STATUS[$i]}"; fi
    done
    printf '  }\n}\n'
  } > "${tmp}" && mv -f "${tmp}" "${STATUS_FILE}"
}
record_step() {  # record_step <step number> <ok|skipped|failed> <reason> [expected]
  local expected=""
  [[ "${4:-}" == expected ]] && expected='"expected": true, '
  STEP_STATUS+=("$(printf '    "step_%02d": {"state": "%s", %s"reason": "%s"}' "$1" "$2" "${expected}" "$(json_str "$3")")")
  write_status_file true null
}
write_run_status() {
  local code=$?
  trap - EXIT
  write_status_file false "${code}"
  exit "${code}"
}
write_status_file true null
trap write_run_status EXIT

# Move a skipped step's old report files aside (never deleted); a same-named file already there gets a date suffix.
set_aside_superseded() {  # set_aside_superseded <file name>...
  local rep="results/reports/${LABEL}" sup="results/reports/${LABEL}/superseded" f dest
  for f in "$@"; do
    [[ -e "${rep}/${f}" ]] || continue
    mkdir -p "${sup}"
    dest="${sup}/${f}"
    [[ -e "${dest}" ]] && dest="${sup}/${f%.*}.$(date +%F).${f##*.}"
    [[ -e "${dest}" ]] && dest="${dest}.$(date +%H%M%S)"
    mv "${rep}/${f}" "${dest}"
  done
}

echo "============================================================"
echo "Running pipeline for sample: ${LABEL} (${SAMPLE_ID}, sex=${SEX})"
echo "Read-only source dir: ${RAW_DIR}"

SNP_RECOPIED=0
index_raw_vcf() {
  local tag="$1"
  local fname="$2"
  local raw_path="${RAW_DIR}/${fname}"
  local out_gz="${PROCESSED_DIR}/${tag}.vcf.gz"
  local header_file="${QC_DIR}/${tag}.header.txt"
  local src_record="${out_gz}.src"  # "<mtime> <size>" of the source VCF when the local copy was made

  # The copy is reused only when the source's mtime and size match the record; a re-issued vendor VCF, or a copy
  # made before the record existed, is re-copied.
  local src_now="" reuse=0
  [[ -r "${raw_path}" ]] && src_now="$(stat -c '%Y %s' "${raw_path}")"
  if [[ -f "${out_gz}" && -f "${out_gz}.tbi" && -f "${src_record}" && -n "${src_now}" \
        && "$(cat "${src_record}")" == "${src_now}" ]]; then
    reuse=1
  fi
  if [[ "${reuse}" -eq 0 && -z "${src_now}" && -f "${out_gz}" && -f "${out_gz}.tbi" ]]; then
    # Source unreachable (the raw VCFs sit on a network drive): keep the working copy and its record as they are.
    echo "[${LABEL}:${tag}] WARNING: source VCF not readable (${raw_path}); reusing the existing copy, which may be out of date" >&2
  elif [[ "${reuse}" -eq 1 ]]; then
    echo "[${LABEL}:${tag}] Already indexed: ${out_gz}"
  else
    if [[ ! -r "${raw_path}" ]]; then
      echo "ERROR: Cannot read ${raw_path}" >&2
      exit 1
    fi
    if [[ -f "${out_gz}" ]]; then
      echo "[${LABEL}:${tag}] Source VCF is new or changed (or has no recorded size and date); re-copying: ${out_gz}"
      [[ "${tag}" == "snp_indel.genome" ]] && SNP_RECOPIED=1
      rm -f "${out_gz}" "${out_gz}.tbi" "${header_file}"
    fi
    if [[ ! -r "${raw_path}" ]]; then
      echo "ERROR: Cannot read ${raw_path}" >&2
      exit 1
    fi
    if [[ ! -f "${header_file}" ]]; then
      awk '/^#/ {print; next} {exit}' "${raw_path}" > "${header_file}"
    fi
    local has_chr
    has_chr="$(awk '/^##contig=<ID=chr/ {print "yes"; exit} /^[^#]/ {if ($1 ~ /^chr/) print "yes"; exit}' "${raw_path}")"
    if [[ "${has_chr}" == "yes" ]]; then
      echo "[${LABEL}:${tag}] Harmonizing 'chr' contigs + bgzip (-@ ${THREADS}) + tabix -> ${out_gz}"
      bcftools annotate --threads "${THREADS}" --rename-chrs "${CHR_MAP}" -Oz -o "${out_gz}" "${raw_path}"
    else
      echo "[${LABEL}:${tag}] bgzip (-@ ${THREADS}) + tabix -> ${out_gz}"
      bgzip -@ "${THREADS}" -c "${raw_path}" > "${out_gz}"
    fi
    tabix -f -p vcf "${out_gz}"
    printf '%s\n' "${src_now}" > "${src_record}"
  fi
  bcftools index -s "${out_gz}" > "${QC_DIR}/${tag}.contigs.tsv"
}

index_raw_vcf "snp_indel.genome" "${SNP_VCF}"
index_raw_vcf "cnv" "${CNV_VCF}"
index_raw_vcf "sv" "${SV_VCF}"

VAR_NORM="${PROCESSED_DIR}/snp_indel.variants.norm.vcf.gz"
GVCF_IN="${PROCESSED_DIR}/snp_indel.genome.vcf.gz"
if [[ "${FORCE_NORM}" -eq 1 || "${SNP_RECOPIED}" -eq 1 || ! -f "${VAR_NORM}" || ! -f "${VAR_NORM}.tbi" ]]; then
  echo "[${LABEL}] Extracting variant-only VCF & running bcftools norm -> ${VAR_NORM}"
  # index_raw_vcf has already renamed any 'chr' contigs in GVCF_IN
  bcftools view --threads "${THREADS}" -r "${PRIMARY_CHROMS}" -e 'ALT="."' -Ou "${GVCF_IN}" \
    | bcftools norm --threads "${THREADS}" -m -any -f "${FASTA_BGZ}" -c w -Oz -o "${VAR_NORM}"
  tabix -f -p vcf "${VAR_NORM}"
  echo "[${LABEL}] Normalized variant records: $(bcftools index -n "${VAR_NORM}")"
else
  echo "[${LABEL}] Already normalized: ${VAR_NORM} ($(bcftools index -n "${VAR_NORM}") records)"
fi

# Step 3 runs before anything reads the BAM results: a failure blocks Step 10, keeps earlier BAM results off the
# Step 7/8/11 reports, and makes this script exit 1 at the end (the VCF-only steps still run).
IDENTITY_OK=1
echo "[${LABEL}] Running Step 3 (sample identity QC: BAM vs VCF genotypes, genetic sex vs samples.tsv)..."
if ! .venv-wsl/bin/python scripts/03_sample_identity_qc.py --sample "${LABEL}"; then
  IDENTITY_OK=0
  record_step 3 failed "sample identity QC failed"
else
  record_step 3 ok ""
fi

echo "[${LABEL}] Running Step 4 (ClinVar + GenCC + ACMG SF v3.3 screening)..."
.venv-wsl/bin/python scripts/04_carrier_screen.py --sample "${LABEL}"
record_step 4 ok ""

echo "[${LABEL}] Running Step 5 (cached gnomAD v4 + Ensembl + novel ACMG LoF rescue)..."
.venv-wsl/bin/python scripts/05_annotate_candidates.py --sample "${LABEL}"
record_step 5 ok ""

echo "[${LABEL}] Running Step 7 (exonic CNV/SV, strict PASS gVCF coverage, PGx & CPIC Medication Card)..."
.venv-wsl/bin/python scripts/07_deep_analysis.py --sample "${LABEL}"
record_step 7 ok ""

if [[ -f "data/reference/prs/ref_distributions.json" ]]; then
  echo "[${LABEL}] Running Step 9 (1000G-calibrated Polygenic Risk Scores)..."
  if .venv-wsl/bin/python scripts/09_polygenic_risk.py --sample "${LABEL}"; then
    record_step 9 ok ""
  else
    echo "[${LABEL}] Step 9 failed; an earlier polygenic risk report, if there is one, was not updated."
    record_step 9 failed "Step 9 exited with an error; an earlier PRS report, if any, was not updated"
  fi
else
  # Not built: an old PRS report is stale, so it moves to superseded/ and Step 12 does not render it as if fresh
  set_aside_superseded polygenic_risk_report.md polygenic_risk_report.pdf polygenic_risk_scores.tsv polygenic_risk_scores.json
  record_step 9 skipped "PRS reference distributions not built; any earlier PRS report moved to superseded/" expected
  echo "[${LABEL}] PRS reference distributions not built yet (run 'bash scripts/setup_prs_references.sh' to enable Step 9)."
fi

ALIGN_FOUND="$(find "data/alignments/${LABEL}" -maxdepth 1 \( -type f -o -type l \) \( -name '*.bam' -o -name '*.cram' \) 2>/dev/null | head -n 1 || true)"
if [[ -n "${ALIGN_FOUND}" && "${IDENTITY_OK}" -eq 0 ]]; then
  echo "[${LABEL}] SKIPPING Step 10: sample identity QC failed (see results/reports/${LABEL}/sample_identity_qc.md)." >&2
  record_step 10 skipped "sample identity QC failed"
elif [[ -n "${ALIGN_FOUND}" ]]; then
  echo "[${LABEL}] Alignment file detected: ${ALIGN_FOUND} (Step 3 wrote ${QC_DIR}/bam.idxstats.tsv)"
  echo "[${LABEL}] Running Step 10 (BAM blind-spot callers: ExpansionHunter, SMNCopyNumberCaller, Cyrius, T1K, UGT1A1 TA repeat, SV/phasing check)..."
  if .venv-wsl/bin/python scripts/10_bam_blind_spots.py --sample "${LABEL}" --threads "${THREADS}"; then
    record_step 10 ok ""
  else
    echo "[${LABEL}] Step 10 failed; earlier BAM results, if there are any, were not updated."
    record_step 10 failed "Step 10 exited with an error; earlier BAM results, if any, were not updated"
  fi
else
  record_step 10 skipped "no alignment file linked in data/alignments/${LABEL}/; earlier BAM results kept" expected
  echo "[${LABEL}] No BAM/CRAM alignment file found in data/alignments/${LABEL}/ (skipping alignment-based blind-spot callers)."
fi

# Step 11 runs after Step 10 so PharmCAT gets the Cyrius CYP2D6 and T1K HLA outside calls; it skips itself without PharmCAT
echo "[${LABEL}] Running Step 11 (PharmCAT cross-check of the medication card)..."
if .venv-wsl/bin/python scripts/11_pharmcat_crosscheck.py --sample "${LABEL}"; then
  record_step 11 ok ""
else
  echo "[${LABEL}] Step 11 failed; the medication card is unaffected."
  record_step 11 failed "Step 11 exited with an error; the medication card is unaffected"
fi

echo "[${LABEL}] Running Step 12 (render every report .md to PDF)..."
if .venv-wsl/bin/python scripts/12_render_pdfs.py "${LABEL}"; then
  record_step 12 ok ""
else
  echo "[${LABEL}] Step 12 failed; the Markdown reports are unaffected."
  record_step 12 failed "Step 12 exited with an error; the Markdown reports are unaffected"
fi

echo "============================================================"
if [[ "${IDENTITY_OK}" -eq 0 ]]; then
  echo "Pipeline for ${LABEL} FAILED sample identity QC: BAM-based results were not used." >&2
  echo "Fix the data/alignments/${LABEL}/ link or the sex in config/samples.tsv, then re-run." >&2
  exit 1
fi
echo "Pipeline complete for ${LABEL}!"
