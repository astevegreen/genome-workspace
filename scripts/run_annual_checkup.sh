#!/usr/bin/env bash
set -euo pipefail

# Annual Checkup Runner:
#   1. Ensures references exist (or refreshes ClinVar & GenCC when --refresh-refs is passed)
#   2. Runs the per-sample pipeline for every sample listed in config/samples.tsv
#   3. Runs joint couple screening + auto-generates plain_language_summary.md
#   4. Writes each sample's annual snapshot (data/snapshots/<label>/<date>.json) and changes_since_last_run.md (Step 13)
#   5. Renders every report .md to PDF (Step 12)
# A sample whose run fails doesn't stop the others or steps 3-5; the script then exits 1 at the end and names it.
#
# Usage:
#   bash scripts/run_annual_checkup.sh                 # Re-run with current local references
#   bash scripts/run_annual_checkup.sh --refresh-refs  # Annual refresh of ClinVar & GenCC first
#   bash scripts/run_annual_checkup.sh --include-apoe  # Also show APOE in the couple plain summary (off by default)

REFRESH_FLAG=""
APOE_FLAG=""
for arg in "$@"; do
  case "${arg}" in
    --refresh-refs) REFRESH_FLAG="--refresh" ;;
    --include-apoe) APOE_FLAG="--include-apoe" ;;
    *) echo "Unknown option: ${arg} (use --refresh-refs or --include-apoe)" >&2; exit 1 ;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

SAMPLES_TSV="config/samples.tsv"
if [[ ! -f "${SAMPLES_TSV}" ]]; then
  echo "ERROR: ${SAMPLES_TSV} not found." >&2
  exit 1
fi

echo "============================================================"
echo "Step A: Checking / Updating Reference Databases..."
bash scripts/setup_references.sh ${REFRESH_FLAG:+"${REFRESH_FLAG}"}

MALE_LABEL=""
FEMALE_LABEL=""
LABELS=()
FAILED=()
COUPLE_FAILED=()  # --run-failed options for Step 8
NOTES=()          # failed or unexpectedly skipped steps that don't make the run fail, one line each
# '|| [[ -n ... ]]': read fails on a last line without a newline, which would silently drop that sample
while IFS=$'\t' read -r label sample_id sex _rest || [[ -n "${label}" ]]; do
  label="${label%$'\r'}"
  sex="${sex%$'\r'}"
  [[ -z "${label}" || "${label}" == "label" ]] && continue
  # </dev/null: a tool inside run_sample.sh otherwise reads the rest of samples.tsv from stdin and ends this loop
  if ! bash scripts/run_sample.sh "${label}" < /dev/null; then
    echo "[${label}] run_sample.sh failed; continuing. Reports for ${label} may be from an earlier run." >&2
    FAILED+=("${label}")
    COUPLE_FAILED+=(--run-failed "${label}")
  fi
  LABELS+=("${label}")
  # Steps run_sample.sh recorded as skipped or failed (results/<label>/run_status.json, one step per line); a skip by
  # design ("expected": true: no PRS references built, no alignment linked) is left out
  if [[ -f "results/${label}/run_status.json" ]]; then
    while IFS= read -r note; do NOTES+=("${label}: ${note}"); done < <(
      sed -n -e '/"expected": true/d' \
        -e 's/^ *"step_0*\([0-9]*\)": {"state": "\(skipped\|failed\)", "reason": "\(.*\)"}.*$/step \1 \2: \3/p' \
        "results/${label}/run_status.json")
  fi
  if [[ "${sex}" == "M" && -z "${MALE_LABEL}" ]]; then
    MALE_LABEL="${label}"
  elif [[ "${sex}" == "F" && -z "${FEMALE_LABEL}" ]]; then
    FEMALE_LABEL="${label}"
  fi
done < "${SAMPLES_TSV}"

if [[ -n "${MALE_LABEL}" && -n "${FEMALE_LABEL}" ]]; then
  echo "============================================================"
  echo "Step B: Running Joint Couple Screening (${MALE_LABEL} + ${FEMALE_LABEL})..."
  if ! .venv-wsl/bin/python scripts/08_couple_carrier_screen.py --male "${MALE_LABEL}" --female "${FEMALE_LABEL}" "${COUPLE_FAILED[@]}" ${APOE_FLAG:+"${APOE_FLAG}"}; then
    echo "Step 8 failed; continuing. The couple reports may be from an earlier run." >&2
    FAILED+=("couple screening (Step 8)")
  fi
fi

echo "============================================================"
echo "Step C: Annual snapshot and 'what changed since the last run' report (Step 13)..."
for label in "${LABELS[@]}"; do
  RUN_FAILED=""
  for failed in "${FAILED[@]}"; do
    [[ "${failed}" == "${label}" ]] && RUN_FAILED="--run-failed"
  done
  .venv-wsl/bin/python scripts/13_annual_snapshot.py --sample "${label}" ${RUN_FAILED:+"${RUN_FAILED}"} || {
    echo "[${label}] Step 13 failed; the other reports are unaffected."
    NOTES+=("${label}: step 13 failed: the snapshot and changes_since_last_run.md were not updated")
  }
done

# Last, so the PDFs include the couple reports and Step 13's changes_since_last_run.md
.venv-wsl/bin/python scripts/12_render_pdfs.py || {
  echo "Step 12 failed; the Markdown reports are unaffected."
  NOTES+=("all samples: step 12 (final PDF render) failed: the Markdown reports are unaffected")
}

echo "============================================================"
if [[ "${#FAILED[@]}" -gt 0 ]]; then
  echo "Annual checkup finished with failures:" >&2
  printf '  - %s\n' "${FAILED[@]}" >&2
  echo "Fix the cause (see the output above) and re-run." >&2
  exit 1
fi
if [[ "${#NOTES[@]}" -gt 0 ]]; then
  echo "Annual checkup complete, but these steps were skipped or failed:"
  printf '  - %s\n' "${NOTES[@]}"
  echo "Reports are in results/reports/."
  exit 0
fi
echo "Annual checkup complete! Reports are in results/reports/."
