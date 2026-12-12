#!/usr/bin/env bash
set -euo pipefail

# Gold-Standard PRS Reference Setup
# Downloads:
#   1. PLINK 2.0 binary (into .venv-wsl/bin/plink2 if missing)
#   2. 1000 Genomes Project Phase 3 GRCh38 high-coverage PLINK2 panel (~3.8 GB one-time)
#   3. Curated PGS Catalog GRCh38 harmonized scoring files (9 clinical traits)
# Then builds cached 1000G empirical reference distributions via scripts/09_polygenic_risk.py --build-ref.
#
# Usage:
#   bash scripts/setup_prs_references.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

PRS_DIR="data/reference/prs"
KG_DIR="${PRS_DIR}/1000g_hg38"
SCORES_DIR="${PRS_DIR}/scores"
mkdir -p "${KG_DIR}" "${SCORES_DIR}"

# Check a finished download (<out>.part) and rename it to its real name; a damaged one is deleted.
# Usage: keep_verified <out> <check command...>, where the command gets <out>.part as its last argument
keep_verified() {
  local out="$1"; shift
  if [[ ! -s "${out}.part" ]] || ! "$@" "${out}.part" > /dev/null; then
    echo "ERROR: incomplete or damaged download for ${out}; run this script again." >&2
    rm -f "${out}.part"
    exit 1
  fi
  mv -f "${out}.part" "${out}"
}

# Pins (W-32b). The plink2 build below is pinned by its dated release file name (20261107). The PLINK 2.0 site
# publishes no sha256 or md5 for it (the page lists none and the S3 object has no .sha256 file), so there is no
# checksum check for plink2. The 1000 Genomes files come from the PLINK 2.0 resources page's Dropbox links, which
# publish no checksums either; they are checked only by plink2 decompressing them and by the psam header test.
PLINK2=".venv-wsl/bin/plink2"
if [[ ! -x "${PLINK2}" ]]; then
  echo "[1/4] Installing PLINK 2.0 into ${PLINK2}..."
  PLINK_TMP="$(mktemp -d)"
  trap 'rm -rf "${PLINK_TMP}"' EXIT
  curl -fL --retry 3 -o "${PLINK_TMP}/plink2.zip" "https://s3.amazonaws.com/plink2-assets/beta1/plink2_linux_x86_64_20261107.zip"
  python3 -m zipfile -e "${PLINK_TMP}/plink2.zip" "${PLINK_TMP}/extract"
  chmod +x "${PLINK_TMP}/extract/plink2"
  mv "${PLINK_TMP}/extract/plink2" "${PLINK2}"
else
  echo "[1/4] PLINK 2.0 ready: $("${PLINK2}" --version)"
fi

# 2. 1000 Genomes GRCh38 PLINK2 reference panel (official PLINK 2.0 resources)
PGEN_ZST="${KG_DIR}/all_hg38.pgen.zst"
PGEN="${KG_DIR}/all_hg38.pgen"
PVAR_ZST="${KG_DIR}/all_hg38_noannot.pvar.zst"
PSAM="${KG_DIR}/hg38_corrected.psam"
KING_OUT="${KG_DIR}/deg2_hg38.king.cutoff.out.id"

if [[ ! -f "${PGEN}" ]]; then
  if [[ ! -f "${PGEN_ZST}" ]]; then
    echo "[2/4] Downloading 1000 Genomes GRCh38 pgen (~3.2 GB, one-time)..."
    curl -fL --retry 5 -C - -o "${PGEN_ZST}.part" "https://www.dropbox.com/s/e5n8yr4n7y91fyp/all_hg38.pgen.zst?dl=1"
    mv -f "${PGEN_ZST}.part" "${PGEN_ZST}"  # verified by the decompression below
  fi
  echo "[2/4] Decompressing all_hg38.pgen.zst via plink2..."
  # Via a .part file: an interrupted decompression must not leave a truncated pgen that the check above accepts
  "${PLINK2}" --zst-decompress "${PGEN_ZST}" > "${PGEN}.part"
  mv -f "${PGEN}.part" "${PGEN}"
  rm -f "${PGEN_ZST}"
else
  echo "[2/4] 1000G GRCh38 pgen ready: ${PGEN}"
fi

if [[ ! -f "${PVAR_ZST}" ]]; then
  echo "[2/4] Downloading 1000 Genomes GRCh38 pvar (~349 MB, one-time)..."
  curl -fL --retry 5 -C - -o "${PVAR_ZST}.part" "https://www.dropbox.com/s/n6ko1td6ltd81bv/all_hg38_noannot.pvar.zst?dl=1"
  keep_verified "${PVAR_ZST}" "${PLINK2}" --zst-decompress
else
  echo "[2/4] 1000G GRCh38 pvar ready: ${PVAR_ZST}"
fi

if [[ ! -f "${PSAM}" ]]; then
  echo "[2/4] Downloading 1000 Genomes GRCh38 psam..."
  curl -fL --retry 3 -o "${PSAM}.part" "https://www.dropbox.com/scl/fi/u5udzzaibgyvxzfnjcvjc/hg38_corrected.psam?rlkey=oecjnk4vmbhc8b1p202l0ih4x&dl=1"
  keep_verified "${PSAM}" grep -i superpop
fi

if [[ ! -f "${KING_OUT}" ]]; then
  echo "[2/4] Downloading 1000 Genomes unrelated cutoff list..."
  curl -fL --retry 3 -o "${KING_OUT}.part" "https://www.dropbox.com/s/4zhmxpk5oclfplp/deg2_hg38.king.cutoff.out.id?dl=1"
  keep_verified "${KING_OUT}" test -s
fi

# 3. Curated PGS Catalog GRCh38 harmonized scoring files
PGS_IDS=(
  "PGS000018"  # Coronary artery disease (Inouye metaGRS, 1.7M SNPs)
  "PGS000014"  # Type 2 diabetes (Khera et al., 6.9M SNPs)
  "PGS000016"  # Atrial fibrillation (Khera et al., 6.7M SNPs)
  "PGS000688"  # LDL cholesterol (16k SNPs)
  "PGS002257"  # Systolic blood pressure (884 SNPs)
  "PGS000004"  # Breast cancer (Mavaddat 313 SNPs)
  "PGS000662"  # Prostate cancer (Conti multi-ancestry 269 SNPs)
  "PGS000734"  # Colorectal cancer (95 SNPs)
  "PGS000334"  # Late-onset Alzheimer's disease (22 SNPs)
)

echo "[3/4] Downloading curated PGS Catalog GRCh38 harmonized scoring files..."
for pid in "${PGS_IDS[@]}"; do
  out="${SCORES_DIR}/${pid}_hmPOS_GRCh38.txt.gz"
  if [[ ! -s "${out}" ]]; then
    echo "  Fetching ${pid}..."
    curl -fL --retry 3 -o "${out}.part" \
      "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/${pid}/ScoringFiles/Harmonized/${pid}_hmPOS_GRCh38.txt.gz"
    keep_verified "${out}" gzip -t
  else
    echo "  Ready: ${out}"
  fi
done

# 4. Build cached 1000G empirical reference distributions & ancestry-informative markers
if [[ -f "scripts/09_polygenic_risk.py" ]]; then
  echo "[4/4] Building 1000 Genomes empirical PRS reference distributions..."
  .venv-wsl/bin/python scripts/09_polygenic_risk.py --build-ref
fi

echo "PRS reference setup complete."
