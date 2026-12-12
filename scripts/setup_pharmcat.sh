#!/usr/bin/env bash
set -euo pipefail

# Install PharmCAT (CPIC star-allele caller) for Step 11's medication-card cross-check, in WSL2/Linux.
#   - Java, Python 3.12 and bcftools/htslib 1.25 come from conda-forge/Bioconda via micromamba
#     (no sudo or apt, same as T1K in setup_bam_tools.sh).
#   - The PharmCAT pipeline (jar + VCF preprocessor) and its positions VCF come from the GitHub release.
#
# Installs into ~/.local/opt/wgs_tools/pharmcat and creates ~/.local/bin/pharmcat_pipeline.

# Pins (W-32b). Every checksum below was copied from what the project publishes; none was computed from a download.
#   PharmCAT 3.4.0: the "digest" field of each asset in `gh api repos/PharmGKB/PharmCAT/releases/tags/v3.4.0`.
#   micromamba 2.10.0-0: the same field for the micromamba-linux-64 asset of mamba-org/micromamba-releases (tag
#     2.10.0-0), equal to the text of that release's published micromamba-linux-64.sha256 file.
# A different PHARMCAT_VER has no pinned checksum here, so the script stops rather than install it unchecked.
PHARMCAT_VER="${PHARMCAT_VER:-3.4.0}"
PHARMCAT_PIPELINE_SHA256="8b3f3fc559a80c00b2dc38ba1c9f617f2271060338a7ca550e4213381556e212"
PHARMCAT_POSITIONS_SHA256="01a28fe31675c9e8a8b18bcab4afb82a62abdfea6606856aeca0e0378e7d6b58"      # .vcf.bgz
PHARMCAT_POSITIONS_CSI_SHA256="eb536edd898613977e7429469e4a8fceb31afc85a839f98423272f90a9491ac4"  # .vcf.bgz.csi
MICROMAMBA_VER="2.10.0-0"
MICROMAMBA_SHA256="701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd"
# bcftools/htslib 1.25 (27 Oct 2026) carries the htslib use-after-free and double-free fixes (GHSA-x79c-vxf6-6j9c,
# GHSA-5cvj-m89h-h3cw, GHSA-2r8w-wxh5-c7r8) that first shipped in 1.24.1. Bioconda has no 1.24.1 build, so 1.25.
HTS_VER="1.25"
TOOLS_DIR="${WGS_TOOLS_DIR:-${HOME}/.local/opt/wgs_tools}"
BIN_DIR="${HOME}/.local/bin"
MAMBA_BIN="${TOOLS_DIR}/bin/micromamba"
PC_ENV="${TOOLS_DIR}/pharmcat-env"
PC_DIR="${TOOLS_DIR}/pharmcat"
RELEASE_URL="https://github.com/PharmGKB/PharmCAT/releases/download/v${PHARMCAT_VER}"
export MAMBA_ROOT_PREFIX="${TOOLS_DIR}/mamba"

if [[ "${PHARMCAT_VER}" != "3.4.0" ]]; then
  echo "ERROR: no pinned sha256 for PharmCAT ${PHARMCAT_VER}; add one from the release's asset digests first." >&2
  exit 1
fi

mkdir -p "${TOOLS_DIR}/bin" "${BIN_DIR}"
WORK="$(mktemp -d "${TOOLS_DIR}/.pharmcat-setup.XXXXXX")"
trap 'rm -rf "${WORK}"' EXIT

# Download <url> to <dest>, check it against <sha256>; on a mismatch delete it and stop.
fetch_verified() {
  local url="$1" dest="$2" sha="$3"
  curl -fL --retry 3 -o "${dest}" "${url}"
  if ! echo "${sha}  ${dest}" | sha256sum -c - >/dev/null 2>&1; then
    echo "ERROR: sha256 mismatch for ${url}; nothing was installed." >&2
    rm -f "${dest}"
    exit 1
  fi
}

# 1. micromamba (skipped when setup_bam_tools.sh already installed it)
if [[ ! -x "${MAMBA_BIN}" ]]; then
  echo "[1/4] Installing micromamba ${MICROMAMBA_VER}..."
  fetch_verified "https://github.com/mamba-org/micromamba-releases/releases/download/${MICROMAMBA_VER}/micromamba-linux-64" \
    "${WORK}/micromamba" "${MICROMAMBA_SHA256}"
  chmod +x "${WORK}/micromamba"
  mv "${WORK}/micromamba" "${MAMBA_BIN}"
fi

# 2. Java 21, Python 3.12, bcftools/htslib (PharmCAT needs Java >= 17 and bcftools/bgzip >= 1.18).
# An older environment is brought up to the pinned htslib release in place.
if [[ ! -x "${PC_ENV}/bin/java" || ! -x "${PC_ENV}/bin/bcftools" ]]; then
  echo "[2/4] Creating the PharmCAT environment..."
  "${MAMBA_BIN}" create -y -p "${PC_ENV}" -c conda-forge -c bioconda \
    "openjdk=21" "python=3.12" "bcftools=${HTS_VER}" "htslib=${HTS_VER}"
elif [[ "$("${PC_ENV}/bin/bcftools" --version | sed -n 1p)" != "bcftools ${HTS_VER}" ]]; then
  echo "[2/4] Updating bcftools/htslib in the PharmCAT environment to ${HTS_VER}..."
  "${MAMBA_BIN}" install -y -p "${PC_ENV}" -c conda-forge -c bioconda "bcftools=${HTS_VER}" "htslib=${HTS_VER}"
fi

# 3. PharmCAT pipeline release + positions VCF. Everything is built in ${WORK}/pharmcat and swapped in only when
# complete and checked, so a failed upgrade keeps the previous install (and the wrapper that points at it).
if [[ ! -s "${PC_DIR}/.installed-${PHARMCAT_VER}" ]]; then
  echo "[3/4] Downloading PharmCAT ${PHARMCAT_VER}..."
  NEW_DIR="${WORK}/pharmcat"
  mkdir -p "${NEW_DIR}"
  fetch_verified "${RELEASE_URL}/pharmcat-pipeline-${PHARMCAT_VER}.tar.gz" "${NEW_DIR}/pipeline.tar.gz" "${PHARMCAT_PIPELINE_SHA256}"
  fetch_verified "${RELEASE_URL}/pharmcat_positions_${PHARMCAT_VER}.vcf.bgz" \
    "${NEW_DIR}/pharmcat_positions_${PHARMCAT_VER}.vcf.bgz" "${PHARMCAT_POSITIONS_SHA256}"
  fetch_verified "${RELEASE_URL}/pharmcat_positions_${PHARMCAT_VER}.vcf.bgz.csi" \
    "${NEW_DIR}/pharmcat_positions_${PHARMCAT_VER}.vcf.bgz.csi" "${PHARMCAT_POSITIONS_CSI_SHA256}"
  tar -xzf "${NEW_DIR}/pipeline.tar.gz" -C "${NEW_DIR}"
  rm -f "${NEW_DIR}/pipeline.tar.gz"
  NEW_SCRIPT="$(find "${NEW_DIR}" -maxdepth 3 -type f -name pharmcat_pipeline | sed -n 1p)"
  [[ -n "${NEW_SCRIPT}" ]] || { echo "ERROR: pharmcat_pipeline not found in the release tarball" >&2; exit 1; }
  REQS="$(find "${NEW_DIR}" -maxdepth 3 -type f -name requirements.txt | sed -n 1p)"
  if [[ -n "${REQS}" ]]; then
    "${PC_ENV}/bin/python" -m pip install --quiet -r "${REQS}"
  fi
  # The script path is recorded relative to the install directory, so it stays right after the swap.
  echo "${NEW_SCRIPT#"${NEW_DIR}"/}" > "${NEW_DIR}/.installed-${PHARMCAT_VER}"
  if [[ -e "${PC_DIR}" ]]; then
    mv "${PC_DIR}" "${WORK}/pharmcat.old"
  fi
  if ! mv "${NEW_DIR}" "${PC_DIR}"; then
    [[ -e "${WORK}/pharmcat.old" ]] && mv "${WORK}/pharmcat.old" "${PC_DIR}"
    echo "ERROR: could not move the new PharmCAT install into place; the previous one was kept." >&2
    exit 1
  fi
fi
PIPELINE_SCRIPT="$(cat "${PC_DIR}/.installed-${PHARMCAT_VER}")"
[[ "${PIPELINE_SCRIPT}" == /* ]] || PIPELINE_SCRIPT="${PC_DIR}/${PIPELINE_SCRIPT}"  # older installs recorded an absolute path

# 4. Wrapper: run the pipeline with this environment's Java, Python and bcftools
echo "[4/4] Writing ${BIN_DIR}/pharmcat_pipeline..."
cat > "${BIN_DIR}/pharmcat_pipeline" <<EOF
#!/usr/bin/env bash
export JAVA_HOME="${PC_ENV}"
export BCFTOOLS_PATH="${PC_ENV}/bin/bcftools"
export BGZIP_PATH="${PC_ENV}/bin/bgzip"
export PATH="${PC_ENV}/bin:\${PATH}"
exec "${PC_ENV}/bin/python" "${PIPELINE_SCRIPT}" "\$@"
EOF
chmod +x "${BIN_DIR}/pharmcat_pipeline"

echo "=== Verification ==="
"${PC_ENV}/bin/java" -version 2>&1 | sed -n 1p
"${PC_ENV}/bin/bcftools" --version | sed -n 1p
"${BIN_DIR}/pharmcat_pipeline" --version 2>&1 | sed -n 1,3p || true
ls -la "${PC_DIR}"/pharmcat_positions_*.vcf.bgz
echo "PharmCAT ${PHARMCAT_VER} installed; Step 11 (scripts/11_pharmcat_crosscheck.py) will now run."
