#!/usr/bin/env bash
set -euo pipefail

ROOT="${1:-/home/ps2327/ycga_work/mimulus/ch4}"
BASE="${ROOT}/enm/climate/worldclim_5m"

download_one() {
  local url="$1"
  local outdir="$2"
  local outfile="$3"
  mkdir -p "${outdir}"
  if [[ -s "${outdir}/${outfile}" ]]; then
    echo "exists: ${outdir}/${outfile}"
  else
    echo "download: ${url}"
    curl -L --fail --retry 5 --retry-delay 10 -C - -o "${outdir}/${outfile}" "${url}"
  fi
}

download_one \
  "https://geodata.ucdavis.edu/climate/worldclim/1_4/grid/cur/bio_5m_bil.zip" \
  "${BASE}/current" \
  "bio_5m_bil.zip"

download_one \
  "https://geodata.ucdavis.edu/climate/cmip5/mid/ccmidbi_5m.zip" \
  "${BASE}/mh/CCSM4" \
  "ccmidbi_5m.zip"
download_one \
  "https://geodata.ucdavis.edu/climate/cmip5/mid/mrmidbi_5m.zip" \
  "${BASE}/mh/MIROC-ESM" \
  "mrmidbi_5m.zip"
download_one \
  "https://geodata.ucdavis.edu/climate/cmip5/mid/memidbi_5m.zip" \
  "${BASE}/mh/MPI-ESM-P" \
  "memidbi_5m.zip"

download_one \
  "https://geodata.ucdavis.edu/climate/cmip5/lgm/cclgmbi_5m.zip" \
  "${BASE}/lgm/CCSM4" \
  "cclgmbi_5m.zip"
download_one \
  "https://geodata.ucdavis.edu/climate/cmip5/lgm/mrlgmbi_5m.zip" \
  "${BASE}/lgm/MIROC-ESM" \
  "mrlgmbi_5m.zip"
download_one \
  "https://geodata.ucdavis.edu/climate/cmip5/lgm/melgmbi_5m.zip" \
  "${BASE}/lgm/MPI-ESM-P" \
  "melgmbi_5m.zip"

# WorldClim 1.4 provides LIG BIO layers at 30 arc-sec, not as the same
# three-GCM 5 arc-min set. The R preprocessing aligns/resamples this to
# the current 5 arc-min template and records that distinction.
download_one \
  "https://geodata.ucdavis.edu/climate/worldclim/1_4/grid/pst/lig/lig_30s_bio.zip" \
  "${BASE}/lig" \
  "lig_30s_bio.zip"

echo "Downloaded ENM climate archives under ${BASE}"
