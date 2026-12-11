#!/usr/bin/env bash
set -euo pipefail

ROOT="${1:-/home/ps2327/ycga_work/mimulus/ch4}"
CLADE_LIST="${ROOT}/enm/occurrences_lineage_no_thin/lineage_enm_parallel_clades_min7.txt"
SRC_ROOT="${ROOT}/enm/sdm_modeling_lineages_no_thin_current_maxent/by_clade"
PLOT_SRC_ROOT="${ROOT}/enm/plots_lineages_no_thin_current_maxent/by_clade"
DEST="${ROOT}/enm/sdm_modeling_lineages_no_thin_current_maxent/combined"
PLOT_DEST="${ROOT}/enm/plots_lineages_no_thin_current_maxent/combined"

mkdir -p "${DEST}" "${PLOT_DEST}"

missing=0
while IFS= read -r clade; do
  [[ -z "${clade}" ]] && continue
  src="${SRC_ROOT}/${clade}"
  plot_src="${PLOT_SRC_ROOT}/${clade}"
  presence="${src}/${clade}_current_ensemble_tss_weighted_binary_maxsensspec_presence_only.tif"
  binary="${src}/${clade}_current_ensemble_tss_weighted_binary_maxsensspec.tif"
  continuous="${src}/${clade}_current_ensemble_tss_weighted_continuous.tif"
  qc="${src}/manual_binary_maxsensspec_threshold_qc.tsv"
  if [[ ! -s "${presence}" || ! -s "${binary}" || ! -s "${continuous}" || ! -s "${qc}" ]]; then
    echo "Missing expected output for ${clade}" >&2
    missing=1
    continue
  fi
  cp -f "${src}/${clade}_"* "${DEST}/"
  if [[ -d "${plot_src}" ]]; then
    cp -f "${plot_src}/${clade}_"* "${PLOT_DEST}/" 2>/dev/null || true
  fi
done < "${CLADE_LIST}"

if [[ "${missing}" -ne 0 ]]; then
  exit 1
fi

{
  first=1
  while IFS= read -r clade; do
    [[ -z "${clade}" ]] && continue
    qc="${SRC_ROOT}/${clade}/manual_binary_maxsensspec_threshold_qc.tsv"
    if [[ "${first}" -eq 1 ]]; then
      cat "${qc}"
      first=0
    else
      tail -n +2 "${qc}"
    fi
  done < "${CLADE_LIST}"
} > "${DEST}/manual_binary_maxsensspec_threshold_qc.tsv"

cp -f "${SRC_ROOT}/$(head -n 1 "${CLADE_LIST}")/sdm_methods_used.txt" "${DEST}/sdm_methods_used.txt"
cp -f "${SRC_ROOT}/$(head -n 1 "${CLADE_LIST}")/pseudo_absence_background_n10000_seed20260525.csv" "${DEST}/pseudo_absence_background_n10000_seed20260525.csv"

echo "Collected maxent lineage ENM outputs into ${DEST}"
