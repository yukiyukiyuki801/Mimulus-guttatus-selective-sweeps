#!/bin/bash
#SBATCH --job-name=make4fold
#SBATCH --partition=ycga
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/scripts/logs/%x_%j.err

set -euo pipefail

BASE=/home/ps2327/ycga_work/mimulus/ch4
DEGEN=/gpfs/ycga/project/coughlan/shared/hutchinson2025/vcf/degeneracy-all-sites.bed
OUT=${BASE}/diversity_4fold_callable_no_maf_662/annotation_derived_4fold

mkdir -p "${OUT}/by_chr" "${BASE}/scripts/logs"

if [[ ! -s "${DEGEN}" ]]; then
  echo "Missing degeneracy BED: ${DEGEN}" >&2
  exit 1
fi

BED=${OUT}/mimulus_v3.degeneracy_col5eq4.fourfold.bed
TSV=${OUT}/mimulus_v3.degeneracy_col5eq4.fourfold.positions.tsv
SUMMARY=${OUT}/mimulus_v3.degeneracy_col5eq4.fourfold.site_counts.tsv

echo "Building 4-fold site lists from ${DEGEN}"
echo "Using BED column 5 == 4; BED coordinates remain 0-based half-open; TSV POS is 1-based VCF coordinate."

awk 'BEGIN{FS=OFS="\t"}
  $5 == 4 && $1 ~ /^Chr_[0-9][0-9]$/ {
    print $1, $2, $3
  }' "${DEGEN}" > "${BED}"

awk 'BEGIN{FS=OFS="\t"; print "chrom","pos"}
  {print $1, $3}' "${BED}" > "${TSV}"

awk 'BEGIN{FS=OFS="\t"; print "contig","fourfold_annotated_sites"}
  {count[$1]++}
  END{
    for(i=1;i<=14;i++){
      chr=sprintf("Chr_%02d", i);
      print chr, count[chr]+0;
    }
  }' "${BED}" > "${SUMMARY}"

for i in $(seq -w 1 14); do
  chr="Chr_${i}"
  awk -v chr="${chr}" 'BEGIN{FS=OFS="\t"} $1==chr {print $1,$2,$3}' "${BED}" > "${OUT}/by_chr/${chr}.fourfold.degeneracy_col5eq4.bed"
done

{
  echo "Purpose: build the complete all-position four-fold degenerate coordinate list for filtering all-site VCFs."
  echo "Source degeneracy BED: ${DEGEN}"
  echo "Filter: keep rows where BED column 5 == 4 and contig matches Chr_01-Chr_14."
  echo "BED output: ${BED}"
  echo "BED coordinate convention: 0-based half-open; columns are chrom, start0, end1."
  echo "TSV output: ${TSV}"
  echo "TSV coordinate convention: 1-based VCF coordinate; columns are chrom, pos."
  echo "Per-chromosome BED output: ${OUT}/by_chr/Chr_*.fourfold.degeneracy_col5eq4.bed"
  echo "Counts: ${SUMMARY}"
  echo "Total four-fold sites: $(wc -l < "${BED}")"
  echo "Downstream use: use this list for corrected all-site four-fold callable VCF and diversity analyses."
  echo "Do not confuse with inputs_4fold_ldpruned/sites/fourfold_sites.tsv, which is VCF/SNP-derived and not an all-position denominator."
} > "${OUT}/README.txt"

cat "${SUMMARY}"
