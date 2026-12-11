#!/usr/bin/env bash
#SBATCH --job-name=spintro_dvcf
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:30:00
#SBATCH --array=1-344
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/vcf_%A_%a.out
set -euo pipefail
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
read C REG < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $R/design/chunks.tsv)
[[ -s $R/dsuite/vcf_chunks/$C.vcf.gz.csi || -e $R/dsuite/vcf_chunks/$C.empty ]] && { echo done $C; exit 0; }
$R/software/d1_chunk_vcf.sh $C $REG
