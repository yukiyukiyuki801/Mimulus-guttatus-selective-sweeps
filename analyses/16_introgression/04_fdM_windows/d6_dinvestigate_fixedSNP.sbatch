#!/usr/bin/env bash
#SBATCH --job-name=spintro_dinvsnp
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --array=1-28
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/dinvsnp_%A_%a.out
# native Dsuite Dinvestigate with fixed usable-SNP windows, the same for all 26 trios.
# Tasks 1-14: 1000 SNPs step 500 (primary fixed-SNP sensitivity); 15-28: 2000 SNPs step 1000 (broad-scale).
set -euo pipefail
module load GCC/12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
i=$SLURM_ARRAY_TASK_ID; if (( i <= 14 )); then S=1000; c=$i; else S=2000; c=$((i-14)); fi
CHR=$(printf 'Chr_%02d' $c); W=$R/dsuite/out/dinvestigate_fixedSNP/w$S/$CHR; mkdir -p $W; cd $W
$DS Dinvestigate -w $S,$((S/2)) $R/dsuite/vcf/$CHR.vcf.gz $R/dsuite/sets/main_SETS.txt $R/dsuite/sets/test_trios.txt
