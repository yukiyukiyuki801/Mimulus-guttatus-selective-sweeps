#!/usr/bin/env bash
#SBATCH --job-name=spintro_dinv
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --array=1-364
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/dinv_%A_%a.out
# native Dsuite Dinvestigate, one trio x chromosome per task (26 x 14). Window size in usable
# SNPs is set per trio (dsuite/sets/dinvestigate_window_sizes.tsv) so the median window is ~50 kb; step = half size.
set -euo pipefail
module load GCC/12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
i=$((SLURM_ARRAY_TASK_ID-1)); t=$((i/14+1)); c=$((i%14+1)); CHR=$(printf 'Chr_%02d' $c)
read P1 P2 P3 MED SIZE STEP < <(sed -n "$((t+1))p" $R/dsuite/sets/dinvestigate_window_sizes.tsv)
W=$R/dsuite/out/dinvestigate/$CHR; mkdir -p $W; cd $W
printf '%s\t%s\t%s\n' $P1 $P2 $P3 > trio_$t.txt
$DS Dinvestigate -w $SIZE,$STEP $R/dsuite/vcf/$CHR.vcf.gz $R/dsuite/sets/main_SETS.txt trio_$t.txt
