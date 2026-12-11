#!/usr/bin/env bash
#SBATCH --job-name=spintro_dinvnew
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/dinvnew_%A_%a.out
# native Dinvestigate for the two glaucescens-P1 trios (S. decorus, corallinus -> gutN):
# per-trio ~50 kb sizes (parity reference) plus fixed 1000- and 2000-SNP windows.
set -euo pipefail
module load GCC/12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
CHR=$(printf 'Chr_%02d' $SLURM_ARRAY_TASK_ID); V=$R/dsuite/vcf/$CHR.vcf.gz; S=$R/dsuite/sets/main_SETS.txt
tail -n +2 $R/dsuite/sets/dinvestigate_window_sizes_new.tsv | while read P1 P2 P3 MED SIZE STEP; do
  W=$R/dsuite/out/dinvestigate/$CHR; mkdir -p $W; cd $W; printf '%s\t%s\t%s\n' $P1 $P2 $P3 > new_$P3.txt
  $DS Dinvestigate -w $SIZE,$STEP $V $S new_$P3.txt
done
for N in 1000 2000; do W=$R/dsuite/out/dinvestigate_fixedSNP/w$N/$CHR; mkdir -p $W; cd $W
  $DS Dinvestigate -w $N,$((N/2)) $V $S $R/dsuite/sets/new_trios.txt; done
