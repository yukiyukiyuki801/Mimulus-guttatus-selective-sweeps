#!/bin/bash
#SBATCH --job-name=ibdfst_ibdseq
#SBATCH --partition=day,ycga
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=23:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204/logs/ibdseq_%a.out
# Primary IBD caller: IBDseq r1206 (Browning & Browning 2013), unphased
# genotypes, default parameters (LOD>=3, errormax 0.001, errorprop 0.25, r2window 500, r2max 0.15).
set -euo pipefail
module load Java/17.0.21.1
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204
c=$(printf "Chr_%02d" $SLURM_ARRAY_TASK_ID)
mkdir -p $R/work/ibdseq
java -Xmx58g -jar $R/tools/ibdseq.r1206.jar gt=$R/work/ibdvcf/$c.vcf.gz out=$R/work/ibdseq/$c nthreads=16
gzip -f $R/work/ibdseq/$c.ibd $R/work/ibdseq/$c.hbd
