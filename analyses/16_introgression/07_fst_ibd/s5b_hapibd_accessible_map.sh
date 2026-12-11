#!/bin/bash
#SBATCH --job-name=ibdfst_hapibd2
#SBATCH --partition=day,ycga
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204/logs/hapibd_accmap_%a.out
# hap-IBD rerun on the same Beagle phase with an accessibility-aware map:
# 4 cM/Mb inside marker-dense runs (design/accessible_100kb_runs.bed), 0 cM across marker deserts,
# so that IBS spans across near-marker-free sequence cannot add genetic length.
set -euo pipefail
module load Java/17.0.21.1
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204
c=$(printf "Chr_%02d" $SLURM_ARRAY_TASK_ID)
mkdir -p $R/work/hapibd_accmap
java -Xmx28g -jar $R/tools/hap-ibd.jar gt=$R/work/phased/$c.vcf.gz map=$R/design/maps_accessible/$c.map \
   out=$R/work/hapibd_accmap/$c min-seed=1.0 min-output=1.0 nthreads=8
