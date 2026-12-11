#!/bin/bash
#SBATCH --job-name=ibdfst_beagle
#SBATCH --partition=day,ycga
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=23:00:00
#SBATCH --array=1-14
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204/logs/beagle_hapibd_%a.out
# Sensitivity IBD caller: Beagle 5.4 (29Oct24.c8e) phasing/imputation of the
# 856-sample IBD SNP set, constant 4 cM/Mb map (project working assumption), then hap-IBD
# (Zhou, Browning & Browning 2020) default extension and max-gap, min-seed and min-output lowered to 1 cM.
set -euo pipefail
module load Java/17.0.21.1 BCFtools/1.21-GCC-13.3.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204
c=$(printf "Chr_%02d" $SLURM_ARRAY_TASK_ID)
mkdir -p $R/work/phased $R/work/hapibd
if [ ! -s $R/work/phased/$c.vcf.gz ]; then
  java -Xmx44g -jar $R/tools/beagle.29Oct24.c8e.jar gt=$R/work/ibdvcf/$c.vcf.gz \
     map=$R/design/maps/$c.4cMperMb.map out=$R/work/phased/$c.tmp nthreads=12 seed=20261204
  mv $R/work/phased/$c.tmp.vcf.gz $R/work/phased/$c.vcf.gz; mv $R/work/phased/$c.tmp.log $R/work/phased/$c.log
fi
java -Xmx44g -jar $R/tools/hap-ibd.jar gt=$R/work/phased/$c.vcf.gz map=$R/design/maps/$c.4cMperMb.map \
   out=$R/work/hapibd/$c min-seed=1.0 min-output=1.0 nthreads=12
