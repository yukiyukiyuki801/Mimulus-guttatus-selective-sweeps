#!/usr/bin/env bash
#SBATCH --job-name=spintro_inv13
#SBATCH --partition=day,ycga,scavenge
#SBATCH --requeue
#SBATCH --account=coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --array=1-2
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/inv13_%A_%a.out
# native Dsuite Dtrios on Chr_13 split at the shared inversion
# (outermost breakpoints: left 25.318 Mb, right 30.003 Mb -> Chr_13:25318000-30003000, 1-based inclusive).
# Task 1 = inside inversion; task 2 = Chr_13 outside inversion. Same VCF, SETS, taxon tree and -k 20 as d3_dtrios.sbatch.
set -euo pipefail
module load GCC/12.2.0 BCFtools/1.21-GCC-12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
O=$R/dsuite/out/chr13_inversion_20261118; REG=Chr_13:25318000-30003000
if (( SLURM_ARRAY_TASK_ID == 1 )); then T=inv13; RO="-r $REG"; else T=chr13out; RO="-t ^$REG"; fi
bcftools view $RO -Oz -o $O/$T.vcf.gz $R/dsuite/vcf/Chr_13.vcf.gz && bcftools index $O/$T.vcf.gz
bcftools view -H $O/$T.vcf.gz | wc -l > $O/$T.nrecords.txt
cd $O; $DS Dtrios -k 20 -t $R/dsuite/sets/taxon_tree.nwk -o $O/main_$T $O/$T.vcf.gz $R/dsuite/sets/main_SETS.txt
