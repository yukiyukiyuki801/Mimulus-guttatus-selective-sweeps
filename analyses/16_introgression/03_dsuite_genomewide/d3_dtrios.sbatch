#!/usr/bin/env bash
#SBATCH --job-name=spintro_dtrios
#SBATCH --partition=priority
#SBATCH --account=prio_coughlan
#SBATCH --qos=prio_coughlan
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --array=1-28
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/dsuite/logs/dtrios_%A_%a.out
# native Dsuite Dtrios per chromosome; tasks 1-14 main taxon sets, 15-28 batch-control sets.
set -euo pipefail
module load GCC/12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
i=$SLURM_ARRAY_TASK_ID; if (( i <= 14 )); then S=main; c=$i; else S=batchcontrol; c=$((i-14)); fi
CHR=$(printf 'Chr_%02d' $c); mkdir -p $R/dsuite/out/$S
TOPT=""; [[ $S == main ]] && TOPT="-t $R/dsuite/sets/taxon_tree.nwk"  # control taxa ctlHut/ctlLab are not on the taxon tree
$DS Dtrios -k 20 $TOPT -o $R/dsuite/out/$S/${S}_$CHR $R/dsuite/vcf/$CHR.vcf.gz $R/dsuite/sets/${S}_SETS.txt
