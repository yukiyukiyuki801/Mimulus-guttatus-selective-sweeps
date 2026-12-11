#!/bin/bash
# s23 step 3: ancestry_HMM single-pulse nasutus -> South guttatus dating (Corbett-Detig & Nielsen 2017).
# Args: set, nasutus proportion (mean f4-ratio of the set, s21), Ne (diploid; FSC South epoch size for the set)
set -e; S=$1; A=$2; NE=$3
module load Armadillo/11.4.3-foss-2022b
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/work/ahmm/$S
G=$(python3 -c "print(round(1-$A,4))")
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Ancestry_HMM/src/ancestry_hmm -i input.tsv -s samples.tsv -g -a 2 $G $A \
  -p 0 100000000 $G -p 1 -1000 $A --tmax 1000000 --ne $NE -b 20 2000 > ahmm_stdout.txt 2> ahmm_stderr.txt
echo done
