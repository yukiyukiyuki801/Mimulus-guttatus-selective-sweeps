#!/bin/bash
# ancestry_HMM 1-, 2- and 3-pulse nasutus -> South guttatus models (Corbett-Detig & Nielsen 2017), each in its own
# directory (posterior files are written per sample into the working directory). Args: set, nasutus proportion A (s21 mean f4-ratio), Ne.
set -e; S=$1; A=$2; NE=$3
module load Armadillo/11.4.3-foss-2022b
B=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113/work/ahmm/$S
H=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Ancestry_HMM/src/ancestry_hmm
G=$(python3 -c "print(round(1-$A,4))"); A2=$(python3 -c "print(round($A/2,4))"); A3=$(python3 -c "print(round($A/3,4))")
for M in pulse1 pulse2 pulse3; do
  mkdir -p $B/$M; cd $B/$M; ln -sf ../input.tsv input.tsv; ln -sf ../samples.tsv samples.tsv
  case $M in
    pulse1) P="-p 0 100000000 $G -p 1 -1000 $A";;
    pulse2) P="-p 0 100000000 $G -p 1 -20000 -$A2 -p 1 -500 -$A2";;
    pulse3) P="-p 0 100000000 $G -p 1 -50000 -$A3 -p 1 -5000 -$A3 -p 1 -300 -$A3";;
  esac
  $H -i input.tsv -s samples.tsv -g -a 2 $G $A $P --tmax 1000000 --ne $NE -r 5 -b 20 2000 --output-ancestry > stdout.txt 2> stderr.txt || echo "FAILED $M"
done
echo done
