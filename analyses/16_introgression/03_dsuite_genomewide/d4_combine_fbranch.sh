#!/usr/bin/env bash
# DtriosCombine across chromosomes, then Fbranch at p<0.01 (Dsuite default, primary),
# p<0.05 and Bonferroni 0.05/220 (sensitivities), with Z and p matrices; dtools.py plot.
set -euo pipefail
module load GCC/12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
PY=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/slim_origin_env/bin/python
TREE=$R/dsuite/sets/taxon_tree.nwk
for S in main batchcontrol; do
  cd $R/dsuite/out/$S
  TOPT=""; [[ $S == main ]] && TOPT="-t $TREE"
  $DS DtriosCombine $TOPT -o $R/dsuite/out/$S/${S}_genome $(for c in $(seq -w 1 14); do echo ${S}_Chr_$c; done)
done
cd $R/dsuite/out/main
for P in 0.01 0.05 0.000227; do
  $DS Fbranch -p $P -Z --Pb-matrix $TREE main_genome_combined_tree.txt > fbranch_p$P.txt
done
$PY /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/utils/dtools.py -n fbranch_p0.01 fbranch_p0.01.txt $TREE --outgroup Outgroup --use_distances
