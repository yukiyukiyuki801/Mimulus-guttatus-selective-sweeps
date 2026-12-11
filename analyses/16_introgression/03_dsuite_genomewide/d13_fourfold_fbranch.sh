#!/usr/bin/env bash
# fourfold sensitivity: Fbranch for whole genome, genome without the Chr_13
# inversion, Chr_13 outside the inversion and the inversion only (same tree/thresholds as the all-site analysis).
set -euo pipefail
module load GCC/12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
O=$R/dsuite/out/fourfold_chr13_inversion_20261118; TREE=$R/dsuite/sets/taxon_tree.nwk; cd $O
$DS DtriosCombine -t $TREE -o genome_all $(for c in $(seq -w 1 14); do echo ff_Chr_$c; done)
$DS DtriosCombine -t $TREE -o genome_noinv13 $(for c in 01 02 03 04 05 06 07 08 09 10 11 12 14; do echo ff_Chr_$c; done) ff_chr13out
for P in 0.01 0.000227; do
  $DS Fbranch -p $P -Z --Pb-matrix $TREE genome_all_combined_tree.txt > fbranch_genome_all_p$P.txt
  $DS Fbranch -p $P -Z --Pb-matrix $TREE genome_noinv13_combined_tree.txt > fbranch_genome_noinv13_p$P.txt
  for T in inv13 chr13out; do $DS Fbranch -p $P -Z --Pb-matrix $TREE ff_${T}_tree.txt > fbranch_${T}_p$P.txt; done
done
