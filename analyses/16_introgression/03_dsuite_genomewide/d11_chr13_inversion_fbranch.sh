#!/usr/bin/env bash
# Fbranch for (1) Chr_13 inversion only, (2) Chr_13 outside inversion,
# (3) whole genome without the Chr_13 inversion = DtriosCombine of main Chr_01-12,14 (unchanged) + Chr_13 outside.
set -euo pipefail
module load GCC/12.2.0
R=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113
DS=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/Dsuite_src/Build/Dsuite
O=$R/dsuite/out/chr13_inversion_20261118; TREE=$R/dsuite/sets/taxon_tree.nwk; cd $O
for c in 01 02 03 04 05 06 07 08 09 10 11 12 14; do for x in BBAA Dmin tree combine combine_stderr; do ln -sf ../main/main_Chr_${c}_$x.txt .; done; done
$DS DtriosCombine -t $TREE -o genome_noinv13 $(for c in 01 02 03 04 05 06 07 08 09 10 11 12 14; do echo main_Chr_$c; done) main_chr13out
for T in inv13 chr13out; do f=main_${T}_tree.txt; for P in 0.01 0.000227; do $DS Fbranch -p $P -Z --Pb-matrix $TREE $f > fbranch_${T}_p$P.txt; done; done
for P in 0.01 0.000227; do $DS Fbranch -p $P -Z --Pb-matrix $TREE genome_noinv13_combined_tree.txt > fbranch_genome_noinv13_p$P.txt; done
