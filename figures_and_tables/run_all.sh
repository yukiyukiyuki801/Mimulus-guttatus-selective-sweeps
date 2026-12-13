#!/bin/bash
# Regenerate every main and supporting figure, then the S Tables workbook and S Data files.
# Scripts read final results from the analysis folders under the project root (see ../README.md)
# and write figures to figures/ and tables to tables/ of the manuscript folder.
# Requires R 4.4.1 with ggplot2, patchwork, ragg, sf, rnaturalearth, ape, ggtree, openxlsx (see README.md).
set -u
cd "$(dirname "$0")/scripts"
for s in fig1_overview fig2_six_groups fig3_sweeps fig4_robustness fig5_shift fig6_genes fig7_introgression \
         S1_sampling_filtering S2_lineage_tree S3_feems_local_migration S4_herodotools S5_biogeobears_treemix \
         S6_phylo_to_map S7_demography S8_fsc_demography S9_selfing_sensitivity S10_polarization S11_method_performance S12_thresholds \
         S13_other_statistics S14_gea_populations S15_allele_age S16_robustness_extra S17_slim S18_slim_sensitivity \
         S19_climate S20_traits S21_loci_introgression S22_introgression_windows; do
  Rscript "$s.R" > "../logs_$s.txt" 2>&1; echo -e "$s\trc=$?"
done
for t in tab_*.R data_S2_sweep_windows.R; do Rscript "$t" > "../logs_${t%.R}.txt" 2>&1; echo -e "$t\trc=$?"; done
Rscript S_Tables_assemble.R
