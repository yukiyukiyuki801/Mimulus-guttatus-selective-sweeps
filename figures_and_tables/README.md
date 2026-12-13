# Figures and tables

Code that draws every main figure (Fig 1-7), supporting figure (S1-S22 Fig), the S Tables workbook (S1-S20 Table) and S2 Data from the final results of the analyses in `../analyses/`.

- `scripts/figN_*.R`, `scripts/SN_*.R`: one script per figure (Fig 6 also sources `fig6_panels.R`). Each writes PDF and PNG.
- `scripts/tab_*.R`: one script per supporting table (or pair of tables); `S_Tables_assemble.R` combines them into one Excel workbook with one sheet per table. `data_S2_sweep_windows.R` writes S2 Data.
- `scripts/theme_min8.R`, `style/ch4_palette.R`: shared plot theme and colors for clades and groups. `table_helpers.R`, `biogeo_helpers.R`: shared helpers.
- `scripts/six_group_tests.py`, `scripts/pop_he_pseudohaploid*.py`: small statistics used in Fig 2 and S8 Table.
- `run_all.sh`: runs all of the above in order.

Input paths are absolute paths under the project root (`/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`); edit the root variable at the top of each script (`F` or `O`) to run elsewhere. Outputs go to the manuscript folder `paper_figures_plosbio_20261204/figures` and `/tables`. `S6_phylo_to_map.R` (clade trees projected onto sampling sites with phytools) was added; supporting figures from S6 on were renumbered accordingly.

Software: R 4.4.1 with ggplot2 3.5.1, patchwork 1.2.0, ragg 1.3.2, cowplot 1.1.3, sf 1.0.16, rnaturalearth 1.1.0, maps 3.4.2, ggtree 3.14.0, ape 5.8, ggrepel 0.9.5, ggnewscale 0.4.10, scales 1.3.0, jsonlite 1.8.8, openxlsx 4.2.5.2, officer 0.6.6, flextable 0.9.6; Python 3 with numpy and scipy.
