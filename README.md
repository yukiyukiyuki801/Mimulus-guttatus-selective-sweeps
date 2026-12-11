# Selective sweeps across the range expansion of *Mimulus guttatus*

Code for the analyses, figures and tables of a study of selective sweeps across the range expansion of *Mimulus guttatus*.

The repository contains only the code of the final analyses reported in the paper. Sequence data, sample lists, configuration tables, intermediate files and results are not included; paths in the code point to where these files were stored on the cluster.

## Layout

| Folder | Analysis | Manuscript items |
|---|---|---|
| `analyses/01_variant_calling_and_site_filtering` | Read processing, variant calling, SNPable and callable masks, fourfold sites | S2 Table; input to all analyses |
| `analyses/02_phasing_and_polarization` | Beagle phasing of the focal plants, Porch (*M. glabratus*) polarization, polarization checks | S9 Fig; input to haplotype analyses |
| `analyses/03_sample_classification_and_structure` | Species assignment, sample filtering, PCA, fastmixture, TESS3, SNP tree, clades, lineage units, six focal groups | Fig 1A, 1C; S1, S2 Figs; S1, S5 Tables; S1 Data |
| `analyses/04_feems` | FEEMS effective migration surface and local migration per site | Fig 1B; S3 Fig |
| `analyses/05_colonization_history` | Lineage niche models, Herodotools, dated tree, BioGeoBEARS, TreeMix | Fig 1D; S4, S5 Figs; S3, S4 Tables |
| `analyses/06_demography` | SMC++, fastsimcoal2 paired models, moments histories used for diPloSHIC training | Fig 2A; S6, S7 Figs; S6, S7 Tables |
| `analyses/07_diversity_ld_load` | Window diversity statistics, LD decay, runs of homozygosity, selfing sensitivity, genetic load | Fig 2B-G; S8, S9 Figs; S8 Table |
| `analyses/08_diploshic` | diPloSHIC simulation, training, evaluation, prediction and reporting rules | Fig 3A-C; S10, S11 Figs; S9 Table; S2 Data |
| `analyses/09_haplosweep` | HaploSweep scores, Mimulus simulation evaluation and typing of real data | Fig 3C-D; S10 Fig; S9 Table; S2 Data |
| `analyses/10_selection_statistics_and_GEA` | SweepFinder2, PBS, other statistics at sweep windows, BayPass/WZA environmental association | Fig 3D-E; S12 Fig; S10, S11 Tables |
| `analyses/11_allele_ages_and_selection_strength` | Relate allele ages, origin relative to population splits, CLUES2 selection coefficients | S14 Fig; S12, S13 Tables; S3 Data |
| `analyses/12_robustness` | Classifier, demography, sample-size, structure, selfing and range-expansion checks; 55 populations | Fig 4; S11 Fig A; S13, S15 Figs; S14 Table |
| `analyses/13_polygenic_simulations` | Two-population polygenic SLiM simulations | Fig 5A-C; S16, S17 Figs |
| `analyses/14_climate_and_traits` | WorldClim present and LGM climate, in-situ change, common-garden traits | Fig 5D-F; S18, S19 Figs; S15-S17 Tables |
| `analyses/15_genes_in_sweep_windows` | Genes in sweep windows, functional categories, g:Profiler enrichment | Fig 6; S20 Fig A; S18, S19 Tables; S4, S5 Data |
| `analyses/16_introgression` | Dsuite *D*/f-branch, window fdM, *M. nasutus* ancestry, IBD and *F*<sub>ST</sub> | Fig 7; S20 Fig B-D; S21 Fig; S20 Table; S6, S7 Data |
| `figures_and_tables` | Scripts that draw every figure and build the S Tables workbook from the results above | All figures and tables |

Each folder has a README with the purpose, inputs, steps in run order, key parameters, software versions and the outputs used by the figure scripts.

## Running the code

The analyses were run on a Slurm cluster (Yale McCleary). Scripts use absolute paths under the project root `/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4`; folder names in those paths (for example `selection_scans/<analysis>_<date>`) are analysis folders, listed in each README. To run elsewhere, change the root path at the top of each script. Slurm partition and account names are specific to the cluster.

Third-party software is not included; versions and commits are given in each README. Main tools: BCFtools 1.21, Beagle 5.4, PLINK 2, fastmixture, tess3r 1.1.0, FEEMS, IQ-TREE, MCMCtree, BioGeoBEARS, TreeMix, SMC++ 1.15.4, fastsimcoal2, moments 1.6.1, pixy 2.2.4, PopLDdecay, est-sfs 2.04, SIFT4G, discoal, diPloSHIC, HaploSweep, SweepFinder2, BayPass, Relate 1.2.4, CLUES2, iSAFE 1.1.1, SLiM 5.2, msprime, Dsuite, IBDseq/hap-IBD, g:Profiler, R 4.4.1 and Python 3.

## License

MIT (see `LICENSE`).
