# 02. Phasing and polarization

Purpose: phase the 131 focal-group plants together, provide the outgroup (*M. glabratus*, Porch) genotypes used to polarize SNPs, and compare Porch polarization with *M. tilingii* and with est-sfs.

Manuscript items: shared input for HaploSweep, Relate, CLUES2, H12 and other haplotype analyses (S2 Table, phasing row); S10 Fig (polarization checks); S1 Text Methods S1/S4.

## Inputs
- Focal-group variant VCFs and SNPable plus failed-variant masks (folder 01, step 4); focal sample lists (folder 03).
- Multi-species all-sites VCF containing Porch (lab file, `allIndv_PlusPorch_rename.allSites.vcf.gz`, see folder 01).
- Porch reads: `/gpfs/gibbs/project/coughlan/shared/genomes/samples/Porch/Unaligned/`.

## Steps
1. `phasing/287_make_ld_snpable_filtered_vcfs_by_chr.sbatch` (array 1-14): removes SNPs inside the SNPable plus failed-variant mask -> `selection_scans/ld_decay_six_focal_poplddecay_snpable_filtered/vcf/by_chr/six_focal.<chr>.variant_only.no_maf.snpable_filtered.vcf.gz`.
2. `phasing/292_run_h12_h2h1_100kb_phase_and_calc.sbatch` (array 1-28; tasks 15-28 = `snpable_masked` tier): Beagle 5.4 (`beagle.29Oct24.c8e.jar`), `impute=true`, `seed=20260701`, no genetic map (Beagle default 1 cM/Mb), all 131 plants phased together -> `selection_scans/h12_h2h1_100kb/snpable_masked/phased/by_chr/*.beagle_phased.vcf.gz` (later copied to `selection_scans/h12_results_collected/h12_h2h1_100kb/snpable_masked/phased/by_chr/`). The same job also computes an older 100-kb H12 scan (`291_calc...py`, not included) that the paper does not use. Pair-specific phases (Beagle 5.4, 4 cM/Mb) for Relate/CLUES2 are built inside those analyses (folder 11).
3. `porch/339_run_sift4g_genetic_load_six_focal.sbatch`: its first block extracts Porch per chromosome from the multi-species VCF (`bcftools view -r <chr> -s Porch`) -> `genetic_load_six_focal/sift4g_six_focal_uniref100/outgroup/Porch.<chr>.allSites.vcf.gz`. These per-chromosome Porch VCFs are the outgroup source for Porch polarization in Relate, CLUES2, HaploSweep and the polarization checks (derived allele = the allele not carried by a homozygous Porch call whose alleles match REF/ALT; the polarization itself is applied inside each downstream input-preparation script). The rest of the script is the SIFT4G genetic-load analysis (documented with the diversity/load analysis).
4. `porch/213_align_porch_bwa_mem_im62.sbatch`: Porch reads -> IM62 (`bwa mem`, fixmate, `markdup -r`, MAPQ >= 20). BAM used for the per-sample coding sequences of the dated lineage tree (folder 05).
5. `polarization_checks/` (S10 Fig):
   - P1: `p1.sbatch` (array 0-41: 3 pairs x 14 chromosomes) runs `p1_porch_vs_tilingii_polarization.py <pair> <chr>`; then `p1_summary.py` -> `selection_scans/hardsoft_colonization_hypotheses_20261112/results/P1_porch_vs_tilingii_polarization.tsv`. Compares Porch ancestral states at all polarized Relate-input SNPs with six *M. tilingii* plants (ICE10, LVR, SAB1, SAB19, SOP12, A25) from the merged species VCF (folder for introgression analyses).
   - P2: `p2_estsfs.sbatch` (array 1-14) runs `p2_estsfs_prepare.py <chr>` and est-sfs 2.04 (model 2, nrandom 10) with Porch only (A) and *M. tilingii* + Porch (B); then `p2_compare.py` -> `results/P2_estsfs_polarity_comparison.tsv`.

## Software
Beagle 5.4 (29Oct24.c8e), BCFtools 1.21 / 1.11, BWA 0.7.17, SAMtools 1.21, est-sfs 2.04 (Keightley & Jackson 2018), Python 3 (numpy, pandas, cyvcf2).

## Outputs used downstream
131-sample phased VCFs; per-chromosome Porch VCFs; P1/P2 tables read by `S9_polarization.R`.
