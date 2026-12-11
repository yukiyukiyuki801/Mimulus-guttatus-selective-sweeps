# 01. Variant calling and site filtering

Purpose: read processing, joint variant/invariant calling and site filters for all sequenced plants, plus the genome masks and fourfold-site sets that all later analyses use.

Manuscript items: Methods "Plant material, sequencing and variant calling"; S1 Text Methods S1 ("Read processing and variant calls"); S2 Table (filters). Shared input for every other analysis folder.

## Inputs
- Reference: IM62 v3 (`Mimulus_guttatus_var_IM62_v3.mainGenome.fasta`); annotation IM62 v3.1 (Phytozome 797).
- Raw reads, BAMs and VCFs of the lab resequencing project: `/gpfs/ycga/project/coughlan/shared/hutchinson2025/{genomes,dedup,realigned,vcf}`.
- Per-base codon degeneracy annotation (lab file): `/gpfs/ycga/project/coughlan/shared/hutchinson2025/vcf/degeneracy-all-sites.bed` (column 5 = degeneracy). The script that made this file is not part of this project.
- Multi-species all-sites VCF with *M. glabratus* (Porch) and other taxa (lab file): `/gpfs/ycga/work/coughlan/mf2235/vcfs/allIndv_PlusPorch_rename.allSites.vcf.gz` (used in 02 and 03).

## Steps (run order)
1. `lab_read_processing_and_calling/` (done by the laboratory, outside this project). `LAB_PIPELINE_COMMANDS.md` is the lab README with the exact commands; the `.sh` files are the lab's batch scripts.
   - fastp (`--detect_adapter_for_pe -g -x -c`, Q20) -> `clean.sh`
   - `bwa mem -M`, `samtools view -q 20`, sort -> `aln1.sh`; Picard MergeSamFiles for re-sequenced plants -> `mergebam.sh`
   - Picard MarkDuplicates (`REMOVE_DUPLICATES true`) -> `dedup.sh`; ABRA2 indel realignment -> `realign1.sh`
   - `bcftools mpileup -a DP | bcftools call -m -f GQ` per chromosome, concatenated to `hutchinson_unfiltered.vcf.gz`
   - VCFtools filters, variant and invariant records separately: `--max-missing 0.5 --minQ 30 --minDP 3` (variants also `--maf 0.01`), remove plants with > 35% missing, `--min-meanDP 5 --max-meanDP 20`, then `bcftools concat` -> `hutchinson_allsites.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz` (and the variant-only `hutchinson_variable...` file). The lab's fourfold SNP VCF `hutchinson_filtered_4_fold_only.vcf` (used only for the structure SNP panel, folder 03) came from the same source; its producing script is not available here.
2. `snpable_mask/33_index_unfiltered_vcf_for_smcpp.sbatch`: links and indexes `hutchinson_unfiltered.vcf.gz`, writes contig/sample lists.
3. `snpable_mask/32_make_snpable_mask.sbatch` (calls `make_missing_mask_from_snpable_sam.py`): SNPable-style mappability mask. `splitfa` 80-mers, `bwa aln` + `bwa samse`, a base is callable only if a uniquely mapping k-mer covers it at its own position; `bedtools sort | merge`. Output `smcpp_runs/smcpp_final/mask/Mimulus_guttatus_var_IM62_v3.snpable_k80.missing.sorted.merged.bed` (107.2 Mb masked of 339.7 Mb). The `.bed.gz` and `.tbi` were then made with `bgzip` and `tabix -p bed` (manual step).
4. `focal_callable_mask/276_make_smcpp_six_focal_variant_mask_by_chr.sbatch` (array 1-14; needs the 131-sample list from folder 03): for the 131 focal plants, masks GT DP < 3, keeps biallelic SNPs with QUAL >= 30, F_MISSING <= 0.50 and 5 <= mean DP <= 20, and adds every other variant-like record to the mask. Outputs `smcpp_runs/smcpp_six_focal_variant_mask/vcf/by_chr/six_focal.<chr>.variant_only.no_maf.vcf.gz` and `mask/by_chr/six_focal.<chr>.snpable_plus_failed_variants.mask.bed(.gz)`. This is the "SNPable plus failed-variant" mask that defines callable fraction in all focal-group analyses (146.2 Mb callable).
5. `fourfold_sites/` (all-position fourfold sites, 662 *M. guttatus*):
   - `137_make_4fold_degenerate_site_list.sbatch`: keeps degeneracy column 5 == 4 -> `diversity_4fold_callable_no_maf_662/annotation_derived_4fold/mimulus_v3.degeneracy_col5eq4.fourfold.{bed,positions.tsv}`.
   - `124_make_4fold_callable_no_maf_662_samples.R`: 662-sample list (939 annotation minus the 5 contaminants; folder 03).
   - `164_make_corrected_4fold_callable_no_maf_662_by_chr.sbatch` (wrapper that runs `124_make_4fold_callable_no_maf_662_by_chr.sbatch` with the fourfold list): DP < 3 masked; SNPs QUAL >= 30; invariant records without QUAL filter; F_MISSING <= 0.50; 5 <= mean DP <= 20; no MAF.
   - `165_concat_corrected_4fold_callable_no_maf_662.sbatch` (runs `135_concat_...`): -> `diversity_4fold_callable_no_maf_662_corrected/vcf/guttatus_662.fourfold.callable.no_maf.merged.vcf.gz`.
   - `184_make_filtered_4fold_variant_vcfs_662.sbatch`: biallelic SNP subsets (no MAF and MAF >= 0.05).
   The fourfold annotation was also checked codon-by-codon against CDS/strand/reference in the paired demography input audit (folder 06).

## Software
fastp 0.24.0, BWA 0.7.17, SAMtools 1.21, Picard 2.25.6, ABRA2 2.23, BCFtools 1.21, VCFtools, BEDTools 2.30.0, `splitfa` (from Heng Li's SNPable tools), Python 3, R.

## Outputs used downstream
Filtered all-sites VCF (lab), SNPable mask, focal-group variant VCFs and callable masks, fourfold site list and the 662-sample fourfold callable VCFs.
