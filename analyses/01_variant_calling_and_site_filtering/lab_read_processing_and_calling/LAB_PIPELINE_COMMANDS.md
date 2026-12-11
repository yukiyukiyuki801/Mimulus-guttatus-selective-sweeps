# hutchinson

Paths to relevant directories.

Raw sequences: ```/gpfs/ycga/project/coughlan/shared/hutchinson2025/genomes```

Deduplicated BAM files: ```/gpfs/ycga/project/coughlan/shared/hutchinson2025/dedup```

Realigned BAM files: ```/gpfs/ycga/project/coughlan/shared/hutchinson2025/realigned```

VCF files:  ```/gpfs/ycga/project/coughlan/shared/hutchinson2025/vcf```

## Downloading sequences

Transfer sequences from YCGA to McCleary.

```
wget -r -nH --cut-dirs=2 -np -l 4 --execute robots=off [PATH_TO_YCGA_REPOSITORY]
```

Paths for project RQ32811 at the YCGA:
- Batch 1 (N=95): ```fcb.ycga.yale.edu:3010/g1pXyF830yuO3tWXui8ZOw3e5nfaeut/sample_dir_000016528```
- Batch 2 (N=192): ```fcb.ycga.yale.edu:3010/ORacVyQaQqRdYvRtM9yqoDYa8o451x8/sample_dir_000016574```
- Batch 3 (N=94): ```fcb.ycga.yale.edu:3010/iOe2CkNRFtwPXkHzZOuRHXtccr7l93f/sample_dir_000016667```
- Batch 4 (N=423): ```fcb.ycga.yale.edu:3010/mEW4ZEVKNjGICQ58BSSoaso5kidfvrw/sample_dir_000016966```
- Batch 5 (N=39): ```fcb.ycga.yale.edu:3010/6xrilq39TPkUpx282GSySFAhoct7n0h/sample_dir_000017061```
- Sample 282-2: ```fcb.ycga.yale.edu:3010/CheXJLT7csh64o9AYrrslORkv2kdn7k/sample_dir_000016607```

Please note that many samples from batch 4 and 5 were sequenced twice.

## Cleaning

Get a list of fastq files (two files per sample: forward and reverse)

```
ls */*.fastq.gz > list_fastq_batch1-2-3.txt
```

Get a list of filename roots (one per sample). In our case, all the fastq files end in either "R1_001.fastq.gz" or "R2_001.fastq.gz".

```
cat list_fastq_batch1-2-3.txt | sed 's|R1_001.fastq.gz||g' | sed 's|R2_001.fastq.gz||g' | sort -u > list_roots_batch1-2-3.txt
```

Trim Illumina adapters and filtered sequences using fastp. We set a quality score threshold of 20, corresponding to a call accuracy of 99%.

```
out=[PATH]

for sp in $(cat ./list_roots_batch1-2-3.txt)
do
echo "fastp: Processing sample ${sp}"
fastp \
-i ${sp}R1_001.fastq.gz \
-I ${sp}R2_001.fastq.gz \
-o $out$(echo "${sp}" | awk -F '/' '{print $2}')R1_001_clean.fastq.gz \
-O $out$(echo "${sp}" | awk -F '/' '{print $2}')R2_001_clean.fastq.gz \
-j $out$(echo "${sp}" | awk -F '/' '{print $1}').json \
--detect_adapter_for_pe -g -x -c --thread 30
done
```

On average, 98.72% (SD = 0.35%) of the reads passed the quality control.

## Alignment

Split the list of files (N=381) into two to submit two independent jobs.

```
head list_roots_batch1-2-3.txt -n 191 > list_roots_batch1-2-3_part1.txt
cat list_roots_batch1-2-3.txt | tail -n 190 > list_roots_batch1-2-3_part2.txt
```

Align sequences to the reference genome using BWA-MEM and clean them using SAMtools with a mapping quality threshold of 20. We additionally sorted the mapped reads according to their position on the chromosomes.

```
clean=[PATH]
out=[PATH]

for sp in $(cat list_roots_batch1-2-3_part1.txt)
do
echo "Processing sample ${sp}"
bwa mem -M -t 30 Mimulus_guttatus_var_IM62_v3.mainGenome.fasta \
$clean$(echo "${sp}" | awk -F '/' '{print $2}')R1_001_clean.fastq.gz \
$clean$(echo "${sp}" | awk -F '/' '{print $2}')R2_001_clean.fastq.gz | \
samtools view -q 20 -@30 -b | \
samtools sort -@30 -o $out$(echo "${sp}" | awk -F '/' '{print $2}')clean_q20_sorted.bam
done
```

## Merging

Some samples were sequenced twice and their corresponding BAM files should be merged before continuing (batch 4 & 5).

```
bams=[PATH]
out=[PATH]

for sp in $(cat $bams/list_bam45_duplicated.txt) # File names are separated by a double hyphen
do
echo "Processing sample ${sp}"
java -jar $EBROOTPICARD/picard.jar MergeSamFiles \
I=$bams/$(echo "${sp}" | awk -F '--' '{print $1}') \
I=$bams/$(echo "${sp}" | awk -F '--' '{print $2}') \
O=$out/$(echo "${sp}" | awk -F '_' '{print $1}')_clean_q20_sorted_merged.bam \
ASSUME_SORTED=true CREATE_INDEX=true
done
```

## Deduplication

Identify reads that derived from PCR duplicates and remove them using Picard.

```
bams=[PATH]
out=[PATH]

# Get a list of bam files (one per sample)
ls $bams/*.bam > list_bam_batch1-2-3.txt

for sp in $(cat $bams/list_bam_batch1-2-3.txt)
do
echo "Processing sample ${sp}"
java -jar $EBROOTPICARD/picard.jar MarkDuplicates \
-I $bams/${sp} \
-O $out/$(echo "${sp}" | awk -F '.' '{print $1}')_dedup.bam \
-M $out/$(echo "${sp}" | awk -F 'clean' '{print $1}')dedupmetrics.txt \
-REMOVE_DUPLICATES true
done
```

## Realignment

Realign reads to detect indels. The BAM files must be indexed.

```
ref=[PATH]/Mimulus_guttatus_var_IM62_v3.mainGenome.fasta
out=[PATH]
dedup=[PATH]

for sp in $(cat list_dedupbam_batch1.txt) # Batches of 170 samples
do
echo "Processing sample ${sp}"
samtools index ${sp} -@ 30
abra2 \
--in $dedup/${sp} \
--out $out/$(echo "${sp}" | awk -F '.' '{print $1}')_abra2.bam \
--ref $ref \
--threads 12 \
--tmpdir tmp_abra2
done
```

## Alignment stats

We estimated the number of reads passed through quality filtering, the mean and standard deviation of sequencing depth per sequence, and the percentage of reads paired. We also indexed the realigned bam files for further analyses.

```
samtools depth sample1_sorted_merged.bam -@ 30 | awk '{sum+=$3; sumsq+=$3*$3} END { print sum/NR,"\t", sqrt(sumsq/NR - (sum/NR)**2)}' > sample1_bamdepth.txt
samtools flagstat -O tsv sample1_sorted_merged.bam -@ 30 > sample1_bamstats.txt
samtools index ${sp} -@ 20
```

## SNP calling

We used BCFtools mpileup and BCFtools call to call for SNPs. Since we are interested in estimating nucleotide diversity, we kept the invariant sites in the resulting VCF files. We also included the depth attribute in the resulting VCF because that information is needed for downstream analyses. Given our large sample size, we called SNPs per chromosome and then merged the output VCFs.

```
bcftools mpileup -f Mimulus_guttatus_var_IM62_v3.mainGenome.fasta \
-r Chr_01 -b list_realigned_bams.txt -a DP | bcftools call -m -f GQ \
-o Chr_01.vcf

bcftools concat *.vcf -O z -o hutchinson_unfiltered.vcf.gz
```
## VCF filtering

Before conducting population-level analyses, we filtered the VCFs for missingness, site quality scores, and depth using VCFtools. We filtered the variant and invariant sites separately to prevent the loss of invariant sites during filtering.

We only kept variants that:
- were genotyped in 50% of individuals
- had a minimum quality score of 30
- had a minimum minor allele count of 1
- had a minimum depth per sample of 3 reads (genotypes with less than 3 reads were recoded as missing data)

```
vcftools --gzvcf hutchinson_unfiltered.vcf.gz --max-missing 0.5 --maf 0.01 --minQ 30 --minDP 3 --recode --recode-INFO-all --out hutchinson_var.m50q30maf1dp3
vcftools --gzvcf hutchinson_unfiltered.vcf.gz --max-missing 0.5 --max-maf 0 --minQ 30 --minDP 3 --recode --recode-INFO-all --out hutchinson_inv.m50q30maf0dp3
```

We inspected the distribution of missingness of all individuals and removed the individuals with the highest proportion of missing data.

```
vcftools --vcf hutchinson_var.m50q30maf1dp3.recode.vcf --missing-indv > hutchinson_var.missing.txt
```

The individual with most missing data (>35%) were: 246-1, DUN, CG, TBC, 167-2, TSG, HAC13, SOL, WLC, 197-1, MEX.

```
vcftools --vcf hutchinson_var.m50q30maf1dp3.recode.vcf --remove samples_remove.txt --recode --recode-INFO-all --out hutchinson_var.m50q30maf1dp3rm35
vcftools --vcf hutchinson_inv.m50q30maf0dp3.recode.vcf --remove samples_remove.txt --recode --recode-INFO-all --out hutchinson_inv.m50q30maf0dp3rm35
```

We set the minimum mean depth as 5 for all VCFs and the maximum mean depth as d+3*sqrt(d), where d=mean depth. To determine the maximum mean depth, we inspected the distribution of this value across all sites.

```
vcftools --vcf hutchinson_var.m50q30maf1dp3rm35.recode.vcf --site-mean-depth --out hutchinson_var.meandepth
```

The maximum mean depth corresponded to 20 (d=10.27).

```
vcftools --vcf hutchinson_var.m50q30maf1dp3rm35.recode.vcf --min-meanDP 5 --max-meanDP 20 --recode --recode-INFO-all --out hutchinson_var.m50q30maf1dp3rm35MinDP5MaxDP20
vcftools --vcf hutchinson_inv.m50q30maf0dp3rm35.recode.vcf --min-meanDP 5 --max-meanDP 20 --recode --recode-INFO-all --out hutchinson_inv.m50q30maf0dp3rm35MinDP5MaxDP20
```

Finally, we indexed and concatenated the variant and invariant sites in a single file.

```
bgzip -c hutchinson_var.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf > hutchinson_var.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz
bgzip -c hutchinson_inv.m50q30maf0dp3rm35MinDP5MaxDP20.recode.vcf > hutchinson_inv.m50q30maf0dp3rm35MinDP5MaxDP20.recode.vcf.gz

tabix hutchinson_var.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz
tabix hutchinson_inv.m50q30maf0dp3rm35MinDP5MaxDP20.recode.vcf.gz

bcftools concat --allow-overlaps hutchinson_var.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz hutchinson_inv.m50q30maf0dp3rm35MinDP5MaxDP20.recode.vcf.gz -O z -o hutchinson_allsites.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz
tabix hutchinson_allsites.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz
```

## GWAS

Remove accessions without phenotypic data (N=215), keeping only biallelic sites (MAF>0.01)

```
vcftools --gzvcf hutchinson_allsites.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz --maf 0.01 --recode --recode-INFO-all --out hutchinson_variable.m50q30maf1dp3rm35MinDP5MaxDP20
bgzip hutchinson_variable.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf > hutchinson_variable.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz
vcftools --gzvcf hutchinson_variable.m50q30maf1dp3rm35MinDP5MaxDP20.recode.vcf.gz --remove no_pheno.ir --recode --recode-INFO-all --stdout | bgzip > hutchinson_variable_gwas.m50q30maf1dp3rm35MinDP5MaxDP20.vcf.gz
bcftools view -m2 -M2 -v snps hutchinson_variable_gwas.m50q30maf1dp3rm35MinDP5MaxDP20.vcf.gz -O z -o hutchinson_variable_gwas_biallelic.m50q30maf1dp3rm35MinDP5MaxDP20.vcf.gz
```

Inspect the distribution of missingness across accessions.

```
vcftools --gzvcf hutchinson_variable_gwas_biallelic.m50q30maf1dp3rm35MinDP5MaxDP20.vcf.gz --missing-indv > hutchinson_variable_gwas_biallelic.missing.txt
```
- Mean = 12.7%
- Median = 12.3%
- Max. value = 29.2%
- 28/717 accessions with >20% missing data
- 12/717 accessions with >23% missing data

Convert the VCF to BED format, including phenotypic data (one trait at a time, e.g., flowering time).

```
plink2 --vcf hutchinson_variable_gwas_biallelic.m50q30maf1dp3rm35MinDP5MaxDP20.vcf.gz --make-bed --out hutchinson_variable_gwas_biallelic --allow-extra-chr
```

Update BED files with phenotypic data (one file per trait).

```
plink2 --bfile hutchinson_variable_gwas_biallelic --allow-extra-chr --pheno phenotype_all.txt --pheno-name "flower_time" --make-bed --out hutchinson_gwas.flower_time
plink2 --bfile hutchinson_variable_gwas_biallelic --allow-extra-chr --pheno phenotype_all.txt --pheno-name "flower_length" --make-bed --out hutchinson_gwas.flower_length
plink2 --bfile hutchinson_variable_gwas_biallelic --allow-extra-chr --pheno phenotype_all.txt --pheno-name "rhizomes" --make-bed --out hutchinson_gwas.rhizomes
...
plink2 --bfile hutchinson_variable_gwas_biallelic --allow-extra-chr --pheno phenotype_all.txt --pheno-name "death_from_wilt" --make-bed --out hutchinson_gwas.death_from_wilt
```

Compute the relatedness matrix.

```
gemma -bfile hutchinson_gwas.flower_time -gk 1 -o hutchinson_gwas.flower_time
gemma -bfile hutchinson_gwas.flower_length -gk 1 -o hutchinson_gwas.flower_length
gemma -bfile hutchinson_gwas.rhizomes -gk 1 -o hutchinson_gwas.rhizomes
...
gemma -bfile hutchinson_gwas.death_from_wilt -gk 1 -o hutchinson_gwas.death_from_wilt
```

Perform GWAS using a likelihood ratio test, including batch and bench as covariates.

```
gemma -bfile hutchinson_gwas.flower_time -k output/hutchinson_gwas.flower_time.cXX.txt -c hutchinson_covariate.txt -lmm 2 -o hutchinson_gwas.flower_time.lmm
gemma -bfile hutchinson_gwas.flower_length -k output/hutchinson_gwas.flower_length.cXX.txt -c hutchinson_covariate.txt -lmm 2 -o hutchinson_gwas.flower_length.lmm
gemma -bfile hutchinson_gwas.rhizomes -k output/hutchinson_gwas.rhizomes.cXX.txt -c hutchinson_covariate.txt -lmm 2 -o hutchinson_gwas.rhizomes.lmm
...
gemma -bfile hutchinson_gwas.death_from_wilt -k output/hutchinson_gwas.death_from_wilt.cXX.txt -c hutchinson_covariate.txt -lmm 2 -o hutchinson_gwas.death_from_wilt.lmm
```
