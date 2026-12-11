#!/bin/bash
#SBATCH --account=coughlan --partition=day,ycga -c 4 --mem=24G -t 4:00:00 -J ch4_xpehh
#SBATCH -o logs/xpehh_%A_%a.out -e logs/xpehh_%A_%a.err
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/sweep_window_stat_enrichment_20261205
P=(north south coast); pair=${P[$((SLURM_ARRAY_TASK_ID/14))]}; c=$((SLURM_ARRAY_TASK_ID%14+1)); chrom=$(printf Chr_%02d $c)
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python software/xpehh_export.py $pair $c
module load R/4.4.1-foss-2022b
Rscript software/xpehh_scan.R $pair $chrom /vast/palmer/scratch/coughlan/ps2327/sweep_enrichment_xpehh_work 4 && rm -f /vast/palmer/scratch/coughlan/ps2327/sweep_enrichment_xpehh_work/${pair}_${chrom}_anc.u8 /vast/palmer/scratch/coughlan/ps2327/sweep_enrichment_xpehh_work/${pair}_${chrom}_der.u8
