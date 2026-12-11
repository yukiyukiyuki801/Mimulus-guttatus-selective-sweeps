#!/usr/bin/env bash
#SBATCH --job-name=mim_fullCDS_calls
#SBATCH --partition=day,ycga
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
set -euo pipefail
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
module purge
module load BCFtools/1.21-GCC-13.3.0
ROOT="$PWD/phylogeny_dating/recent_guttatus_coalescent_20261023/all_genes_full_CDS"
PY="$PWD/phylogeny_dating/recent_guttatus_coalescent_20261023/software/whatshap_env/bin/python"
readarray -t fields < <("$PY" - "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv,sys
rows=list(csv.DictReader(open('phylogeny_dating/recent_guttatus_coalescent_20261023/all_genes_full_CDS/design/samples.tsv'),delimiter='\t'))
r=rows[int(sys.argv[1])-1]
print(r['sequence_id']);print(r['bam_path'])
PY
)
sid="${fields[0]}"
bam="${fields[1]}"
ref="$PWD/phylogeny_dating/recent_guttatus_coalescent_20261023/multireference/mapping_references/Mimulus_guttatus_IM62/genome.fa"
mkdir -p "$ROOT/calls/$sid"
if [[ ! -s "$ROOT/calls/$sid/all_sites.bcf.csi" ]]; then
  bcftools mpileup -Ou -f "$ref" -R "$ROOT/design/full_gene_regions.bed" -q 30 -Q 20 -d 10000 -a FORMAT/DP,FORMAT/AD "$bam" |
    bcftools call -m -P 0.01 -f GQ -Ob -o "$ROOT/calls/$sid/all_sites.tmp.bcf"
  mv "$ROOT/calls/$sid/all_sites.tmp.bcf" "$ROOT/calls/$sid/all_sites.bcf"
  bcftools index "$ROOT/calls/$sid/all_sites.bcf"
fi
"$PY" scripts/716_export_full_gene_sample.py "$SLURM_ARRAY_TASK_ID"
