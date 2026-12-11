#!/usr/bin/env bash
#SBATCH --job-name=dating_ortho_calls
#SBATCH --partition=day,ycga
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
set -euo pipefail
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
module purge
module load SAMtools/1.21-GCC-13.3.0 BCFtools/1.21-GCC-13.3.0
PY=/vast/palmer/home.mccleary/ps2327/miniconda3/bin/python
ENV="$PWD/phylogeny_dating/recent_guttatus_coalescent_20261023/software/whatshap_env/bin"
ROOT="$PWD/phylogeny_dating/recent_guttatus_coalescent_20261023/multireference"
MANIFEST="${1:-$ROOT/design/mapping_tasks.json}"
readarray -t fields < <("$PY" - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import json,sys
t=next(t for t in json.load(open(sys.argv[1])) if t['task_id']==int(sys.argv[2]))
print(t['sequence_id']);print(t['mapping_reference_id'])
if t.get('input_mode')=='existing_correct_reference_BAM':
 assert t['reference_coordinate_validation'] is True
 print(t['input_bam'])
else:print('')
PY
)
sid="${fields[0]}"
taxon="${fields[1]}"
ref="$ROOT/mapping_references/$taxon/genome.fa"
bam="$ROOT/mapping/$sid/mapped.markdup.bam"
if [[ -n "${fields[2]:-}" ]]; then bam="${fields[2]}"; else test -s "$ROOT/mapping/$sid/mapping_complete.json"; fi
dir="$ROOT/calls/$sid"
mkdir -p "$dir"
test -s "$ROOT/design/cross_reference_loci.json"
samtools quickcheck -v "$bam"
if [[ ! -s "$dir/all_sites.bcf.csi" ]]; then
 bcftools mpileup -f "$ref" -R "$ROOT/design/$taxon.regions.bed" -q 30 -Q 20 -d 1000 -a FORMAT/DP,FORMAT/AD -Ou "$bam" |
  bcftools call -m -P 0.01 -a GQ -Ob -o "$dir/all_sites.partial.bcf"
 n=$(bcftools query -l "$dir/all_sites.partial.bcf" | wc -l)
 if [[ "$n" -ne 1 ]]; then echo "Expected one biological sample in $bam; found $n" >&2; exit 2; fi
 printf '%s\n' "$sid" > "$dir/sample_name.txt"
 bcftools reheader -s "$dir/sample_name.txt" -o "$dir/all_sites.bcf" "$dir/all_sites.partial.bcf"
 rm "$dir/all_sites.partial.bcf"
 bcftools index -f "$dir/all_sites.bcf"
fi
bcftools view -v snps -m2 -M2 -i 'QUAL>=20 && FORMAT/DP>=5 && FORMAT/GQ>=20' -Oz -o "$dir/phase_input.vcf.gz" "$dir/all_sites.bcf"
bcftools index -f "$dir/phase_input.vcf.gz"
"$ENV/whatshap" phase --reference "$ref" --sample "$sid" --ignore-read-groups --mapping-quality 30 -o "$dir/read_phased.vcf" "$dir/phase_input.vcf.gz" "$bam"
bcftools view -Oz -o "$dir/read_phased.vcf.gz" "$dir/read_phased.vcf"
bcftools index -f "$dir/read_phased.vcf.gz"
rm "$dir/read_phased.vcf"
"$ENV/python" scripts/701_extract_multireference_dating_sample.py --task "$SLURM_ARRAY_TASK_ID" --manifest "$MANIFEST"
