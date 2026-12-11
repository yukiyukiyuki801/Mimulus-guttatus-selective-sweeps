#!/bin/bash
#SBATCH --job-name=mim_restore_fourfold_column_mapping_repair
#SBATCH --partition=day,ycga
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
set -euo pipefail
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
module purge
module load BCFtools/1.21-GCC-13.3.0
export CH4_BASE=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export LD_LIBRARY_PATH="/vast/palmer/apps/avx2/software/beagle-lib/4.0.0-GCC-12.2.0/lib:${LD_LIBRARY_PATH:-}"
/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/phylogeny_dating/recent_guttatus_coalescent_20261023/software/whatshap_env/bin/python -I -B /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/phylogeny_dating/recent_guttatus_coalescent_20261023/restored_taxa_fixed_topology_20261030/software/932_fixed_topology_calibrated_phylogeny.py fourfold
