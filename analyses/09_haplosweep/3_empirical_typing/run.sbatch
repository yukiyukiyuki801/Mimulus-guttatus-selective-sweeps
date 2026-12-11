#!/bin/bash
#SBATCH -p day,ycga,week,scavenge
#SBATCH --requeue -c 4 --mem=32G -t 6:00:00 -J hs_real
#SBATCH -o logs/%x_%a.out
G=(north_der_node968 north_anc_node672 coast_anc_node997 coast_der_node1057 south_der_node1194 south_anc_node1145_noSCH)
cd /gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/haplosweep_empirical_typing_20261126

/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/tools/diploshic_env/bin/python -u software/type_real.py ${G[$SLURM_ARRAY_TASK_ID]}
