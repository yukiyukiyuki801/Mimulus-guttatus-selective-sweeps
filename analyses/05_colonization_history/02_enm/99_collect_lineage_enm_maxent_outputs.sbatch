#!/usr/bin/env bash
#SBATCH --job-name=enm_mcoll
#SBATCH --partition=day
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/home/ps2327/ycga_work/mimulus/ch4/enm/logs/%x_%j.out
#SBATCH --error=/home/ps2327/ycga_work/mimulus/ch4/enm/logs/%x_%j.err

set -euo pipefail

bash /home/ps2327/ycga_work/mimulus/ch4/scripts/98_collect_lineage_enm_maxent_outputs.sh /home/ps2327/ycga_work/mimulus/ch4
