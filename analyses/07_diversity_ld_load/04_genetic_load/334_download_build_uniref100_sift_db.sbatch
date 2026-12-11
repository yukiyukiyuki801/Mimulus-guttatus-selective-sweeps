#!/usr/bin/env bash
#SBATCH --job-name=uniref100_sift_db
#SBATCH --partition=ycga
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/uniref100_sift_db_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/genetic_load_six_focal/logs/uniref100_sift_db_%j.err

set -euo pipefail

ROOT=/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4
DBDIR="$ROOT/genetic_load_six_focal/db/uniref100"
mkdir -p "$DBDIR" "$ROOT/genetic_load_six_focal/logs"

module purge
module load BLAST+/2.16.0-gompi-2024a

URL=https://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref100/uniref100.fasta.gz
GZ="$DBDIR/uniref100.fasta.gz"
FA="$DBDIR/uniref100.SIFT.fasta"

echo "date=$(date)"
echo "host=$(hostname)"
echo "url=$URL"
echo "dbdir=$DBDIR"

if [[ ! -s "$GZ" && ! -s "$FA" ]]; then
  wget -c -O "$GZ" "$URL"
fi

if [[ ! -s "$FA" ]]; then
  gzip -cd "$GZ" > "$FA"
fi

if [[ ! -s "$FA.pin" && ! -s "$FA.00.pin" ]]; then
  makeblastdb -in "$FA" -dbtype prot -parse_seqids -out "$FA"
fi

echo "done=$(date)"
find "$DBDIR" -maxdepth 1 -type f -printf '%f\t%s bytes\n' | sort
