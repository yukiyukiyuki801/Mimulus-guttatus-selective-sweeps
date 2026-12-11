#!/usr/bin/env python3
"""Build SIFT4G inputs for all REF->ALT nonsynonymous coding SNPs.

The previous SIFT4G run only scored Porch-hom-ref nonsynonymous variants. For
est-sfs polarization we need the functional score of the REF->ALT substitution
independent of the outgroup state, then est-sfs supplies P(REF ancestral).
"""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path


def open_text(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def read_fasta(path: str) -> dict[str, str]:
    seqs, name, chunks = {}, None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                header = line[1:]
                name = header.split()[0].replace(".p", "").replace(".v3.1", "")
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    return seqs


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--variant-table", required=True)
    p.add_argument("--protein-fasta", required=True)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    subst_dir = outdir / "sift4g_substitutions"
    subst_dir.mkdir(parents=True, exist_ok=True)
    proteins = read_fasta(args.protein_fasta)
    subst_by_tx = defaultdict(set)
    rows = 0
    with open(args.variant_table) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rows += 1
            if row.get("consequence") != "nonsynonymous":
                continue
            tid = row["transcript"]
            subst = row["substitution"]
            if tid in proteins and subst and "NA" not in subst and "X" not in subst and "*" not in subst:
                subst_by_tx[tid].add(subst)

    query = outdir / "sift4g_query.primary_transcripts.fasta"
    jobs = outdir / "transcript_sift_jobs.tsv"
    with open(query, "w") as fa, open(jobs, "w") as job:
        job.write("transcript\tprotein_length\tn_substitutions\tsubst_file\n")
        for tid in sorted(subst_by_tx):
            subst_file = subst_dir / f"{tid}.subst"
            with open(subst_file, "w") as out:
                out.write("\n".join(sorted(subst_by_tx[tid])) + "\n")
            fa.write(f">{tid}\n{proteins[tid]}\n")
            job.write(f"{tid}\t{len(proteins[tid])}\t{len(subst_by_tx[tid])}\t{subst_file}\n")

    print(f"coding_variant_rows={rows}")
    print(f"transcripts_with_refalt_sift_jobs={len(subst_by_tx)}")
    print(f"refalt_unique_substitutions={sum(len(v) for v in subst_by_tx.values())}")
    print(f"query={query}")
    print(f"subst_dir={subst_dir}")
    print(f"jobs={jobs}")


if __name__ == "__main__":
    main()
