#!/usr/bin/env python3
"""Reservoir sample BayPass genotype lines for omega estimation."""

from __future__ import annotations

import argparse
import random
from pathlib import Path


BASE = Path("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4")
DEFAULT_IN = BASE / "gea_baypass_55pop_genomewide_filtered_snps/baypass_inputs/gea55_genomewide_filtered_snps.baypass.geno"
DEFAULT_OUT = BASE / "gea_baypass_55pop_genomewide_filtered_snps/omega/gea55_genomewide_filtered_snps.omega_subset.geno"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--geno", type=Path, default=DEFAULT_IN)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--n-sites", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=20260715)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.geno.exists():
        raise SystemExit(f"missing genotype input: {args.geno}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    random.seed(args.seed)
    reservoir: list[str] = []
    total = 0
    with args.geno.open() as handle:
        for line in handle:
            total += 1
            if len(reservoir) < args.n_sites:
                reservoir.append(line)
            else:
                j = random.randrange(total)
                if j < args.n_sites:
                    reservoir[j] = line
    with args.out.open("w") as out:
        out.writelines(reservoir)
    summary = args.out.with_suffix(args.out.suffix + ".summary.tsv")
    with summary.open("w") as out:
        out.write(f"source\t{args.geno}\n")
        out.write(f"total_sites\t{total}\n")
        out.write(f"sampled_sites\t{len(reservoir)}\n")
        out.write(f"seed\t{args.seed}\n")
    print(args.out)


if __name__ == "__main__":
    main()
