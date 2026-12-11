#!/usr/bin/env python3
"""Helpers for the fast PLINK-based BayPass input workflow."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_sample_lists(sample_list_dir: Path, pop_order: list[str]) -> dict[str, str]:
    pop_set = set(pop_order)
    sample_to_pop: dict[str, str] = {}
    for pop in pop_order:
        path = sample_list_dir / f"{pop}.samples.txt"
        if not path.exists():
            raise SystemExit(f"missing sample list for {pop}: {path}")
        with path.open() as handle:
            for line in handle:
                sample = line.strip()
                if not sample:
                    continue
                if sample in sample_to_pop:
                    raise SystemExit(f"sample appears in multiple populations: {sample}")
                sample_to_pop[sample] = pop
    bad = sorted(set(sample_to_pop.values()) - pop_set)
    if bad:
        raise SystemExit(f"sample lists include populations not in order file: {bad[:5]}")
    return sample_to_pop


def cmd_metadata(args: argparse.Namespace) -> None:
    args.out_dir.mkdir(parents=True, exist_ok=True)
    pop_order = [row["population"] for row in read_tsv(args.pop_order)]
    sample_to_pop = read_sample_lists(args.sample_list_dir, pop_order)

    sample_path = args.out_dir / f"{args.prefix}.samples.txt"
    map_path = args.out_dir / f"{args.prefix}.sample_to_population.tsv"
    with sample_path.open("w") as samples, map_path.open("w") as mapping:
        mapping.write("sample\tpopulation\n")
        for sample, pop in sorted(sample_to_pop.items()):
            samples.write(sample + "\n")
            mapping.write(f"{sample}\t{pop}\n")

    summary_path = args.out_dir / f"{args.prefix}.metadata_summary.tsv"
    with summary_path.open("w") as out:
        out.write(f"n_populations\t{len(pop_order)}\n")
        out.write(f"n_samples\t{len(sample_to_pop)}\n")
        out.write(f"sample_file\t{sample_path}\n")
        out.write(f"sample_to_population\t{map_path}\n")
        out.write(f"population_order\t{args.pop_order}\n")
    print(summary_path)


def cmd_rewrite_ped(args: argparse.Namespace) -> None:
    sample_to_pop = {}
    with args.sample_to_population.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            sample_to_pop[row["sample"]] = row["population"]

    with args.in_ped.open() as inp, args.out_ped.open("w") as out:
        for line in inp:
            parts = line.rstrip("\n").split()
            if len(parts) < 7:
                raise SystemExit(f"short PED line in {args.in_ped}")
            sample = parts[1]
            pop = sample_to_pop.get(sample)
            if pop is None:
                raise SystemExit(f"PED sample not in population map: {sample}")
            parts[0] = pop
            parts[1] = sample
            out.write(" ".join(parts) + "\n")
    print(args.out_ped)


def cmd_frq_to_baypass(args: argparse.Namespace) -> None:
    args.out_dir.mkdir(parents=True, exist_ok=True)
    pop_order = [row["population"] for row in read_tsv(args.pop_order)]
    pop_index = {pop: i for i, pop in enumerate(pop_order)}

    snp_map: dict[str, tuple[str, str]] = {}
    with args.map.open() as handle:
        duplicate_snps = set()
        for line in handle:
            chrom, snp, _cm, pos = line.rstrip("\n").split()[:4]
            if snp in snp_map:
                duplicate_snps.add(snp)
            snp_map[snp] = (chrom, pos)
    if duplicate_snps:
        examples = ", ".join(sorted(duplicate_snps)[:5])
        raise SystemExit(
            f"{args.map} has duplicate SNP IDs; BayPass conversion requires unique IDs. "
            f"Examples: {examples}"
        )

    data: dict[str, list[tuple[int, int, str, str] | None]] = defaultdict(lambda: [None] * len(pop_order))
    snp_order: list[str] = []
    with args.frq.open() as handle:
        header = handle.readline().strip().split()
        col = {name: i for i, name in enumerate(header)}
        required = ["SNP", "CLST", "A1", "A2", "MAC", "NCHROBS"]
        missing = [name for name in required if name not in col]
        if missing:
            raise SystemExit(f"{args.frq} missing columns: {missing}; header={header}")
        seen = set()
        for line in handle:
            parts = line.strip().split()
            if not parts:
                continue
            snp = parts[col["SNP"]]
            pop = parts[col["CLST"]]
            if pop not in pop_index:
                continue
            if snp not in seen:
                seen.add(snp)
                snp_order.append(snp)
            mac = int(float(parts[col["MAC"]]))
            nchrobs = int(float(parts[col["NCHROBS"]]))
            data[snp][pop_index[pop]] = (mac, nchrobs - mac, parts[col["A1"]], parts[col["A2"]])

    geno_path = args.out_dir / f"{args.prefix}.baypass.geno"
    map_path = args.out_dir / f"{args.prefix}.map"
    index_path = args.out_dir / f"{args.prefix}.snp_index.tsv"
    summary_path = args.out_dir / f"{args.prefix}.conversion_summary.tsv"

    n_missing_pop_rows = 0
    with geno_path.open("w") as geno, map_path.open("w") as mout, index_path.open("w") as idx:
        idx.write("MRK\tCHR\tPOS\tSNPID\tA1\tA2\n")
        for mrk, snp in enumerate(snp_order, start=1):
            chrom, pos = snp_map.get(snp, (".", "."))
            counts: list[str] = []
            a1 = a2 = "."
            for entry in data[snp]:
                if entry is None:
                    counts.extend(["0", "0"])
                    n_missing_pop_rows += 1
                    continue
                c1, c2, a1, a2 = entry
                counts.extend([str(c1), str(c2)])
            geno.write(" ".join(counts) + "\n")
            mout.write(f"{chrom}\t{snp}\t0\t{pos}\n")
            idx.write(f"{mrk}\t{chrom}\t{pos}\t{snp}\t{a1}\t{a2}\n")

    with summary_path.open("w") as out:
        out.write(f"frq_strat\t{args.frq}\n")
        out.write(f"plink_map\t{args.map}\n")
        out.write(f"population_order\t{args.pop_order}\n")
        out.write(f"n_populations\t{len(pop_order)}\n")
        out.write(f"n_sites_written\t{len(snp_order)}\n")
        out.write(f"n_missing_population_rows_filled_zero\t{n_missing_pop_rows}\n")
        out.write("filters\tGenerated from PLINK --freq counts --family after subsetting the existing genome-wide filtered variable VCF to 559 GEA samples; F_MISSING<=0.50 recalculated after subsetting; no additional MAF filter during GEA prep; no LD pruning; no four-fold restriction; no SNPable/repetitive mask\n")
        out.write(f"geno\t{geno_path}\n")
        out.write(f"map\t{map_path}\n")
        out.write(f"snp_index\t{index_path}\n")
    print(summary_path)


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("metadata")
    p.add_argument("--sample-list-dir", type=Path, required=True)
    p.add_argument("--pop-order", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--prefix", required=True)
    p.set_defaults(func=cmd_metadata)

    p = sub.add_parser("rewrite-ped")
    p.add_argument("--in-ped", type=Path, required=True)
    p.add_argument("--sample-to-population", type=Path, required=True)
    p.add_argument("--out-ped", type=Path, required=True)
    p.set_defaults(func=cmd_rewrite_ped)

    p = sub.add_parser("frq-to-baypass")
    p.add_argument("--frq", type=Path, required=True)
    p.add_argument("--map", type=Path, required=True)
    p.add_argument("--pop-order", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--prefix", required=True)
    p.set_defaults(func=cmd_frq_to_baypass)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
