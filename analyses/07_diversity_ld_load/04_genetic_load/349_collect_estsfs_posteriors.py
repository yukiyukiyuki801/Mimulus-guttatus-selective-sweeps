#!/usr/bin/env python3
"""Collect est-sfs P(REF ancestral) tables from per-n strata outputs."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def parse_panc(path: Path) -> dict[int, float]:
    out = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("0 "):
                continue
            f = line.split()
            if len(f) >= 3:
                out[int(f[0])] = float(f[2])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--tier", required=True)
    ap.add_argument("--estsfs-dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    root = Path(args.estsfs_dir)
    rows = []
    for sidecar in sorted((root / "sidecars").glob(f"{args.chrom}.{args.tier}.n*.sites.tsv")):
        parts = sidecar.name.split(".")
        # Expected: Chr_09.unmasked.n164.sites.tsv.  The n-tag is the field
        # before "sites", not "sites" itself.
        n_tag = parts[-3]
        panc = root / "outputs" / f"{args.chrom}.{args.tier}.{n_tag}.p_anc.txt"
        if not panc.exists():
            continue
        probs = parse_panc(panc)
        with open(sidecar) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                local = int(row["local_site"])
                p_major = probs.get(local)
                if p_major is None:
                    continue
                ref = row["ref"]
                alt = row["alt"]
                major = row["major"]
                if major == ref:
                    p_ref = p_major
                elif major == alt:
                    p_ref = 1.0 - p_major
                else:
                    p_ref = "NA"
                p_alt = 1.0 - p_ref if isinstance(p_ref, float) else "NA"
                rows.append({
                    "chrom": row["chrom"],
                    "pos": row["pos"],
                    "ref": ref,
                    "alt": alt,
                    "major": major,
                    "minor": row["minor"],
                    "n_called_alleles": row["n_called_alleles"],
                    "outgroup_base": row["outgroup_base"],
                    "p_major_ancestral": p_major,
                    "p_ref_ancestral": p_ref,
                    "p_alt_ancestral": p_alt,
                    "p_alt_derived": p_ref,
                })
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    fields = ["chrom", "pos", "ref", "alt", "major", "minor", "n_called_alleles", "outgroup_base", "p_major_ancestral", "p_ref_ancestral", "p_alt_ancestral", "p_alt_derived"]
    with open(args.out, "w", newline="") as out:
        writer = csv.DictWriter(out, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"out={args.out}")
    print(f"posterior_sites={len(rows)}")


if __name__ == "__main__":
    main()
