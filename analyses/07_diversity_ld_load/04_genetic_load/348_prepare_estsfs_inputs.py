#!/usr/bin/env python3
"""Prepare est-sfs input files for one chromosome and one mask tier."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path

BASES = ["A", "C", "G", "T"]


def open_text(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def dosage_alt(gt_field: str) -> list[int] | None:
    gt = gt_field.split(":", 1)[0].replace("|", "/")
    if gt in {".", "./.", ".|."}:
        return None
    parts = gt.split("/")
    if len(parts) != 2 or "." in parts:
        return None
    try:
        vals = [int(x) for x in parts]
    except ValueError:
        return None
    if any(v not in (0, 1) for v in vals):
        return None
    return vals


def gt_state(gt_field: str, ref: str, alt: str) -> str | None:
    vals = dosage_alt(gt_field)
    if vals is None:
        return None
    if sum(vals) == 0:
        return ref
    if sum(vals) == 2:
        return alt
    return None


def load_popmap(path: str) -> set[str]:
    samples = set()
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            sample = line.rstrip("\n").split("\t")[0]
            if sample.lower() != "sample":
                samples.add(sample)
    return samples


def load_annotation_sites(path: str):
    sites = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            ref = row["ref"].upper()
            alt = row["alt"].upper()
            if len(ref) == 1 and len(alt) == 1 and ref in BASES and alt in BASES:
                sites[(row["chrom"], int(row["pos"]), ref, alt)] = row
    return sites


def load_outgroup_states(path: str, positions: set[tuple[str, int]]):
    states = {}
    sample_idx = None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                sample_idx = samples.index("Porch")
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos = f[0], int(f[1])
            if (chrom, pos) not in positions:
                continue
            ref, alt = f[3].upper(), f[4].upper()
            if "," in alt or len(ref) != 1 or len(alt) != 1:
                states[(chrom, pos)] = None
                continue
            states[(chrom, pos)] = (ref, alt, gt_state(f[9 + sample_idx], ref, alt))
    return states


def counts_string(counts: dict[str, int]) -> str:
    return ",".join(str(counts.get(b, 0)) for b in BASES)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--tier", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--outgroup-vcf", required=True)
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-called-alleles", type=int, default=2)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    input_dir = outdir / "inputs"
    sidecar_dir = outdir / "sidecars"
    input_dir.mkdir(parents=True, exist_ok=True)
    sidecar_dir.mkdir(parents=True, exist_ok=True)

    focal_samples = load_popmap(args.popmap)
    ann = load_annotation_sites(args.annotation)
    positions = {(chrom, pos) for chrom, pos, _ref, _alt in ann}
    outgroup = load_outgroup_states(args.outgroup_vcf, positions)

    handles = {}
    sidecars = {}
    counts_by_n = defaultdict(int)
    skipped = defaultdict(int)
    sample_idx = []
    header_samples = []

    def get_handles(n_called: int):
        if n_called not in handles:
            inp = input_dir / f"{args.chrom}.{args.tier}.n{n_called}.estsfs_input.txt"
            side = sidecar_dir / f"{args.chrom}.{args.tier}.n{n_called}.sites.tsv"
            handles[n_called] = open(inp, "w")
            sidecars[n_called] = open(side, "w", newline="")
            w = csv.writer(sidecars[n_called], delimiter="\t")
            w.writerow(["local_site", "chrom", "pos", "ref", "alt", "major", "minor", "n_called_alleles", "outgroup_base"])
        return handles[n_called], sidecars[n_called]

    with open_text(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header_samples = line.rstrip("\n").split("\t")[9:]
                sample_idx = [i for i, s in enumerate(header_samples) if s in focal_samples]
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = f[0], int(f[1]), f[3].upper(), f[4].upper()
            key = (chrom, pos, ref, alt)
            if key not in ann:
                continue
            if "," in alt or len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES:
                skipped["non_biallelic_or_non_acgt"] += 1
                continue
            counts = {b: 0 for b in BASES}
            for i in sample_idx:
                vals = dosage_alt(f[9 + i])
                if vals is None:
                    continue
                for val in vals:
                    counts[alt if val == 1 else ref] += 1
            n_called = sum(counts.values())
            if n_called < args.min_called_alleles:
                skipped["too_few_called_alleles"] += 1
                continue
            sorted_counts = sorted(BASES, key=lambda b: (-counts[b], BASES.index(b)))
            major = sorted_counts[0]
            minor = next((b for b in sorted_counts[1:] if counts[b] > 0), sorted_counts[1])
            og = outgroup.get((chrom, pos))
            out_counts = {b: 0 for b in BASES}
            out_base = "missing"
            if og is not None:
                og_ref, og_alt, og_base = og
                if og_ref == ref and og_alt == alt and og_base in BASES:
                    out_counts[og_base] = 1
                    out_base = og_base
            inp, side = get_handles(n_called)
            counts_by_n[n_called] += 1
            inp.write(f"{counts_string(counts)}\t{counts_string(out_counts)}\n")
            writer = csv.writer(side, delimiter="\t")
            writer.writerow([counts_by_n[n_called], chrom, pos, ref, alt, major, minor, n_called, out_base])

    for fh in handles.values():
        fh.close()
    for fh in sidecars.values():
        fh.close()

    summary = outdir / f"{args.chrom}.{args.tier}.estsfs_prepare_summary.tsv"
    with open(summary, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerow(["chrom", args.chrom])
        writer.writerow(["tier", args.tier])
        writer.writerow(["focal_samples", len(focal_samples)])
        writer.writerow(["annotation_sites", len(ann)])
        writer.writerow(["input_strata", len(counts_by_n)])
        writer.writerow(["prepared_sites", sum(counts_by_n.values())])
        for n, count in sorted(counts_by_n.items()):
            writer.writerow([f"n_called_{n}", count])
        for key, count in sorted(skipped.items()):
            writer.writerow([f"skipped_{key}", count])
    print(f"summary={summary}")
    print(f"prepared_sites={sum(counts_by_n.values())}")


if __name__ == "__main__":
    main()
