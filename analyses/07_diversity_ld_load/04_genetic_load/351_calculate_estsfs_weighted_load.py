#!/usr/bin/env python3
"""Calculate est-sfs posterior-weighted genetic load for masked/no-mask tiers."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path


def open_text(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def fnum(x: str) -> float | None:
    try:
        if x in {"", "NA", "."}:
            return None
        return float(x)
    except ValueError:
        return None


def dosage_alt(gt_field: str) -> int | None:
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
    return sum(vals)


def load_popmap(path: str) -> dict[str, str]:
    popmap = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            sample, group = line.rstrip("\n").split("\t")[:2]
            if sample.lower() != "sample":
                popmap[sample] = group
    return popmap


def load_annotation(path: str, deleterious_cutoff: float, severe_cutoff: float):
    ann = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            ref, alt = row["ref"].upper(), row["alt"].upper()
            key = (row["chrom"], int(row["pos"]), ref, alt)
            consequence = row["consequence"]
            score = fnum(row["refalt_sift_score"])
            cats = []
            if consequence == "synonymous":
                cats.append("synonymous")
            elif consequence.startswith("lof"):
                cats.append("lof")
            elif consequence == "nonsynonymous" and score is not None:
                if score <= deleterious_cutoff:
                    cats.append("deleterious")
                else:
                    cats.append("tolerated")
                if score <= severe_cutoff:
                    cats.append("severe_deleterious")
            if cats:
                ann[key] = {**row, "categories": cats, "score": score}
    return ann


def load_posteriors(path: str):
    post = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            p = fnum(row["p_alt_derived"])
            if p is None:
                continue
            key = (row["chrom"], int(row["pos"]), row["ref"].upper(), row["alt"].upper())
            post[key] = p
    return post


def mean_sd(vals: list[float]) -> tuple[float, float]:
    if not vals:
        return math.nan, math.nan
    mean = sum(vals) / len(vals)
    if len(vals) == 1:
        return mean, math.nan
    return mean, math.sqrt(sum((x - mean) ** 2 for x in vals) / (len(vals) - 1))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", required=True)
    ap.add_argument("--annotation-pattern", required=True)
    ap.add_argument("--posterior-pattern", required=True)
    ap.add_argument("--vcf-pattern", required=True)
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--chroms", nargs="+", default=[f"Chr_{i:02d}" for i in range(1, 15)])
    ap.add_argument("--deleterious-cutoff", type=float, default=0.05)
    ap.add_argument("--severe-cutoff", type=float, default=0.01)
    args = ap.parse_args()

    popmap = load_popmap(args.popmap)
    categories = ["synonymous", "lof", "deleterious", "severe_deleterious", "tolerated"]
    ind = defaultdict(float)
    grp = defaultdict(float)
    samples_seen = []
    run_summary = defaultdict(float)

    for chrom in args.chroms:
        ann = load_annotation(args.annotation_pattern.format(chrom=chrom), args.deleterious_cutoff, args.severe_cutoff)
        post = load_posteriors(args.posterior_pattern.format(chrom=chrom, tier=args.tier))
        run_summary["annotation_load_sites"] += len(ann)
        run_summary["posterior_sites"] += len(post)
        with open_text(args.vcf_pattern.format(chrom=chrom)) as fh:
            keep_idx = []
            samples = []
            for line in fh:
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    header = line.rstrip("\n").split("\t")[9:]
                    keep_idx = [i for i, s in enumerate(header) if s in popmap]
                    samples = [header[i] for i in keep_idx]
                    if not samples_seen:
                        samples_seen = samples
                    continue
                f = line.rstrip("\n").split("\t")
                ref, alt = f[3].upper(), f[4].upper()
                if "," in alt or len(ref) != 1 or len(alt) != 1:
                    continue
                key = (f[0], int(f[1]), ref, alt)
                rec = ann.get(key)
                p_alt_derived = post.get(key)
                if rec is None or p_alt_derived is None:
                    continue
                run_summary["vcf_load_sites_with_posterior"] += 1
                for i, sample in zip(keep_idx, samples):
                    alt_dosage = dosage_alt(f[9 + i])
                    if alt_dosage is None:
                        continue
                    # Expected derived ALT dosage. Reverse REF-derived effects are
                    # not counted because SIFT scores are for REF->ALT effects.
                    expected = alt_dosage * p_alt_derived
                    group = popmap[sample]
                    for cat in rec["categories"]:
                        ind[(sample, cat, "called_sites")] += 1
                        ind[(sample, cat, "expected_derived_alt_dosage")] += expected
                        grp[(group, cat, "called_sites")] += 1
                        grp[(group, cat, "called_alleles")] += 2
                        grp[(group, cat, "expected_derived_alt_dosage")] += expected

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    ratio_cats = ["lof", "deleterious", "severe_deleterious", "tolerated"]

    with open(f"{args.out_prefix}.per_group_total_load_ratios.tsv", "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["tier", "group", "n_samples", "category", "called_sites", "called_alleles", "expected_derived_alt_dosage", "expected_derived_alt_af", "synonymous_expected_derived_alt_dosage", "ratio_to_synonymous"])
        for group in sorted(set(popmap.values())):
            n_samples = sum(1 for g in popmap.values() if g == group)
            syn = grp[(group, "synonymous", "expected_derived_alt_dosage")]
            for cat in categories:
                called_sites = grp[(group, cat, "called_sites")]
                called_alleles = grp[(group, cat, "called_alleles")]
                dosage = grp[(group, cat, "expected_derived_alt_dosage")]
                writer.writerow([args.tier, group, n_samples, cat, int(called_sites), int(called_alleles), dosage, dosage / called_alleles if called_alleles else "NA", syn, dosage / syn if syn else "NA"])

    with open(f"{args.out_prefix}.per_individual_load_ratios.tsv", "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["tier", "sample", "group", "category", "synonymous_expected_derived_alt_dosage", "category_expected_derived_alt_dosage", "ratio_to_synonymous"])
        for sample in sorted(samples_seen):
            syn = ind[(sample, "synonymous", "expected_derived_alt_dosage")]
            for cat in ratio_cats:
                dosage = ind[(sample, cat, "expected_derived_alt_dosage")]
                writer.writerow([args.tier, sample, popmap[sample], cat, syn, dosage, dosage / syn if syn else "NA"])

    ratio_vals = defaultdict(list)
    for sample in samples_seen:
        syn = ind[(sample, "synonymous", "expected_derived_alt_dosage")]
        if syn:
            for cat in ratio_cats:
                ratio_vals[(popmap[sample], cat)].append(ind[(sample, cat, "expected_derived_alt_dosage")] / syn)
    with open(f"{args.out_prefix}.per_group_individual_ratio_summary.tsv", "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["tier", "group", "category", "n_individuals", "mean_ratio_to_synonymous", "sd_ratio_to_synonymous"])
        for (group, cat), vals in sorted(ratio_vals.items()):
            mean, sd = mean_sd(vals)
            writer.writerow([args.tier, group, cat, len(vals), mean, sd])

    with open(f"{args.out_prefix}.run_summary.tsv", "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["tier", "metric", "value"])
        for key, val in sorted(run_summary.items()):
            writer.writerow([args.tier, key, val])

    print(f"out_prefix={args.out_prefix}")


if __name__ == "__main__":
    main()
