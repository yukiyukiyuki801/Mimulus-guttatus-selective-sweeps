#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def normalize_text(value):
    return "".join(ch.lower() for ch in value if ch.isalnum())


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--qfile", required=True)
    parser.add_argument("--fam", required=True)
    parser.add_argument("--annotation-file", required=True)
    parser.add_argument("--title", required=True)
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def load_annotations(path):
    with open(path, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    bam_map = {row["BAM"].strip(): row for row in rows}
    norm_bam_map = {normalize_text(row["BAM"].strip()): row for row in rows}
    alias_map = {}
    norm_alias_map = {}
    for row in rows:
        seq_name = row["SequenceNa"].strip()
        if seq_name:
            alias = f"{seq_name}_abra2.bam"
            alias_map[alias] = row
            norm_alias_map[normalize_text(alias)] = row
    pop_to_groups = {}
    for row in rows:
        popcode = row["PopCode"].strip()
        pop_to_groups.setdefault(popcode, set()).add(row["spp_new"].strip())
    ambiguous_popcodes = {
        popcode for popcode, groups in pop_to_groups.items() if len(groups) > 1
    }
    return bam_map, norm_bam_map, alias_map, norm_alias_map, ambiguous_popcodes


def lookup_annotation(sample_id, bam_map, norm_bam_map, alias_map, norm_alias_map):
    if sample_id in bam_map:
        return bam_map[sample_id]
    norm = normalize_text(sample_id)
    if norm in norm_bam_map:
        return norm_bam_map[norm]
    if sample_id in alias_map:
        return alias_map[sample_id]
    if norm in norm_alias_map:
        return norm_alias_map[norm]
    raise ValueError(f"Missing annotation for sample '{sample_id}'")


def load_fam(path, bam_map, norm_bam_map, alias_map, norm_alias_map, ambiguous_popcodes):
    samples = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.strip().split()
            if len(fields) < 2:
                continue
            sample_id = fields[1]
            row = dict(
                lookup_annotation(sample_id, bam_map, norm_bam_map, alias_map, norm_alias_map)
            )
            row["sample_id"] = sample_id
            popcode = row["PopCode"].strip()
            spp_new = row["spp_new"].strip()
            if popcode in ambiguous_popcodes:
                row["population_unit"] = f"{popcode} [{spp_new}]"
            else:
                row["population_unit"] = popcode
            samples.append(row)
    return samples


def load_qmatrix(path):
    return np.loadtxt(path, dtype=float)


def component_colors(k):
    cmap_names = ["tab20", "Set3", "Dark2"]
    colors = []
    for cmap_name in cmap_names:
        cmap = plt.get_cmap(cmap_name)
        colors.extend([cmap(i) for i in range(cmap.N)])
    return colors[:k]


def plot_qmatrix(samples, qmatrix, title, out_path):
    if qmatrix.ndim == 1:
        qmatrix = qmatrix.reshape(-1, 1)
    if len(samples) != qmatrix.shape[0]:
        raise ValueError("Sample count in .fam does not match Q-matrix rows.")

    order = sorted(
        range(len(samples)),
        key=lambda idx: (
            0 if samples[idx]["Spp"] != "TBD" else 1,
            samples[idx]["spp_new"] if samples[idx]["Spp"] != "TBD" else "",
            samples[idx]["population_unit"] if samples[idx]["Spp"] == "TBD" else samples[idx]["sample_id"],
            samples[idx]["sample_id"],
        ),
    )
    ordered_samples = [samples[idx] for idx in order]
    ordered_q = qmatrix[order, :]
    k = ordered_q.shape[1]
    colors = component_colors(k)

    pop_labels = []
    pop_positions = []
    boundaries = []
    transition = None
    current = None
    start = 0
    for idx, row in enumerate(ordered_samples):
        if transition is None and row["Spp"] == "TBD":
            transition = idx
        popcode = row["spp_new"] if row["Spp"] != "TBD" else row["population_unit"]
        if current is None:
            current = popcode
            start = idx
        elif popcode != current:
            boundaries.append(idx)
            pop_positions.append((start + idx - 1) / 2)
            pop_labels.append(current)
            current = popcode
            start = idx
    if ordered_samples:
        pop_positions.append((start + len(ordered_samples) - 1) / 2)
        pop_labels.append(current)
    if transition is None:
        transition = len(ordered_samples)

    x = np.arange(len(ordered_samples))
    bottom = np.zeros(len(ordered_samples))
    fig_width = max(16, len(ordered_samples) * 0.08)
    fig, ax = plt.subplots(figsize=(fig_width, 7), dpi=220)
    for component in range(k):
        ax.bar(
            x,
            ordered_q[:, component],
            bottom=bottom,
            width=1.0,
            color=colors[component],
            linewidth=0,
            align="center",
        )
        bottom += ordered_q[:, component]

    for boundary in boundaries:
        ax.axvline(boundary - 0.5, color="#222222", linewidth=0.3)
    if 0 < transition < len(ordered_samples):
        ax.axvline(transition - 0.5, color="#C62828", linewidth=1.0)
        ax.text((transition - 1) / 2, 1.03, "non-TBD on left", ha="center", va="bottom", fontsize=9)
        ax.text(
            (transition + len(ordered_samples) - 1) / 2,
            1.03,
            "TBD group on right",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    ax.set_xlim(-0.5, len(ordered_samples) - 0.5)
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("Ancestry proportion")
    ax.set_title(title)
    ax.set_xticks(pop_positions)
    ax.set_xticklabels(pop_labels, rotation=90, fontsize=6)
    ax.set_xlabel("Left blocks: non-TBD labeled by spp_new; right blocks: TBD labeled by population unit")
    ax.grid(False)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def main():
    args = parse_args()
    bam_map, norm_bam_map, alias_map, norm_alias_map, ambiguous_popcodes = load_annotations(args.annotation_file)
    samples = load_fam(
        args.fam,
        bam_map,
        norm_bam_map,
        alias_map,
        norm_alias_map,
        ambiguous_popcodes,
    )
    qmatrix = load_qmatrix(args.qfile)
    plot_qmatrix(samples, qmatrix, args.title, args.out)


if __name__ == "__main__":
    main()
