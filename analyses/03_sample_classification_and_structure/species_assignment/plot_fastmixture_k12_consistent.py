#!/usr/bin/env python3
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ANNOTATION_FILE = "939_with_population_names_with_adaptive_5_zone.csv"
RECLASSIFICATION_FILE = "tbd_reclassification_1sd.tsv"
BASE_DIR = Path(__file__).resolve().parent
WORKDIR = BASE_DIR / "fastmixture_salinity"
OUTDIR = WORKDIR / "k12_consistent_species_colors"
GROUPS = ["arctic", "coast_N", "coast_S", "inland_N", "inland_S", "mt_N", "mt_S"]
K = 12
SEED = 42

SPECIES_COLORS = {
    "CAESPITOSA": "#4E79A7",
    "S_DECORUS": "#E15759",
    "N_DECORUS": "#FF7F0E",
    "CORALLINUS": "#D62728",
    "GLAUC": "#B07AA1",
    "MINOR": "#76B7B2",
    "NAS": "#59A14F",
    "NORTH": "#F28E2B",
    "NORTH_SIERRA": "#EDC948",
    "SOUTH": "#FF9DA7",
    "SOUTH_SIERRA": "#9C755F",
    "TILI": "#8C564B",
}

EXTRA_COLORS = [
    "#6B6ECF",
    "#17BECF",
    "#BCBD22",
    "#7F7F7F",
]


def normalize_text(value):
    return "".join(ch.lower() for ch in value if ch.isalnum())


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


def load_fastmixture_calls(path):
    path = Path(path)
    if not path.exists():
        return {}
    with open(path, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {
        row["sample_id"]: row["fastmixture_revised_id"]
        for row in rows
        if row["Spp"] == "TBD"
    }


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


def load_group_samples(group, ann, fastmix_calls):
    bam_map, norm_bam_map, alias_map, norm_alias_map, ambiguous_popcodes = ann
    fam_path = WORKDIR / group / f"{group}.fam"
    q_path = WORKDIR / group / f"{group}.K{K}.s{SEED}.Q"
    qmatrix = np.loadtxt(q_path, dtype=float)
    if qmatrix.ndim == 1:
        qmatrix = qmatrix.reshape(-1, 1)

    samples = []
    with open(fam_path, "r", encoding="utf-8") as handle:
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
            row["fastmixture_revised_id"] = fastmix_calls.get(sample_id, "")
            samples.append(row)

    if len(samples) != qmatrix.shape[0]:
        raise ValueError(f"Sample count mismatch for {group}")
    return samples, qmatrix


def assign_component_labels(samples, qmatrix, focal_group):
    non_tbd_species = sorted({row["spp_new"] for row in samples if row["Spp"] != "TBD"})
    species_scores = []
    for species in non_tbd_species:
        idx = [i for i, row in enumerate(samples) if row["Spp"] != "TBD" and row["spp_new"] == species]
        mean_props = np.mean(qmatrix[idx, :], axis=0)
        for comp_idx, score in enumerate(mean_props):
            species_scores.append((float(score), species, comp_idx))

    species_to_component = {}
    used_components = set()
    for score, species, comp_idx in sorted(species_scores, reverse=True):
        if species in species_to_component or comp_idx in used_components:
            continue
        species_to_component[species] = comp_idx
        used_components.add(comp_idx)

    remaining = [idx for idx in range(qmatrix.shape[1]) if idx not in used_components]
    remaining_scores = []
    tbd_idx = [i for i, row in enumerate(samples) if row["Spp"] == "TBD"]
    if tbd_idx:
        mean_tbd = np.mean(qmatrix[tbd_idx, :], axis=0)
        remaining_scores = sorted(((float(mean_tbd[idx]), idx) for idx in remaining), reverse=True)
    else:
        remaining_scores = [(0.0, idx) for idx in remaining]

    component_labels = {}
    component_colors = {}
    for species, comp_idx in species_to_component.items():
        component_labels[comp_idx] = species
        component_colors[comp_idx] = SPECIES_COLORS[species]

    extra_idx = 0
    for _, comp_idx in remaining_scores:
        component_labels[comp_idx] = f"{focal_group}_extra_{extra_idx + 1}"
        component_colors[comp_idx] = EXTRA_COLORS[extra_idx % len(EXTRA_COLORS)]
        extra_idx += 1

    return component_labels, component_colors


def reorder_samples(samples, qmatrix):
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
    return ordered_samples, ordered_q


def block_labels(samples):
    labels = []
    positions = []
    boundaries = []
    transition = None
    current = None
    start = 0
    for idx, row in enumerate(samples):
        if transition is None and row["Spp"] == "TBD":
            transition = idx
        label = row["spp_new"] if row["Spp"] != "TBD" else row["population_unit"]
        if current is None:
            current = label
            start = idx
        elif label != current:
            boundaries.append(idx)
            positions.append((start + idx - 1) / 2)
            labels.append(current)
            current = label
            start = idx
    if samples:
        positions.append((start + len(samples) - 1) / 2)
        labels.append(current)
    if transition is None:
        transition = len(samples)
    return labels, positions, boundaries, transition


def plot_group(group, samples, qmatrix, component_labels, component_colors):
    ordered_samples, ordered_q = reorder_samples(samples, qmatrix)
    labels, positions, boundaries, transition = block_labels(ordered_samples)

    x = np.arange(len(ordered_samples))
    bottom = np.zeros(len(ordered_samples))
    fig_width = max(18, len(ordered_samples) * 0.09)
    fig, ax = plt.subplots(figsize=(fig_width, 7), dpi=220)

    for comp_idx in range(ordered_q.shape[1]):
        ax.bar(
            x,
            ordered_q[:, comp_idx],
            bottom=bottom,
            width=1.0,
            color=component_colors[comp_idx],
            linewidth=0,
        )
        bottom += ordered_q[:, comp_idx]

    # Highlight only TBD samples classified as non-guttatus by the fastmixture criterion.
    for idx, row in enumerate(ordered_samples):
        if row["Spp"] != "TBD":
            continue
        if not row["fastmixture_revised_id"] or row["fastmixture_revised_id"] == "guttatus":
            continue
        ax.add_patch(
            plt.Rectangle(
                (idx - 0.5, 0),
                1.0,
                1.0,
                fill=False,
                edgecolor="#111111",
                linewidth=1.5,
                joinstyle="miter",
                zorder=5,
            )
        )

    for boundary in boundaries:
        ax.axvline(boundary - 0.5, color="#222222", linewidth=0.25)
    if 0 < transition < len(ordered_samples):
        ax.axvline(transition - 0.5, color="#C62828", linewidth=1.0)
        ax.text((transition - 1) / 2, 1.03, "non-TBD on left", ha="center", va="bottom", fontsize=9)
        ax.text(
            (transition + len(ordered_samples) - 1) / 2,
            1.03,
            f"TBD {group} on right",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    ax.set_xlim(-0.5, len(ordered_samples) - 0.5)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Ancestry proportion")
    ax.set_title(f"fastmixture {group}, K=12\nConsistent non-TBD species colors across groups")
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=90, fontsize=6)
    ax.set_xlabel(
        "Left blocks: non-TBD labeled by spp_new; right blocks: TBD labeled by population unit; "
        "outlined bars are TBD called non-guttatus by fastmixture"
    )
    ax.grid(False)

    legend_handles = []
    seen_labels = set()
    for comp_idx in range(ordered_q.shape[1]):
        label = component_labels[comp_idx]
        if label in seen_labels:
            continue
        seen_labels.add(label)
        legend_handles.append(
            plt.Rectangle((0, 0), 1, 1, facecolor=component_colors[comp_idx], edgecolor="none", label=label)
        )
    ax.legend(
        handles=legend_handles,
        title="Component label",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        borderaxespad=0.0,
        fontsize=8,
        title_fontsize=9,
    )

    fig.tight_layout()
    fig.savefig(OUTDIR / f"{group}.K12.consistent_nonTBD_species_colors.pdf")
    plt.close(fig)


def write_mapping(group, component_labels):
    with open(OUTDIR / f"{group}.K12.component_mapping.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["component_index", "assigned_label"])
        for comp_idx in sorted(component_labels):
            writer.writerow([comp_idx + 1, component_labels[comp_idx]])


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    annotations = load_annotations(ANNOTATION_FILE)
    fastmix_calls = load_fastmixture_calls(RECLASSIFICATION_FILE)
    for group in GROUPS:
        samples, qmatrix = load_group_samples(group, annotations, fastmix_calls)
        component_labels, component_colors = assign_component_labels(samples, qmatrix, group)
        plot_group(group, samples, qmatrix, component_labels, component_colors)
        write_mapping(group, component_labels)


if __name__ == "__main__":
    main()
