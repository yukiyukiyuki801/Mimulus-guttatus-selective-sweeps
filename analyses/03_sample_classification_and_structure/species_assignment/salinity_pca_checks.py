#!/usr/bin/env python3
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np


def normalize_text(value):
    return "".join(ch.lower() for ch in value if ch.isalnum())


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--script-dir", required=False, default=".")
    parser.add_argument("--eigenvec", required=True)
    parser.add_argument("--eigenval", required=True)
    parser.add_argument("--annotation-file", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--total-sites", type=int, required=True)
    return parser.parse_args()


def load_annotations(path):
    with open(path, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError("Annotation file is empty.")

    required = {"BAM", "SequenceNa", "PopCode", "Spp", "spp_new"}
    missing = required.difference(rows[0].keys())
    if missing:
        raise ValueError(
            f"Annotation file is missing required columns: {', '.join(sorted(missing))}"
        )

    bam_map = {}
    norm_bam_map = {}
    alias_map = {}
    norm_alias_map = {}
    for row in rows:
        bam = row["BAM"].strip()
        bam_map[bam] = row
        norm_bam_map[normalize_text(bam)] = row

        seq_name = row["SequenceNa"].strip()
        if seq_name:
            alias = f"{seq_name}_abra2.bam"
            alias_map[alias] = row
            norm_alias_map[normalize_text(alias)] = row
    pop_to_groups = defaultdict(set)
    for row in rows:
        pop_to_groups[row["PopCode"].strip()].add(row["spp_new"].strip())
    ambiguous_popcodes = {pop for pop, groups in pop_to_groups.items() if len(groups) > 1}
    return rows, bam_map, norm_bam_map, alias_map, norm_alias_map, ambiguous_popcodes


def parse_eigenvalues(path):
    values = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line:
                values.append(float(line))
    if len(values) < 2:
        raise ValueError("PLINK eigenvalue file has fewer than 2 values.")
    return np.array(values, dtype=float)


def parse_eigenvec(path):
    with open(path, "r", encoding="utf-8") as handle:
        header = handle.readline().strip().split()
        if len(header) < 4:
            raise ValueError("PLINK eigenvec header is malformed.")
        pc_headers = header[2:]
        rows = []
        for line in handle:
            fields = line.strip().split()
            if not fields:
                continue
            rows.append((fields[0], fields[1], [float(value) for value in fields[2:]]))
    if not rows:
        raise ValueError("PLINK eigenvec file contains no sample rows.")
    return pc_headers, rows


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
    return None


def attach_annotations(eigenvec_rows, bam_map, norm_bam_map, alias_map, norm_alias_map):
    records = []
    missing = []
    for _, sample_id, pcs in eigenvec_rows:
        annotation = lookup_annotation(
            sample_id, bam_map, norm_bam_map, alias_map, norm_alias_map
        )
        if annotation is None:
            missing.append(sample_id)
            continue
        record = dict(annotation)
        record["sample_id"] = sample_id
        record["PC1"] = float(pcs[0])
        record["PC2"] = float(pcs[1])
        records.append(record)
    if missing:
        raise ValueError(
            "Missing annotation for sample(s): " + ", ".join(sorted(missing)[:10])
        )
    return records


def assign_population_units(records, ambiguous_popcodes):
    for row in records:
        popcode = row["PopCode"].strip()
        spp_new = row["spp_new"].strip()
        if popcode in ambiguous_popcodes:
            row["population_unit"] = f"{popcode} [{spp_new}]"
        else:
            row["population_unit"] = popcode
    return records


def centroid(records):
    xs = [row["PC1"] for row in records]
    ys = [row["PC2"] for row in records]
    return float(np.mean(xs)), float(np.mean(ys))


def distance(x1, y1, x2, y2):
    return math.hypot(x1 - x2, y1 - y2)


def save_scores(records, path):
    fieldnames = [
        "sample_id",
        "SequenceNa",
        "BAM",
        "PopID",
        "PopCode",
        "population_unit",
        "Spp",
        "spp_new",
        "Long",
        "Lat",
        "PC1",
        "PC2",
    ]
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in records:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def save_metadata(path, annotation_file, total_sites, records, var_explained):
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(f"annotation_file\t{annotation_file}\n")
        handle.write(f"sample_count\t{len(records)}\n")
        handle.write(f"total_filtered_sites\t{total_sites}\n")
        handle.write(f"pc1_variance_explained\t{var_explained[0]}\n")
        handle.write(f"pc2_variance_explained\t{var_explained[1]}\n")


def select_tbd_centroid_representatives(records):
    tbd_records = [row for row in records if row["Spp"] == "TBD"]
    by_group = defaultdict(list)
    for row in tbd_records:
        by_group[row["spp_new"]].append(row)

    group_centroids = {group: centroid(rows) for group, rows in by_group.items()}
    by_pop = defaultdict(list)
    for row in tbd_records:
        by_pop[row["population_unit"]].append(row)

    selected = []
    for popcode, rows in sorted(by_pop.items()):
        group = rows[0]["spp_new"]
        cx, cy = group_centroids[group]
        best = min(
            rows,
            key=lambda row: distance(row["PC1"], row["PC2"], cx, cy),
        )
        chosen = dict(best)
        chosen["group_centroid_pc1"] = cx
        chosen["group_centroid_pc2"] = cy
        chosen["distance_to_group_centroid"] = distance(best["PC1"], best["PC2"], cx, cy)
        selected.append(chosen)
    return selected


def save_selected_tbd(records, path):
    fieldnames = [
        "sample_id",
        "SequenceNa",
        "BAM",
        "PopCode",
        "population_unit",
        "Spp",
        "spp_new",
        "PC1",
        "PC2",
        "group_centroid_pc1",
        "group_centroid_pc2",
        "distance_to_group_centroid",
    ]
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in records:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def compute_population_variation(records):
    by_pop = defaultdict(list)
    for row in records:
        by_pop[row["population_unit"]].append(row)

    variation_rows = []
    for popcode, rows in by_pop.items():
        if len(rows) <= 1:
            continue
        cx, cy = centroid(rows)
        distances = [distance(row["PC1"], row["PC2"], cx, cy) for row in rows]
        variation_rows.append(
            {
                "PopCode": popcode,
                "population_unit": popcode,
                "sample_count": len(rows),
                "centroid_pc1": cx,
                "centroid_pc2": cy,
                "mean_distance_to_centroid": float(np.mean(distances)),
                "sd_distance_to_centroid": float(np.std(distances, ddof=0)),
            }
        )
    variation_rows.sort(key=lambda row: row["mean_distance_to_centroid"])
    return variation_rows


def save_variation(rows, path):
    fieldnames = [
        "PopCode",
        "population_unit",
        "sample_count",
        "centroid_pc1",
        "centroid_pc2",
        "mean_distance_to_centroid",
        "sd_distance_to_centroid",
    ]
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_plot_inputs(records, selected_tbd, variation_rows, out_prefix, pc_headers, var_explained, total_sites):
    step2_all_tbd_path = out_prefix.with_name(out_prefix.name + ".step2_all_tbd_scores.tsv")
    with open(step2_all_tbd_path, "w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "sample_id",
            "SequenceNa",
            "BAM",
            "PopCode",
            "population_unit",
            "Spp",
            "spp_new",
            "PC1",
            "PC2",
            "selected_representative",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        selected_ids = {row["sample_id"] for row in selected_tbd}
        for row in records:
            if row["Spp"] != "TBD":
                continue
            out_row = {key: row.get(key, "") for key in fieldnames}
            out_row["selected_representative"] = "yes" if row["sample_id"] in selected_ids else "no"
            writer.writerow(out_row)

    plots_meta_path = out_prefix.with_name(out_prefix.name + ".plot_metadata.tsv")
    with open(plots_meta_path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["field", "value"])
        writer.writerow(["pc1_label", f"{pc_headers[0]} ({var_explained[0] * 100:.2f}%)"])
        writer.writerow(["pc2_label", f"{pc_headers[1]} ({var_explained[1] * 100:.2f}%)"])
        writer.writerow(["total_filtered_sites", str(total_sites)])
        writer.writerow(["sample_count", str(len(records))])
        writer.writerow(["tbd_sample_count", str(sum(row["Spp"] == "TBD" for row in records))])
        writer.writerow(["selected_tbd_count", str(len(selected_tbd))])


def compute_step3_threshold(rows):
    values = np.array([row["mean_distance_to_centroid"] for row in rows], dtype=float)
    return float(np.mean(values) + 3 * np.std(values, ddof=0))


def main():
    args = parse_args()
    script_dir = Path(args.script_dir).resolve()
    helper_path = script_dir / "salinity_pca_checks.py"
    if helper_path.exists() and not Path("salinity_pca_checks.py").exists():
        Path("salinity_pca_checks.py").write_text(
            helper_path.read_text(encoding="utf-8"),
            encoding="utf-8",
        )
    _, bam_map, norm_bam_map, alias_map, norm_alias_map, ambiguous_popcodes = load_annotations(
        args.annotation_file
    )
    eigenvalues = parse_eigenvalues(args.eigenval)
    pc_headers, eigenvec_rows = parse_eigenvec(args.eigenvec)
    records = attach_annotations(
        eigenvec_rows, bam_map, norm_bam_map, alias_map, norm_alias_map
    )
    records = assign_population_units(records, ambiguous_popcodes)
    var_explained = eigenvalues / np.sum(eigenvalues)

    out_prefix = Path(args.out_prefix)
    save_scores(records, out_prefix.with_suffix(".scores.tsv"))
    save_metadata(
        out_prefix.with_suffix(".metadata.txt"),
        args.annotation_file,
        args.total_sites,
        records,
        var_explained,
    )

    selected_tbd = select_tbd_centroid_representatives(records)
    save_selected_tbd(
        selected_tbd,
        out_prefix.with_name(out_prefix.name + ".step2_tbd_centroid_representatives.tsv"),
    )

    variation_rows = compute_population_variation(records)
    save_variation(
        variation_rows,
        out_prefix.with_name(out_prefix.name + ".step3_popcode_variation.tsv"),
    )
    threshold = compute_step3_threshold(variation_rows)
    write_plot_inputs(
        records,
        selected_tbd,
        variation_rows,
        out_prefix,
        pc_headers,
        var_explained,
        args.total_sites,
    )
    with open(
        out_prefix.with_name(out_prefix.name + ".step3_threshold.txt"),
        "w",
        encoding="utf-8",
    ) as handle:
        handle.write(f"mean_plus_3sd\t{threshold}\n")


if __name__ == "__main__":
    main()
