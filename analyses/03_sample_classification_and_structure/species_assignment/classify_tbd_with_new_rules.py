#!/usr/bin/env python3

import csv
import math
from pathlib import Path


BASE_DIR = Path(__file__).resolve().parent
PCA_DIR = BASE_DIR / "pca_salinity"
SCORES_PATH = PCA_DIR / "salinity_overlap_max20missing.scores.tsv"
VARIATION_PATH = PCA_DIR / "salinity_overlap_max20missing.step3_popcode_variation.tsv"
FASTMIX_DIR = BASE_DIR / "fastmixture_salinity"
MAPPING_DIR = FASTMIX_DIR / "k12_consistent_species_colors"
OUT_PATH = BASE_DIR / "tbd_reclassification_1sd.tsv"
SUMMARY_PATH = BASE_DIR / "tbd_reclassification_1sd.summary.tsv"
PCA_THRESHOLDS_PATH = BASE_DIR / "tbd_reclassification_1sd.pca_reference_thresholds.tsv"
FASTMIX_RULES_PATH = BASE_DIR / "tbd_reclassification_1sd.fastmixture_group_rules.tsv"

GROUPS = ["arctic", "coast_N", "coast_S", "inland_N", "inland_S", "mt_N", "mt_S"]
GUTTATUS_LABELS = {"NORTH", "SOUTH", "NORTH_SIERRA", "SOUTH_SIERRA"}
PURE_NON_GUTT = ["NAS", "TILI", "MINOR", "GLAUC", "CAESPITOSA", "N_DECORUS", "CORALLINUS"]
SIMILARITY_NON_GUTT = ["S_DECORUS"]


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def mean(values):
    return sum(values) / len(values)


def pop_sd(values):
    mu = mean(values)
    return math.sqrt(sum((x - mu) ** 2 for x in values) / len(values))


def dist(a1, a2, b1, b2):
    return math.hypot(a1 - b1, a2 - b2)


def load_scores():
    rows = read_tsv(SCORES_PATH)
    for row in rows:
        row["PC1"] = float(row["PC1"])
        row["PC2"] = float(row["PC2"])
    return rows


def build_pca_reference_model(rows):
    species_points = {}
    species_refs = {}
    guttatus_refs = []
    for row in rows:
        spp = row["Spp"]
        if spp == "TBD":
            continue
        if spp in GUTTATUS_LABELS:
            guttatus_refs.append(row)
            continue
        species_points.setdefault(spp, []).append((row["PC1"], row["PC2"]))
        species_refs.setdefault(spp, []).append(row)

    model = {}
    for species, points in species_points.items():
        if len(points) < 2:
            continue
        nearest_neighbor_dists = []
        for i, point in enumerate(points):
            other_dists = [
                dist(point[0], point[1], other[0], other[1])
                for j, other in enumerate(points)
                if i != j
            ]
            nearest_neighbor_dists.append(min(other_dists))
        nearest_neighbor_dists.sort()
        q75_index = min(len(nearest_neighbor_dists) - 1, int(0.75 * (len(nearest_neighbor_dists) - 1)))
        nn_radius = nearest_neighbor_dists[q75_index]

        model[species] = {
            "nn_radius": nn_radius,
            "refs": species_refs[species],
        }
    return model, guttatus_refs


def classify_tbd_by_pca(row, model, guttatus_refs):
    nearest_guttatus_ref_dist = min(
        dist(row["PC1"], row["PC2"], ref["PC1"], ref["PC2"])
        for ref in guttatus_refs
    )
    candidates = []
    for species, stats in model.items():
        d_ref = min(
            dist(row["PC1"], row["PC2"], ref["PC1"], ref["PC2"])
            for ref in stats["refs"]
        )
        near_reference = d_ref <= stats["nn_radius"]
        closer_than_guttatus = d_ref < nearest_guttatus_ref_dist
        if near_reference and closer_than_guttatus:
            candidates.append(
                {
                    "species": species,
                    "d_ref": d_ref,
                    "score": d_ref / stats["nn_radius"] if stats["nn_radius"] > 0 else float("inf"),
                }
            )

    if not candidates:
        return {
            "call": "guttatus",
            "nearest_species": "",
            "distance_to_nearest_species_reference": "",
            "distance_to_nearest_guttatus_reference": f"{nearest_guttatus_ref_dist:.15f}",
            "pca_rule": "no non-guttatus reference closer than guttatus",
        }

    best = min(candidates, key=lambda item: (item["score"], item["d_ref"], item["species"]))
    return {
        "call": best["species"],
        "nearest_species": best["species"],
        "distance_to_nearest_species_reference": f"{best['d_ref']:.15f}",
        "distance_to_nearest_guttatus_reference": f"{nearest_guttatus_ref_dist:.15f}",
        "pca_rule": "non-guttatus reference closer than guttatus",
    }


def load_fastmixture_group(group):
    fam_path = FASTMIX_DIR / group / f"{group}.fam"
    q_path = FASTMIX_DIR / group / f"{group}.K12.s42.Q"
    map_path = MAPPING_DIR / f"{group}.K12.component_mapping.tsv"

    fam_rows = []
    with fam_path.open() as handle:
        for line in handle:
            fam_rows.append(line.strip().split())

    q_rows = []
    with q_path.open() as handle:
        for line in handle:
            q_rows.append([float(x) for x in line.strip().split()])

    map_rows = read_tsv(map_path)
    component_labels = {
        int(row["component_index"]) - 1: row["assigned_label"]
        for row in map_rows
    }

    sample_q = {}
    for fam_row, q_row in zip(fam_rows, q_rows):
        sample_id = fam_row[1]
        sample_q[sample_id] = q_row

    return component_labels, sample_q


def overlap_similarity(q1, q2):
    return sum(min(a, b) for a, b in zip(q1, q2))


def most_common_top_component(reference_rows):
    counts = {}
    for q_row in reference_rows:
        top_idx = max(range(len(q_row)), key=lambda i: q_row[i])
        counts[top_idx] = counts.get(top_idx, 0) + 1
    ranked = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    return ranked[0][0], ranked[0][1], counts


def build_fastmixture_calls(rows):
    by_sample = {row["sample_id"]: row for row in rows}
    calls = {}
    rule_rows = []

    for group in GROUPS:
        component_labels, sample_q = load_fastmixture_group(group)
        group_species_refs = {}
        for species in PURE_NON_GUTT:
            species_rows = [
                sample_q[row["sample_id"]]
                for row in rows
                if row["Spp"] == species and row["sample_id"] in sample_q
            ]
            if species_rows:
                group_species_refs[species] = species_rows

        species_component = {}
        component_species = {}
        for species, species_rows in group_species_refs.items():
            top_idx, top_count, top_counts = most_common_top_component(species_rows)
            species_component[species] = top_idx
            component_species.setdefault(top_idx, []).append(species)
            rule_rows.append({
                "group": group,
                "species": species,
                "rule_type": "dominant_component",
                "component_index": str(top_idx + 1),
                "component_mapping_label": component_labels.get(top_idx, ""),
                "reference_count": str(len(species_rows)),
                "dominant_component_reference_count": str(top_count),
                "rule_value": ">0.40 ancestry on dominant component",
                "detail": ",".join(
                    f"{idx + 1}:{count}" for idx, count in sorted(top_counts.items())
                ),
            })

        component_call = {}
        for top_idx, species_list in component_species.items():
            species_list = sorted(species_list)
            if species_list == ["MINOR", "TILI"]:
                label = "TILI/MINOR"
            else:
                label = "/".join(species_list)
            component_call[top_idx] = label

        similarity_refs = [
            sample_q[row["sample_id"]]
            for row in rows
            if row["Spp"] in SIMILARITY_NON_GUTT and row["sample_id"] in sample_q
        ]
        similarity_mean = None
        if similarity_refs:
            similarity_mean = [
                mean([vec[i] for vec in similarity_refs])
                for i in range(len(similarity_refs[0]))
            ]
            rule_rows.append({
                "group": group,
                "species": "S_DECORUS",
                "rule_type": "profile_similarity",
                "component_index": "",
                "component_mapping_label": "",
                "reference_count": str(len(similarity_refs)),
                "dominant_component_reference_count": "",
                "rule_value": ">=0.80 profile similarity",
                "detail": "group-specific S_DECORUS mean profile",
            })

        for sample_id, q_row in sample_q.items():
            row = by_sample.get(sample_id)
            if row is None or row["Spp"] != "TBD" or row["spp_new"] != group:
                continue

            dominant_props = {}
            for species, top_idx in species_component.items():
                dominant_props[species] = q_row[top_idx]

            dominant_component_props = {}
            for top_idx, label in component_call.items():
                dominant_component_props[label] = q_row[top_idx]

            best_component_label = ""
            best_component_prop = 0.0
            if dominant_component_props:
                best_component_label = max(dominant_component_props, key=dominant_component_props.get)
                best_component_prop = dominant_component_props[best_component_label]

            similarity_overlap = overlap_similarity(q_row, similarity_mean) if similarity_mean is not None else 0.0

            if best_component_prop > 0.40:
                call = best_component_label
                rule = f"{best_component_label} dominant-component ancestry > 0.40"
            elif similarity_mean is not None and similarity_overlap >= 0.80:
                call = "S_DECORUS"
                rule = "S_DECORUS mean-profile similarity >= 0.80"
            else:
                call = "guttatus"
                rule = "no non-guttatus ancestry rule met"

            calls[sample_id] = {
                "call": call,
                "group": group,
                "best_pure_species": best_component_label,
                "best_pure_prop": f"{best_component_prop:.15f}",
                "s_decorus_similarity": f"{similarity_overlap:.15f}",
                "rule": rule,
                "prop_NAS": f"{dominant_props.get('NAS', 0.0):.15f}",
                "prop_TILI": f"{dominant_props.get('TILI', 0.0):.15f}",
                "prop_MINOR": f"{dominant_props.get('MINOR', 0.0):.15f}",
                "prop_GLAUC": f"{dominant_props.get('GLAUC', 0.0):.15f}",
                "prop_CAESPITOSA": f"{dominant_props.get('CAESPITOSA', 0.0):.15f}",
                "prop_N_DECORUS": f"{dominant_props.get('N_DECORUS', 0.0):.15f}",
                "prop_CORALLINUS": f"{dominant_props.get('CORALLINUS', 0.0):.15f}",
            }
    write_tsv(
        FASTMIX_RULES_PATH,
        rule_rows,
        [
            "group",
            "species",
            "rule_type",
            "component_index",
            "component_mapping_label",
            "reference_count",
            "dominant_component_reference_count",
            "rule_value",
            "detail",
        ],
    )
    return calls


def build_variation_status(rows):
    variation_rows = read_tsv(VARIATION_PATH)
    for row in variation_rows:
        row["mean_distance_to_centroid"] = float(row["mean_distance_to_centroid"])
        row["centroid_pc1"] = float(row["centroid_pc1"])
        row["centroid_pc2"] = float(row["centroid_pc2"])

    values = [row["mean_distance_to_centroid"] for row in variation_rows]
    cutoff = mean(values) + pop_sd(values)

    variation_by_unit = {row["population_unit"]: row for row in variation_rows}
    rows_by_unit = {}
    for row in rows:
        rows_by_unit.setdefault(row["population_unit"], []).append(row)

    status = {}
    for unit, sample_rows in rows_by_unit.items():
        variation_row = variation_by_unit.get(unit)
        if variation_row is None or variation_row["mean_distance_to_centroid"] <= cutoff:
            for row in sample_rows:
                status[row["sample_id"]] = {
                    "status": "small variation",
                    "population_mean_distance": (
                        f"{variation_row['mean_distance_to_centroid']:.15f}" if variation_row else ""
                    ),
                    "distance_to_population_centroid": "",
                }
            continue

        centroid_pc1 = variation_row["centroid_pc1"]
        centroid_pc2 = variation_row["centroid_pc2"]
        ranked = sorted(
            sample_rows,
            key=lambda row: (
                dist(row["PC1"], row["PC2"], centroid_pc1, centroid_pc2),
                row["sample_id"],
            ),
        )
        kept_id = ranked[0]["sample_id"]
        for row in sample_rows:
            d_centroid = dist(row["PC1"], row["PC2"], centroid_pc1, centroid_pc2)
            status[row["sample_id"]] = {
                "status": "large variation; kept" if row["sample_id"] == kept_id else "large variation; removed",
                "population_mean_distance": f"{variation_row['mean_distance_to_centroid']:.15f}",
                "distance_to_population_centroid": f"{d_centroid:.15f}",
            }

    large_units = [
        row["population_unit"]
        for row in variation_rows
        if row["mean_distance_to_centroid"] > cutoff
    ]
    return cutoff, status, large_units


def main():
    rows = load_scores()
    pca_model, guttatus_refs = build_pca_reference_model(rows)
    fastmix_calls = build_fastmixture_calls(rows)
    variation_cutoff, variation_status, large_units = build_variation_status(rows)

    pca_threshold_rows = []
    for species in sorted(pca_model):
        pca_threshold_rows.append({
            "species": species,
            "reference_count": str(len(pca_model[species]["refs"])),
            "nearest_neighbor_q75_threshold": f"{pca_model[species]['nn_radius']:.15f}",
        })
    write_tsv(
        PCA_THRESHOLDS_PATH,
        pca_threshold_rows,
        ["species", "reference_count", "nearest_neighbor_q75_threshold"],
    )

    out_rows = []
    for row in rows:
        base = dict(row)
        base["PC1"] = f"{row['PC1']:.15f}"
        base["PC2"] = f"{row['PC2']:.15f}"
        base["original_species_identification"] = row["Spp"]

        if row["Spp"] == "TBD":
            pca_call = classify_tbd_by_pca(row, pca_model, guttatus_refs)
            fast_call = fastmix_calls.get(row["sample_id"], {
                "call": "guttatus",
                "group": row["spp_new"],
                "best_pure_species": "",
                "best_pure_prop": "",
                "s_decorus_similarity": "",
                "rule": "missing fastmixture row",
                "prop_NAS": "",
                "prop_TILI": "",
                "prop_MINOR": "",
                "prop_GLAUC": "",
                "prop_CAESPITOSA": "",
                "prop_N_DECORUS": "",
                "prop_CORALLINUS": "",
            })
            base["pca_revised_id"] = pca_call["call"]
            base["pca_nearest_non_guttatus_species"] = pca_call["nearest_species"]
            base["pca_distance_to_nearest_species_reference"] = pca_call["distance_to_nearest_species_reference"]
            base["pca_distance_to_nearest_guttatus_reference"] = pca_call["distance_to_nearest_guttatus_reference"]
            base["pca_rule"] = pca_call["pca_rule"]
            base["fastmixture_revised_id"] = fast_call["call"]
            base["fastmixture_group"] = fast_call["group"]
            base["fastmixture_best_pure_species"] = fast_call["best_pure_species"]
            base["fastmixture_best_pure_prop"] = fast_call["best_pure_prop"]
            base["fastmixture_s_decorus_similarity"] = fast_call["s_decorus_similarity"]
            base["fastmixture_rule"] = fast_call["rule"]
            base["fastmixture_prop_NAS"] = fast_call["prop_NAS"]
            base["fastmixture_prop_TILI"] = fast_call["prop_TILI"]
            base["fastmixture_prop_MINOR"] = fast_call["prop_MINOR"]
            base["fastmixture_prop_GLAUC"] = fast_call["prop_GLAUC"]
            base["fastmixture_prop_CAESPITOSA"] = fast_call["prop_CAESPITOSA"]
            base["fastmixture_prop_N_DECORUS"] = fast_call["prop_N_DECORUS"]
            base["fastmixture_prop_CORALLINUS"] = fast_call["prop_CORALLINUS"]
        else:
            base["pca_revised_id"] = row["Spp"]
            base["pca_nearest_non_guttatus_species"] = ""
            base["pca_distance_to_nearest_species_reference"] = ""
            base["pca_distance_to_nearest_guttatus_reference"] = ""
            base["pca_rule"] = "original non-TBD label retained"
            base["fastmixture_revised_id"] = row["Spp"]
            base["fastmixture_group"] = ""
            base["fastmixture_best_pure_species"] = ""
            base["fastmixture_best_pure_prop"] = ""
            base["fastmixture_s_decorus_similarity"] = ""
            base["fastmixture_rule"] = "original non-TBD label retained"
            base["fastmixture_prop_NAS"] = ""
            base["fastmixture_prop_TILI"] = ""
            base["fastmixture_prop_MINOR"] = ""
            base["fastmixture_prop_GLAUC"] = ""
            base["fastmixture_prop_CAESPITOSA"] = ""
            base["fastmixture_prop_N_DECORUS"] = ""
            base["fastmixture_prop_CORALLINUS"] = ""

        var_status = variation_status[row["sample_id"]]
        base["variation_status"] = var_status["status"]
        base["population_mean_distance_to_centroid"] = var_status["population_mean_distance"]
        base["distance_to_population_centroid"] = var_status["distance_to_population_centroid"]
        out_rows.append(base)

    fieldnames = list(out_rows[0].keys())
    write_tsv(OUT_PATH, out_rows, fieldnames)

    tbd_rows = [row for row in out_rows if row["Spp"] == "TBD"]
    summary_rows = []
    summary_rows.append({
        "metric": "variation_cutoff_mean_plus_1sd",
        "value": f"{variation_cutoff:.15f}",
    })
    summary_rows.append({
        "metric": "large_variation_population_units_total",
        "value": str(len(large_units)),
    })

    for column in ["pca_revised_id", "fastmixture_revised_id", "variation_status"]:
        counts = {}
        for row in tbd_rows:
            counts[row[column]] = counts.get(row[column], 0) + 1
        for key in sorted(counts):
            summary_rows.append({
                "metric": f"{column}:{key}",
                "value": str(counts[key]),
            })

    write_tsv(SUMMARY_PATH, summary_rows, ["metric", "value"])


if __name__ == "__main__":
    main()
