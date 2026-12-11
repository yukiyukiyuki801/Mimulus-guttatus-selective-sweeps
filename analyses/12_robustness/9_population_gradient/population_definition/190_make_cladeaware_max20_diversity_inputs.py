#!/usr/bin/env python3
from pathlib import Path
import csv
import math
from collections import Counter, defaultdict

BASE = Path("/home/ps2327/ycga_work/mimulus/ch4")
ANNOT = BASE / "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv"
REMOVE = BASE / "iqtree_plus_porch/clade_annotation/iqtree_remove5_contamination_removed_tips.tsv"
OUT = BASE / "population_diversity_662_corrected_4fold"
PREFIX = "merged50km_cladeaware_max20_min4"

MAX_DIST_KM = 50.0
MIN_SAMPLES = 4
MAX_SAMPLES = 20


def haversine_km(lat1, lon1, lat2, lon2):
    r = 6371.0088
    p1 = math.radians(lat1)
    p2 = math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.atan2(math.sqrt(a), math.sqrt(1 - a))


def centroid(rows):
    return (
        sum(float(x["Lat"]) for x in rows) / len(rows),
        sum(float(x["Long"]) for x in rows) / len(rows),
    )


def split_large_unit(unit):
    rows = sorted(unit["rows"], key=lambda x: (float(x["Long"]), float(x["Lat"]), x["BAM"]))
    out = []
    for i in range(0, len(rows), MAX_SAMPLES):
        chunk = rows[i : i + MAX_SAMPLES]
        lat, lon = centroid(chunk)
        out.append({
            "clade": unit["clade"],
            "popcodes": set(unit["popcodes"]),
            "rows": chunk,
            "lat": lat,
            "lon": lon,
        })
    return out


def refresh_cluster(cluster):
    rows = cluster["rows"]
    lat, lon = centroid(rows)
    cluster["lat"] = lat
    cluster["lon"] = lon
    cluster["n"] = len(rows)
    cluster["popcodes"] = set(x["PopCode"] for x in rows)
    return cluster


def make_clusters(units):
    clusters = []
    for clade in sorted({u["clade"] for u in units}):
        clade_units = [u for u in units if u["clade"] == clade]
        clade_units = sorted(clade_units, key=lambda u: (-len(u["rows"]), u["lat"], u["lon"], sorted(u["popcodes"])[0]))
        unused = set(range(len(clade_units)))
        while unused:
            idx = min(unused, key=lambda i: (-len(clade_units[i]["rows"]), clade_units[i]["lat"], clade_units[i]["lon"]))
            unused.remove(idx)
            cluster = {
                "clade": clade,
                "rows": list(clade_units[idx]["rows"]),
                "popcodes": set(clade_units[idx]["popcodes"]),
            }
            refresh_cluster(cluster)
            changed = True
            while changed:
                changed = False
                candidates = []
                for j in unused:
                    u = clade_units[j]
                    if cluster["n"] + len(u["rows"]) > MAX_SAMPLES:
                        continue
                    dist = haversine_km(cluster["lat"], cluster["lon"], u["lat"], u["lon"])
                    if dist <= MAX_DIST_KM:
                        candidates.append((dist, -len(u["rows"]), u["lat"], u["lon"], j))
                if candidates:
                    _, _, _, _, j = sorted(candidates)[0]
                    unused.remove(j)
                    cluster["rows"].extend(clade_units[j]["rows"])
                    refresh_cluster(cluster)
                    changed = True
            clusters.append(cluster)
    return clusters


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sample_dir = OUT / f"{PREFIX}.population_sample_lists"
    sample_dir.mkdir(parents=True, exist_ok=True)

    remove = set()
    with REMOVE.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            remove.add(row["BAM"])

    rows = []
    with ANNOT.open(newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            if row.get("final_classification") != "guttatus":
                continue
            if row.get("BAM") in remove:
                continue
            if not row.get("BAM") or not row.get("PopCode") or not row.get("iqtree_three_clade"):
                continue
            if not row.get("Lat") or not row.get("Long"):
                continue
            rows.append(row)

    by_unit = defaultdict(list)
    for row in rows:
        by_unit[(row["iqtree_three_clade"], row["PopCode"])].append(row)

    units = []
    pre_split_large = []
    for (clade, popcode), vals in sorted(by_unit.items()):
        lat, lon = centroid(vals)
        unit = {"clade": clade, "popcodes": {popcode}, "rows": vals, "lat": lat, "lon": lon}
        if len(vals) > MAX_SAMPLES:
            pre_split_large.append((clade, popcode, len(vals)))
            units.extend(split_large_unit(unit))
        else:
            units.append(unit)

    clusters = make_clusters(units)
    kept = [c for c in clusters if len(c["rows"]) >= MIN_SAMPLES]
    dropped = [c for c in clusters if len(c["rows"]) < MIN_SAMPLES]

    metadata = []
    sample_rows = []
    for i, cluster in enumerate(sorted(kept, key=lambda c: (c["clade"], c["lat"], c["lon"])), start=1):
        pop = f"{PREFIX}_{cluster['clade']}_{i:03d}"
        clades = Counter(x["iqtree_three_clade"] for x in cluster["rows"])
        popcodes = sorted({x["PopCode"] for x in cluster["rows"]})
        lat, lon = centroid(cluster["rows"])
        metadata.append({
            "population": pop,
            "n_samples": len(cluster["rows"]),
            "n_popcodes": len(popcodes),
            "latitude": f"{lat:.8f}",
            "longitude": f"{lon:.8f}",
            "majority_clade": cluster["clade"],
            "clade_counts": ";".join(f"{k}:{v}" for k, v in sorted(clades.items())),
            "popcodes": ";".join(popcodes),
            "merge_rule": f"same_iqtree_three_clade;within_{int(MAX_DIST_KM)}km;min{MIN_SAMPLES};max{MAX_SAMPLES}",
        })
        with (sample_dir / f"{pop}.samples.txt").open("w") as fh:
            for row in sorted(cluster["rows"], key=lambda x: x["BAM"]):
                fh.write(row["BAM"] + "\n")
                sample_rows.append({
                    "sample": row["BAM"],
                    "population": pop,
                    "latitude": f"{float(row['Lat']):.8f}",
                    "longitude": f"{float(row['Long']):.8f}",
                    "PopCode": row["PopCode"],
                    "iqtree_three_clade": row["iqtree_three_clade"],
                })

    with (OUT / f"{PREFIX}.pixy_popmap.tsv").open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        for row in sample_rows:
            writer.writerow([row["sample"], row["population"]])

    with (OUT / f"{PREFIX}.sample_metadata.tsv").open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sample", "population", "latitude", "longitude", "PopCode", "iqtree_three_clade"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(sample_rows)

    with (OUT / f"{PREFIX}.population_metadata.tsv").open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "population",
                "n_samples",
                "n_popcodes",
                "latitude",
                "longitude",
                "majority_clade",
                "clade_counts",
                "popcodes",
                "merge_rule",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(metadata)

    dropped_rows = []
    for cluster in dropped:
        for row in cluster["rows"]:
            dropped_rows.append({
                "sample": row["BAM"],
                "PopCode": row["PopCode"],
                "iqtree_three_clade": row["iqtree_three_clade"],
                "reason": f"merged_cluster_n_lt_{MIN_SAMPLES}",
            })
    with (OUT / f"{PREFIX}.dropped_samples.tsv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["sample", "PopCode", "iqtree_three_clade", "reason"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(dropped_rows)

    by_clade = Counter(m["majority_clade"] for m in metadata)
    with (OUT / f"{PREFIX}.input_summary.tsv").open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerow(["source_samples_after_remove5", len(rows)])
        writer.writerow(["retained_samples", len(sample_rows)])
        writer.writerow(["dropped_samples", len(dropped_rows)])
        writer.writerow(["merged_populations", len(metadata)])
        for clade, n in sorted(by_clade.items()):
            writer.writerow([f"merged_populations_{clade}", n])
        writer.writerow(["max_samples_per_merged_population", MAX_SAMPLES])
        writer.writerow(["min_samples_per_merged_population", MIN_SAMPLES])
        writer.writerow(["max_merge_distance_km", MAX_DIST_KM])
        writer.writerow(["pre_split_large_popcode_clade_units", ";".join(f"{c}:{p}:{n}" for c, p, n in pre_split_large)])
        writer.writerow(["annotation", str(ANNOT)])
        writer.writerow(["remove_file", str(REMOVE)])

    print(OUT / f"{PREFIX}.population_metadata.tsv")


if __name__ == "__main__":
    main()
