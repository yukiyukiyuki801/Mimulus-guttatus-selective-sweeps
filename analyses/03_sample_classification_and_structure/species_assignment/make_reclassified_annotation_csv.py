#!/usr/bin/env python3

import csv
from pathlib import Path


BASE_DIR = Path(__file__).resolve().parent
ANNOTATION_PATH = BASE_DIR / "939_with_population_names_with_adaptive_5_zone.csv"
RECLASS_PATH = BASE_DIR / "tbd_reclassification_1sd.tsv"
OUT_PATH = BASE_DIR / "939_with_population_names_with_adaptive_5_zone.reclassified.csv"


def normalize_text(value):
    return "".join(ch.lower() for ch in value if ch.isalnum())


def main():
    with ANNOTATION_PATH.open(newline="", encoding="utf-8") as handle:
        annotation_rows = list(csv.DictReader(handle))
        fieldnames = list(annotation_rows[0].keys())

    with RECLASS_PATH.open(newline="", encoding="utf-8") as handle:
        reclass_rows = list(csv.DictReader(handle, delimiter="\t"))

    by_sample = {}
    for row in reclass_rows:
        sample_id = row["sample_id"].strip()
        by_sample[sample_id] = row
        by_sample[normalize_text(sample_id)] = row

    extra_fields = [
        "original_species_identification",
        "pca_revised_id",
        "fastmixture_revised_id",
        "variation_status",
        "fastmixture_rule",
        "pca_rule",
    ]

    output_rows = []
    for row in annotation_rows:
        merged = dict(row)
        keys_to_try = [
            row["BAM"].strip(),
            normalize_text(row["BAM"].strip()),
            row["SequenceNa"].strip(),
            normalize_text(row["SequenceNa"].strip()),
            f"{row['SequenceNa'].strip()}_abra2.bam" if row["SequenceNa"].strip() else "",
            normalize_text(f"{row['SequenceNa'].strip()}_abra2.bam") if row["SequenceNa"].strip() else "",
        ]
        match = None
        for key in keys_to_try:
            if key and key in by_sample:
                match = by_sample[key]
                break
        for field in extra_fields:
            merged[field] = match.get(field, "") if match else ""
        output_rows.append(merged)

    with OUT_PATH.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames + extra_fields)
        writer.writeheader()
        writer.writerows(output_rows)


if __name__ == "__main__":
    main()
