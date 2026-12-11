#!/usr/bin/env python3
"""Join all REF->ALT SIFT4G predictions to coding variant annotations."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def load_scores(sift_root: str) -> dict[tuple[str, str], tuple[str, str]]:
    scores = {}
    root = Path(sift_root)
    for pred in root.glob("*.SIFTprediction"):
        tid = pred.name.replace(".SIFTprediction", "")
        with open(pred) as fh:
            for line in fh:
                if not line.strip() or line.startswith("WARNING"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 3:
                    scores[(tid, f[0])] = (f[1], f[2])
    for pred in root.glob("*/query.SIFTprediction"):
        tid = pred.parent.name
        with open(pred) as fh:
            for line in fh:
                if not line.strip() or line.startswith("WARNING"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 3:
                    scores[(tid, f[0])] = (f[1], f[2])
    return scores


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant-table", required=True)
    ap.add_argument("--sift-root", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    scores = load_scores(args.sift_root)
    fields = [
        "chrom", "pos", "ref", "alt", "refalt_sift_score", "refalt_sift_prediction",
        "gene", "consequence", "transcript", "substitution", "porch_state",
        "ref_aa", "alt_aa",
    ]
    with open(args.variant_table) as inp, open(args.out, "w", newline="") as out:
        reader = csv.DictReader(inp, delimiter="\t")
        writer = csv.DictWriter(out, fields, delimiter="\t")
        writer.writeheader()
        for row in reader:
            score = "NA"
            pred = "NA"
            if row["consequence"] == "synonymous":
                score = "1"
                pred = "SYNONYMOUS"
            elif row["consequence"].startswith("lof"):
                score = "0"
                pred = "LOF"
            elif row["consequence"] == "nonsynonymous":
                val = scores.get((row["transcript"], row["substitution"]))
                if val:
                    pred, score = val
            writer.writerow({
                "chrom": row["chrom"],
                "pos": row["pos"],
                "ref": row["ref"],
                "alt": row["alt"],
                "refalt_sift_score": score,
                "refalt_sift_prediction": pred,
                "gene": row["transcript"],
                "consequence": row["consequence"],
                "transcript": row["transcript"],
                "substitution": row["substitution"],
                "porch_state": row["porch_state"],
                "ref_aa": row.get("ref_aa", "NA"),
                "alt_aa": row.get("alt_aa", "NA"),
            })
    print(f"sift_scores_loaded={len(scores)}")
    print(f"out={args.out}")


if __name__ == "__main__":
    main()
