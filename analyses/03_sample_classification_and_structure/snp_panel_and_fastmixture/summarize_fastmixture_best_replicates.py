#!/usr/bin/env python3
import argparse
import re
from collections import defaultdict
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--log-dir", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--expected-reps", type=int, default=10)
    return parser.parse_args()


def parse_log(log_path):
    text = Path(log_path).read_text(encoding="utf-8")
    name_match = re.search(r"\.K(\d+)\.s(\d+)\.log$", Path(log_path).name)
    cv_match = re.search(
        r"Cross-validation error \(SD\):\s*([0-9.]+)\s*\(([0-9.]+)\)",
        text,
    )
    if not name_match or not cv_match:
        return None
    k = int(name_match.group(1))
    seed = int(name_match.group(2))
    prefix = str(log_path)[: -len(".log")]
    return {
        "K": k,
        "seed": seed,
        "cv_error": float(cv_match.group(1)),
        "cv_sd": float(cv_match.group(2)),
        "q_path": prefix + ".Q",
        "p_path": prefix + ".P",
        "log_path": str(log_path),
    }


def main():
    args = parse_args()
    log_dir = Path(args.log_dir)
    out_prefix = Path(args.out_prefix)

    rows = []
    for log_path in sorted(log_dir.glob("*.K*.s*.log")):
        parsed = parse_log(log_path)
        if parsed is not None:
            rows.append(parsed)
    if not rows:
        raise ValueError(f"No parsable fastmixture logs found in {log_dir}")

    rows.sort(key=lambda row: (row["K"], row["seed"]))
    by_k = defaultdict(list)
    for row in rows:
        by_k[row["K"]].append(row)

    missing_k = [k for k in range(2, 16) if k not in by_k]
    if missing_k:
        raise ValueError(f"Missing all replicates for K={missing_k}")

    incomplete = {
        k: len({row["seed"] for row in by_k[k]})
        for k in range(2, 16)
        if len({row["seed"] for row in by_k[k]}) != args.expected_reps
    }
    if incomplete:
        raise ValueError(f"Incomplete replicate counts by K: {incomplete}")

    all_path = out_prefix.parent / f"{out_prefix.name}.all_replicates.tsv"
    best_path = out_prefix.parent / f"{out_prefix.name}.best_by_k.tsv"

    columns = ["K", "seed", "cv_error", "cv_sd", "q_path", "p_path", "log_path"]
    with all_path.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[col]) for col in columns) + "\n")

    with best_path.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for k in range(2, 16):
            best = min(by_k[k], key=lambda row: row["cv_error"])
            handle.write("\t".join(str(best[col]) for col in columns) + "\n")


if __name__ == "__main__":
    main()
