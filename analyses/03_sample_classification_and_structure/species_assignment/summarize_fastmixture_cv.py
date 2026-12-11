#!/usr/bin/env python3
import argparse
import math
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--log-dir", required=True)
    parser.add_argument("--out-prefix", required=True)
    return parser.parse_args()


def parse_log(log_path):
    log_text = Path(log_path).read_text(encoding="utf-8")
    k_match = re.search(r"\.K(\d+)\.s\d+\.log$", Path(log_path).name)
    cv_match = re.search(
        r"Cross-validation error \(SD\):\s*([0-9.]+)\s*\(([0-9.]+)\)", log_text
    )
    if not k_match or not cv_match:
        return None
    return {
        "K": int(k_match.group(1)),
        "cv_error": float(cv_match.group(1)),
        "cv_sd": float(cv_match.group(2)),
        "log_path": str(log_path),
    }


def main():
    args = parse_args()
    log_dir = Path(args.log_dir)
    rows = []
    for log_path in sorted(log_dir.glob("*.log")):
        parsed = parse_log(log_path)
        if parsed is not None:
            rows.append(parsed)
    if not rows:
        raise ValueError(f"No parsable fastmixture log files found in {log_dir}")

    rows.sort(key=lambda row: row["K"])
    best = min(rows, key=lambda row: row["cv_error"])

    out_prefix = Path(args.out_prefix)
    summary_path = Path(str(out_prefix) + ".tsv")
    with open(summary_path, "w", encoding="utf-8") as handle:
        handle.write("K\tcv_error\tcv_sd\tlog_path\n")
        for row in rows:
            handle.write(
                f"{row['K']}\t{row['cv_error']}\t{row['cv_sd']}\t{row['log_path']}\n"
            )

    fig, ax = plt.subplots(figsize=(8, 5), dpi=220)
    ax.errorbar(
        [row["K"] for row in rows],
        [row["cv_error"] for row in rows],
        yerr=[row["cv_sd"] for row in rows],
        fmt="-o",
        color="#1F77B4",
        ecolor="#7F7F7F",
        capsize=3,
    )
    ax.axvline(best["K"], color="#D62728", linestyle="--", linewidth=1.2)
    ax.set_xlabel("K")
    ax.set_ylabel("Cross-validation error")
    ax.set_title(f"fastmixture CV summary\nBest K = {best['K']}")
    ax.grid(True, color="#d9d9d9", linewidth=0.5)
    fig.tight_layout()
    fig.savefig(Path(str(out_prefix) + ".pdf"))
    plt.close(fig)

    with open(out_prefix.with_name(out_prefix.name + ".best_k.txt"), "w", encoding="utf-8") as handle:
        handle.write(str(best["K"]) + "\n")


if __name__ == "__main__":
    main()
