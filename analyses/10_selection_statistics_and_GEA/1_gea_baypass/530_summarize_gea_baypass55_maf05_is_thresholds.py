#!/usr/bin/env python3
"""Summarize real and POD BF thresholds for MAF05 BayPass IS/regression output."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


BASE = Path("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4")
WORK = BASE / "gea_baypass_55pop_maf05_is"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", type=Path, default=WORK)
    parser.add_argument("--pod-tag", default="POD1k")
    parser.add_argument("--out-dir", type=Path, default=WORK / "pod_thresholds")
    return parser.parse_args()


def bf_col(fieldnames: list[str]) -> str:
    hits = [x for x in fieldnames if "BF" in x]
    if len(hits) != 1:
        raise ValueError(f"Expected one BF column, found {hits}")
    return hits[0]


def quantile(vals: list[float], q: float) -> float:
    xs = sorted(v for v in vals if math.isfinite(v))
    if not xs:
        return float("nan")
    pos = (len(xs) - 1) * q
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return xs[int(lo)]
    return xs[int(lo)] * (hi - pos) + xs[int(hi)] * (pos - lo)


def read_real(path: Path) -> tuple[list[dict[str, str]], list[float]]:
    rows: list[dict[str, str]] = []
    vals: list[float] = []
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        col = bf_col(reader.fieldnames or [])
        for row in reader:
            try:
                bf = float(row[col])
            except (TypeError, ValueError):
                continue
            row["_BFdB"] = f"{bf:.12g}"
            rows.append(row)
            vals.append(bf)
    return rows, vals


def read_bfs(path: Path) -> list[float]:
    vals: list[float] = []
    with path.open() as handle:
        header = handle.readline().split()
        col = bf_col(header)
        idx = header.index(col)
        for line in handle:
            parts = line.split()
            if not parts:
                continue
            vals.append(float(parts[idx]))
    return vals


def write_hits(path: Path, rows: list[dict[str, str]], threshold: float) -> int:
    keep = [r for r in rows if float(r["_BFdB"]) >= threshold]
    fields = ["CHR", "POS", "SNPID", "REF", "ALT", "MRK", "BFdB", "chunk_id"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in keep:
            out = dict(row)
            out["BFdB"] = out.pop("_BFdB")
            writer.writerow(out)
    return len(keep)


def main() -> None:
    args = parse_args()
    merged_dir = args.work_dir / "merged"
    pod_dir = args.work_dir / "pod"
    args.out_dir.mkdir(parents=True, exist_ok=True)
    summary_path = args.out_dir / "baypass_maf05_is_pod_and_real_bf_threshold_summary.tsv"

    fields = [
        "env_pc", "pod_tag", "n_real_snps", "n_pod_snps",
        "pod_bf_q99", "pod_bf_q999", "real_bf_q99", "real_bf_q999",
        "n_real_ge_pod_q99", "n_real_ge_pod_q999",
        "n_real_ge_real_q99", "n_real_ge_real_q999",
    ]
    with summary_path.open("w", newline="") as out:
        writer = csv.DictWriter(out, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for pc in (1, 2, 3):
            env_pc = f"PC{pc}"
            real_path = merged_dir / f"{env_pc}.merged_betai_reg.with_chrpos.tsv"
            pod_path = pod_dir / env_pc / f"gea55_{args.pod_tag}.{env_pc}.is_summary_betai_reg.out"
            if not real_path.exists():
                raise SystemExit(f"missing real merged file: {real_path}")
            if not pod_path.exists():
                raise SystemExit(f"missing POD file: {pod_path}")
            real_rows, real_bfs = read_real(real_path)
            pod_bfs = read_bfs(pod_path)
            pod_q99 = quantile(pod_bfs, 0.99)
            pod_q999 = quantile(pod_bfs, 0.999)
            real_q99 = quantile(real_bfs, 0.99)
            real_q999 = quantile(real_bfs, 0.999)
            n_pod_q99 = write_hits(args.out_dir / f"{env_pc}.real_snps_ge_POD_q99.tsv", real_rows, pod_q99)
            n_pod_q999 = write_hits(args.out_dir / f"{env_pc}.real_snps_ge_POD_q999.tsv", real_rows, pod_q999)
            n_real_q99 = write_hits(args.out_dir / f"{env_pc}.real_snps_ge_real_q99.tsv", real_rows, real_q99)
            n_real_q999 = write_hits(args.out_dir / f"{env_pc}.real_snps_ge_real_q999.tsv", real_rows, real_q999)
            writer.writerow({
                "env_pc": env_pc,
                "pod_tag": args.pod_tag,
                "n_real_snps": len(real_bfs),
                "n_pod_snps": len(pod_bfs),
                "pod_bf_q99": pod_q99,
                "pod_bf_q999": pod_q999,
                "real_bf_q99": real_q99,
                "real_bf_q999": real_q999,
                "n_real_ge_pod_q99": n_pod_q99,
                "n_real_ge_pod_q999": n_pod_q999,
                "n_real_ge_real_q99": n_real_q99,
                "n_real_ge_real_q999": n_real_q999,
            })
    print(summary_path)


if __name__ == "__main__":
    main()
