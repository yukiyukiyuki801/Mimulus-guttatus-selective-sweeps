#!/usr/bin/env python3
"""Validate and summarize fixed-m0 TreeMix runs."""

import argparse
import gzip
import re
import shutil
import subprocess
from pathlib import Path


def valid_run(llik: Path) -> bool:
    if not llik.is_file() or llik.stat().st_size == 0:
        return False
    tree = llik.with_suffix(".treeout.gz")
    if not tree.is_file() or tree.stat().st_size == 0:
        return False
    try:
        with gzip.open(tree, "rb") as handle:
            handle.read(1)
    except Exception:
        return False
    return True


def parse_likelihood(llik: Path):
    start = None
    final = None
    pattern = re.compile(r"(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)")
    for line in llik.read_text().splitlines():
        if "Starting ln(likelihood)" in line:
            matches = pattern.findall(line)
            if matches:
                start = float(matches[-1])
        if "Exiting ln(likelihood)" in line:
            matches = pattern.findall(line)
            if matches:
                final = float(matches[-1])
    return start, final


def infer_run_fields(path: Path):
    text = str(path)
    m = re.search(r"/m(\d+)/", text)
    k = re.search(r"_k(\d+)/", text)
    rep = re.search(r"/rep(\d+)_k", text)
    rescue = re.search(r"/rescue(\d+)_run(\d+)_k", text)
    return {
        "m": int(m.group(1)) if m else None,
        "k": int(k.group(1)) if k else None,
        "rep": int(rep.group(1)) if rep else None,
        "rescue_round": int(rescue.group(1)) if rescue else None,
        "rescue_index": int(rescue.group(2)) if rescue else None,
        "run_type": "rescue" if rescue else "original",
    }


def write_tsv(path: Path, rows, fields):
    with path.open("w") as handle:
        handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(f, "")) for f in fields) + "\n")


def make_base_r_plot(runs_tsv: Path, best_tsv: Path, pdf: Path, png: Path):
    r_code = f"""
runs <- read.delim("{runs_tsv}", stringsAsFactors=FALSE)
best <- read.delim("{best_tsv}", stringsAsFactors=FALSE)
pdf("{pdf}", width=9, height=5)
par(mar=c(4.5, 4.5, 1.5, 1))
plot(runs$m, runs$final_lnL, pch=16, col="#9aa0a6",
     xlab="Migration edges (m)", ylab="Final ln(likelihood)")
lines(best$m, best$final_lnL, type="b", pch=19, col="#1f77b4", lwd=2)
legend("bottomright", legend=c("valid runs", "best per m"),
       col=c("#9aa0a6", "#1f77b4"), pch=c(16,19), lwd=c(NA,2), bty="n")
dev.off()
png("{png}", width=1800, height=1000, res=200)
par(mar=c(4.5, 4.5, 1.5, 1))
plot(runs$m, runs$final_lnL, pch=16, col="#9aa0a6",
     xlab="Migration edges (m)", ylab="Final ln(likelihood)")
lines(best$m, best$final_lnL, type="b", pch=19, col="#1f77b4", lwd=2)
legend("bottomright", legend=c("valid runs", "best per m"),
       col=c("#9aa0a6", "#1f77b4"), pch=c(16,19), lwd=c(NA,2), bty="n")
dev.off()
"""
    subprocess.run(["Rscript", "-e", r_code], check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--runroot", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--m-min", type=int, default=1)
    parser.add_argument("--m-max", type=int, default=15)
    parser.add_argument("--target", type=int, default=10)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    counts = []
    for m in range(args.m_min, args.m_max + 1):
        mdir = args.runroot / "results" / f"m{m}"
        n_valid = 0
        if mdir.exists():
            for llik in sorted(mdir.glob("**/*.llik")):
                if not valid_run(llik):
                    continue
                start, final = parse_likelihood(llik)
                if final is None:
                    continue
                fields = infer_run_fields(llik)
                tree = llik.with_suffix(".treeout.gz")
                row = {
                    **fields,
                    "start_lnL": start if start is not None else "",
                    "final_lnL": final,
                    "delta_lnL": (final - start) if start is not None else "",
                    "llik": llik,
                    "treeout": tree,
                    "outprefix": str(llik)[:-5],
                }
                rows.append(row)
                n_valid += 1
        counts.append({"m": m, "valid_runs": n_valid, "target": args.target, "deficit": max(0, args.target - n_valid)})

    deficits = [row for row in counts if row["deficit"] > 0]
    count_fields = ["m", "valid_runs", "target", "deficit"]
    write_tsv(args.outdir / "treemix_fixed_m0_valid_run_counts.tsv", counts, count_fields)
    if deficits:
        raise SystemExit("TreeMix validation failed; some m values still have fewer than target valid runs.")

    fields = [
        "m", "rep", "run_type", "rescue_round", "rescue_index", "k",
        "start_lnL", "final_lnL", "delta_lnL", "llik", "treeout", "outprefix",
    ]
    rows.sort(key=lambda x: (x["m"], -float(x["final_lnL"]), str(x["llik"])))
    write_tsv(args.outdir / "treemix_fixed_m0_all_valid_runs.tsv", rows, fields)

    best = []
    for m in range(args.m_min, args.m_max + 1):
        m_rows = [row for row in rows if row["m"] == m]
        best.append(max(m_rows, key=lambda row: float(row["final_lnL"])))
    write_tsv(args.outdir / "treemix_fixed_m0_best_run_by_m.tsv", best, fields)

    best_dir = args.outdir / "best_runs"
    best_dir.mkdir(exist_ok=True)
    for row in best:
        src = Path(row["treeout"])
        dest = best_dir / f"m{row['m']:02d}.best.treeout.gz"
        shutil.copy2(src, dest)

    make_base_r_plot(
        args.outdir / "treemix_fixed_m0_all_valid_runs.tsv",
        args.outdir / "treemix_fixed_m0_best_run_by_m.tsv",
        args.outdir / "treemix_fixed_m0_likelihood_by_m.pdf",
        args.outdir / "treemix_fixed_m0_likelihood_by_m.png",
    )
    print(f"TreeMix summary written to {args.outdir}")


if __name__ == "__main__":
    main()
