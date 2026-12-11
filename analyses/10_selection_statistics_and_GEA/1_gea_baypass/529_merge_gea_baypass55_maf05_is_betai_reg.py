#!/usr/bin/env python3
"""Merge MAF05 BayPass IS/regression chunk outputs and add chromosome/position."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


BASE = Path("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4")
WORK = BASE / "gea_baypass_55pop_maf05_is"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", type=Path, default=WORK)
    parser.add_argument("--prefix", default="gea55_genomewide_filtered_snps_maf05")
    parser.add_argument("--n-pc", type=int, default=3)
    parser.add_argument("--out-dir", type=Path, default=WORK / "merged")
    return parser.parse_args()


def read_index(path: Path) -> dict[int, tuple[str, str, str, str, str]]:
    out: dict[int, tuple[str, str, str, str, str]] = {}
    with path.open() as handle:
        for local_i, row in enumerate(csv.DictReader(handle, delimiter="\t"), start=1):
            out[local_i] = (
                row["CHR"],
                row["POS"],
                row["SNPID"],
                row.get("A2", row.get("REF", "NA")),
                row.get("A1", row.get("ALT", "NA")),
            )
    return out


def main() -> None:
    args = parse_args()
    manifest = args.work_dir / "chunks" / f"{args.prefix}.chunk_manifest.tsv"
    run_dir = args.work_dir / "baypass_runs"
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if not manifest.exists():
        raise SystemExit(f"missing manifest: {manifest}")

    chunks: list[dict[str, str]] = []
    with manifest.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            chunks.append(row)
    if not chunks:
        raise SystemExit("no chunks in manifest")

    fields = [
        "COVARIABLE", "MRK", "M_Pearson", "SD_Pearson", "M_Spearman", "SD_Spearman",
        "BF(dB)", "Beta_is", "SD_Beta_is", "eBPis",
        "CHR", "POS", "SNPID", "REF", "ALT", "chunk_id",
    ]

    for pc in range(1, args.n_pc + 1):
        out_path = args.out_dir / f"PC{pc}.merged_betai_reg.with_chrpos.tsv"
        missing: list[int] = []
        n_written = 0
        with out_path.open("w", newline="") as out:
            writer = csv.DictWriter(out, delimiter="\t", fieldnames=fields)
            writer.writeheader()
            for chunk in chunks:
                chunk_id = int(chunk["chunk_id"])
                tag = f"chunk_{chunk_id:05d}"
                index = read_index(Path(chunk["snp_index"]))
                betai = run_dir / f"PC{pc}" / f"{args.prefix}.{tag}.PC{pc}.is_summary_betai_reg.out"
                if not betai.exists():
                    missing.append(chunk_id)
                    continue
                with betai.open() as handle:
                    header = handle.readline().strip().split()
                    for line in handle:
                        vals = line.strip().split()
                        if not vals:
                            continue
                        row = dict(zip(header, vals))
                        local_mrk = int(row["MRK"])
                        chrom, pos, snpid, ref, alt = index[local_mrk]
                        out_row = {field: row.get(field, "") for field in fields}
                        out_row["COVARIABLE"] = row.get("COVARIABLE", row.get("covariable", "1"))
                        out_row["MRK"] = int(chunk["start_mrk"]) + local_mrk - 1
                        out_row["CHR"] = chrom
                        out_row["POS"] = pos
                        out_row["SNPID"] = snpid
                        out_row["REF"] = ref
                        out_row["ALT"] = alt
                        out_row["chunk_id"] = chunk_id
                        writer.writerow(out_row)
                        n_written += 1
        if missing:
            miss_path = args.out_dir / f"PC{pc}.missing_chunks.txt"
            miss_path.write_text("\n".join(map(str, missing)) + "\n")
            raise SystemExit(f"PC{pc} missing {len(missing)} chunks; first missing: {missing[:10]}")
        print(f"{out_path}\t{n_written}")


if __name__ == "__main__":
    main()
