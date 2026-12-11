#!/usr/bin/env python3
"""Create MAF-filtered BayPass inputs and chunks from an existing BayPass matrix."""

from __future__ import annotations

import argparse
import math
from pathlib import Path


BASE = Path("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4")
SRC = BASE / "gea_baypass_55pop_genomewide_filtered_snps/baypass_inputs"
WORK = BASE / "gea_baypass_55pop_maf05_is"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path, default=SRC)
    parser.add_argument("--source-prefix", default="gea55_genomewide_filtered_snps")
    parser.add_argument("--work-dir", type=Path, default=WORK)
    parser.add_argument("--prefix", default="gea55_genomewide_filtered_snps_maf05")
    parser.add_argument("--maf", type=float, default=0.05)
    parser.add_argument("--chunk-size", type=int, default=5000)
    parser.add_argument("--max-sites", type=int, default=None, help="Optional smoke-test limit on input sites scanned.")
    return parser.parse_args()


def maf_from_counts(line: str) -> tuple[float, int, int]:
    vals = [int(x) for x in line.split()]
    if len(vals) % 2 != 0:
        raise ValueError("BayPass genotype row has an odd number of allele-count columns")
    a1 = sum(vals[0::2])
    a2 = sum(vals[1::2])
    total = a1 + a2
    if total == 0:
        return 0.0, a1, a2
    return min(a1, a2) / total, a1, a2


def open_chunk(work_dir: Path, prefix: str, chunk_id: int, header: str):
    tag = f"chunk_{chunk_id:05d}"
    gpath = work_dir / "chunks" / f"{prefix}.{tag}.baypass.geno"
    mpath = work_dir / "chunks" / f"{prefix}.{tag}.map"
    ipath = work_dir / "chunks" / f"{prefix}.{tag}.snp_index.tsv"
    go = gpath.open("w")
    mo = mpath.open("w")
    io = ipath.open("w")
    io.write(header)
    return tag, gpath, mpath, ipath, go, mo, io


def main() -> None:
    args = parse_args()
    in_geno = args.source_dir / f"{args.source_prefix}.baypass.geno"
    in_map = args.source_dir / f"{args.source_prefix}.map"
    in_index = args.source_dir / f"{args.source_prefix}.snp_index.tsv"
    for path in (in_geno, in_map, in_index):
        if not path.exists():
            raise SystemExit(f"missing input: {path}")

    out_input = args.work_dir / "baypass_inputs"
    out_chunks = args.work_dir / "chunks"
    out_input.mkdir(parents=True, exist_ok=True)
    out_chunks.mkdir(parents=True, exist_ok=True)

    out_geno = out_input / f"{args.prefix}.baypass.geno"
    out_map = out_input / f"{args.prefix}.map"
    out_index = out_input / f"{args.prefix}.snp_index.tsv"
    summary = out_input / f"{args.prefix}.maf_filter_summary.tsv"
    manifest = out_chunks / f"{args.prefix}.chunk_manifest.tsv"

    n_scanned = 0
    n_kept = 0
    n_zero_total = 0
    maf_sum = 0.0
    kept_maf_sum = 0.0
    chunk_id = 1
    chunk_n = 0
    chunk_start_mrk = 1
    chunk_records: list[tuple[int, int, int, int, Path, Path, Path]] = []

    with (
        in_geno.open() as gf,
        in_map.open() as mf,
        in_index.open() as inf,
        out_geno.open("w") as g_all,
        out_map.open("w") as m_all,
        out_index.open("w") as i_all,
    ):
        header = next(inf)
        i_all.write(header)
        tag, gpath, mpath, ipath, go, mo, io = open_chunk(args.work_dir, args.prefix, chunk_id, header)
        try:
            for geno_line, map_line, index_line in zip(gf, mf, inf):
                if args.max_sites is not None and n_scanned >= args.max_sites:
                    break
                n_scanned += 1
                maf, a1, a2 = maf_from_counts(geno_line)
                if a1 + a2 == 0:
                    n_zero_total += 1
                maf_sum += maf
                if maf < args.maf:
                    continue

                n_kept += 1
                kept_maf_sum += maf
                parts = index_line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    raise SystemExit(f"bad SNP index line {n_scanned + 1}: {index_line[:120]}")
                parts[0] = str(n_kept)
                new_index_line = "\t".join(parts) + "\n"

                g_all.write(geno_line)
                m_all.write(map_line)
                i_all.write(new_index_line)
                go.write(geno_line)
                mo.write(map_line)
                io.write(new_index_line)
                chunk_n += 1

                if chunk_n == args.chunk_size:
                    chunk_records.append((chunk_id, chunk_start_mrk, n_kept, chunk_n, gpath, mpath, ipath))
                    go.close()
                    mo.close()
                    io.close()
                    chunk_id += 1
                    chunk_start_mrk = n_kept + 1
                    chunk_n = 0
                    tag, gpath, mpath, ipath, go, mo, io = open_chunk(args.work_dir, args.prefix, chunk_id, header)
        finally:
            go.close()
            mo.close()
            io.close()

    if chunk_n > 0:
        chunk_records.append((chunk_id, chunk_start_mrk, n_kept, chunk_n, gpath, mpath, ipath))
    else:
        gpath.unlink(missing_ok=True)
        mpath.unlink(missing_ok=True)
        ipath.unlink(missing_ok=True)

    with manifest.open("w") as out:
        out.write("chunk_id\tstart_mrk\tend_mrk\tn_sites\tgeno\tmap\tsnp_index\n")
        for cid, start, end, n, gp, mp, ip in chunk_records:
            out.write(f"{cid}\t{start}\t{end}\t{n}\t{gp}\t{mp}\t{ip}\n")

    with summary.open("w") as out:
        out.write("source_geno\t" + str(in_geno) + "\n")
        out.write("source_map\t" + str(in_map) + "\n")
        out.write("source_snp_index\t" + str(in_index) + "\n")
        out.write("maf_threshold\t" + str(args.maf) + "\n")
        out.write("n_sites_scanned\t" + str(n_scanned if args.max_sites is None else min(n_scanned, args.max_sites)) + "\n")
        out.write("n_sites_kept\t" + str(n_kept) + "\n")
        out.write("fraction_kept\t" + (str(n_kept / n_scanned) if n_scanned else "nan") + "\n")
        out.write("n_zero_total_count_sites\t" + str(n_zero_total) + "\n")
        out.write("mean_global_maf_all_scanned\t" + (str(maf_sum / n_scanned) if n_scanned else "nan") + "\n")
        out.write("mean_global_maf_kept\t" + (str(kept_maf_sum / n_kept) if n_kept else "nan") + "\n")
        out.write("chunk_size\t" + str(args.chunk_size) + "\n")
        out.write("n_chunks\t" + str(len(chunk_records)) + "\n")
        out.write("baypass_geno\t" + str(out_geno) + "\n")
        out.write("map\t" + str(out_map) + "\n")
        out.write("snp_index\t" + str(out_index) + "\n")
        out.write("chunk_manifest\t" + str(manifest) + "\n")

    print(summary)
    print(manifest)
    print(f"kept {n_kept} / {n_scanned} sites in {len(chunk_records)} chunks")


if __name__ == "__main__":
    main()
