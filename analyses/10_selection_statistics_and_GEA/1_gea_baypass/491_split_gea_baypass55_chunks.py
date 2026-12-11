#!/usr/bin/env python3
"""Split BayPass genotype and map files into matching SNP chunks."""

from __future__ import annotations

import argparse
import math
from pathlib import Path


BASE = Path("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4")
DEFAULT_IN = BASE / "gea_baypass_55pop_genomewide_filtered_snps/baypass_inputs"
DEFAULT_OUT = BASE / "gea_baypass_55pop_genomewide_filtered_snps/chunks"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_IN)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--prefix", default="gea55_genomewide_filtered_snps")
    parser.add_argument("--chunk-size", type=int, default=1000)
    parser.add_argument("--max-chunks", type=int, default=None, help="Optional smoke-test chunk limit.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    geno = args.input_dir / f"{args.prefix}.baypass.geno"
    map_file = args.input_dir / f"{args.prefix}.map"
    index_file = args.input_dir / f"{args.prefix}.snp_index.tsv"
    for path in [geno, map_file, index_file]:
        if not path.exists():
            raise SystemExit(f"missing input: {path}")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    n_lines = sum(1 for _ in geno.open())
    n_chunks = math.ceil(n_lines / args.chunk_size)
    if args.max_chunks is not None:
        n_chunks = min(n_chunks, args.max_chunks)

    manifest = args.out_dir / f"{args.prefix}.chunk_manifest.tsv"
    with geno.open() as gf, map_file.open() as mf, index_file.open() as inf, manifest.open("w") as man:
        header = next(inf)
        man.write("chunk_id\tstart_mrk\tend_mrk\tn_sites\tgeno\tmap\tsnp_index\n")
        for chunk_id in range(1, n_chunks + 1):
            start = (chunk_id - 1) * args.chunk_size + 1
            chunk = f"chunk_{chunk_id:05d}"
            gpath = args.out_dir / f"{args.prefix}.{chunk}.baypass.geno"
            mpath = args.out_dir / f"{args.prefix}.{chunk}.map"
            ipath = args.out_dir / f"{args.prefix}.{chunk}.snp_index.tsv"
            n = 0
            with gpath.open("w") as go, mpath.open("w") as mo, ipath.open("w") as io:
                io.write(header)
                for _ in range(args.chunk_size):
                    gl = gf.readline()
                    ml = mf.readline()
                    il = inf.readline()
                    if not gl:
                        break
                    go.write(gl)
                    mo.write(ml)
                    io.write(il)
                    n += 1
            if n == 0:
                gpath.unlink(missing_ok=True)
                mpath.unlink(missing_ok=True)
                ipath.unlink(missing_ok=True)
                break
            end = start + n - 1
            man.write(f"{chunk_id}\t{start}\t{end}\t{n}\t{gpath}\t{mpath}\t{ipath}\n")
    print(manifest)


if __name__ == "__main__":
    main()
