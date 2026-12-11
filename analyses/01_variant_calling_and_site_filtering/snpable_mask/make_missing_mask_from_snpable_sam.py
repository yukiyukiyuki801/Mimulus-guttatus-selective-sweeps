#!/usr/bin/env python3

from __future__ import annotations

import argparse
import gzip
import re
import sys
from pathlib import Path


def open_text(path: str):
    if path == "-":
        return sys.stdin
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_fai(path: str):
    lengths = {}
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                lengths[fields[0]] = int(fields[1])
    return lengths


def parse_query_name(qname: str):
    match = re.match(r"(.+)_([0-9]+)$", qname)
    if match is None:
        raise ValueError(f"Cannot parse splitfa query name: {qname}")
    return match.group(1), int(match.group(2))


def flush_contig(contig: str, intervals: list[tuple[int, int]], length: int, out):
    if contig is None:
        return
    intervals.sort()
    merged = []
    for start, end in intervals:
        start = max(0, start)
        end = min(length, end)
        if start >= end:
            continue
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        elif end > merged[-1][1]:
            merged[-1][1] = end

    cursor = 0
    for start, end in merged:
        if cursor < start:
            out.write(f"{contig}\t{cursor}\t{start}\n")
        cursor = max(cursor, end)
    if cursor < length:
        out.write(f"{contig}\t{cursor}\t{length}\n")


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Convert BWA aln/samse output from SNPable splitfa k-mers into a BED "
            "mask of regions not covered by uniquely mapped k-mers."
        )
    )
    parser.add_argument("--sam", required=True, help="SAM from splitfa k-mers aligned back to the reference")
    parser.add_argument("--fai", required=True, help="Reference .fai")
    parser.add_argument("--k", type=int, default=80)
    parser.add_argument("--out-bed", required=True)
    args = parser.parse_args()

    lengths = read_fai(args.fai)
    by_contig: dict[str, list[tuple[int, int]]] = {name: [] for name in lengths}

    with open_text(args.sam) as sam:
        for line in sam:
            if not line or line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                continue
            qname, flag_s, rname, pos_s = fields[0], fields[1], fields[2], fields[3]
            flag = int(flag_s)
            if flag & 4 or rname == "*" or rname not in lengths:
                continue

            tags = {}
            for tag in fields[11:]:
                parts = tag.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]
            if tags.get("X0") != "1":
                continue

            query_contig, query_pos = parse_query_name(qname)
            if query_contig != rname:
                continue

            ref_start = int(pos_s) - 1
            expected_start = (query_pos - 1) * args.k
            if ref_start != expected_start:
                continue
            by_contig[rname].append((ref_start, ref_start + args.k))

    out_path = Path(args.out_bed)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as out:
        for contig, length in lengths.items():
            flush_contig(contig, by_contig.get(contig, []), length, out)


if __name__ == "__main__":
    main()
