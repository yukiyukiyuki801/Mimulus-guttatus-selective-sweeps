#!/usr/bin/env python3
"""Convert coding SNPs to SIFT protein-substitution inputs.

This first-pass polarization keeps sites where the outgroup sample is
homozygous reference, so REF is ancestral and ALT is derived. Sites with Porch
missing/heterozygous/ALT are written to the full table but not to SIFT input.
The outgroup genotype can be read either from the focal VCF itself or from a
separate outgroup VCF with matching coordinates.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
from collections import defaultdict
from pathlib import Path

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
GENETIC_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def parse_attrs(s):
    out = {}
    for part in s.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                header = line[1:]
                m = re.search(r"ID=([^ ]+)", header)
                name = m.group(1).replace(".v3.1", "") if m else header.split()[0].replace(".p", "")
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    return seqs


def read_gff_primary_cds(path):
    tx = {}
    cds = defaultdict(list)
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom, _src, typ, start, end, _score, strand, phase, attrs = f
            at = parse_attrs(attrs)
            if typ == "mRNA" and at.get("longest") == "1":
                tid = at["ID"].replace(".v3.1", "")
                tx[tid] = {"chrom": chrom, "strand": strand}
            elif typ == "CDS":
                parent = at.get("Parent", "").replace(".v3.1", "")
                cds[parent].append((int(start), int(end)))
    out = {}
    for tid, info in tx.items():
        segs = sorted(cds.get(tid, []), key=lambda x: x[0], reverse=(info["strand"] == "-"))
        if segs:
            out[tid] = {**info, "cds": segs}
    return out


def gt_state(sample_field):
    gt = sample_field.split(":", 1)[0].replace("|", "/")
    if gt == "0/0":
        return "hom_ref"
    if gt == "1/1":
        return "hom_alt"
    if gt in {"0/1", "1/0"}:
        return "het"
    return "missing"


def read_outgroup_states(path, outgroup_sample):
    states = {}
    sample_idx = None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                sample_idx = samples.index(outgroup_sample)
                continue
            f = line.rstrip().split("\t")
            chrom, pos, ref, alt = f[0], int(f[1]), f[3].upper(), f[4].upper()
            states[(chrom, pos)] = {
                "state": gt_state(f[9 + sample_idx]),
                "ref": ref,
                "alt": alt,
            }
    return states


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--cds-fasta", required=True)
    ap.add_argument("--protein-fasta", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--porch-sample", default="Porch")
    ap.add_argument("--outgroup-vcf", default=None, help="Optional VCF containing the outgroup sample at matching coordinates")
    ap.add_argument("--outgroup-sample", default=None, help="Outgroup sample name in --outgroup-vcf; defaults to --porch-sample")
    ap.add_argument("--max-substitutions", type=int, default=0)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cds_seqs = read_fasta(args.cds_fasta)
    prot_seqs = read_fasta(args.protein_fasta)
    transcripts = read_gff_primary_cds(args.gff)
    outgroup_states = read_outgroup_states(args.outgroup_vcf, args.outgroup_sample or args.porch_sample) if args.outgroup_vcf else None

    posmap = defaultdict(list)
    for tid, info in transcripts.items():
        idx = 0
        for start, end in info["cds"]:
            rng = range(start, end + 1) if info["strand"] == "+" else range(end, start - 1, -1)
            for gpos in rng:
                posmap[(info["chrom"], gpos)].append((tid, idx))
                idx += 1

    samples, porch_idx = [], None
    rows = []
    subst_by_tx = defaultdict(list)
    kept = 0
    with open_text(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                porch_idx = None if outgroup_states is not None else samples.index(args.porch_sample)
                continue
            f = line.rstrip().split("\t")
            chrom, pos, ref, alt = f[0], int(f[1]), f[3].upper(), f[4].upper()
            if len(ref) != 1 or len(alt) != 1 or "," in alt:
                continue
            if outgroup_states is not None:
                og = outgroup_states.get((chrom, pos))
                if og is None:
                    porch_state = "missing"
                    outgroup_ref = "NA"
                    outgroup_alt = "NA"
                else:
                    porch_state = og["state"]
                    outgroup_ref = og["ref"]
                    outgroup_alt = og["alt"]
                    if outgroup_ref != ref:
                        porch_state = "ref_mismatch"
            else:
                porch_state = gt_state(f[9 + porch_idx])
                outgroup_ref = ref
                outgroup_alt = alt
            for tid, cdna_idx in posmap.get((chrom, pos), []):
                cds = cds_seqs.get(tid)
                prot = prot_seqs.get(tid)
                if not cds or not prot:
                    continue
                strand = transcripts[tid]["strand"]
                ref_coding = ref if strand == "+" else ref.translate(COMP).upper()
                alt_coding = alt if strand == "+" else alt.translate(COMP).upper()
                aa_pos = cdna_idx // 3 + 1
                ref_aa = "NA"
                alt_aa = "NA"
                if cdna_idx >= len(cds) or cds[cdna_idx] != ref_coding:
                    status = "ref_mismatch"
                else:
                    codon_start = (cdna_idx // 3) * 3
                    ref_codon = cds[codon_start:codon_start + 3]
                    alt_codon = ref_codon[:cdna_idx % 3] + alt_coding + ref_codon[(cdna_idx % 3) + 1:]
                    ref_aa = GENETIC_CODE.get(ref_codon, "X")
                    alt_aa = GENETIC_CODE.get(alt_codon, "X")
                    status = "synonymous" if ref_aa == alt_aa else ("lof_stop_gained" if alt_aa == "*" else "nonsynonymous")
                    if aa_pos <= len(prot) and prot[aa_pos - 1] != ref_aa:
                        status = "protein_mismatch"
                    if porch_state == "hom_ref" and status == "nonsynonymous" and args.max_substitutions != 0:
                        if kept < args.max_substitutions:
                            subst_by_tx[tid].append(f"{ref_aa}{aa_pos}{alt_aa}")
                            kept += 1
                    elif porch_state == "hom_ref" and status == "nonsynonymous":
                        subst_by_tx[tid].append(f"{ref_aa}{aa_pos}{alt_aa}")
                        kept += 1
                    rows.append({
                        "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "transcript": tid,
                        "strand": strand, "cdna_index0": cdna_idx, "aa_pos": aa_pos,
                        "ref_aa": ref_aa, "alt_aa": alt_aa, "substitution": f"{ref_aa}{aa_pos}{alt_aa}",
                        "porch_state": porch_state,
                        "outgroup_ref": outgroup_ref,
                        "outgroup_alt": outgroup_alt,
                        "ancestral_allele": ref if porch_state == "hom_ref" else "NA",
                        "derived_allele": alt if porch_state == "hom_ref" else "NA",
                        "consequence": status,
                    })

    table = outdir / "coding_variant_substitutions.tsv"
    with open(table, "w", newline="") as out:
        fields = ["chrom", "pos", "ref", "alt", "transcript", "strand", "cdna_index0", "aa_pos", "ref_aa", "alt_aa", "substitution", "porch_state", "outgroup_ref", "outgroup_alt", "ancestral_allele", "derived_allele", "consequence"]
        w = csv.DictWriter(out, fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    jobs = outdir / "transcript_sift_jobs.tsv"
    combined_query = outdir / "sift4g_query.primary_transcripts.fasta"
    subst_dir = outdir / "sift4g_substitutions"
    subst_dir.mkdir(exist_ok=True)
    with open(jobs, "w") as j:
        j.write("transcript\tfasta\tsubst\n")
        for tid, substs in sorted(subst_by_tx.items()):
            fasta = outdir / f"{tid}.fasta"
            subst = outdir / f"{tid}.subst"
            with open(fasta, "w") as fa:
                fa.write(f">{tid}\n{prot_seqs[tid]}\n")
            with open(subst, "w") as su:
                su.write("\n".join(sorted(set(substs))) + "\n")
            with open(subst_dir / f"{tid}.subst", "w") as su:
                su.write("\n".join(sorted(set(substs))) + "\n")
            j.write(f"{tid}\t{fasta}\t{subst}\n")
    with open(combined_query, "w") as fa:
        for tid in sorted(subst_by_tx):
            fa.write(f">{tid}\n{prot_seqs[tid]}\n")

    print(f"coding_records={len(rows)}")
    print(f"sift_substitutions={kept}")
    print(f"transcripts_with_sift_jobs={len(subst_by_tx)}")
    print(f"table={table}")
    print(f"jobs={jobs}")
    print(f"sift4g_query={combined_query}")
    print(f"sift4g_subst_dir={subst_dir}")


if __name__ == "__main__":
    main()
