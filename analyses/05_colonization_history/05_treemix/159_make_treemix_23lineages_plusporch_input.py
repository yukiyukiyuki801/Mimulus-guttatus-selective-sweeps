#!/usr/bin/env python3
import argparse
import csv
import gzip
from collections import Counter, defaultdict


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_gt(gt_field):
    gt = gt_field.split(":", 1)[0]
    if gt in {".", "./.", ".|."}:
        return None
    alleles = gt.replace("|", "/").split("/")
    parsed = []
    for allele in alleles:
        if allele == ".":
            return None
        try:
            parsed.append(int(allele))
        except ValueError:
            return None
    return parsed


def clean_pop_name(name):
    return name.replace("-", "_").replace(".", "_").replace(" ", "_")


def read_popmap(annotation, vcf_samples, out_popmap):
    vcf_sample_set = set(vcf_samples)
    sample_to_pop = {}
    missing_from_vcf = []

    with open(annotation, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"BAM", "lineage_clade"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"Annotation is missing required columns: {', '.join(sorted(missing))}")
        for row in reader:
            sample = row["BAM"]
            lineage = row["lineage_clade"]
            if not sample or not lineage or lineage in {"NA", "unassigned"}:
                continue
            if sample in vcf_sample_set:
                sample_to_pop[sample] = clean_pop_name(lineage)
            else:
                missing_from_vcf.append(sample)

    if "Porch" not in vcf_sample_set:
        raise SystemExit("VCF does not contain the required root sample named Porch")
    sample_to_pop["Porch"] = "Porch"

    with open(out_popmap, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", "treemix_pop"])
        for sample in vcf_samples:
            if sample in sample_to_pop:
                writer.writerow([sample, sample_to_pop[sample]])

    return sample_to_pop, missing_from_vcf


def read_vcf_samples(vcf):
    with open_text(vcf) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
    raise SystemExit("No #CHROM header found in VCF")


def main():
    parser = argparse.ArgumentParser(
        description="Convert plus-porch VCF to TreeMix allele-count input for 23 Herodotools lineages rooted with Porch."
    )
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--popmap", required=True)
    parser.add_argument("--sample-summary", required=True)
    parser.add_argument("--site-summary", required=True)
    parser.add_argument(
        "--require-all-pops-called",
        action="store_true",
        help="Drop SNPs if any TreeMix population has zero called chromosomes at that site.",
    )
    args = parser.parse_args()

    vcf_samples = read_vcf_samples(args.vcf)
    sample_to_pop, missing_from_vcf = read_popmap(args.annotation, vcf_samples, args.popmap)

    pops = sorted({pop for pop in sample_to_pop.values() if pop != "Porch"}) + ["Porch"]
    sample_indices = [(idx, sample, sample_to_pop[sample]) for idx, sample in enumerate(vcf_samples) if sample in sample_to_pop]
    pop_counts = Counter(pop for _, _, pop in sample_indices)

    with open(args.sample_summary, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["treemix_pop", "n_samples"])
        for pop in pops:
            writer.writerow([pop, pop_counts[pop]])
        writer.writerow(["annotation_samples_missing_from_vcf", len(missing_from_vcf)])

    n_records = 0
    n_biallelic = 0
    n_written = 0
    n_skipped_missing_pop = 0
    n_skipped_non_snp_or_multiallelic = 0

    with open_text(args.vcf) as in_handle, gzip.open(args.out, "wt") as out_handle:
        out_handle.write(" ".join(pops) + "\n")
        for line in in_handle:
            if line.startswith("#"):
                continue
            n_records += 1
            fields = line.rstrip("\n").split("\t")
            ref = fields[3]
            alts = fields[4].split(",")
            if len(ref) != 1 or len(alts) != 1 or len(alts[0]) != 1:
                n_skipped_non_snp_or_multiallelic += 1
                continue
            n_biallelic += 1

            counts = {pop: [0, 0] for pop in pops}
            genotypes = fields[9:]
            for idx, _sample, pop in sample_indices:
                gt = parse_gt(genotypes[idx])
                if gt is None:
                    continue
                for allele in gt:
                    if allele == 0:
                        counts[pop][0] += 1
                    elif allele == 1:
                        counts[pop][1] += 1

            if args.require_all_pops_called and any(sum(counts[pop]) == 0 for pop in pops):
                n_skipped_missing_pop += 1
                continue

            out_handle.write(" ".join(f"{counts[pop][0]},{counts[pop][1]}" for pop in pops) + "\n")
            n_written += 1

    with open(args.site_summary, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerow(["vcf_records_seen", n_records])
        writer.writerow(["biallelic_snp_records", n_biallelic])
        writer.writerow(["treemix_rows_written", n_written])
        writer.writerow(["skipped_non_snp_or_multiallelic", n_skipped_non_snp_or_multiallelic])
        writer.writerow(["skipped_missing_any_population", n_skipped_missing_pop])
        writer.writerow(["require_all_pops_called", str(args.require_all_pops_called)])
        writer.writerow(["n_treemix_populations", len(pops)])
        writer.writerow(["n_samples_in_popmap", len(sample_indices)])


if __name__ == "__main__":
    main()
