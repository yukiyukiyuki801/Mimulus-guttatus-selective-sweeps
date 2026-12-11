#!/usr/bin/env python
"""
Per-chromosome per-site allele counts for every group in designs A and B.

Reads the merged informative-site VCF of the species-level introgression analysis
(read-only). For each group writes: diploid ALT allele count, called-allele count,
and a pseudo-haploid sensitivity (one allele per called individual; a random allele
for heterozygotes; seed fixed per chromosome).
"""
import subprocess, sys, numpy as np, os

SP = "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113"
ROOT = "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/ibd_fst_species_20261204"
chrom = sys.argv[1]
vcf = f"{SP}/dsuite/vcf/{chrom}.vcf.gz"

def read_sets(p):
    d = {}
    for l in open(p):
        s, g = l.rstrip("\n").split("\t")[:2]
        d[s] = g
    return d
A = read_sets(f"{SP}/dsuite/sets/main_SETS.txt")
B = read_sets(f"{SP}/dsuite/sets/six_SETS.txt")
samples = subprocess.run(["bcftools", "query", "-l", vcf], capture_output=True, text=True, check=True).stdout.split()
ns = len(samples)
groups = {}
for i, s in enumerate(samples):
    for d, tag in ((A, "A"), (B, "B")):
        g = d.get(s, "xxx")
        if g in ("xxx", "Outgroup"):
            continue
        if tag == "B" and g in A.values() and g not in ("north_anc", "north_der", "south_anc", "south_der", "coast_anc", "coast_der"):
            continue  # non-guttatus taxa already defined in A (identical membership)
        groups.setdefault(g, []).append(i)
# check non-guttatus membership identical between A and B
for g in set(B.values()) - {"xxx", "Outgroup", "north_anc", "north_der", "south_anc", "south_der", "coast_anc", "coast_der"}:
    assert sorted(s for s in A if A[s] == g) == sorted(s for s in B if B[s] == g), g
gnames = sorted(groups)
gidx = [np.array(groups[g]) for g in gnames]

rng = np.random.default_rng(20261204 + int(chrom.split("_")[1]))
proc = subprocess.Popen(["bcftools", "query", "-f", "%POS\t[%GT]\n", vcf], stdout=subprocess.PIPE, bufsize=1 << 24)
pos_l, ac_l, an_l, hac_l, han_l = [], [], [], [], []
buf = []
def flush(buf):
    n = len(buf)
    pos = np.empty(n, np.int64)
    gtb = bytearray()
    for k, line in enumerate(buf):
        p, g = line.split(b"\t", 1)
        pos[k] = int(p)
        g = g.rstrip(b"\n")
        if len(g) != 3 * ns:
            raise SystemExit(f"unexpected GT width at {chrom}:{p.decode()}")
        gtb += g
    a = np.frombuffer(bytes(gtb), np.uint8).reshape(n, ns, 3)
    a1, a2 = a[:, :, 0], a[:, :, 2]
    ok = ((a1 == 48) | (a1 == 49)) & ((a2 == 48) | (a2 == 49))
    miss = (a1 == 46) & (a2 == 46)
    if not np.all(ok | miss):
        raise SystemExit("non-biallelic or haploid genotype found")
    alt = np.where(ok, (a1 == 49).astype(np.int8) + (a2 == 49).astype(np.int8), 0)
    het = alt == 1
    pick = rng.integers(0, 2, size=alt.shape).astype(np.int8)
    halt = np.where(het, pick, alt // 2)
    AC = np.stack([alt[:, ix].sum(1) for ix in gidx], 1).astype(np.uint16)
    AN = np.stack([2 * ok[:, ix].sum(1) for ix in gidx], 1).astype(np.uint16)
    HAC = np.stack([(halt[:, ix] * ok[:, ix]).sum(1) for ix in gidx], 1).astype(np.uint16)
    HAN = (AN // 2).astype(np.uint16)
    pos_l.append(pos); ac_l.append(AC); an_l.append(AN); hac_l.append(HAC); han_l.append(HAN)
for line in proc.stdout:
    buf.append(line)
    if len(buf) == 50000:
        flush(buf); buf = []
if buf:
    flush(buf)
assert proc.wait() == 0
out = f"{ROOT}/work/counts/{chrom}.npz"
os.makedirs(os.path.dirname(out), exist_ok=True)
np.savez_compressed(out, groups=np.array(gnames), pos=np.concatenate(pos_l), AC=np.concatenate(ac_l),
                    AN=np.concatenate(an_l), HAC=np.concatenate(hac_l), HAN=np.concatenate(han_l),
                    nind=np.array([len(ix) for ix in gidx]))
print(chrom, "sites", sum(len(p) for p in pos_l), "groups", dict(zip(gnames, [len(ix) for ix in gidx])))
