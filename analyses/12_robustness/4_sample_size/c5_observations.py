#!/usr/bin/env python3
"""C5 step 1: rebuild one group's per-chromosome genotype observations exactly as 
940_diploshic_literature_pipeline.observations() did (same VCF, sample order, mask BED, SNV / >=50% called / polymorphic
rules, duplicate masking). Run with tools/slim_origin_env (cyvcf2)."""
import gzip, json, sys
from pathlib import Path
import numpy as np
from cyvcf2 import VCF
SRC = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_literature_priors_20261030/groups')
BASE = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4')
group, task_id, out = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])
t = json.load(open(SRC / group / 'design/chromosomes.json'))[task_id - 1]
names = json.load(open(SRC / group / 'design/group_profile.json'))['sample_names']
chrom, length = t['chrom'], int(t['chrom_len'])
mask = np.ones(length, bool)
with gzip.open(BASE / f'smcpp_runs/smcpp_six_focal_variant_mask/mask/by_chr/six_focal.{chrom}.snpable_plus_failed_variants.mask.bed.gz', 'rt') as f:
    for line in f:
        c, a, b = line.split()[:3]
        if c == chrom: mask[max(0, int(a)):min(length, int(b))] = False
v = VCF(t['vcf'], samples=names); ix = [v.samples.index(n) for n in names]
pp, gg, seen, dup = [], [], set(), set()
for z in v(chrom):
    p = z.POS - 1
    if p in seen: dup.add(p)
    seen.add(p)
    if len(z.REF) != 1 or len(z.ALT) != 1 or len(z.ALT[0]) != 1: mask[p] = False; continue
    g = np.asarray(z.genotypes, np.int16)[ix, :2].astype(np.int8)
    valid = ((g >= 0) & (g <= 1)).all(1)
    k, n = int(np.where(valid[:, None], g, 0).sum()), 2 * int(valid.sum())
    if valid.mean() < .5 or k == 0 or k == n: mask[p] = False; continue
    pp.append(p); gg.append(g)
v.close()
if dup: mask[np.asarray(list(dup), np.int64)] = False
pp = np.asarray(pp, np.int32); g = np.asarray(gg, np.int8).reshape(-1, len(names), 2)
keep = mask[pp]; pp, g = pp[keep], g[keep]
out.mkdir(parents=True, exist_ok=True)
np.savez_compressed(out / f'{group}.{chrom}.obs.npz', positions=pp, genotypes=g, mask_packed=np.packbits(mask), sample_names=np.asarray(names), length=length)
