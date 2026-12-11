from pathlib import Path
import json,numpy as np
R=Path(__file__).resolve().parent.parent
K=json.loads((R/'design/window_SNP_counts.json').read_text())
def window_stats(pos, D, H, k):
    """pos: sorted positions of within-group segregating SNPs; D: sites x individuals dosage (int8);
    H: sites x haplotypes (int8) or None. Returns list of dicts, one per window."""
    out = []
    n = D.shape[1]
    step = max(1, k // 8)
    for a in range(0, len(pos) - k + 1, step):
        M = np.ascontiguousarray(D[a:a + k].T, dtype=np.int8)
        _, c = np.unique(M.view(np.dtype((np.void, M.shape[1]))), return_counts=True)
        assert c.sum() == n
        p = np.sort(c / n)[::-1]
        G1 = float((p ** 2).sum())
        p1 = p[0]
        p2 = p[1] if len(p) > 1 else 0.0
        p3 = p[2] if len(p) > 2 else 0.0
        r = dict(start=int(pos[a]), end=int(pos[a + k - 1]), G1=G1, G12=float((p1 + p2) ** 2 + (p[2:] ** 2).sum()), G123=float((p1 + p2 + p3) ** 2 + (p[3:] ** 2).sum()), G2G1=float((G1 - p1 ** 2) / G1), n_MLG=int(len(p)), pair_identity=float((c * (c - 1)).sum() / (n * (n - 1))))
        if H is not None:
            X = np.ascontiguousarray(H[a:a + k].T, dtype=np.int8)
            _, ch = np.unique(X.view(np.dtype((np.void, X.shape[1]))), return_counts=True)
            q = np.sort(ch / ch.sum())[::-1]
            H1 = float((q ** 2).sum())
            r.update(H12=float((q[0] + (q[1] if len(q) > 1 else 0)) ** 2 + (q[2:] ** 2).sum()), H2H1=float((H1 - q[0] ** 2) / H1))
        out.append(r)
    return out
ns={'window_stats':window_stats}
def metric(pos, gt, mask, seed, g):
    ok = (pos >= 0) & (pos < 550000)
    pos, gt = (pos[ok], gt[ok])
    ok = mask[pos] & ~(gt < 0).any(axis=(1, 2))
    pos, gt = (pos[ok], gt[ok])
    dos = gt.sum(2)
    n = dos.shape[1]
    p = dos.sum(1) / (2 * n)
    seg = (p > 0) & (p < 1)
    he = 2 * p * (1 - p) * 2 * n / (2 * n - 1)
    ho = (dos == 1).mean(1)
    out = dict(pi=he.sum() / mask.sum(), heterozygosity=ho.sum() / mask.sum(), Fis=1 - ho.sum() / he.sum() if he.sum() else np.nan)
    ws = ns['window_stats'](pos[seg], dos[seg].astype(np.int8), None, K[g])
    for name in ['G12', 'pair_identity']:
        out[name] = float(np.mean([v[name] for v in ws])) if ws else np.nan
    pp = pos[seg]
    dd = dos[seg].astype(float)
    rng = np.random.default_rng(seed)
    if len(pp) > 1:
        ii = rng.integers(0, len(pp), 10000)
        jj = np.searchsorted(pp, pp[ii] + rng.integers(1, 20001, len(ii)))
        ok = jj < len(pp)
        ii, jj = (ii[ok], jj[ok])
        dist = pp[jj] - pp[ii]
        a = dd[ii]
        b = dd[jj]
        a -= a.mean(1)[:, None]
        b -= b.mean(1)[:, None]
        den = (a * a).sum(1) * (b * b).sum(1)
        r2 = np.divide((a * b).sum(1) ** 2, den, out=np.full(len(den), np.nan), where=den > 0)
        for lo, hi in [(0, 5000), (5000, 20000)]:
            out[f'LD_{lo}_{hi}'] = float(np.nanmean(r2[(dist > lo) & (dist <= hi)]))
    out['n_windows']=len(ws)
    return out

def full_metrics(pos,gt,mask,seed,cfg):
 out=metric(pos,gt,mask,seed,cfg['group']);ok=(pos>=0)&(pos<550000);pos,gt=pos[ok],gt[ok];gt=gt[mask[pos]&~(gt<0).any(axis=(1,2))];D=gt.sum(2);n=D.shape[1];p=D.sum(1)/(2*n);seg=(p>0)&(p<1);out['rare_fraction']=float(np.mean(np.minimum(p[seg],1-p[seg])<=.1)) if seg.any() else np.nan
 vals=[]
 for i,a in enumerate(cfg['sampling']):
  aa=D[:,a['sample_indices']];pa=aa.mean(1)/2;na=2*aa.shape[1]
  for b in cfg['sampling'][i+1:]:
   bb=D[:,b['sample_indices']];pb=bb.mean(1)/2;nb=2*bb.shape[1];den=(pa*(1-pb)+pb*(1-pa)).sum();num=((pa-pb)**2-pa*(1-pa)/(na-1)-pb*(1-pb)/(nb-1)).sum()
   if den>0:vals.append(num/den)
 out['within_Fst']=float(np.mean(vals)) if vals else np.nan
 return out
