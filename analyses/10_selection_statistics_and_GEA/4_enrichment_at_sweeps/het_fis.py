"""Per-window observed heterozygosity and Fis per group (5 Dec 2026).
Input: original called genotypes of the matched pair-only Relate inputs (relate_*/inputs/<chrom>/original.npz; no imputed calls;
missing = -1; callable_packed = per-base callable mask). Per site and group: n = called diploids, Ho_site = het / n,
He_site = 2p(1-p) * 2n/(2n-1). Window (25 kb, same grid as the pixy windows): Ho_per_bp = sum Ho_site / callable bp;
Fis = 1 - sum Ho_site / sum He_site over sites segregating in the group with n >= 50% of the group."""
import json,numpy as np,csv,sys
from pathlib import Path
B=Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans')
PAIRS={'north':B/'relate_north_current_windows_20261107','coast':B/'relate_coast_south_extension_20261110/coast','south':B/'relate_coast_south_extension_20261110/south'}
GN={'north':('north_anc_node672','north_der_node968'),'coast':('coast_anc_node997','coast_der_node1057'),'south':('south_anc_node1145_noSCH','south_der_node1194')}
out=[]
for pair,root in PAIRS.items():
    cfg=json.loads((root/'design/contract.json').read_text());na=len(cfg['groups']['anc'])
    for c in range(1,15):
        p=root/'inputs'/f'Chr_{c:02d}';z=np.load(p/'original.npz');meta=json.loads((p/'completion.json').read_text())
        assert meta['names']==cfg['groups']['anc']+cfg['groups']['der']
        pos=z['positions'].astype(np.int64);gt=z['genotypes'];call=np.unpackbits(z['callable_packed'])
        nwin=(len(call)+24999)//25000;cb=np.add.reduceat(call[:nwin*25000].astype(np.int64) if len(call)>=nwin*25000 else np.pad(call,(0,nwin*25000-len(call))).astype(np.int64),np.arange(0,nwin*25000,25000))
        for gi,(a,b) in enumerate(((0,na),(na,gt.shape[1]))):
            g=gt[:,a:b,:];ok=(g>=0).all(2);n=ok.sum(1);het=((g[:,:,0]!=g[:,:,1])&ok).sum(1);alt=np.where(ok[:,:,None],g,0).sum((1,2))
            with np.errstate(divide='ignore',invalid='ignore'):
                p_=alt/(2*n);ho=het/n;he=2*p_*(1-p_)*2*n/(2*n-1)
            use=(n>=0.5*(b-a))&(he>0);w=pos//25000
            hos=np.bincount(w[use],ho[use],minlength=nwin);hes=np.bincount(w[use],he[use],minlength=nwin);ns=np.bincount(w[use],minlength=nwin)
            for i in range(nwin):
                out.append(dict(group=GN[pair][gi],chrom=f'Chr_{c:02d}',start0=i*25000,end0=(i+1)*25000,callable_bp=int(cb[i]),seg_sites=int(ns[i]),
                    Ho_per_bp=hos[i]/cb[i] if cb[i] else '',He_per_bp=hes[i]/cb[i] if cb[i] else '',Fis=1-hos[i]/hes[i] if hes[i]>0 else ''))
        print(pair,c,flush=True)
with open(B/'sweep_window_stat_enrichment_20261205/results/het_fis_25kb.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
