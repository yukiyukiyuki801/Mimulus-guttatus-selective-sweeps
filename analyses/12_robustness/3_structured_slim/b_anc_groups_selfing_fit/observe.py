from pathlib import Path
import json,numpy as np,pandas as pd
from phase_adapter import phase
from metrics import full_metrics,window_stats,K
R=Path(__file__).resolve().parent.parent

def phase_stats(pos,gt,mask,out,seed,cfg):
 ok=(pos>=0)&(pos<550000);pos,gt=pos[ok],gt[ok];keep=mask[pos];pos,gt=pos[keep],gt[keep];called=~(gt<0).any(2);ac=np.where(called,gt.sum(2),0).sum(1);an=2*called.sum(1);keep=(ac>0)&(ac<an);pos,gt=pos[keep],gt[keep]
 complete=~(gt<0).any(axis=(1,2));dd=gt[complete].sum(2);pg=pos[complete];sg=(dd.sum(1)>0)&(dd.sum(1)<2*dd.shape[1]);gw=pd.DataFrame(window_stats(pg[sg],dd[sg],None,K[cfg['group']]),columns=['start','end','G1','G12','G123','G2G1','n_MLG','pair_identity']);gw.to_csv(out/'unphased_windows.tsv.gz',sep='\t',index=False)
 if len(pos)<2:
  pd.DataFrame(columns=['start','end','H12','H2H1']).to_csv(out/'haplotype_windows.tsv.gz',sep='\t',index=False)
  return dict(G2G1_mean=float(gw.G2G1.mean()),G2G1_median=float(gw.G2G1.median()),G12_median=float(gw.G12.median()),H12_mean=np.nan,H12_median=np.nan,H12_p95=np.nan,H2H1_mean=np.nan,H2H1_median=np.nan,haplotype_windows=0,unscorable_reason='fewer_than_two_segregating_sites')
 cache=out/'inferred_haplotypes.npz'
 if cache.exists():
  with np.load(cache) as z:hp=z['haplotypes'];pp=z['positions']
 else:
  hp,pp,meta=phase(gt,pos,out,seed);np.savez_compressed(cache,haplotypes=hp,positions=pp);(out/'phase_metadata.json').write_text(json.dumps(meta,indent=2))
 D=hp[:,0::2]+hp[:,1::2];s=(D.sum(1)>0)&(D.sum(1)<2*D.shape[1]);windows=window_stats(pp[s],D[s],hp[s],K[cfg['group']]);T=pd.DataFrame(windows,columns=['start','end','G1','G12','G123','G2G1','n_MLG','pair_identity','H12','H2H1']);T.to_csv(out/'haplotype_windows.tsv.gz',sep='\t',index=False)
 return dict(G2G1_mean=float(gw.G2G1.mean()),G2G1_median=float(gw.G2G1.median()),G12_median=float(gw.G12.median()),H12_mean=float(T.H12.mean()),H12_median=float(T.H12.median()),H12_p95=float(T.H12.quantile(.95)),H2H1_mean=float(T.H2H1.mean()),H2H1_median=float(T.H2H1.median()),haplotype_windows=len(T))

def simulated(c,cfg,out):
 donors=json.loads(Path(cfg['donor_json']).read_text());rng=np.random.default_rng(c['seed']+11);dn=donors[int(rng.integers(len(donors)))]
 with np.load(dn['path']) as z:mask=np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool);eg=z['genotypes']
 with np.load(out/'genotypes_full.npz') as z:pos=z['positions'].astype(int);gt=z['genotypes'].copy()
 gt[(eg[np.arange(len(gt))%len(eg)]<0).any(2)]=-1
 v=dict(G_statistic_version=2,**full_metrics(pos,gt,mask,c['seed'],cfg),**phase_stats(pos,gt,mask,out,c['seed']+701,cfg));(out/'metrics.json').write_text(json.dumps(v,indent=2))

def empirical(rep):
 c=json.loads((R/'design/empirical_cases.json').read_text())[rep];cfg=next(v for v in json.loads((R/'design/configs.json').read_text()).values() if v['group']==c['group']);out=R/'empirical'/c['group']/f'rep_{c["replicate"]:03d}';out.mkdir(parents=True,exist_ok=True)
 if (out/'metrics.json').exists():return
 donors=json.loads(Path(cfg['donor_json']).read_text());rng=np.random.default_rng(c['seed']+11);idx=int(rng.integers(len(donors)));dn=donors[idx]
 with np.load(dn['path']) as z:mask=np.unpackbits(z['callable_mask_packed'])[:550000].astype(bool);pos=z['positions'].astype(int);gt=z['genotypes']
 v=dict(G_statistic_version=2,donor_index=idx,donor=dn,**full_metrics(pos,gt,mask,c['seed'],cfg),**phase_stats(pos,gt,mask,out,c['seed']+701,cfg));(out/'metrics.json').write_text(json.dumps(v,indent=2))
if __name__=='__main__':
 import sys
 empirical(int(sys.argv[1]))
