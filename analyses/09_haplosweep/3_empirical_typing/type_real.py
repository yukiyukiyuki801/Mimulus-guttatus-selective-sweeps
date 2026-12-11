"""HaploSweep hard/soft typing of REAL data with the Mimulus partial-sweep references.
Inputs (read-only): own-genome native-normalized per-SNP scores (haplosweep_complete_sweeps_20261122/runs/paper_snp_*/SNP_pvalues.tsv.gz)
and the frozen per-group reference SNP library (haplosweep_paper_evaluation_20261122/runs/analyze_*/reference_SNP_scores.tsv.gz;
reference role, independent seeds only; 10,000 neutral/hard/soft each).
SNP level: significant = P(iHSL) < 0.01 (stable tail); votes = author 200-nearest reference points in (|iHSL|, sign-selected RiHS),
using the evaluation's own votes() (same tie rule). Shared 3-fold rule: hard if vote_HARD >= 3 vote_SOFT, soft if the reverse, else ambiguous.
Window level (pre-declared, note 43; not simulation-validated, H10): diPloSHIC 50-kb targets passing the SNP-poor filter (H6 keep_primary).
Detection: WZA (Booker et al. 2023) on per-SNP P(iHSL): z = Phi^-1(1-p), weight = q(1-q) (q = '1' frequency); window Z_W standardized
within 20 SNP-count quantile bins; empirical upper-tail p within bin. Type: vote-sum support = sum vote_HARD/(sum vote_HARD+sum vote_SOFT)
over significant typed SNPs in the window: hard >= 0.75, soft <= 0.25, else ambiguous. Sensitivities: leading (lowest-p) SNP 3-fold call;
count of 3-fold hard vs soft SNPs. Arg: group."""
import sys, json, numpy as np, pandas as pd
from scipy.stats import norm
SS='/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans'; EV=f'{SS}/haplosweep_paper_evaluation_20261122'
sys.path.insert(0, f'{EV}/software'); from analyze import votes
OUT=f'{SS}/haplosweep_empirical_typing_20261126/results'
g=sys.argv[1]
snp_dir={json.load(open(f'{SS}/haplosweep_complete_sweeps_20261122/runs/paper_snp_000{i}/completion.json'))['group']:i for i in range(1,7)}[g]
ana=[d for d in range(1,40) if __import__('os').path.exists(f'{EV}/runs/analyze_{d:04d}/completion.json') and json.load(open(f'{EV}/runs/analyze_{d:04d}/completion.json')).get('cohort')==g]
assert ana, 'reference not complete for '+g
ref=pd.read_csv(f'{EV}/runs/analyze_{ana[-1]:04d}/reference_SNP_scores.tsv.gz',sep='\t')
ref=ref[(ref.role=='reference')&ref.independent.astype(bool)]
E_=pd.read_csv(f'{SS}/haplosweep_complete_sweeps_20261122/runs/paper_snp_000{snp_dir}/SNP_pvalues.tsv.gz',sep='\t',
               usecols=['#locusID','chr','physicalPos',"'1'_freq",'iHSL','abs_iHSL','RiHS_selected','p_iHSL_stable'])
E_=E_.rename(columns={'#locusID':'locus','chr':'chrom','physicalPos':'pos','p_iHSL_stable':'p'})
E_['typing_available']=np.isfinite(E_[['abs_iHSL','RiHS_selected']]).all(1)
sig=E_[(E_.p<0.01)].copy(); sig['case_id']=sig.locus
sig=votes(ref,sig,200)
sig['call3']=np.where(~sig.typing_available,'untypable',np.where(sig.vote_HARD>=3*sig.vote_SOFT,np.where(sig.vote_HARD>0,'hard','ambiguous'),
              np.where(sig.vote_SOFT>=3*sig.vote_HARD,'soft','ambiguous')))
sig.drop(columns='case_id').assign(group=g).to_csv(f'{OUT}/SNPs_significant_{g}.tsv.gz',sep='\t',index=False)
# windows
H6=pd.read_csv(f'{SS}/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv',sep='\t')
W=H6[(H6.group==g)&H6.keep_primary].copy().sort_values(['chrom','start0']).reset_index(drop=True)
E_=E_[np.isfinite(E_.p)].copy(); q=E_["'1'_freq"].clip(0,1); E_['w']=q*(1-q); E_['z']=norm.isf(E_.p.clip(1e-300,1))
rows=[]
for ch,w in W.groupby('chrom'):
    e=E_[E_.chrom==ch].sort_values('pos'); s=sig[sig.chrom==ch]
    pos=e.pos.to_numpy(); lo=np.searchsorted(pos,w.start0.to_numpy(),side='right'); hi=np.searchsorted(pos,w.start0.to_numpy()+50000,side='right')
    z=e.z.to_numpy(); wt=e.w.to_numpy(); sp=s.pos.to_numpy()
    for (idx,r),a,b in zip(w.iterrows(),lo,hi):
        n=b-a; zw=(wt[a:b]*z[a:b]).sum()/np.sqrt((wt[a:b]**2).sum()) if n and (wt[a:b]**2).sum()>0 else np.nan
        t=s[(sp>r.start0)&(sp<=r.start0+50000)]; tt=t[t.typing_available]
        H,S=tt.vote_HARD.sum(),tt.vote_SOFT.sum(); sup=H/(H+S) if H+S>0 else np.nan
        lead=t.loc[t.p.idxmin(),'call3'] if len(t) else 'none'
        rows.append(dict(group=g,chrom=ch,start0=int(r.start0),snps_scored=int(n),Z_W=zw,sig_snps=len(t),sig_typed=len(tt),
                         sig_hard=int((t.call3=='hard').sum()),sig_soft=int((t.call3=='soft').sum()),sig_ambiguous=int((t.call3=='ambiguous').sum()),
                         min_p=t.p.min() if len(t) else np.nan,hard_support=sup,leading_call=lead,
                         diploshic_support=r.prob_hard+r.prob_soft,diploshic_type=('hard' if r.prob_hard>=3*r.prob_soft else 'soft' if r.prob_soft>=3*r.prob_hard else 'ambiguous')))
R=pd.DataFrame(rows)
R['nbin']=pd.qcut(R.snps_scored.rank(method='first'),20,labels=False)
R['WZA_p']=R.groupby('nbin').Z_W.transform(lambda v:(1+v.rank(ascending=False,method='max')-1)/v.notna().sum())
R['type_votesum']=np.where(R.hard_support>=.75,'hard',np.where(R.hard_support<=.25,'soft',np.where(R.hard_support.notna(),'ambiguous','no_typed_SNP')))
R['type_count']=np.where((R.sig_hard>0)&(R.sig_hard>=3*R.sig_soft),'hard',np.where((R.sig_soft>0)&(R.sig_soft>=3*R.sig_hard),'soft',np.where(R.sig_hard+R.sig_soft>0,'ambiguous','no_typed_SNP')))
R.to_csv(f'{OUT}/windows_{g}.tsv',sep='\t',index=False)
print(g,'SNPs',len(E_),'significant',len(sig),sig.call3.value_counts().to_dict(),'windows',len(R))
