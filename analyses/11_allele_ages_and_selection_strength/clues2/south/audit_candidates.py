#!/usr/bin/env python3
"""Audit existing target-specific iSAFE candidates before any CLUES2 fitting."""
from pathlib import Path
import collections,csv,hashlib,json,math,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1];B=ROOT.parents[1]
SOURCE=B/'selection_scans/relate_coast_south_extension_20261110/south'
def read(p):return json.loads(Path(p).read_text())
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def table(p,rr):
    fields=list(dict.fromkeys(k for r in rr for k in r))
    with Path(p).open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rr)
def mismatch(g):
    n=g.shape[1]
    if n<2 or not len(g):return None
    c=g.sum(1,dtype=np.int64)
    return float(2*np.sum(c*(n-c))/(n*(n-1)*len(g)))
def homozygosity(g):
    if g.shape[1]==0:return None
    _,n=np.unique(np.packbits(g.T,axis=1),axis=0,return_counts=True)
    return float(np.sum((n/n.sum())**2))

def main():
    for x in ['design','software','results','logs','runs','jobs','inputs']:(ROOT/x).mkdir(exist_ok=True)
    windows=read(SOURCE/'design/windows.json');grouped=collections.defaultdict(list);allrows=[];window_rows=[];selected=[];alternatives=[]
    for w in windows:grouped[w['chrom']].append(w)
    for chrom,ww in sorted(grouped.items()):
        inp=SOURCE/'inputs'/chrom
        with np.load(inp/'original.npz') as z:
            pos=z['positions'];gt=z['genotypes'];flip=z['flip'];ref=z['REF'];alt=z['ALT']
        blocks={};bywindow={}
        def block(k):
            if k not in blocks:
                f=inp/f'block_{k:03d}.npz'
                if f.exists():
                    with np.load(f) as z:blocks[k]={x:z[x] for x in ['positions','haplotypes']}
                else:blocks[k]=None
            return blocks[k]
        for w in ww:
            f=SOURCE/'markers'/f"window_{w['task_id']:05d}/completion.json"
            z=read(f);rr=[]
            for rank,candidate in enumerate(z.get('top20',[]),1):
                p=int(candidate['position1'])-1;j=int(np.searchsorted(pos,p));assert pos[j]==p
                raw=gt[j];valid=(raw>=0).all(1);dose=raw.sum(1)
                if flip[j]:dose=2-dose
                va=valid[:23];vd=valid[23:];na=int(va.sum());nd=int(vd.sum())
                fa=float(dose[:23][va].mean()/2) if na else None
                fd=float(dose[23:][vd].mean()/2) if nd else None
                a,b=(0,23) if w['target']=='anc' else (23,45)
                ft,fo=(fa,fd) if w['target']=='anc' else (fd,fa)
                d=block(p//1000000);k=int(np.searchsorted(d['positions'],p));assert d['positions'][k]==p
                h=d['haplotypes'][k,2*a:2*b].reshape(-1,2);called=valid[a:b]
                assert np.array_equal(h.sum(1)[called],dose[a:b][called])
                rate_a=na/23;rate_d=nd/22;score=float(candidate['isafe_score']);reasons=[]
                if not math.isfinite(score) or score<=0:reasons.append('nonpositive_or_nonfinite_iSAFE')
                if rate_a<.9 or rate_d<.9:reasons.append('called_fraction_below_90percent')
                if ft is None or ft<.5:reasons.append('target_derived_frequency_below_50percent')
                if ft is None or fo is None or ft-fo<.2-1e-12:reasons.append('target_enrichment_below_20percentage_points')
                q=dict(w,position1=p+1,isafe_rank=rank,isafe_score=score,
                    iSAFE_input_frequency=float(candidate['iSAFE_input_frequency']),
                    ancestral_proxy=str(alt[j] if flip[j] else ref[j]),
                    dated_derived_base=str(ref[j] if flip[j] else alt[j]),REF=str(ref[j]),ALT=str(alt[j]),
                    n_called_anc=na,n_called_der=nd,called_fraction_anc=rate_a,called_fraction_der=rate_d,
                    observed_derived_frequency_anc=fa,observed_derived_frequency_der=fd,
                    target_frequency=ft,paired_frequency=fo,enrichment=ft-fo if ft is not None and fo is not None else None,
                    phase_frequency=float(h.mean()),called_individual_indices=np.flatnonzero(called).tolist(),
                    called_original_haplotype_indices=np.flatnonzero(np.repeat(called,2)).tolist(),
                    derived_called_haplotypes=h[called].reshape(-1).astype(int).tolist(),
                    called_genotypes_preserved=True,adaptive_donor_used=z['counts'].get('adaptive_donor_used',False),
                    donor_haplotypes_added=z['counts'].get('donor_haplotypes_added',0),
                    QC_pass=not reasons,QC_reasons=';'.join(reasons),focal_fixed=ft==1,
                    locus_is_not_known_causal=True)
                rr.append(q);allrows.append(q)
            good=[q for q in rr if q['QC_pass']]
            report=dict(w,n_iSAFE_candidates=len(rr),n_QC_candidates=len(good),
                        selection_rule='Highest native iSAFE rank among candidates passing predefined observed-genotype/enrichment filters')
            if not good:
                report.update(status='no_eligible_candidate',reason='No candidate in retained native top20 passed predefined QC; no frequency/FST fallback')
            else:
                q=dict(good[0]);q['marker_id']=len(selected)+1
                q['exact_score_ties']=sum(abs(v['isafe_score']-q['isafe_score'])<1e-12 for v in good)
                # Haplotype diagnostics are descriptive, never a hard-sweep-like gate.
                contexts=[]
                for k in range(w['context_start0']//1000000,(w['context_end0']-1)//1000000+1):
                    z=block(k)
                    if z is not None:
                        keep=(z['positions']>=w['context_start0'])&(z['positions']<w['context_end0'])
                        contexts.append((z['positions'][keep],z['haplotypes'][keep]))
                cp=np.concatenate([x[0] for x in contexts]);cg=np.concatenate([x[1] for x in contexts])
                a,b=(0,23) if w['target']=='anc' else (23,45)
                ids=np.array(q['called_original_haplotype_indices'],int)
                cg=cg[:,2*a:2*b][:,ids].astype(np.int64)
                k=int(np.searchsorted(cp,q['position1']-1));assert cp[k]==q['position1']-1
                carriers=cg[k].astype(bool);assert carriers.mean()==q['target_frequency']
                central=(cp>=w['start0'])&(cp<w['end0']);cc=cg[central]
                haf=cg.T@cg.sum(1,dtype=np.int64)
                q.update(haplotype_diagnostics_not_selection_gate=True,n_called_haplotypes=len(ids),
                    derived_carriers=int(carriers.sum()),noncarriers=int((~carriers).sum()),
                    mean_HAF_carriers=float(haf[carriers].mean()) if carriers.any() else None,
                    mean_HAF_noncarriers=float(haf[~carriers].mean()) if (~carriers).any() else None,
                    central_SNP_mismatch_carriers=mismatch(cc[:,carriers]),
                    central_SNP_mismatch_noncarriers=mismatch(cc[:,~carriers]),
                    central_H1_carriers=homozygosity(cc[:,carriers]),central_H1_noncarriers=homozygosity(cc[:,~carriers]))
                selected.append(q);bywindow[w['task_id']]=q
                report.update(status='primary_fixed_not_CLUES_estimable' if q['focal_fixed'] else 'primary_segregating',
                    primary_position1=q['position1'],primary_iSAFE_rank=q['isafe_rank'],
                    primary_frequency=q['target_frequency'],primary_enrichment=q['enrichment'],primary_marker_id=q['marker_id'])
                for v in good[:5]:
                    kj=int(np.searchsorted(cp,v['position1']-1));vv=cg[kj].astype(float);u=carriers.astype(float)
                    r2=float(np.corrcoef(u,vv)[0,1]**2) if u.std()>0 and vv.std()>0 else None
                    alternatives.append(dict(task_id=w['task_id'],target=w['target'],primary_marker_id=q['marker_id'],
                        position1=v['position1'],iSAFE_rank=v['isafe_rank'],iSAFE_score=v['isafe_score'],
                        observed_frequency=v['target_frequency'],enrichment=v['enrichment'],haplotype_r2_to_primary=r2))
            window_rows.append(report)
        print(chrom,'audited',len(ww),'windows',flush=True)
    write(ROOT/'design/selected_markers.json',selected)
    table(ROOT/'results/all_iSAFE_candidate_audit.tsv',allrows);table(ROOT/'results/window_candidate_status.tsv',window_rows)
    table(ROOT/'results/selected_marker_audit.tsv',selected);table(ROOT/'results/alternative_candidate_LD.tsv',alternatives)
    fit=[q for q in selected if not q['focal_fixed']]
    summary=dict(state='audit_complete',time=time.time(),source_windows=len(windows),ranked_candidates=len(allrows),
        filters=dict(called_fraction_both_groups=.9,min_target_derived_frequency=.5,min_target_minus_paired_frequency=.2,min_iSAFE_score='strictlypositive',choice='native_iSAFE_rank_before_CLUES'),
        selected_primary_markers=len(selected),fixed_primary_markers=sum(q['focal_fixed'] for q in selected),
        segregating_primary_markers=len(fit),no_eligible_candidate=sum(q['status']=='no_eligible_candidate' for q in window_rows),
        window_status_by_group_class={str(k):dict(v) for k,v in _counts(window_rows).items()},
        do_not_interpret_QC_as_known_causal_or_calibrated_selection_probability=True,
        high_frequency_native_filter='Existing output uses mixed-panelfrequency<0.95;donorprotocolretained;eligibilityrefersonlyretainedtop20,notexhaustivefine-mapping',
        no_ancestral_allele_relabelling=True,full_history_branch_remains_stopped=True)
    write(ROOT/'results/audit_completion.json',summary);print(json.dumps(summary),flush=True)

def _counts(rr):
    result=collections.defaultdict(collections.Counter)
    for q in rr:result[(q['target'],q['diploshic_class'])][q['status']]+=1
    return result
if __name__=='__main__':main()
