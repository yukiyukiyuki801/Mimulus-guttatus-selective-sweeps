"""Reuse completed mutation dates; compare each pair with its own actual FSC CI."""
from pathlib import Path
import csv, json, hashlib, statistics, collections, math, fcntl

ROOT = Path(__file__).resolve().parents[1]
B = ROOT.parents[1]

def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))

def table(p, rr):
    with p.open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(rr[0]), delimiter='\t')
        w.writeheader(); w.writerows(rr)

def quantile(a, p):
    a = sorted(a); x = (len(a)-1)*p; i = int(x)
    return a[i] + (a[min(i+1,len(a)-1)]-a[i])*(x-i)

def category(lo, hi, slo, shi):
    return 'pre' if lo > shi else 'post' if hi < slo else 'ambiguous'

def main():
    for d in ['results', 'design']:
        (ROOT/d).mkdir(parents=True, exist_ok=True)
    splits=[]; observations=[]; summaries=[]; sources=[]
    for pair in ['north','coast','south']:
        fsc=B/({'north':'fsc_north_reoptimization_20261109','coast':'fsc_coast_fourfold_N3_20261110','south':'fsc_south_reoptimization_20261110'}[pair])/'results'
        complete=json.loads((fsc/'completion.json').read_text())
        ci=next(r for r in rows(fsc/'bootstrap_conditional_intervals.tsv') if r['parameter']=='TSPLIT')
        draws=[float(r['TSPLIT']) for r in rows(fsc/'bootstrap_joint_estimates.tsv')]
        assert len(draws)==complete['bootstrap_replicates']==100
        lo,hi=float(ci['lower']),float(ci['upper'])
        assert all(math.isfinite(x) and x>0 for x in draws)
        assert math.isclose(quantile(draws,.025),lo,abs_tol=1e-6)
        assert math.isclose(quantile(draws,.975),hi,abs_tol=1e-6)
        split=dict(pair=pair,engine='FSC',model=complete['working_AIC_winner'],point=float(complete['point_split_generations']),lower95=lo,upper95=hi,bootstrap_replicates=100)
        splits.append(split)
        sources += [fsc/n for n in ['completion.json','bootstrap_conditional_intervals.tsv','bootstrap_joint_estimates.tsv']]
        if pair=='north':
            agepath=B/'selection_scans/relate_north_split_CI_ranked_plots_20261109/results/ranked_marker_ages.tsv'
            aa=rows(agepath)
            ww=json.loads((B/'selection_scans/relate_north_fsc_initialNe_sensitivity_20261108/design/windows.json').read_text())
        else:
            parent=B/'selection_scans/relate_coast_south_extension_20261110'/pair
            agepath=parent/'results/candidate_mutation_ages.tsv'
            aa=[]
            for r in rows(agepath):
                if r['date_available']!='True': continue
                aa.append(dict(marker_recipe=r['marker_kind'],target=r['target'],window_class=r['diploshic_class'],task_id=r['task_id'],unique_mutation_id=r['unique_mutation_id'],chrom=r['chrom'],position1=r['position1'],ancestral=r['ancestral_proxy'],derived=r['dated_derived_base'],age_median=r['allele_age_median'],age_lower95=r['allele_age_lower95'],age_upper95=r['allele_age_upper95'],diploshic_score=r['diploshic_winning_score']))
            ww=json.loads((parent/'design/windows.json').read_text())
        sources.append(agepath)
        for r in aa:
            q={k:r[k] for k in ['marker_recipe','target','window_class','task_id','unique_mutation_id','chrom','position1','ancestral','derived','age_median','age_lower95','age_upper95','diploshic_score']}
            a,b,c=map(float,[q['age_lower95'],q['age_median'],q['age_upper95']]);assert 0<=a<=b<=c and all(math.isfinite(x) for x in [a,b,c])
            q.update(pair=pair,split_model=split['model'],split_point=split['point'],split_lower95=lo,split_upper95=hi,interval_assignment=category(a,c,lo,hi),median_point_assignment='pre' if b>split['point'] else 'post' if b<split['point'] else 'equal')
            observations.append(q)
        for recipe in ['maximum_Hudson_FST_sensitivity','native_default_top1_iSAFE']:
            for target in ['anc','der']:
                for cl in ['hard','soft']:
                    for cutoff in [0,.5,.6,.7,.8,.9,.95,.99]:
                        base=[w for w in ww if w['target']==target and w['diploshic_class']==cl and float(w['diploshic_winning_score'])>=cutoff]
                        good=[r for r in observations if r['pair']==pair and r['marker_recipe']==recipe and r['target']==target and r['window_class']==cl and float(r['diploshic_score'])>=cutoff]
                        n=len(good);cc=collections.Counter(r['interval_assignment'] for r in good)
                        assert sum(cc.values())==n and n<=len(base)
                        summaries.append(dict(pair=pair,target=target,window_class=cl,marker_recipe=recipe,winning_score_cutoff=cutoff,window_denominator=len(base),dated=n,missing=len(base)-n,unique_mutations=len({r['unique_mutation_id'] for r in good}),**{k:cc[k] for k in ['pre','post','ambiguous']},**{k+'_percent':100*cc[k]/n if n else '' for k in ['pre','post','ambiguous']},median_age=statistics.median(float(r['age_median']) for r in good) if n else '',split_model=split['model'],split_point=split['point'],split_lower95=lo,split_upper95=hi))
    table(ROOT/'results/split_reference_intervals.tsv',splits)
    table(ROOT/'results/dated_marker_classifications.tsv',observations)
    table(ROOT/'results/prepost_support_summary.tsv',summaries)
    primary=[r for r in summaries if r['winning_score_cutoff']==0 and r['marker_recipe']=='maximum_Hudson_FST_sensitivity']
    table(ROOT/'results/FST_no_threshold_three_pair_summary.tsv',primary)
    # Independent reconstruction checks against the already published pair reports.
    checks=0
    for pair,rel,name in [('north','selection_scans/relate_north_split_CI_ranked_plots_20261109/results','interval_classification_summary.tsv'),('coast','selection_scans/relate_coast_south_extension_20261110/coast/results','prepost_support_summary.tsv')]:
        for old in rows(B/rel/name):
            if old['split_engine']!='FSC':continue
            if pair=='coast' and (old['winning_score_cutoff']!='0' or old['subset']!='all_markers'):continue
            new=next(r for r in summaries if r['pair']==pair and r['marker_recipe']==old['marker_recipe'] and r['target']==old['target'] and r['window_class']==old['window_class'] and r['winning_score_cutoff']==0)
            assert all(new[k]==int(old[k]) for k in ['dated','pre','post','ambiguous']);checks+=1
    provenance=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sources]
    (ROOT/'design/input_hashes.json').write_text(json.dumps(provenance,indent=2)+'\n')
    (ROOT/'results/completion.json').write_text(json.dumps(dict(state='complete',scope='FSC-only interval comparison; no new ages or demographic fits',observations=len(observations),summary_rows=len(summaries),existing_pair_summary_checks=checks,bootstrap_quantile_checks=3,South_moments_and_original_final_report_gate_unchanged=True),indent=2)+'\n')
    lines=['## Three-pair Relate comparison using actual FSC split intervals, 11 November 2026','',
        'Completed mutation-age tables are reused without rerunning Relate. Each pair uses its own selected FSC model and actual 100-bootstrap split interval. Pre: mutation-age lower95 > split upper95; post: age upper95 < split lower95; otherwise ambiguous. These are conditional interval-overlap categories, not joint origin posterior probabilities. No additional diPloSHIC winning-score cutoff in the primary table. Highest-Hudson-FST candidate markers are primary; native group iSAFE and cutoffs 0/.5/.6/.7/.8/.9/.95/.99 are retained separately in the full table. Missing markers and unsuccessful dates stay missing, never ambiguous or neutral.', '',
        '| Pair/group | Type | Dated/targets | Pre % | Post % | Ambiguous % | Median age (generations) |',
        '|---|---|---:|---:|---:|---:|---:|']
    for r in primary:
        lines.append(f'| {r["pair"].title()} {r["target"]} | {r["window_class"]} | {r["dated"]}/{r["window_denominator"]} | {r["pre_percent"]:.1f} | {r["post_percent"]:.1f} | {r["ambiguous_percent"]:.1f} | {r["median_age"]:,.0f} |')
    lines+=['','Descriptive pattern: FST-marker median ages in hard windows are younger than in soft windows in all six groups, with only a small contrast in South derived. North has mostly clear post-split assignments; Coast is predominantly ambiguous. South has 85–89% clear post-split assignments in all four categories, reflecting its older external split reference as well as its age distributions. South derived soft has a slightly higher post-split fraction than hard, so the North/Coast hard-versus-soft ordering of post-split fractions is not universal. Comparisons across pairs are conditional on distinct fitted split references, not solely differences in allele ages.','',
        'FSC split references: '+ '; '.join(f'{r["pair"]} {r["model"]}: {r["point"]:,.0f} ({r["lower95"]:,.0f}–{r["upper95"]:,.0f}) generations' for r in splits)+'.','',
        'South is the fresh SC_N3 optimizer-lineage sensitivity, not the superseded 1.44-million-generation AM fit. Its bootstrap median and upper bound equal its point, optimizer recovery remains weak, and predicted FST misses the held-out interval; this comparison does not resolve those concerns. Relate estimates pooled coalescence histories internally; FSC provides initialization and an external split reference, not an imposed migration/epoch history.', '',
        'These date polarized derived candidate mutations irrespective of focal enrichment. Neither FST nor iSAFE establishes a causal selected allele. Shared mutations/context overlap prevent interpreting observation counts as independent replicates. Relate conditional age-sampler convergence and full genealogy uncertainty remain unestablished. Pre-split mutation origin is not equivalent to selection onset, and post-split origin can still precede a neutral standing phase. Missing-date selection may affect group contrasts. No group significance test is claimed. South moments and its original two-engine final-report gate continue unchanged.','',
        'Outputs: [comparison tables](selection_scans/relate_three_pair_FSC_comparison_20261111/results/FST_no_threshold_three_pair_summary.tsv), [all recipes/support cutoffs](selection_scans/relate_three_pair_FSC_comparison_20261111/results/prepost_support_summary.tsv), and [dated marker assignments](selection_scans/relate_three_pair_FSC_comparison_20261111/results/dated_marker_classifications.tsv). No new figures generated in this table comparison. Existing North/Coast ranked figures remain separate.']
    body='\n'.join(lines)+'\n';(ROOT/'README.md').write_text(body)
    marker='RELATE_THREE_PAIR_FSC_COMPARISON_20261111';section=f'<!-- {marker} -->\n{body}\n<!-- /{marker} -->'
    with (B/'.pairwise_demography_docs.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for name in ['09_hard_soft_sweep_test.md','20_current_chapter_results_summary.md','23_relate_tmrca_sweep_windows.md','AGENTS.md']:
            p=B/name;text=p.read_text();start=f'<!-- {marker} -->';end=f'<!-- /{marker} -->'
            if start in text:
                a=text.index(start);b=text.index(end,a)+len(end);text=text[:a]+section+text[b:]
            else:text+='\n\n'+section+'\n'
            tmp=p.with_name(p.name+'.threepair.tmp');tmp.write_text(text);tmp.replace(p)
    print(body)

if __name__=='__main__':main()
