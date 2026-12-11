"""Bind published controls and current Mimulus baselines before evaluation."""
from pathlib import Path
import json,hashlib,math,shutil,sys,time
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H

def main():
    if (H.ROOT/'design/source_hashes.json').exists():H.verify();return
    cohorts=[]
    for pop,n in [('CHB',206),('CEU',198),('YRI',216)]:
        for sample in [n,50]:
            cohorts.append(dict(name=f'paper_Gravel_{pop}_n{sample}',kind='paper_human',population=pop,
                n=sample,L=2000000,radius=400,extension=1000000,Nref=10000.,mu=2.5e-8,r=1.25e-8,
                reference=100000 if sample==n else 10000,heldout=1000,
                selection_alpha_uniform=[50.,1000.],onset_uniform=[0.,2000.],
                hard_f0_uniform=[0.,.001],soft_f0_uniform=[.01,.2]))
    for n in [50,100,1000]:
        cohorts.append(dict(name=f'paper_equilibrium_n{n}',kind='paper_equilibrium',n=n,L=2000000,
            radius=400,extension=1000000,Nref=10000.,mu=2.5e-8,r=1.25e-8,reference=10000,heldout=1000,
            selection_alpha_uniform=[50.,1000.],onset_uniform=[0.,2000.],hard_f0_uniform=[0.,.001],soft_f0_uniform=[.01,.2]))
    sources=[]
    parent=H.B/'selection_scans/haplosweep_complete_sweeps_20261122'
    groups=H.read(parent/'design/contract.json')['groups']
    for g in groups:
        p=H.B/'selection_scans/h12_discoal_fixed500_1000snp_20261121/inputs/configs'/(g+'.json')
        cfg=H.read(p)['contract'];h=cfg['background']['history'];sources.append(p)
        cohorts.append(dict(name=g,kind='mimulus_baseline',n=cfg['sample_diploids']*2,L=550000,radius=200,
            extension=250000,Nref=h['reference_diploid_Ne'],history=h,reference=10000,heldout=1000,
            mu_uniform=cfg['mutation_rate_uniform'],r_exponential_scale=4e-8,r_upper=8e-8,
            s_log_uniform=cfg['s_log_uniform'],onset_uniform=[0.,2000.],
            soft_f0_uniform=cfg['standing_f0_uniform']['band05'],
            hard_f0='one_copy_in_focal_population_at_onset',observation='ideal_true_phase_initial_validation',
            limitation='Original panmictic moments baseline; no local structure/selfing; not an observed-data adequacy claim'))
    H.write(H.ROOT/'design/cohorts.json',cohorts)
    batches=[];probes=[]
    for cohort in cohorts:
        for truth in ['NEUTRAL','HARD','SOFT']:
            probes.append(dict(id=len(probes)+1,cohort=cohort['name'],truth=truth,role='fixture',first=0,count=2))
            for role in ['reference','heldout']:
                for first in range(0,cohort[role],500):
                    batches.append(dict(id=len(batches)+1,cohort=cohort['name'],truth=truth,role=role,
                                        first=first,count=min(500,cohort[role]-first)))
    H.write(H.ROOT/'design/cases.json',batches);H.write(H.ROOT/'design/probes.json',probes)
    H.write(H.ROOT/'design/contract.json',dict(
        purpose='Reconstruct published SNP evaluations and independently test Mimulus usability before new empirical typing',
        publication='https://doi.org/10.1093/molbev/msae192',
        scope='Known-selected-SNP detection/power; neutral/hard/soft confusion, significant-signal confusion, ROC, parameter strata and independent test intervals',
        source_reconstruction_limits=['Author simulation/classifier scripts not released in pinned repository',
          'Human selection initially shared among active demes with additive fitness; exact author deme initialization not stated',
          'Reference-neutral frequency normalization for simulated SNP scores is explicit; paper does not publish its simulation-normalization driver',
          'Euclidean nearest200 with modal vote and deterministic ties; classifier distance/tie code not released',
          'Neutral reference SNP is nearest eligible polymorphic marker to center, without score-based selection'],
        new_simulator='Unmodified msms3.2rc-b163.jar; selected-SNP Smark with all nonzero origin characters recoded to derived1',
        allele_filters=dict(sample_frequency=[.05,.95],hard_founder_count=1,soft_min_founders=2),
        retries='Biological partial-frequency/founder conditioning uses independent recorded prior draws; no hidden SFC. Resource retries preserve same attempt/seed.',
        fast_prescreen='NC forward pass skips only endpoint exactly0 or1; same seed reruns full replicate; no near-endpoint frequency prescreen',
        normalization='Reference-neutral pooled SNP frequency moments, bin .01, sampleSD; frozen for reference and heldout; native-math parity',
        typing='200 nearest reference SNPs in abs_iHSL and sign-selected RiHS; largest class count; exact ties explicit',
        tests='P_iHSL two-sided<.01 and P_RiHSL upper<.01 separately; paper power also Z>2.3263 and RiHSL>9.2103 with Zpositive',
        exclusions='Unscorable retained in all-attempt recovery; conditional matrix reports exact retained denominators',
        test_independence='Unique new seeds; whole-replicate reference/heldout roles; test does not set normalization or rule',
        primary_human_reference_per_truth=100000,reduced_n_and_mimulus_reference_per_truth=10000,
        heldout_per_truth_cohort=1000,
        no_new_empirical_classification_until_validation=True,
        no_empirical_ratio_tuning=True,no_array_concurrency_cap=True,public_and_priority_authorized=True,
        existing_analyses_and_stops_preserved=True))
    H.write(H.ROOT/'design/Gravel_model.json',dict(
        Nref=10000,N_A=7310,N_AF=14474,N_B=1861,N_EU0=1032,N_AS0=554,
        T_AF_generations=5920,T_OOA_generations=2040,T_EU_AS_generations=920,
        growth_EU=.0038,growth_AS=.0048,m_AF_B=.00015,m_AF_EU=.000025,m_AF_AS=.0000078,m_EU_AS=.0000311,
        citation='https://doi.org/10.1073/pnas.1019276108',
        primary_implementation_crosscheck='https://github.com/popsim-consortium/stdpopsim/blob/main/stdpopsim/catalog/HomSap/demographic_models.py AmericanAdmixture_4B18 ancestral three-population component only',
        no_American_admixture_included=True))
    H.write(H.ROOT/'design/tools.json',dict(msms=str(H.B/'tools/msms_population_genetics/msms3.2rc-b163.jar'),
        haplosweep=str(parent/'bin/HaploSweep_native'),java='java'))
    sources += [H.B/'tools/msms_population_genetics/msms3.2rc-b163.jar',parent/'bin/HaploSweep_native',
        parent/'author/iHS_soft.c',parent/'author/myfunc.c',parent/'design/paper_audit/paper_fulltext.xml',
        parent/'design/paper_audit/official_human_models.py']
    sources+=list((H.ROOT/'software').glob('*.py'))+list((H.ROOT/'design').glob('*.json'))
    H.write(H.ROOT/'design/source_hashes.json',{str(p.resolve()):H.digest(p) for p in sources})
    H.write(H.ROOT/'results/preparation.json',dict(state='prepared',cohorts=len(cohorts),probes=len(probes),
        batches=len(batches),planned_accepted_histories=sum(x['count'] for x in batches),time=time.time()))
    print(H.read(H.ROOT/'results/preparation.json'))

if __name__=='__main__':main()
