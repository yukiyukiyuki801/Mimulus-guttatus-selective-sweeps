"""Document the authorized South optimizer-lineage-exclusion sensitivity."""
from pathlib import Path
import fcntl,json,re
R=Path(__file__).resolve().parents[1];B=R.parent
def update(state):
    marker='SOUTH_FSC_REOPTIMIZATION_20261110';start=f'<!-- {marker} -->';end=f'<!-- /{marker} -->'
    body=f'''The user requested omitting the South1,440,807-generation best fit and another optimization/model comparison. Independent root `fsc_south_reoptimization_20261110/` preserves the original run. Original `refine/AM_N3/0003` and its ancestor `start/AM_N3/0032` are excluded from warm starts and primary reuse. Full split support remains1,000–5,000,000generations; independently recovered older estimates remain eligible. This is an optimizer-lineage sensitivity, not evidence that old split estimates are false.

The exact South corrected fourfold input is reused read-only:23ancestral/22derived diploids,20×20folded SFS with explicit invariant exposure,257physical blocks,205fitting/52held out. The native FSC worker/likelihood, four SI/IM/AM/SC N3 models, independently timed size and flow changes, two bidirectional active-migration epochs, mu1.5e-8 and one-year generation time are unchanged. N search support is100–10million diploid; active migration1e-8–1e-3/generation.

Each model receives100new optimizations:9exact eligible finalists,41jointly perturbed eligible finalists and50fresh global starts. All9remaining AM finalists are represented, including646,600and498,621generations. Seeds are new; neither an age bound nor a diversity-selected subset replaces the full search. Then10refinements/model and5independent native scores of5million genealogies/finalist precede model comparison. Report same-SFS composite AIC, held-out likelihood, all4scalar checks, candidate-by-candidate adequacy and optimizer/MC uncertainty. The working new winner receives100conditional block bootstraps,10starts/resample,2refinements and3native rescores/candidate. Intervals remain conditional, not model posterior probabilities.

Workers request30CPUs/4GB/8h initially, nice1000, without an array concurrency cap. Automatic same-case memory/time/preemption recovery and a renewing priority monitor retain completed work and seeds. Unfinished original South bootstraps are superseded; completed old results are retained. The user subsequently requested South moments wait for this new FSC comparison. The old seeded moments branch is stopped with completed fits retained; a fresh moments branch automatically starts after the new point comparison, using all four new FSC model finalists. No classifier, Relate or other-pair inputs are replaced.

Current state: {state}. Full completion requires `results/completion.json`. Biological/input/seed/exclusion and recovery fixtures are retained under design. This reuses the tested North reoptimization workflow and its [FSC methods](https://doi.org/10.1093/bioinformatics/btab468); optimizer-lineage exclusion is explicitly a user-requested sensitivity.'''
    block=f'{start}\n## South FSC fresh optimization sensitivity,10November2026\n\n{body}\n{end}\n'
    with (B/'.pairwise_demography_docs.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for name in ['03_demographic_history_and_colonization.md','22_pairwise_fsc_gene_flow_workflow.md','20_current_chapter_results_summary.md','AGENTS.md']:
            p=B/name;s=p.read_text()
            if start in s:a=s.index(start);z=s.index(end,a)+len(end);s=s[:a]+s[z:]
            p.write_text(block+'\n'+s.lstrip())
    (R/'README.md').write_text('# South FSC reoptimization\n\n'+body+'\n')
