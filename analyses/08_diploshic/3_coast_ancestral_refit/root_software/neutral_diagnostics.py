"""Summarize actual neutral reference diversity without retuning the new history."""
from pathlib import Path
import json,numpy as np

def run(root):
    root=Path(root);rows=[]
    for role in ['train','early_stop','model_selection']:
        rows+=json.loads((root/'libraries'/role/'neutral.json').read_text())
    assert len(rows)==3000 and all(r['state']=='complete' for r in rows)
    result=dict(state='actual_neutral_references_summarized',histories=len(rows),
        demography_reestimated_or_retuned=False,full_structure_fit_claimed=False,
        source='Actual neutral references with the same observation masks and missingness as training')
    for key in ['neutral_pi_per_callable_bp','neutral_heterozygosity_per_callable_bp']:
        values=np.array([r[key] for r in rows]);assert np.isfinite(values).all()
        result[key]=dict(mean=float(values.mean()),median=float(np.median(values)),
            lower=float(np.quantile(values,.025)),upper=float(np.quantile(values,.975)))
    (root/'results/new_neutral_reference_diagnostics.json').write_text(json.dumps(result,indent=2)+'\n')
