"""the six one-population moments Ne(t) histories used to simulate diPloSHIC training data (discoal),
read from each active group's production/design/background.json (Coast ancestral from the replacement refit root, per
diploshic_active_group_results_20261110.json). Writes figures/diploshic_training_demographies_six_groups.tsv (all epochs)."""
import json, csv
from pathlib import Path
A = json.load(open('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_active_group_results_20261110.json'))['groups']
out = Path('/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_single_cnn_s001_20261101/figures/diploshic_training_demographies_six_groups.tsv')
with open(out, 'w') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(['group', 'epoch', 'start_generations_ago', 'diploid_Ne'])
    for g, v in A.items():
        b = json.load(open(Path(v['root']) / 'design/background.json'))['history']['backward_epochs']
        for i, e in enumerate(b): w.writerow([g, i, e['age_generations'], e['Ne']])
print(open(out).read())
