#!/usr/bin/env python3
"""Dsuite SETS files: main taxa (Porch = Outgroup, lab batch-control copies = xxx) and
batch control (ctlHut/ctlLab = the same 71 guttatus called by each pipeline, species as P3, other guttatus = xxx)."""
import pandas as pd
R = '/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
T = pd.read_csv(f'{R}/design/samples.tsv', sep='\t')
allsamp = pd.concat([pd.read_csv(f'{R}/design/{d}.samples.txt', header=None)[0] for d in ('hutchinson', 'lab')]).unique()
main = T[~T.taxon.isin(['ctlHut', 'ctlLab'])].drop_duplicates('sample').set_index('sample').taxon.replace({'Porch': 'Outgroup'})
m = pd.Series('xxx', index=allsamp); m.update(main); m.to_csv(f'{R}/dsuite/sets/main_SETS.txt', sep='\t', header=False)
ctl = T[T.taxon.isin(['ctlHut', 'ctlLab'])].set_index('sample').taxon
sp = main[~main.isin(['gutN', 'gutS', 'gutC'])]
c = pd.Series('xxx', index=allsamp); c.update(sp); c.update(ctl); c.to_csv(f'{R}/dsuite/sets/batchcontrol_SETS.txt', sep='\t', header=False)
print(m.value_counts().to_dict())
