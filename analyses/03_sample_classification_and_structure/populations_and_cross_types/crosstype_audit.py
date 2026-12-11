"""which samples / populations lack inbreeding (cross-type) information.
Source: ../samples_hutchinson.xlsx, sheet NewSequences, column 'Cross type' (Crossed / G1..G7 selfed generations / Field / F / i4-5 / Inbred / ? / G?).
Sample code = first '_' token of the BAM name (e.g. 001-1, KFC003, BCB2). Missing = '?' or 'G?' in the sheet, an old sequenced line listed only
in OldSequences (no cross-type column), or not found in the sheet. Universe: 662 guttatus (population_sweeps_existing_classifiers_20261114
metadata) and the 131 six-group samples (window_selection_stats_100kb popmap).
Run with python + pandas + openpyxl."""
import pandas as pd
B = '/gpfs/ycga/work/coughlan/ps2327/mimulus'; SS = f'{B}/ch4/selection_scans'; O = f'{SS}/sample_crosstype_audit_20261203/results'
n = pd.read_excel(f'{B}/samples_hutchinson.xlsx', sheet_name='NewSequences'); n['Code'] = n.Code.astype(str).str.strip()
ct = dict(zip(n.Code, n['Cross type'].astype(str).str.strip()))
oldacc = set(pd.read_excel(f'{B}/samples_hutchinson.xlsx', sheet_name='OldSequences').Accession.astype(str).str.strip())
m = pd.read_csv(f'{SS}/population_sweeps_existing_classifiers_20261114/design/sample_metadata_662.tsv', sep='\t')
pm = pd.read_csv(f'{SS}/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv', sep='\t', header=None, names=['BAM', 'group'])
def stat(b):
    c = b.split('_')[0]; v = ct.get(c)
    if v is None: return c, '', 'no cross-type record (old sequenced line)' if c in oldacc else 'not found in sample sheet'
    if v in ('?', 'nan'): return c, v, 'unknown (?)'
    if v == 'G?': return c, v, 'selfed, generation unknown'
    return c, v, 'known'
for d in (m, pm):
    r = d.BAM.map(stat); d['code'] = r.str[0]; d['cross_type'] = r.str[1]; d['status'] = r.str[2]
# User-supplied cross types (3-4 Dec 2026), applied only to samples still missing information, by population code.
# 'MBK' given by the user is taken as MBR (no MBK in the data; MBR is the only close code) - assumption to confirm.
# 'OBR' is the sheet's population name for the OPR samples (OPR105). 'inbred' = selfed, generation unknown.
USER = {'Qug': 'G2', 'REM': 'G2', 'TP': 'G2', 'KYR': 'G2', 'MCB': 'Field', 'KHB': 'Field', 'MBR': 'Field', 'CroninPit': 'Field',
        'Excham': 'Field', 'Onion': 'Field', 'SilverTho': 'Field', 'OPR': 'Inbred'}
m['source'] = 'sample sheet'
miss = (m.status != 'known') & m.PopCode.isin(USER)
m.loc[miss, 'cross_type'] = m.loc[miss, 'PopCode'].map(USER); m.loc[miss, 'status'] = 'known'; m.loc[miss, 'source'] = 'user (Dec 2026)'
# User (4 Dec 2026): all Alaska populations are field-collected; the old lab lines in the six groups are selfed G2+.
# Alaska = Long <= -141, or Long <= -130 and Lat >= 54.6 (includes Unalaska/Aleutians). Applied only to samples still missing information.
ak = (m.status != 'known') & ((m.Long <= -141) | ((m.Long <= -130) & (m.Lat >= 54.6)))
m.loc[ak, 'cross_type'] = 'Field'; m.loc[ak, 'status'] = 'known'; m.loc[ak, 'source'] = 'user (Dec 2026): Alaska = field'
lab = (m.status != 'known') & m.BAM.str.split('_').str[0].isin(['BCB2', 'CCC9', 'HEC2', 'OPB26', 'OSW4', 'SWB', 'SWB35'])
m.loc[lab, 'cross_type'] = 'Selfed G2+ (old lab line)'; m.loc[lab, 'status'] = 'known'; m.loc[lab, 'source'] = 'user (Dec 2026): old lab line'
# User (4 Dec 2026): easy cases - HLS, KLM033, PortEdward001 field-collected (same pattern as Alaska; het 0.062-0.097); IM62 = inbred reference line.
EASY = {'HLS001': 'Field', 'HLS006': 'Field', 'HLS007': 'Field', 'HLS008': 'Field', 'HLS015': 'Field', 'HLS021': 'Field',
        'KLM033': 'Field', 'PortEdward001': 'Field', 'IM62': 'Inbred (reference line)'}
ez = (m.status != 'known') & m.BAM.str.split('_').str[0].isin(EASY)
m.loc[ez, 'cross_type'] = m.loc[ez, 'BAM'].str.split('_').str[0].map(EASY); m.loc[ez, 'status'] = 'known'; m.loc[ez, 'source'] = 'user (Dec 2026): easy case'
pm = pm.drop(columns=['cross_type', 'status']).merge(m[['BAM', 'cross_type', 'status', 'source']], on='BAM', how='left')
pm = pm.merge(m[['BAM', 'PopCode', 'iqtree_three_clade']], on='BAM', how='left')
m.to_csv(f'{O}/all662_sample_crosstype.tsv', sep='\t', index=False); pm.to_csv(f'{O}/six_group_sample_crosstype.tsv', sep='\t', index=False)
x = m[m.status != 'known']
g = x.groupby(['iqtree_three_clade', 'PopCode']).agg(n_missing=('BAM', 'size'), reasons=('status', lambda s: '; '.join(sorted(set(s))))).reset_index()
g = g.merge(m.groupby('PopCode').size().rename('n_total').reset_index(), on='PopCode')
g['all_missing'] = g.n_missing == g.n_total
g.to_csv(f'{O}/populations_missing_crosstype_662.tsv', sep='\t', index=False)
pm[pm.status != 'known'].sort_values(['group', 'PopCode', 'code'])[['group', 'PopCode', 'code', 'status', 'BAM']].to_csv(f'{O}/six_group_samples_missing_crosstype.tsv', sep='\t', index=False)
print(m.status.value_counts().to_string()); print(pm.groupby(['group', 'status']).size().to_string())
# Possible recovery: '?' samples whose population code + accession number also appear in another NewSequences row with a known cross type
import re
n['pop3'] = n.Population.astype(str).str.replace(r'^\d+\s*', '', regex=True).str.strip().str.upper()
n['acc'] = n['Accession ID'].astype(str).str.strip().str.upper().str.lstrip('0')
known = n[~n['Cross type'].astype(str).str.strip().isin(['?', 'G?', 'nan'])]
rows = []
for r in pm[pm.status == 'unknown (?)'].itertuples():
    me = n[n.Code == r.code].iloc[0]
    hit = known[(known.pop3 == me.pop3) & (known.acc == me.acc)]
    rows.append(dict(group=r.group, code=r.code, population=me.Population, accession=me['Accession ID'],
                     other_record=';'.join(hit.Code + ' ' + hit['Cross type'].astype(str)) if len(hit) else ''))
pd.DataFrame(rows).to_csv(f'{O}/six_group_unknown_possible_matches.tsv', sep='\t', index=False); print(pd.DataFrame(rows).to_string(index=False))
