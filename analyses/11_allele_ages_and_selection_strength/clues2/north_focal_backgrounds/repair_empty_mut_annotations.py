#!/usr/bin/env python3
"""One-time native-parser format repair; retain all canonical mutation fields."""
from pathlib import Path
import csv,gzip,hashlib,json,shutil,time
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4194304),b''):h.update(b)
    return h.hexdigest()
def main():
    records=[]
    for p in sorted((ROOT/'raw').glob('*/chr*/completion.json')):
        c=json.loads(p.read_text());m=Path(c['prefix']+'.mut');backup=Path(str(m)+'.optional_empty_columns.gz')
        old_sha=sha(m)
        with m.open() as f:
            reader=csv.reader(f,delimiter=';');header=next(reader);rows=list(reader)
        assert len(header)==15 and len(rows)>0,(m,header)
        assert all(not v.strip() for r in rows for v in r[11:]),m
        core=[r[:11] for r in rows]
        dest=Path(str(m)+'.canonical.tmp')
        with dest.open('w') as f:
            writer=csv.writer(f,delimiter=';',lineterminator='\n');writer.writerow(header[:11]+[''])
            writer.writerows(r+[''] for r in core)
        with dest.open() as f:
            rr=csv.reader(f,delimiter=';');next(rr)
            assert [r[:11] for r in rr]==core
        with m.open('rb') as src,gzip.open(backup,'wb',compresslevel=1) as out:shutil.copyfileobj(src,out)
        dest.replace(m)
        records.append(dict(path=str(m),old_SHA256=old_sha,new_SHA256=sha(m),
          archived_original=str(backup),rows=len(rows),all_11_core_fields_exactly_retained=True,
          removed_optional_values='All empty',reason='Author SubTrees optional empty columns rejected by downstream author parser'))
    assert len(records)==28
    (ROOT/'design/mut_format_recovery.json').write_text(json.dumps(dict(state='complete',
      time=time.time(),records=records,biological_parameters_changed=False,seeds_changed=False),indent=2)+'\n')
    print('Canonical format repaired; all 28 extraction results retained unchanged in their 11 core fields.')
if __name__=='__main__':main()
