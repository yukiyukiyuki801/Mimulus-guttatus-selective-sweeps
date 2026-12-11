from pathlib import Path
import csv, hashlib, json, os, subprocess

R = Path(__file__).resolve().parents[1]
B = R.parents[1]
STAIRWAY = B / 'stairway_plot_20261115'
PYTHON = B / 'tools/coast_demography_env/bin/python'
SMCENV = B / 'smcpp_runs/smcpp_test_chr1/envs/smcpp'
SMCPY = SMCENV / 'bin/python'
SMC = SMCENV / 'bin/smc++'

def read(p):
    return json.loads(Path(p).read_text())

def write(p, d):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    q = p.with_name(p.name + f'.{os.getpid()}.tmp')
    q.write_text(json.dumps(d, indent=2, allow_nan=False) + '\n'); q.replace(p)

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for x in iter(lambda: f.read(2**20), b''): h.update(x)
    return h.hexdigest()

def seed(s):
    return int(hashlib.sha256(('smcpp_fourfold_20261115:' + s).encode()).hexdigest()[:8], 16) % 2147483646 + 1

def tsv(p, rows):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    if not rows: p.write_text(''); return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with p.open('w') as f:
        w = csv.DictWriter(f, keys, delimiter='\t'); w.writeheader(); w.writerows(rows)

def table(p):
    with Path(p).open() as f: return list(csv.DictReader(f, delimiter='\t'))

def stopped():
    return (R/'design/USER_STOPPED.json').exists()

def verify():
    for p, h in read(R/'design/source_hashes.json').items():
        assert sha(p) == h, ('Source changed', p)
    for x in read(R/'design/input_identity.json'):
        s = Path(x['path']).stat()
        assert s.st_size == x['size'] and s.st_mtime_ns == x['mtime_ns'], ('Input changed', x['path'])

def run(cmd, **kwargs):
    return subprocess.run([str(x) for x in cmd], check=True, **kwargs)
