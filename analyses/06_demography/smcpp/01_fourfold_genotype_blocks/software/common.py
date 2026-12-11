from pathlib import Path
import json,os,csv,hashlib,subprocess
R=Path(__file__).resolve().parents[1];B=R.parent
PYTHON=B/'tools/coast_demography_env/bin/python'
JAVA=Path('/vast/palmer/apps/avx2/software/Java/17.0.4/bin/java')
BCF=Path('/vast/palmer/apps/avx2/software/BCFtools/1.21-GCC-12.2.0/bin/bcftools')
VENDOR=R/'software/vendor/stairway_plot_v2.2/stairway_plot_es'
SOURCES={'hutchinson': B/'smcpp_runs/smcpp_final/vcf/hutchinson_unfiltered.vcf.gz','lab':Path('/home/mf2235/ycga_work/vcfs/allIndv_PlusPorch_rename.allSites.vcf.gz')}
def read(p):return json.loads(Path(p).read_text())
def write(p,d):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+f'.{os.getpid()}.tmp');q.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n');q.replace(p)
def seed(s):return int(hashlib.sha256(('ch4_stairway_20261115:'+s).encode()).hexdigest()[:8],16)%2147483646+1
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def tsv(p,rows):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 if not rows:p.write_text('');return
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with p.open('w') as f:
  w=csv.DictWriter(f,keys,delimiter='\t');w.writeheader();w.writerows(rows)
def table(p):
 with Path(p).open() as f:return list(csv.DictReader(f,delimiter='\t' if str(p).endswith('.tsv') else ','))
def stopped():return (R/'design/USER_STOPPED.json').exists()
def verify():
 for p,h in read(R/'design/source_hashes.json').items():assert sha(p)==h,('Source changed',p)
 for x in read(R/'design/input_identity.json'):
  st=Path(x['path']).stat();assert st.st_size==x['size'] and st.st_mtime_ns==x['mtime_ns'],('Input changed',x['path'])
def run(cmd,**kw):return subprocess.run([str(x) for x in cmd],check=True,**kw)
