"""Author g:Profiler custom-GMT g:SCS and FDR, with exact native-gene counts."""
from pathlib import Path
import json,csv,hashlib,gzip,urllib.request,urllib.error,time,fcntl,sys,collections,math
import numpy as np
from scipy.stats import hypergeom

R=Path(__file__).resolve().parents[1];P=R.parent;API='https://biit.cs.ut.ee/gprofiler/api/gost/'
def read(p):return json.loads(p.read_text())
def write(p,x):
 p.parent.mkdir(exist_ok=True,parents=True);q=p.with_name(p.name+'.tmp');q.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');q.replace(p)
def gzread(p):
 with gzip.open(p,'rt') as f:return json.load(f)
def gzwrite(p,x):
 q=p.with_name(p.name+'.tmp')
 with gzip.open(q,'wt') as f:json.dump(x,f,allow_nan=False)
 q.replace(p)
def rows(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def table(p,data):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
def bh(p):
 p=np.asarray(p);i=np.argsort(p,kind='stable');q=np.ones(len(p));q[i]=np.minimum(1,np.minimum.accumulate((p[i]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q
def post(name,path,payload):
 response=R/'responses'/f'{name}.json.gz';request=R/'requests'/f'{name}.json.gz'
 if response.exists():return gzread(response)
 gzwrite(request,payload);data=json.dumps(payload).encode();errors=[]
 for attempt in range(5):
  try:
   req=urllib.request.Request(API+path+'/',data=data,headers={'Content-Type':'application/json','User-Agent':'gprofiler2/0.2.4'})
   with urllib.request.urlopen(req,timeout=180) as f:raw=f.read()
   result=json.loads(raw)
   if 'message' in result and 'result' not in result and 'organism' not in result:raise RuntimeError(result)
   gzwrite(response,result);time.sleep(.4);return result
  except Exception as e:
   errors.append(dict(attempt=attempt,error=repr(e),time=time.time()))
   write(R/'logs'/f'{name}.errors.json',errors)
   if isinstance(e,urllib.error.HTTPError) and 400<=e.code<500 and e.code!=429:raise
   if attempt==4:raise
   time.sleep(min(30,3*2**attempt))
def all_sources():return read(R/'design/source_manifest.json')
def source_terms(source):
 d={};names={}
 for line in Path(source['gmt']).read_text().splitlines():
  a=line.split('\t');d[a[0]]=set(a[2:]);names[a[0]]=a[1]
 return d,names
def upload(source):
 name='upload_'+source['source']+'_'+source['background_hash']
 result=post(name,'custom',dict(gmt=Path(source['gmt']).read_text(),name=Path(source['gmt']).name))
 assert result.get('organism','').startswith('gp__');return result['organism']
def batches(source,primary_only=False):
 qq=[q for q in read(R/'inputs/queries.json') if q['background_hash']==source['background_hash'] and (not primary_only or q['winning_score_cutoff']=='0')]
 # Identical foreground/background cases may appear under own/common labels.
 unique={q['query_id']:q for q in qq}
 result=[]
 for start in range(0,len(unique),8):result.append(list(unique.values())[start:start+8])
 return result
def profile(source,org,batch,method):
 bg=read(R/'inputs/backgrounds.json')[source['background_hash']]
 payload=dict(organism=org,query={q['query_id']:q['genes'] for q in batch},background=bg,domain_scope='custom',significance_threshold_method=method,all_results=True,ordered=False,no_evidences=True,combined=False,user_threshold=.05,measure_underrepresentation=False,no_iea=False,numeric_ns='',sources=None,output='json')
 digest=hashlib.sha256(json.dumps(payload,sort_keys=True).encode()).hexdigest()[:20]
 name='profile_'+source['source']+'_'+source['background_hash']+'_'+method+'_'+digest
 return post(name,'profile',payload)
def validate(source,batch,result):
 terms,_=source_terms(source);lookup={q['query_id']:set(q['genes']) for q in batch};ncheck=0
 meta=result['meta'];assert meta['genes_metadata']['failed']==[],meta['genes_metadata']
 assert meta['genes_metadata']['ambiguous']=={}
 assert all(r['number_of_terms']==len(terms) for r in meta['result_metadata'].values())
 assert len(result['result'])>0
 for r in result['result']:
  foreground=lookup[r['query']];n=len(foreground);K=len(terms[r['native']]);k=len(foreground&terms[r['native']])
  assert int(r['effective_domain_size'])==source['background_genes']
  assert (int(r['query_size']),int(r['term_size']),int(r['intersection_size']))==(n,K,k)
  ncheck+=1
 return ncheck
def run(primary=False):
 sources=all_sources();sources.sort(key=lambda s:(s['source']!='KEGG_pathway',s['source']!='GO_BP',s['source'],s['background_hash']))
 if primary:sources=[s for s in sources if s['source']=='KEGG_pathway']
 done=[]
 for source in sources:
  org=upload(source)
  for bi,batch in enumerate(batches(source,primary)):
   for method in ['g_SCS','fdr']:
    result=profile(source,org,batch,method);n=validate(source,batch,result)
    record=dict(source=source['source'],background_hash=source['background_hash'],batch=bi,method=method,queries=[q['query_id'] for q in batch],parity_checked_rows=n,server_version=result['meta']['version'],organism=org)
    done.append(record);write(R/'results/status.json',dict(state='running',primary_only=primary,completed_batches=len(done),latest=record,time=time.time()));print(json.dumps(record),flush=True)
  # Actual early primary KEGG report uses precisely the requests just completed.
  if primary:report(primary=True)
 if not primary:report(primary=False)
def report(primary=False):
 sources=all_sources();queries=read(R/'inputs/queries.json');out=[];coverage=[];checks=[]
 for source in sources:
  if primary and source['source']!='KEGG_pathway':continue
  upload_path=R/'responses'/('upload_'+source['source']+'_'+source['background_hash']+'.json.gz')
  if not upload_path.exists():continue
  org=gzread(upload_path)['organism'];by_query=collections.defaultdict(dict)
  # Reuse every verified batch, irrespective of primary/full batching boundaries.
  for method in ['g_SCS','fdr']:
   for path in sorted((R/'responses').glob('profile_'+source['source']+'_'+source['background_hash']+'_'+method+'_*.json.gz')):
    request=gzread(R/'requests'/path.name)
    assert request['organism']==org and request['significance_threshold_method']==method
    assert request['background']==read(R/'inputs/backgrounds.json')[source['background_hash']]
    batch=[dict(query_id=k,genes=v) for k,v in request['query'].items()]
    result=gzread(path);validate(source,batch,result)
    for q in batch:
     rr=[r for r in result['result'] if r['query']==q['query_id']];rr={r['native']:r for r in rr}
     if method in by_query[q['query_id']]:
      previous=by_query[q['query_id']][method];assert set(previous)==set(rr)
      assert all(math.isclose(previous[t]['p_value'],rr[t]['p_value'],rel_tol=1e-10,abs_tol=1e-12) for t in rr)
     by_query[q['query_id']][method]=rr
  terms,names=source_terms(source);biological=[t for t in terms if t!='CH4_ALL_BACKGROUND_BOOKKEEPING'];M=source['background_genes']
  for q in queries:
   if q['background_hash']!=source['background_hash'] or (primary and q['winning_score_cutoff']!='0'):continue
   results=by_query.get(q['query_id'],{})
   if set(results)!={'g_SCS','fdr'}:continue
   fg=set(q['genes']);n=len(fg);praw=np.array([float(hypergeom.sf(len(fg&terms[t])-1,M,len(terms[t]),n)) for t in biological]);old_bh=bh(praw)
   positive=[i for i,t in enumerate(biological) if fg&terms[t]]
   native_family_bh=bh(np.append(praw[positive],1))[:-1]
   gmt_bh=np.ones(len(biological))
   for i,v in zip(positive,native_family_bh):gmt_bh[i]=v
   diffs=[]
   for i,t in enumerate(biological):
    k=len(fg&terms[t]);native_fdr=results['fdr'].get(t,{}).get('p_value',1.);native_scs=results['g_SCS'].get(t,{}).get('p_value',1.)
    # API omits zero-hit terms; they are explicitly p=1 here.
    if not k:assert t not in results['fdr'] and t not in results['g_SCS']
    assert math.isclose(native_fdr,float(gmt_bh[i]),rel_tol=2e-7,abs_tol=1e-10),(source['source'],t,native_fdr,float(gmt_bh[i]))
    diffs.append(abs(native_fdr-float(old_bh[i])))
    out.append(dict(background_mode=q['background_mode'],winning_score_cutoff=q['winning_score_cutoff'],group=q['group'],sweep_set=q['sweep_set'],source=source['source'],term_id=t,term_name=names[t],background_genes=M,foreground_genes=n,background_term_genes=len(terms[t]),foreground_term_genes=k,p_raw=float(praw[i]),original_BH_reconstructed=float(old_bh[i]),native_same_GMT_FDR=native_fdr,native_gSCS_adjusted_p=native_scs,significant_original_BH=float(old_bh[i])<.05,significant_native_FDR=native_fdr<.05,significant_native_gSCS=native_scs<.05,bookkeeping_term_in_correction_family=1,organism=org))
   coverage.append(dict(background_mode=q['background_mode'],winning_score_cutoff=q['winning_score_cutoff'],group=q['group'],sweep_set=q['sweep_set'],source=source['source'],background_genes=M,foreground_genes=n,biological_available_terms=len(biological),native_FDR_positive_overlap_biological_terms=len(positive),bookkeeping_terms=1,original_BH_significant=int(np.sum(old_bh<.05)),native_FDR_significant=sum(r['p_value']<.05 for t,r in results['fdr'].items() if t!='CH4_ALL_BACKGROUND_BOOKKEEPING'),native_gSCS_significant=sum(r['p_value']<.05 for t,r in results['g_SCS'].items() if t!='CH4_ALL_BACKGROUND_BOOKKEEPING'),maximum_native_vs_original_BH_difference=max(diffs),exact_N_n_K_k_parity=True,no_failed_gene_IDs=True))
 if not out:return
 prefix='primary_KEGG' if primary else 'all_sources'
 table(R/'results'/f'{prefix}_correction_comparison.tsv',out);table(R/'results'/f'{prefix}_summary.tsv',coverage)
 write(R/'results'/f'{prefix}_completion.json',dict(state='complete' if not primary else 'available_primary_KEGG',rows=len(out),families=len(coverage),all_N_n_K_k_exact=True,native_FDR_matches_local_BH_over_positive_overlap_terms_plus_universe=True,original_BH_uses_all_available_terms_including_zero_overlap=True,bookkeeping_term_per_correction_family=1,bookkeeping_terms_excluded_from_biological_display_only=True,method='Actual g:Profiler custom-GMT native g_SCS; distinct from FDR control',old_BH_outputs_unchanged=True,time=time.time()))
 print('REPORT',prefix,len(out),len(coverage),flush=True)
def main():
 mode=sys.argv[1] if len(sys.argv)>1 else 'run'
 if mode=='report':report();return
 with (R/'design/run.lock').open('a') as f:
  fcntl.flock(f,fcntl.LOCK_EX)
  run(primary=mode=='primary')
if __name__=='__main__':main()
