"""Owner-local paired recoding sensitivity. No private rows in output."""
import argparse,collections,hashlib,itertools,json,math,os,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ARCHIVE='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
QUEUE='dbd8d1eeba363b594ad8cddde45b9a84413f66acc1b56f34a9093850f0e54088'
OLDZIP='4f3d7f8bd0555b631bb854c0865193fd4891227929d78eafa46224aabfd4ea2f'
OLDJSON='9cc4ef3bb751f4f8b6c918e8840602fa13f80aa019dd280e443174196aed163e'
INPUTS={
'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',
'fixed/canonical/input/chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',
'fixed/isolation/results/purpose_shortest_island_data.csv':'9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a',
'fixed/source/result/island_source_assignments.csv.gz':'8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',
'fixed/source/source/gift_native_mainland_flora.csv.gz':'3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef'}
TRAITS=['flower_primary_color','floral_form','floral_symmetry'];N=15;SEEDS=(20261206,20261207);DRAWS=1000
DEFS=[(b,r) for b in ('species','genera') for r in (0,1)]
SCENARIOS=['frozen','head_fixed_bins','head_reestimated_bins'];METRICS=['rare','common','raw_gap','adjusted_gap','adjusted_seed1','adjusted_seed2']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def seed(*a):return int.from_bytes(hashlib.sha256(':'.join(map(str,a)).encode()).digest()[:8],'big')
def genus(s):
 w=str(s).strip().split();return w[0] if len(w)>=2 and w[0][0].isalpha() else ''
def groups(names):
 d=collections.defaultdict(list)
 for s in sorted(names):
  if genus(s):d[genus(s)].append(s)
 return [d[g] for g in sorted(d)]
def expected(q,n):
 dp=np.zeros((n+1,q.shape[1]));dp[0]=1.
 for m,row in enumerate(q,1):
  j=np.arange(1,min(n,m)+1)[:,None]/m
  dp[1:len(j)+1]=(1-j)*dp[1:len(j)+1]+j*row*dp[:len(j)]
 return np.clip(1-dp[n],0.,1.)
def fixture():
 q=np.random.default_rng(119).random((8,7))
 for n in range(1,9):
  ex=1-np.mean([np.prod(q[list(k)],axis=0) for k in itertools.combinations(range(8),n)],axis=0)
  np.testing.assert_allclose(expected(q,n),ex,rtol=0,atol=1e-14)
def run(archive,queue,old):
 fixture();assert (sha(archive),sha(queue),sha(old))==(ARCHIVE,QUEUE,OLDZIP)
 with zipfile.ZipFile(old) as z:
  assert z.namelist()==['anonymous_rarity_geometry.json'] and z.testzip() is None
  b=z.read(z.namelist()[0]);assert hashlib.sha256(b).hexdigest()==OLDJSON;prior=json.loads(b)
 assert prior['seeds']==list(SEEDS) and prior['numerical_draws_per_seed']==DRAWS
 with zipfile.ZipFile(archive) as z:
  paths=list(INPUTS);assert all(hashlib.sha256(z.read(p)).hexdigest()==h for p,h in INPUTS.items())
  def read(i,cols):return pd.read_csv(z.open(paths[i]),compression='gzip' if paths[i].endswith('.gz') else None,usecols=cols)
  ledger=read(0,['accepted_species','trait_name','normalized_value','evidence_scope','evidence_quality']);flora=read(1,['island_id','accepted_species','origin_status']);geo=read(2,['island_id','analysis_regime','spatial_block']).drop_duplicates();src=read(3,['island_id','source_mode','source_rank','entity_ID']);mainland=read(4,['entity_ID','work_species'])
 x=ledger[ledger.trait_name.isin(TRAITS)&ledger.evidence_scope.eq('species_direct')&ledger.evidence_quality.isin(['high','medium'])&ledger.normalized_value.notna()&~ledger.normalized_value.astype(str).str.contains('|',regex=False)]
 assert not x.duplicated(['accepted_species','trait_name']).any()
 d=x.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=TRAITS)[TRAITS];assert len(d)==2234
 rows=json.loads(queue.read_bytes());assert len(rows)==175
 h=[r for r in rows if r['trait']=='floral_form' and any(a['representation'].startswith('trait-source/') and a['value']=='composite_head' for a in r['later_records'])]
 assert len(h)==len({r['species'] for r in h})==67 and collections.Counter(r['state'] for r in h)=={'other_described':51,'tubular':16}
 alt=d.copy()
 for r in h:
  assert d.at[r['species'],'floral_form']==r['state'];alt.at[r['species'],'floral_form']='composite_head'
 profiles=sorted(set(map(tuple,d.to_numpy())));assert len(profiles)==100 and set(profiles)==set(map(tuple,alt.to_numpy()));idx={p:i for i,p in enumerate(profiles)}
 ids=[{str(s):idx[tuple(row)] for s,row in zip(frame.index,frame.to_numpy())} for frame in (d,alt)]
 def bins(v):
  g=[set() for _ in profiles]
  for s,k in v.items():g[k].add(genus(s))
  return {b:(n<=2,n>=26) for b,n in [('species',np.bincount(list(v.values()),minlength=100)),('genera',np.array(list(map(len,g))))]}
 b0,b1=map(bins,ids)
 def bc(b):return {k:{'rare':int(r.sum()),'common':int(c.sum()),'middle':int(100-r.sum()-c.sum())} for k,(r,c) in b.items()}
 assert bc(b0)==prior['rarity_bin_counts'];assert bc(b1)=={'species':{'rare':28,'common':27,'middle':45},'genera':{'rare':36,'common':11,'middle':53}}
 a=np.array(profiles);dist=(a[:,None,:]!=a[None,:,:]).sum(axis=2);adj=[(dist<=r).astype(float) for r in (0,1)];mats=np.concatenate(adj,axis=1)
 null={}
 for l,bs in enumerate((b0,b1)):
  for b,r in DEFS:
   rare,common=bs[b];cov=[np.array([1-math.comb(100-int(deg),k)/math.comb(100,k) for deg in adj[r].sum(axis=0)]) for k in range(1,16)]
   null[l,b,r]=np.array([0.]+[float(c[rare].mean()-c[common].mean()) for c in cov])
 flora=flora[flora.accepted_species.isin(d.index)];assert not flora.isna().any().any() and not flora.duplicated(['island_id','accepted_species']).any();sizes=flora.groupby('island_id').accepted_species.nunique();eligible=set(sizes[sizes>=30].index);flora=flora[flora.island_id.isin(eligible)];assert len(eligible)==928 and len(flora)==81635
 assert not geo.island_id.duplicated().any() and eligible<=set(geo.island_id);loc=geo.set_index('island_id')
 src=src[src.island_id.isin(eligible)&src.source_mode.eq('geo_k5')&src.source_rank.between(1,5)];assert not src.duplicated(['island_id','source_rank']).any();donors=src.sort_values(['island_id','source_rank']).groupby('island_id').entity_ID.agg(tuple).to_dict();assert all(len(donors[i])==len(set(donors[i]))==5 for i in eligible)
 gift=mainland[mainland.work_species.isin(d.index)].groupby('entity_ID').work_species.agg(set).to_dict()
 def side(g,i,s):
  lengths=np.array(list(map(len,g)));offsets=np.r_[0,np.cumsum(lengths)[:-1]];flat=[np.array([v[x] for names in g for x in names]) for v in ids];cov=[];ks=[[],[]]
  for f in flat:
   freq=np.stack([np.bincount(f[o:o+n],minlength=100)/n for o,n in zip(offsets,lengths)])
   cov.append(expected(np.clip(1-freq@mats,0,1),N).reshape(2,100))
  for sd in SEEDS:
   rng=np.random.default_rng(seed(sd,i,'all_recorded',s,N));gg=np.argpartition(rng.random((DRAWS,len(lengths))),N-1,axis=1)[:,:N];within=(rng.random(gg.shape)*lengths[gg]).astype(int);sample=offsets[gg]+within
   for j,f in enumerate(flat):
    v=np.sort(f[sample],axis=1);ks[j].append(1+(v[:,1:]!=v[:,:-1]).sum(axis=1))
  res={}
  for scen,j,l,bs in [('frozen',0,0,b0),('head_fixed_bins',1,0,b0),('head_reestimated_bins',1,1,b1)]:
   for b,r in DEFS:
    rare,common=bs[b];aa=float(cov[j][r][rare].mean());cc=float(cov[j][r][common].mean());v=aa-cc;adjv=[v-float(null[l,b,r][k].mean()) for k in ks[j]]
    res[scen,b,r]=dict(zip(METRICS,[aa,cc,v,float(np.mean(adjv)),*adjv]))
  return res
 def col(s,b,r,m):return f'{s}_{b}_r{r}_{m}'
 data=[]
 for i,g in flora.groupby('island_id'):
  names=set(g.accepted_species);donor=set().union(*(gift.get(j,set()) for j in donors[i]))-names;left,right=groups(names),groups(donor)
  if min(len(left),len(right))<N:continue
  row={'region':str(loc.at[i,'analysis_regime']),'block':str(loc.at[i,'spatial_block']),'source':donors[i][0]}
  if row['region']!='northern_high_latitude':
   ll,rr=side(left,i,'local'),side(right,i,'donor')
   for k in ll:
    for m in METRICS:row[col(*k,m)]=ll[k][m]-rr[k][m]
  data.append(row)
  if len(data)%100==0:print('pairs',len(data),flush=True)
 q=pd.DataFrame(data);panels=[];checks=0;errmax=0.
 for p in prior['panels']:
  if p['scope']!='all_recorded' or p['n']!=N:continue
  reg=p['region'];w=q[q.region==reg];support={'islands':len(w),'blocks':w.block.nunique(),'sources':w.source.nunique()};assert support==p['support'];entry={'region':reg,'support':support,'estimable':p['estimable'],'definitions':[]}
  for b,r in DEFS:
   old=next(t for t in p['definitions'] if t['rarity']==b and t['radius']==r);e={'rarity':b,'radius':r,'estimable':old['estimable']}
   if old['estimable']:
    e['scenarios']={s:{} for s in SCENARIOS};e['paired_change_vs_frozen']={s:{} for s in SCENARIOS[1:]}
    for m in METRICS:
     for c in ('block','source'):
      v=[w.groupby(c,sort=True)[col(s,b,r,m)].mean().to_numpy(float) for s in SCENARIOS];assert all(np.isfinite(x).all() for x in v)
      ix=np.random.default_rng(seed(20261206,reg,'all_recorded',N,f'{b}_r{r}_delta_{m}',c)).integers(len(v[0]),size=(1999,len(v[0])))
      def summary(x):return {'estimate':float(x.mean()),'interval':np.quantile(x[ix].mean(axis=1),[.025,.975]).tolist()}
      for s,x in zip(SCENARIOS,v):e['scenarios'][s].setdefault(m,{})[c]=summary(x)
      for s,x in zip(SCENARIOS[1:],v[1:]):e['paired_change_vs_frozen'][s].setdefault(m,{})[c]=summary(x-v[0])
      f=e['scenarios']['frozen'][m][c];t=old['estimates']['delta_'+m][c];err=float(np.max(np.abs(np.array([f['estimate'],*f['interval']])-np.array([t['estimate'],*t['interval']]))));errmax=max(errmax,err)
      if err>1e-10: print('BASELINE_DIFF',reg,b,r,m,c,err,flush=True)
      checks+=1
   entry['definitions'].append(e)
  panels.append(entry)
 assert checks==144 and len(panels)==4
 return {'status':'post_result_bounded_head_coding_sensitivity_not_primary','archive_sha256':ARCHIVE,'all_five_member_hashes_verified':True,'private_queue_sha256':QUEUE,'prior_geometry_zip_sha256':OLDZIP,'prior_geometry_json_sha256':OLDJSON,'baseline_estimate_and_interval_sets_reproduced':checks,'baseline_max_abs_error':errmax,'original_species':2234,'original_eligible_islands':928,'matched_15_genus_pairs':len(data),'counterfactual_species':67,'profile_set_unchanged':True,'baseline_bins':bc(b0),'reestimated_bins':bc(b1),'genus_draws':N,'draws_per_seed':DRAWS,'seeds':list(SEEDS),'paired_common_random_draws':True,'bootstrap_draws':1999,'scope':'all_recorded','panels':panels,'original_traits_changed':0,'new_adjudicated_labels':0,'rights_cleared':False,'protected_identifiers_exported':False}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
 for n in ('archive','queue','baseline','output'):p.add_argument('--'+n,type=Path)
 a=p.parse_args();os.umask(0o077);fixture()
 if not a.self_test:
  assert all((a.archive,a.queue,a.baseline,a.output)) and not a.output.exists();v=run(a.archive,a.queue,a.baseline);a.output.write_text(json.dumps(v,sort_keys=True,indent=2,allow_nan=False)+'\n');print('Passed')
