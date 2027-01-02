"""Stage inventory and matched phenotype differences. Only aggregate replay outputs leave owner."""
from pathlib import Path
import sys,json,gzip,base64,hashlib
import numpy as np,pandas as pd
from scipy.stats import t
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v236_owner';R=H/'results';R.mkdir(exist_ok=True)
for v in ['221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from model220 import fit
from rates221 import geo_data
def py(x):return int(x) if isinstance(x,(np.integer,)) else float(x) if isinstance(x,(np.floating,)) else x
M={};mom={};stage={};sm={}
def add(k,q,ys,xs,inter=[],within=False):
 r,m=fit(q,ys,xs,inter,'pair',within)
 M[k]=r
 if m:mom[k]=m
def getstage(k,q,col,cov):
 z=q.copy();z['state']=z[col].fillna('unknown')
 if cov is not None:z.loc[z[col+'_n']<cov*z.n,'state']='unknown'
 z=z[z.known.eq(z.n)]
 stat={}
 for st,w in z.groupby('state'):
  stat[st]={'units':len(w),'species_unit_incidences':int(w.n.sum()),'strict':int(w.strict.sum()),'island_units':int(w.pair.nunique()),'blocks':int(w.block.nunique()),'multi_species_units':int(w.n.gt(1).sum()),'mean_strict':float(w.strict.mean())}
 # Equal geographical unit, then block, using both classes on identical units.
 good=z[z.state.isin(['D','I'])].copy()
 p=good.groupby(['block','pair','state']).agg(count=('n','size'),strict=('strict','sum'),mean=('strict','mean'),total=('n','mean')).unstack('state')
 a={}
 if set(good.state)=={'D','I'}:
  p=p.dropna();b=pd.DataFrame({'count_share_D':p['count']['D']/(p['count']['D']+p['count']['I']),'strict_mean_D_minus_I':p['mean']['D']-p['mean']['I'],'total_mean_D_minus_I':p['total']['D']-p['total']['I']})
  # Zero totals valid; fractions are observed counts, not joining probabilities.
  b=b.groupby(level=0).mean()
  for v,w in b.items():
   x=w.to_numpy();n=len(x)
   if n>=4:
    mu=x.mean();se=t.ppf(.975,n-1)*x.std(ddof=1)/np.sqrt(n);a[v]={'n':n,'sum':float(x.sum()),'sum2':float(x@x),'mean':float(mu),'ci':[float(mu-se),float(mu+se)]}
  matched=len(p)
 else:matched=0
 stage[k]={'status_known_units':len(z),'class_counts':stat,'paired_regions':matched,'paired_blocks':len(b) if set(good.state)=={'D','I'} else 0,'paired':a}
 sm[k]=a
 return good
def main():
 if '--reuse-stage' in sys.argv:
  cached=json.load(gzip.open(O/'stage236.json.gz'));stage.update(cached['stage']);M.update(cached['models']);mom.update(cached['moments'])
 else:
  q=pd.read_csv(O/'lineages.csv.gz',low_memory=False)
  geo,ag=geo_data();g=geo.rename(columns={'island_id':'pair'});g['scale']='island';a=ag.rename(columns={'reg':'pair'});a['scale']='arch'
  cols=['pair','scale','area','outer','frag250','het','abs_lat','nearest'];gg=pd.concat([g[cols],a[cols]],ignore_index=True)
  q=q.merge(gg,on=['pair','scale'],how='left',validate='many_to_one')
  for (sc,tr),d in q.groupby(['scale','tree']):
   for origin,w in [('all',d),('oceanic',d[d.origin.eq('oceanic')])]:
    for trait in ['fruit','seed','mode','capacity']+(['sister_fruit','sister_mode'] if tr!='genus' else []):
     for cov in ([1.,.5] if not trait.startswith('sister_') else [None]):
      k=f'stage/{sc}/{tr}/{origin}/{trait}/{cov}'
      z=getstage(k,w,trait,cov)
      if z.empty or z.state.nunique()<2:continue
      z=z.copy();z['dependent']=z.state.eq('D').astype(float);z['log_strict']=np.log1p(z.strict);z['log_total']=np.log1p(z.n)
      matched_units=z.groupby('pair').dependent.nunique();m=z[z.pair.isin(matched_units[matched_units.eq(2)].index)].copy()
      if m.pair.nunique()>=10 and m.groupby('dependent').strict.sum().min()>0:add(k+'/paired',m,['log_strict','log_total'],['dependent'],within=True)
      else:M[k+'/paired']={'status':'insufficient common regions or zero observed strict endemics in a class','support':{'units':len(m),'pairs':int(m.pair.nunique()),'blocks':int(m.block.nunique())}}
      # Keep full count endpoint; stem age proxy only as separate sensitivity, not residence time.
      if cov==1 and trait in ('fruit','mode','capacity') and z.groupby('dependent').strict.sum().min()>0:
       x=['dependent','area','outer','frag250','het','abs_lat']
       add(k+'/geo',z,['log_strict','log_total'],x)
       if tr!='genus':
        z['logstem']=np.log1p(z.stem_age);add(k+'/geo_stem',z,['log_strict','log_total'],x+['logstem'])
  print('stage fits',len(mom),flush=True)
  (O/'stage236.json.gz').write_bytes(gzip.compress(json.dumps({'stage':stage,'models':M,'moments':mom},allow_nan=False,default=py).encode(),mtime=0))
 if '--stage-only' in sys.argv:return
 # Assay classification is not required for the independently measured contextual AF and backup test.
 p=pd.read_csv(O/'niches.csv.gz',low_memory=False)
 p['log_strict']=np.log1p(p.sample_strict);p['log_sample_n']=np.log1p(p.sample_n);p['logclim']=np.log1p(p.clim)
 for (sc,tr,pan),d in p.groupby(['scale','tree','panel']):
  ys=['log_strict']+({'climate':['logclim'],'guild':['guild'],'flower':['flower'],'joint':['logclim','guild']}[pan])
  for ori,z in [('all',d),('oceanic',d[d.origin.eq('oceanic')])]:
   for coverage,w in [('all',z),('complete_context',z[z.network_coverage.eq(1)&z.sample_cov.ge(.5)])]:
    key=f'niche/{sc}/{tr}/{pan}/{ori}/{coverage}'
    x=['af','backup_excess','fd','pooldegree','log_sample_n','sample_cov']
    # Sample-size adjustment is a matched geographic richness-vs-distance test, not speciation rate.
    if coverage=='all':
     add(key+'/reduced',w,ys,x,[('af','backup_excess')])
     add(key+'/reduced_add',w,ys,x)
    add(key+'/full',w,ys,x+['area','outer','frag250','het','abs_lat'],[('af','backup_excess')])
    if coverage=='all':
     # Within-archipelago, only island grain has replication beyond single region.
     if sc=='island':add(key+'/within',w,ys,x,[('af','backup_excess')],True)
     # Separate trait-defined subsets, three-way term not attempted if sparse.
     w=w[w.fruit.isin(['D','I'])&w.fruit_n.ge(.5*w.n)].copy();w['dependent']=w.fruit.eq('D').astype(float)
     if w.dependent.nunique()==2:add(key+'/measured_dependence',w,ys,x+['dependent'],[('af','backup_excess'),('dependent','backup_excess'),('dependent','af')])
 print('total fits',len(mom),flush=True)
 receipt=json.loads((O/'build_receipt.json').read_text());result={'receipt':receipt,'stage':stage,'models':M,'moments':mom}
 (O/'result236.json.gz').write_bytes(gzip.compress(json.dumps(result,allow_nan=False,separators=(',',':'),default=py).encode(),mtime=0))
 # Publish aggregate inventories; no species, islands, cluster labels, or individual joins.
 # Include the primary and sensitivity fits, plus nonfit reasons, no block-specific data.
 raw=gzip.compress(json.dumps(result,allow_nan=False,separators=(',',':'),default=py).encode(),mtime=0)
 for f in R.glob('replay.part*'):f.unlink()
 for i,j in enumerate(range(0,len(raw),24000)):(R/f'replay.part{i:03d}').write_bytes(base64.b64encode(raw[j:j+24000]))
 (R/'receipt.json').write_text(json.dumps({'receipt':receipt,'fits':len(mom),'attempts':len(M),'stage_panels':len(stage),'replay_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
 print('chunks',len(list(R.glob('replay.part*'))))
if __name__=='__main__':main()
