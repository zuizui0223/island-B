"""v211 matched measured native species set: within-island genus richness and
mean pairwise divergence. This is a cross-sectional composition comparison,
not a molecular lineage age or speciation rate. Geology-source agreement is
categorical in the source, not boolean. Outcome-blind pair completeness checks."""
import pathlib,sys,gzip,json,itertools
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
import species_pairs208 as v
P=v.P;O=P/'v211_owner';O.mkdir(exist_ok=True)
q=pd.read_csv(P/'v210_owner/macro_carrier.csv.gz',low_memory=False)
geo=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').set_index('island_id')
assert not geo.index.duplicated().any()
# v208-210 previously compared the categorical origin_agree string to True.
# Correct it for each island (no change to their primary manual origin).
q['agreement']=(q.i.map(geo.origin_agree).notna()&q.j.map(geo.origin_agree).notna())
q['volcanic']=q.i.map(geo.manual_geology).fillna('').str.lower().str.contains('volcanic')&q.j.map(geo.manual_geology).fillna('').str.lower().str.contains('volcanic')
status=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
status=status[status.origin_status.eq('native')&status.endemic_status.isin(['endemic','nonendemic'])][['island_id','species','endemic_status']].drop_duplicates()
assert not status.duplicated(['island_id','species']).any()
status['genus']=status.species.str.split().str[0]
status['endemic']=status.endemic_status.eq('endemic')
status['strict']=status.endemic&status.species.map(status.groupby('species').island_id.nunique()).eq(1)
# Strict ranges must use all native statuses, including unknown endemism.
alln=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status'])
ranges=alln[alln.origin_status.eq('native')].groupby('accepted_species').island_id.nunique()
status['strict']=status.endemic&status.species.map(ranges).eq(1)
status=status.set_index(['island_id','species'])
counts=status.reset_index().groupby(['island_id','genus']).agg(roster_n=('species','nunique'),roster_endemic=('endemic','sum'),roster_strict=('strict','sum'))
axes=['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class']
context=['fd','af','local_backup','pool_log_visitors','pool_classified','pool_coverage','area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']
results={};mom={};support={};coverage={};car=[]
def fit(tag,w,ys,terms):
 a,b=v.fit_multi(w,ys,terms,['fd','af','fd_af','fd_oceanic','af_oceanic','fragment','climate_heterogeneity','outer_gap','nearest_island','area','age'])
 results[tag]=a
 support[tag]={'units':len(w.dropna(subset=ys+terms)),'archipelagos':w.dropna(subset=ys+terms).block.nunique(),'islands':w.dropna(subset=ys+terms).island_id.nunique(),'species_incidence':int(w.dropna(subset=ys+terms).measured_n.sum())}
 if b is not None:mom[tag]=b
for gname,w0 in [('standard',q[q.context_standard]),('minimal',q[q.context_minimal])]:
 for ax in axes+['climate_res']:
  ys=['climate_res'] if ax=='climate_res' else [ax,'climate_res']
  for scope in ['native','strict']:
   w=w0[w0.between.eq(0)&~w0.conspecific].dropna(subset=ys)
   if scope=='strict':w=w[w.strict]
   rr=[]
   for (i,g),h in w.groupby(['i','genus']):
    ss=set(h.sa)|set(h.sb);n=len(ss)
    if n<2:continue
    # Exactly complete pairwise carrier, hence each taxon is weighted equally.
    if len(h)!=n*(n-1)//2 or len({tuple(sorted(x)) for x in zip(h.sa,h.sb)})!=len(h):continue
    ix=pd.MultiIndex.from_tuples([(i,s) for s in ss]);z=status.reindex(ix)
    if z.endemic.isna().any():continue
    c=counts.loc[i,g]
    en=int(z.endemic.sum());st=int(z.strict.sum())
    row=dict(island_id=i,genus=g,block=h.block.iloc[0],origin=h.origin.iloc[0],agreement=bool(h.agreement.iloc[0]),volcanic=bool(h.volcanic.iloc[0]),measured_n=n,roster_n=int(c.roster_n),endemic_n=en,strict_n=st,roster_endemic=int(c.roster_endemic),roster_strict=int(c.roster_strict),coverage=n/c.roster_n,log_n=np.log1p(n),log_endemic=np.log1p(en),log_strict=np.log1p(st),log_roster_endemic=np.log1p(c.roster_endemic),log_roster_strict=np.log1p(c.roster_strict),log_roster=np.log1p(c.roster_n),log_cells=float(h.log_cells.mean()),age=np.log1p(geo.loc[i,'age_Ma']) if pd.notna(geo.loc[i,'age_Ma']) else np.nan,gate=gname,axis=ax,scope=scope)
    for y in context+ys:row[y]=float(h[y].mean())
    rr.append(row)
   z=pd.DataFrame(rr)
   if not len(z):continue
   car.append(z)
   for origin in ['all','oceanic','continental','oceanic_agreement','oceanic_volcanic']:
    a=z[z.origin.eq(origin)] if origin in ['oceanic','continental'] else z[z.origin.eq('oceanic')&z.agreement] if origin=='oceanic_agreement' else z[z.origin.eq('oceanic')&z.volcanic] if origin=='oceanic_volcanic' else z
    if not len(a):continue
    tag=f'{gname}/{ax}/{scope}/{origin}';coverage[tag]={'units':len(a),'species_incidence':int(a.measured_n.sum()),'endemic_incidence':int(a.endemic_n.sum()),'strict_incidence':int(a.strict_n.sum()),'islands':a.island_id.nunique(),'archipelagos':a.block.nunique(),'median_species':float(a.measured_n.median()),'median_coverage':float(a.coverage.median())}
    a=a.copy();a['fd_af']=(a.fd-a.fd.mean())*(a.af-a.af.mean());a['oceanic']=a.origin.eq('oceanic').astype(float);a['fd_oceanic']=(a.fd-a.fd.mean())*a.oceanic;a['af_oceanic']=(a.af-a.af.mean())*a.oceanic
    x=['fd','pool_log_visitors','log_cells','area','fragment','climate_heterogeneity','outer_gap','nearest_island']
    if origin=='all':x+=['oceanic','fd_oceanic']
    # Primary shared roster: conditional number of endemic taxa among exactly the
    # species with measured climate and focal floral axis. Not total origination.
    # Strict-only sample: all measured taxa endemic by definition; richness contrast
    # conditional on >=2 is descriptive and excludes singletons.
    for endpoint in (['log_endemic','log_strict','log_n'] if scope=='native' else ['log_n']):
     y=[endpoint]+ys
     xx=x+(['log_n'] if endpoint!='log_n' else [])
     fit(tag+'/'+endpoint+'/geo',a,y,xx)
     xx2=xx+['af','local_backup','fd_af']+(['af_oceanic'] if origin=='all' else [])
     b=a.dropna(subset=y+xx2)
     fit(tag+'/'+endpoint+'/af_common_base',b,y,xx)
     fit(tag+'/'+endpoint+'/af',b,y,xx2)
     if gname=='standard' and origin.startswith('oceanic'):fit(tag+'/'+endpoint+'/age',a,y,xx+['age'])
   if gname=='standard' and scope=='native':print(ax,[(k,x) for k,x in coverage.items() if k.startswith(f'{gname}/{ax}/{scope}/oceanic')],flush=True)
full=pd.concat(car,ignore_index=True);full.to_csv(O/'lineage_carrier.csv.gz',index=False)
r=dict(results=results,moments=mom,support=support,coverage=coverage,geology=dict(pair_count=len(q),agreement_pairs=int(q.agreement.sum()),oceanic_pairs=int(q.origin.eq('oceanic').sum()),oceanic_agreement_pairs=int((q.origin.eq('oceanic')&q.agreement).sum()),oceanic_volcanic_pairs=int((q.origin.eq('oceanic')&q.volcanic).sum())))
(O/'lineage_results.json.gz').write_bytes(gzip.compress(json.dumps(r,allow_nan=False,separators=(',',':')).encode(),mtime=0));print('models',len(mom),'attempts',len(results),flush=True)
