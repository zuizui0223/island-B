"""Observed focal breeding-system traits; no genus imputation or bagged hand-cross as autofertility."""
import argparse,pathlib,sys,zipfile,hashlib,json,io
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'b_own_db_radiation_v176'))
from carrier import readmaster,assurance,species
from restore_pairs import fs_source
def norm(x):return species(str(x).replace('_',' '))
def agg(q,val,group):return q.dropna(subset=['species',val,group]).groupby(['species',group])[val].median().groupby('species').median()
def direct_source(p):
 n,_=readmaster(p);natives=set(n.species);q=pd.read_csv(p/'v176_pairs.csv.gz');target=set(s for x in q.pair_key.unique() for s in x.split('|'))
 a,ar=assurance(p,n);f=fs_source(p)
 # Species direct fruit-set / seed-per-flower indices, separately from autonomous/open.
 a['AF_SFL']=f['Autofertility_index_SFL'];a['AF_rank']=a[['FS','Rodger','AF_SFL']].rank(pct=True).mean(axis=1)
 # GloPL bagged OUTCROSS is supplemented hand-cross not autonomous selfing.
 # Use the direct fruit-set natural/manual cross deficit, separate estimand.
 gpath=p/'v176_sources/v163/GloPL.csv';g=pd.read_csv(gpath,encoding='latin1',low_memory=False)
 assert len(g)==2969
 g['species']=g.Species_accepted_names.map(norm)
 g['study']=g.Author.astype(str)+'|'+g.Year.astype(str)
 for t in ['Sup','Bagout']:
  x=g['Natural_X_FS'];y=g[t+'_X_FS'];ok=x.between(0,1)&y.gt(0)&y.le(1)
  g[t+'_deficit']=np.where(ok,1-x/y,np.nan)
  # Retain negative outcomes (natural > supplemented). Ratio instability
  # bounded only for this sensitivity, not an alternate selfing measurement.
  g[t+'_deficit']=g[t+'_deficit'].clip(-1,1)
 for t in ['Sup','Bagout']:a=a.join(agg(g,t+'_deficit','study').rename('PL_'+t),how='outer')
 sources=[];aud={}
 with zipfile.ZipFile(p/'master.zip') as z:
  for name in ['meyer_2026_reproductive_traits','ferrer_2024_si_traits','pladias_czech_flora','razanajatovo_2016_reproductive_traits']:
   k=next(i for i in z.namelist() if '/'+name+'/trait_candidates.csv.gz' in i)
   d=pd.read_csv(z.open(k),compression='gzip',low_memory=False)
   d=d[d.name_match_method.eq('accepted_name_exact')&d.evidence_scope.eq('species_direct')&d.candidate_kind.eq('source_backed')&d.confidence.isin(['medium','high'])&d.source_url.notna()&d.source_record_id.notna()]
   d=d.assign(source=name);sources.append(d)
 d=pd.concat(sources,ignore_index=True)
 # Explicit mixed/variable cases deliberately excluded, no forced binarization.
 for field,code,mapping in [('self_incompatibility','SC',{'SC':1.,'SI':0.}),('mating_system','MS_selfing',{'obligate_selfing':1.,'predominantly_selfing':1.,'predominantly_outcrossing':0.}),('autonomous_selfing_capacity','auto_binary',{'autonomous':1.,'absent':0.})]:
  sub=d[d.trait_name.eq(field)].copy();sub['x']=sub.standardized_value.map(mapping)
  ss=sub.groupby('accepted_species').x.agg(lambda v:v.iloc[0] if v.notna().all() and v.nunique()==1 else np.nan).dropna()
  a=a.join(ss.rename(code),how='outer')
  for src,v in sub.groupby('source'):
   vv=v.groupby('accepted_species').x.agg(lambda a:a.iloc[0] if a.notna().all() and a.nunique()==1 else np.nan).dropna()
   a=a.join(vv.rename(code+'_'+src.split('_')[0]),how='outer')
  aud[code]={'records':len(sub),'unambiguous_species':len(ss),'ambiguous_or_conflicting_species':sub.accepted_species.nunique()-len(ss)}
 return q,n,a,target,{'base':ar,'categorical':aud,'glopl_source_sha256':hashlib.sha256(gpath.read_bytes()).hexdigest()}
def add_external(a,path):
 audit={}
 # additional records added only once verified against actual schema; no mixed
 # continuous outcrossing and self-compatibility indexes.
 m=path/'moeller_Database_BioGeo_mating.csv'
 if m.exists():
  d=pd.read_csv(m,encoding='latin1');print('MOELLER',d.shape,d.columns.tolist(),flush=True)
  d['species_name']=(d.genus.str.strip()+' '+d.species.str.strip()).map(norm);d['selfing_genetic','genetic_selfing']=1-pd.to_numeric(d['mean.tm'],errors='coerce');d.loc[~d.selfing_genetic.between(0,1),'selfing_genetic','genetic_selfing']=np.nan
  v=d.groupby('species_name').selfing_genetic.median().dropna()
  a=a.join(v.rename('selfing_genetic'),how='outer');audit['moeller']={'rows':len(d),'quantitative_species':len(v),'sha256':hashlib.sha256(m.read_bytes()).hexdigest()}
 m=path/'meyer_Input_Data_MS.xlsx'
 if m.exists():
  sha=hashlib.sha256(m.read_bytes()).hexdigest();assert sha=='d6f30a8ad728a3b1b3c8ac5a5143fb935ffc64a38ce06708f6f2df4331737647'
  d=pd.read_excel(m,'Data from large reviews');d.columns=d.columns.str.strip();d['ref']=d.ref.str.strip()
  series=[];rec={}
  for ref,code in [('Moeller et al 2017','Moeller'),('Prior and Busch','Prior'),('Whitehead et al','Whitehead')]:
   v=d[d.ref.eq(ref)].copy()
   # Whitehead block has shifted fields: numeric Tm in mating_system,
   # with explicit quant=TM in adjacent quant column; other two in quant.
   if code=='Whitehead':
    assert len(v)==741 and v['quant'].astype(str).str.strip().str.lower().eq('quant = tm').all();val=v.mating_system
   else:
    assert v.notes.astype(str).str.strip().str.lower().eq('quant = tm').all();val=v['quant']
   v['tm']=pd.to_numeric(val,errors='coerce');v['species']=v.genus_species.map(norm);v=v[v.tm.between(0,1)&v.species.notna()]
   x=(1-v.groupby('species').tm.median()).rename('genetic_'+code);series.append(x)
   rec[code]={'valid_exact_rows':len(v),'species':len(x)}
  c=pd.concat(series,axis=1);c['genetic_selfing']=c.mean(axis=1)
  c['genetic_sources']=c.notna().sum(axis=1)-1
  a=a.join(c,how='outer');audit['meyer_genetic']={'sha256':sha,'sources':rec,'union':int(c.genetic_selfing.count()),'note':'Species medians per review; equal review mean, overlapping reviews are not replication. Exact binomials only; no extrapolation to unmeasured populations.'}
 return a,audit
def add_focal(q,a):
 fields=[c for c in a if c!='assurance_rank']
 for field in fields:
  u=q.pair_key.str.split('|').str[0].map(a[field]);v=q.pair_key.str.split('|').str[1].map(a[field]);w=pd.concat([u,v],axis=1)
  n=w.notna().sum(axis=1);q['f_'+field+'_n']=n
  q['f_'+field+'_obs']=w.mean(axis=1)
  q['f_'+field+'_both']=w.mean(axis=1).where(n.eq(2))
  q['f_'+field+'_min']=w.min(axis=1).where(n.eq(2))
  q['f_'+field+'_diff']=(u-v).abs()
 return q
def contextual(q,n,a,p):
 from scipy.cluster.hierarchy import linkage,fcluster
 from scipy.spatial.distance import pdist
 geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str});r=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(r[:,0])*np.cos(r[:,1]),np.cos(r[:,0])*np.sin(r[:,1]),np.sin(r[:,0])];Z=linkage(pdist(xyz),method='complete')
 fields=[x for x in ['SC','MS_selfing','genetic_selfing','genetic_Moeller','genetic_Whitehead','genetic_Prior','AF_rank','PL_Sup','PL_Bagout'] if x in a]
 # Nonfocal-genus region context, instead of falsely designating a
 # geographically projected species measurement as an island measurement.
 rec=[]
 for dist in [250,500]:
  geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
  nr=n.assign(region=n.island_id.map(rm))[['region','species','genus']].drop_duplicates()
  nr=nr.merge(a[fields],left_on='species',right_index=True,how='inner')
  z=q[q.protocol.eq('range'+str(dist))]
  for region,dd in z.groupby('region'):
   vv=nr[nr.region.eq(region)]
   for genus in dd.genus.unique():
    x=vv[vv.genus.ne(genus)];r={'region':region,'genus':genus}
    for f in fields:
     y=x.dropna(subset=[f])
     if len(y)>=3 and y.genus.nunique()>=2:
      r['ctx_'+f]=y[f].mean();r['ctx_'+f+'_n']=np.log1p(len(y))
    rec.append(r)
 return q.merge(pd.DataFrame(rec),on=['region','genus'],how='left',validate='many_to_one')
def main(p):
 q,n,a,target,rec=direct_source(p)
 a,ar=add_external(a,p/'v177_sources');rec['external']=ar
 rec['species_support']={c:{'all':int(a[c].count()),'native':int(a.loc[a.index.isin(set(n.species)),c].count()),'focal':int(a.loc[a.index.isin(target),c].count())} for c in a}
 d=add_focal(q.copy(),a);d=contextual(d,n,a,p);assert d.pair_key.equals(q.pair_key) and d.protocol.equals(q.protocol)
 i=pd.read_csv(p/'v176_island_context.csv.gz');assert len(i)==len(d);d=pd.concat([d,i],axis=1)
 rec['panels']={}
 for prot,dd in d.groupby('protocol'):
  z={}
  for field in ['AF_rank','FS','Rodger','AF_SFL','SC','MS_selfing','auto_binary','PL_Sup','PL_Bagout','selfing_genetic','genetic_selfing']:
   c='f_'+field+'_obs';n0='f_'+field+'_n'
   if c not in dd:continue
   z[field]={'any':int(dd[c].count()),'both':int(dd[n0].eq(2).sum()),'one':int(dd[n0].eq(1).sum()),'unique_any':int(dd.loc[dd[c].notna(),'pair_key'].nunique()),'joint_color_guild':int(dd.dropna(subset=[c,'flower_color_augmented','global_guild']).shape[0]),'joint_color_guild_both':int(dd.loc[dd[n0].eq(2)].dropna(subset=[c,'flower_color_augmented','global_guild']).shape[0])}
  rec['panels'][prot]=z
  rec['panels'][prot]['context']={c:int(dd[c].count()) for c in dd if c.startswith('ctx_') and not c.endswith('_n')}
 print(json.dumps(rec['panels'],indent=2),flush=True)
 (p/'v177_focal_receipt.json').write_text(json.dumps(rec,indent=2));d.to_csv(p/'v177_pairs.csv.gz',index=False)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--private',type=pathlib.Path,required=True);main(ap.parse_args().private)
