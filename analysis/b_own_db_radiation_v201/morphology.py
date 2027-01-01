"""Measured-only morphology reanalysis; estimated Safeguard tongues are never
included in the direct panel, including estimated primary-source BeeIT rows."""
import sys,pathlib,zipfile,gzip,json,functools
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from integrate import O,P,R,load,v
from morph import binom
from paired_excess import model
sys.path.insert(0,str(R/'b_own_db_radiation_v200'))
import flowers as fl
K=['island_id','genus','block'];PAIR=['island_id','genus','sa','sb']
def norm(s):return v.j.names(s)
def measured():
 S=P/'v201_sources';E=P/'v201_sources_fix'
 d=pd.read_csv(P/'v194_sources/bee_morphology_primary/Sup Table 4 Morphological Dataset Revised.csv',encoding='latin1',low_memory=False)
 d['name']=d.verbatimAcceptedNameUsage.map(binom)
 name=d[['acceptedNameUsageID','name']].dropna().drop_duplicates();name=name[name.acceptedNameUsageID.str.fullmatch('gbif:[0-9]+')];name=name[~name.acceptedNameUsageID.duplicated(keep=False)]
 d=d.merge(name.rename(columns={'name':'resolved'}),on='acceptedNameUsageID',how='left',validate='many_to_one')
 q=d[d.measurementType.eq('tongue length')&d.measurementUnit.eq('mm')&d.lifeStage.eq('adult')].copy()
 q['direct']=q.measurementMethod.str.contains('carefully dissected|fully stretched',case=False,na=False)
 q['estimated']=q.measurementMethod.str.contains('estimat|BeeIT',case=False,na=False)
 q['value']=pd.to_numeric(q.measurementValue,errors='coerce')
 q=q[q.resolved.notna()&(q.name.isna()|q.name.eq(q.resolved))&q.value.between(.05,60)&q.associatedReferences.notna()&q.sex.fillna('').str.lower().isin(['f','female','female (assumed)','worker',''])]
 a=q[q.direct&~q.estimated].groupby(['resolved','associatedReferences']).value.median().groupby('resolved').median()
 a.index.name='species'
 # Source metadata in 18032357 describes tongue length as ITD conversion.
 z=zipfile.ZipFile(S/'new_eu_traits/pollinator_traits_bees_hoverflies_repository.zip')
 def read(s):return pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith(s))),encoding='cp1252',low_memory=False)
 m=read('dwc_MOF_bees_hoverflies.csv');t=read('dwc_taxon_core_bees_hoverflies.csv')
 m=m.merge(t[['taxonID','scientificName','order','family']],on='taxonID',validate='many_to_one')
 m['species']=norm(m.scientificName);m['val']=pd.to_numeric(m.measurementValue,errors='coerce')
 sm=m[m.originalColumn.eq('TongueLength_F_mm')].dropna(subset=['species','val']);old=pd.read_csv(P/'v195_owner/safeguard_species_traits.csv.gz');u=sm[['species','val']].merge(old,on='species').dropna(subset=['tongue'])
 equal=int(np.isclose(u.val,u.tongue).sum())
 rec={'source_primary_tongue_qualified_rows':len(q),'direct_primary_rows':int((q.direct&~q.estimated).sum()),'estimated_primary_rows':int(q.estimated.sum()),'unclassified_primary_rows':int((~q.direct&~q.estimated).sum()),'direct_primary_species':len(a),'safeguard_new_female_overlap':len(u),'safeguard_identical':equal,'safeguard_tongue_provenance':'estimated using ITD conversion; excluded'}
 assert len(u)==1696 and equal==1696
 # Direct Zurich individual measurements; adult females, identified species,
 # used as a measurement source (not as island visitation data).
 za=zipfile.ZipFile(S/'zurich/RejiChacko_etal_2025_EnviDat.zip');p=pd.read_csv(za.open('06_trait_data/individual_traits.csv'));tx=pd.read_csv(za.open('04_taxonomic_data/taxa_checklist.csv'))
 p=p.merge(tx[['taxon','pollinator_group','order','family','taxon_rank']].drop_duplicates(),on='taxon',validate='many_to_one')
 p['species']=norm(p.taxon);p=p[p.species.notna()&p.taxon_rank.str.lower().eq('species')&p.adult.eq(1)&p.female.eq(1)]
 bp=p[p.pollinator_group.eq('Anthophila')&p.proboscis_length.gt(0)]
 b=bp.groupby('species').proboscis_length.median()
 # Hoverfly proboscis is sum of actual measured anatomical components.
 # Exclude incomplete anatomical measurements and round-off >0.003 mm.
 cols=['fulcrum_length','prementum_length','labellum_lenght']
 hp=p[p.pollinator_group.eq('Hoverflies')&p[cols].gt(0).all(axis=1)&p.proboscis_length.gt(0)&(p[cols].sum(axis=1)-p.proboscis_length).abs().le(.003)]
 fly=hp.groupby('species').proboscis_length.median()
 rec['zurich_hoverfly_complete_components_species']=len(fly)
 # Additional source if separately verified exact measurement column/reference.
 rec['zurich_direct_female_bee_species']=len(b);rec['zurich_direct_rows']=len(bp)
 bee=pd.concat([a,b]).groupby(level=0).median()
 # Hawkmoth measured proboscis and wing lengths from Table S2 (not estimates).
 f=next((E/'hawkmoths_S2').glob('*.xlsx'));s=pd.read_excel(f,sheet_name='Couch_Measurements');h=pd.read_excel(f,sheet_name='KawaharaHamilton_Measurements')
 s['species0']=norm(s.Genus+' '+s.species.astype(str));h['species0']=norm(h.Genus+' '+h.species.astype(str))
 x=[]
 for c in [c for c in s if str(c).startswith('PL (mm) #')]:
  x.append(pd.DataFrame({'species':s.species0,'value':pd.to_numeric(s[c],errors='coerce')}))
 x.append(pd.DataFrame({'species':h.species0,'value':pd.to_numeric(h['Proboscis Length (mm)'],errors='coerce')}))
 x=pd.concat(x);x=x[x.species.notna()&x.value.gt(0)&x.value.lt(500)]
 moth=x.groupby('species').value.median();rec['hawkmoth_measured_species']=len(moth);rec['hawkmoth_positive_measurements']=len(x)
 # Direct bill measurements in Dalsgaard source, different organ; separate panel.
 z=P/'v200_extra/hummingbird_mirror'
 rec['direct_bee_union_species']=len(bee)
 # ITD is separately labeled recorded body size; new source metadata confirms
 # measurements with positive n, while tongue function is explicitly estimated.
 mi=m[m.originalColumn.eq('ITD_F_mm')].copy();mi['n']=pd.to_numeric(mi.measurementRemarks,errors='coerce')
 itd=mi[mi.species.notna()&mi.val.between(.05,50)&mi.n.gt(0)].groupby('species').val.median()
 olditd=pd.read_csv(P/'v195_owner/combined_species_traits.csv.gz').set_index('species').itd.dropna()
 itd=pd.concat([itd,olditd]).groupby(level=0).median()
 rec['recorded_bee_itd_species']=len(itd)
 for k,ss in [('direct_bee_tongue',bee),('direct_hawkmoth_tongue',moth),('direct_hoverfly_proboscis',fly),('recorded_bee_itd',itd)]:
  pd.DataFrame({'species':ss.index,'value':ss.values,'visitor_key':[v.j.ident('visitor',s) for s in ss.index]}).to_csv(O/f'{k}_traits.csv.gz',index=False)
 return {'direct_bee_tongue':(bee,['bombus','non_bombus_bees']),'direct_hawkmoth_tongue':(moth,['lepidoptera']),'direct_hoverfly_proboscis':(fly,['diptera']),'recorded_bee_itd':(itd,['bombus','non_bombus_bees'])},rec
def main():
 ts,rec=measured();print(rec,flush=True)
 n,l,reg=load();pairs=pd.read_csv(O/'pairs.csv.gz',low_memory=False);old=pd.read_csv(P/'v199_owner/pairs.csv.gz',low_memory=False)
 pairs=pairs.merge(old[PAIR].assign(frozen=True),on=PAIR,how='left',validate='one_to_one');pairs['frozen']=pairs.frozen.eq(True)
 F,_=fl.get_traits();e=pd.read_csv(P/'v200_owner/extra_flower_traits.csv.gz')
 for k,x in e.groupby('axis'):F[k]=x.set_index('species').value
 fs=['nhm_tube','literature_tube','flores_corolla_depth','hummingbird_effective_corolla','canary_max_flower_length','nectar_daily_sugar']
 results={};mom={};support={}
 def fit(k,z,y,tt,focus,K0=K,within=False):
  z=z.dropna(subset=[y]+tt).groupby(K0)[[y]+tt].mean().reset_index()
  if within:
   z=z[z.groupby('genus').island_id.transform('size').gt(1)].copy()
   for c in [y]+tt:z[c]-=z.groupby('genus')[c].transform('mean')
  if not len(z):return
  a,b=model(z,y,tt,focus);results[k]=a
  if b is not None:mom[k]=b
 for tag,(traits,guilds) in ts.items():
  m=l[l.visitor_key.map(reg).isin(guilds)].copy()
  tr=pd.Series(np.log(traits.values),index=[v.j.ident('visitor',s) for s in traits.index])
  m['value']=m.visitor_key.map(tr);q={};pools={}
  for k,w in m.groupby(['island_id','species']):
   z=w[['visitor_key','value']].drop_duplicates();x=z.value.dropna().to_numpy()
   if len(x):q[k]=(x,len(z))
  pools={i:w[['genus','visitor_key','value']].drop_duplicates() for i,w in m.groupby('island_id')}
  @functools.lru_cache(None)
  def pool(i,g):
   if i not in pools:return (np.array([]),0)
   w=pools[i];w=w[w.genus.ne(g)][['visitor_key','value']].drop_duplicates()
   return w.value.dropna().to_numpy(),len(w)
  rr=dict(network_group_species=m.visitor_key.nunique(),measured_network_species=m[m.value.notna()].visitor_key.nunique(),observed_profiles=len(q),observed_profile_islands=len({i for i,s in q}),profiles_m2=sum(len(x)>=2 for x,nt in q.values()),qualified_profiles_m2=sum(len(x)>=2 and len(x)/nt>=.5 for x,nt in q.values()))
  rec[tag]=rr;rows=[]
  for z in pairs.itertuples(index=False):
   i,h=z.island_id.split('|');a=q.get((i,z.sa));b=q.get((h,z.sb))
   if a is None or b is None:continue
   x,na=a;y,nb=b;u,nu=pool(i,z.genus);w,nw=pool(h,z.genus)
   r=dict(island_id=z.island_id,genus=z.genus,sa=z.sa,sb=z.sb,degree=min(len(x),len(y)),coverage=min(len(x)/na,len(y)/nb),pool_n=min(len(u),len(w)),morph_pool_coverage=min(len(u)/max(1,nu),len(w)/max(1,nw)),difference=float(y.mean()-x.mean()))
   if min(len(u),len(w))>=3:
    r['fd_measured']=(np.var(u,ddof=1)+np.var(w,ddof=1))/2
    r['shift_excess']=r['difference']-(w.mean()-u.mean())
    r['logpool']=np.log1p(min(len(u),len(w)));r['logmorph']=np.log1p(r['degree'])
    for k in [2,3]:
     if r['degree']>=k:r[f'excess{k}']=v.energy(x,y,k)-v.energy(u,w,k)
   rows.append(r)
  if not rows:continue
  p=pd.DataFrame(rows).merge(pairs,on=PAIR,validate='one_to_one');p.to_csv(O/f'{tag}_pairs.csv.gz',index=False)
  diff=p[~p.conspecific].copy()
  for k in [1,2,3]:
   for lab,z in [('expanded',diff[diff.degree.ge(k)]),('strict',diff[diff.degree.ge(k)&diff.strict]),('qualified',diff[diff.degree.ge(k)&diff.coverage.ge(.5)&diff.pool_n.ge(3)&diff.morph_pool_coverage.ge(.3)]),('strict_qualified',diff[diff.degree.ge(k)&diff.coverage.ge(.5)&diff.pool_n.ge(3)&diff.morph_pool_coverage.ge(.3)&diff.strict])]:
    key=f'{tag}/{k}/{lab}';support[key]=v.cov(z)
    if k>=2 and f'excess{k}' in z and lab=='qualified':
     fit(key+'/FD',z,f'excess{k}',['fd_measured','log_distance','logpool','logmorph'],['fd_measured','mean'])
     fit(key+'/terrain',z,f'excess{k}',['fd_measured','log_distance','logpool','logmorph','fragment','climate_heterogeneity'],['fd_measured','mean'])
    for f in fs:
     t=F[f];w=z[z.sa.isin(t.index)&z.sb.isin(t.index)]
     support[key+'/'+f]=v.cov(w)
     if k==2 and lab=='qualified' and len(w):
      w=w.copy();w['flower_delta']=np.log(w.sb.map(t))-np.log(w.sa.map(t))
      fit(key+'/'+f+'/direction',w,'shift_excess',['flower_delta','fd_measured','log_distance','logpool','logmorph'],['flower_delta','fd_measured'])
  local=[];geo=pd.read_csv(P/'corrected_geo.csv',dtype={'island_id':str}).drop_duplicates('island_id').set_index('island_id')
  for (i,s),(x,nt) in q.items():
   g=s.split()[0];u,nu=pool(i,g)
   if i not in geo.index or len(x)<2 or len(x)/nt<.5 or len(u)<3 or len(u)/max(1,nu)<.3:continue
   local.append(dict(island_id=i,genus=g,block=geo.loc[i,'spatial_block'],species=s,residual=x.mean()-u.mean(),fd_measured=np.var(u,ddof=1),logmorph=np.log1p(len(x)),logpool=np.log1p(len(u))))
  a=pd.DataFrame(local);a.to_csv(O/f'{tag}_local.csv.gz',index=False)
  if len(a):
   for f in fs:
    t=F[f];z=a[a.species.isin(t.index)].copy();z['flower']=np.log(z.species.map(t));support[tag+'/local/'+f]=dict(v.cov(z),species=z.species.nunique())
    fit(tag+'/local/'+f,z,'residual',['flower','fd_measured','logmorph','logpool'],['flower','fd_measured'])
    fit(tag+'/local/'+f+'/within_genus',z,'residual',['flower','fd_measured','logmorph','logpool'],['flower'],within=True)
  print(tag,rr,{k:x for k,x in support.items() if k.startswith(tag) and k.endswith(('/qualified','/strict_qualified'))},flush=True)
 out=dict(receipt=rec,support=support,results=results,moments=mom)
 (O/'measured_results.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0));print('fit',len(mom),flush=True)
if __name__=='__main__':main()
