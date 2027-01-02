"""Observed visitation expansion, strict pair audit, and geological sensitivity.
No inference of named visitors from functional-group records. Distinct observed
visitors are incidences, not abundance or pollination effectiveness.
"""
from pathlib import Path
import sys,json,gzip,re,itertools,hashlib
import numpy as np,pandas as pd
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v222_owner'
for v in ['221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from rates221 import getclim,geo_data,ENV,G,trait_maps
from tree221 import Tree
from model220 import fit,support,summary
G=G+['flower_visiting_reptiles']
def h(s):return hashlib.sha256(s.encode()).hexdigest()
def gap(a,b):return float(.5*np.sum((np.sqrt(a)-np.sqrt(b))**2))
def tv(a,b):return float(.5*np.sum(abs(a-b)))
def manual(n,g):
 # Positive observations only. Conservation-plan photograph documents floral use,
 # not demonstrated pollen transfer. Schiedea restored/experimental field sites
 # flagged separately and not merged into the primary natural-field cohort.
 items=[
 ('Angraecum striatum','Réunion','Zosterops borbonicus','flower_visiting_birds','10.1093/aob/mcl056','natural_field','pollination'),
 ('Angraecum bracteosum','Réunion','Phelsuma borbonica','flower_visiting_reptiles','French national Phelsuma action plan 2020–2029 fig.15C (Bègue et al. 2014 photo)','field_photo','flower_visit'),
 ('Hypericum lanceolatum','Réunion','Phelsuma borbonica','flower_visiting_reptiles','French national Phelsuma action plan 2020–2029 fig.15A (Sanchez & Probst 2017)','field_photo','flower_visit'),
 ('Trochetia granulata','Réunion','Phelsuma borbonica','flower_visiting_reptiles','French national Phelsuma action plan 2020–2029 fig.15B','field_photo','flower_visit'),
 ('Schiedea kaalae','Oahu','Pseudoschrankia brevipalpis','lepidoptera','10.1111/nph.14254','restored_experimental_field','pollination'),
 ('Schiedea hookeri','Oahu','Pseudoschrankia brevipalpis','lepidoptera','10.1111/nph.14254','restored_experimental_field','flower_visit')]
 a=pd.DataFrame(items,columns=['species','locality','visitor_name','guild','doi_source','context','relation'])
 print(g[g.geo_entity.str.contains('union|ahu',case=False,na=False)][['island_id','geo_entity','archipelago']].to_string(index=False),flush=True)
 lookup={'Réunion':'gshhg_2.3.7_h_4e427e144e9214d3f05a','Oahu':'gshhg_2.3.7_h_39d93d9066f02ff6dce3'}
 z=g[g.geo_entity.str.replace('[ʻ’]','',regex=True).str.contains('Oahu',case=False,na=False)]
 if len(z)==1:lookup['Oahu']=z.island_id.iloc[0]
 a['island_id']=a.locality.map(lookup)
 a=a.merge(n[['island_id','species','genus','plant_key']],on=['island_id','species'],how='left',validate='many_to_one')
 a['visitor_key']=a.visitor_name.map(lambda s:h('visitor:'+s))
 # Keep raw evidence, exact match ledger for primary.
 a.to_csv(O/'manual_links.csv',index=False)
 return a[a.plant_key.notna()&a.context.ne('restored_experimental_field')].copy()
def nc(n,p):
 a=pd.read_csv(O/'nc222_groups.csv');a['species']=a.species_raw.str.split().str[:2].str.join(' ')
 i='gshhg_2.3.7_h_b2f279839b24d5ac1507';a['island_id']=i
 a=a[a.row_checked&a.status.isin(['N','E'])].merge(n,on=['island_id','species'],how='inner',validate='many_to_one')
 groups=['thrips','neuropterans','beetle','honey_bee','leafcutter_bee','small_bee','wasp','ant','diptera','hawkmoth','gracillariid','micropterigid','other_moth','butterfly','bird']
 m=a.groupby('species')[groups].sum();m=m[m.sum(axis=1)>0]
 M=m.copy();coarse=pd.DataFrame({'thrips':M.thrips,'neuropterans':M.neuropterans,'beetle':M.beetle,'bee':M[['honey_bee','leafcutter_bee','small_bee']].sum(axis=1),'nonbee_hymenoptera':M[['wasp','ant']].sum(axis=1),'diptera':M.diptera,'lepidoptera':M[['hawkmoth','gracillariid','micropterigid','other_moth','butterfly']].sum(axis=1),'bird':M.bird})
 pr=coarse.div(coarse.sum(axis=1),axis=0);pres=coarse.gt(0).astype(float);pres=pres.div(pres.sum(axis=1),axis=0)
 q=p[p.block.eq('New Caledonia')&p.sa.isin(pr.index)&p.sb.isin(pr.index)].copy()
 q['nc_group_distance']=[gap(pr.loc[x].values,pr.loc[y].values) for x,y in zip(q.sa,q.sb)]
 q['nc_group_presence_distance']=[gap(pres.loc[x].values,pres.loc[y].values) for x,y in zip(q.sa,q.sb)]
 q.to_csv(O/'nc_sister_group.csv',index=False);coarse.to_csv(O/'nc_native_group.csv')
 print('NC',len(a),len(coarse),len(q),q[['sa','sb','nc_group_distance','nc_group_presence_distance']].to_string(index=False),flush=True)
 return {'validated_native_rows':len(a),'native_taxa_positive':len(coarse),'matched_endemic_taxa':int(a[a.strict].species.nunique()),'strict_sister_pairs':len(q),'group_distances':q.nc_group_presence_distance.tolist(),'count_weighted_distances':q.nc_group_distance.tolist()}
def globi(n,g):
 # Optional successful rerun source files. Strict polygon and exact native name.
 files=list((P/'v222_retry/globi').glob('*.csv'))
 if not files:return pd.DataFrame(columns=['island_id','species','genus','visitor_key','guild'])
 sys.path.insert(0,str(H.parent/'b_own_db_radiation_v193'))
 from point_join import exact_points
 z=pd.concat([pd.read_csv(f,low_memory=False) for f in files],ignore_index=True)
 for c in ['latitude','longitude']:z[c]=pd.to_numeric(z[c],errors='coerce')
 z=z.dropna(subset=['latitude','longitude','target_taxon_name','source_taxon_name'])
 z=z[z.interaction_type.isin(['visitsFlowersOf','pollinates','http://purl.obolibrary.org/obo/RO_0002622','http://purl.obolibrary.org/obo/RO_0002455'])]
 z['species']=z.target_taxon_name.astype(str).str.strip();z['visitor_name']=z.source_taxon_name.astype(str).str.strip()
 z=z[z.species.str.fullmatch(r'[A-Z][a-z-]+ [a-z-]+')&z.visitor_name.str.fullmatch(r'[A-Z][a-z-]+ [a-z-]+')&z.species.isin(n.species)]
 def guild(s):
  ss=str(s)
  if 'Bombus' in ss:return 'bombus'
  if any(c in ss for c in ['Apidae','Halictidae','Megachilidae','Colletidae','Andrenidae','Melittidae','Stenotritidae','Anthophila']):return 'non_bombus_bees'
  for c,k in [('Diptera','diptera'),('Lepidoptera','lepidoptera'),('Coleoptera','beetle'),('Hymenoptera','nonbee_hymenoptera'),('Aves','flower_visiting_birds'),('Chiroptera','flower_visiting_bats'),('Mammalia','mammal'),('Squamata','flower_visiting_reptiles')]:
   if c in ss:return k
  return None
 z['guild']=z.get('source_taxon_path',pd.Series('',index=z.index)).map(guild);z=z[z.guild.notna()]
 z=z.reset_index(drop=True);z['point_id']=z.index
 xy=exact_points(z[['point_id','longitude','latitude']],P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
 z=z.merge(xy,on='point_id',validate='one_to_one')
 z=z[z.island_id.isin(g.island_id)]
 z=z.merge(n[['island_id','species','genus','plant_key']],on=['island_id','species'],how='inner',validate='many_to_one')
 z['visitor_key']=z.visitor_name.map(lambda s:h('visitor:'+s))
 z.to_csv(O/'globi_joined.csv.gz',index=False)
 return pd.DataFrame(z[['island_id','species','genus','visitor_key','guild']]).drop_duplicates()
def main():
 n=pd.read_csv(P/'v216_owner/native216.csv.gz');g,ag=geo_data();geo=g.set_index('island_id')
 n=n.merge(g[['island_id','archipelago','ori','reg']],on='island_id',validate='many_to_one')
 fixed=pd.read_csv(P/'v221_owner/exclusive_sister_pairs.csv.gz').query("tree=='GBOTB'").copy()
 new_nc=nc(n,fixed)
 old=pd.read_csv(P/'v216_owner/named216.csv.gz')
 cols=['island_id','species','genus','visitor_key','guild']
 base=old[cols].drop_duplicates();man=manual(n,g);gl=globi(n,g)
 extra=pd.concat([man[cols],gl[cols]],ignore_index=True).drop_duplicates()
 base=base[base.island_id.isin(geo.index)&base.guild.isin(G)]
 c500,c1000=getclim()
 climate=c1000.set_index(['island_id','species'])[[e+'_res' for e in ENV]+['n_cells']].to_dict('index')
 m,_,_=trait_maps();a=['flower_primary_color','floral_symmetry'];sig={s:tuple(m[k][s] for k in a) for s in set(m[a[0]])&set(m[a[1]])}
 results={};mom={};summ={};allpaired=[]
 def add(tag,q,ys,xs,inter=[]):
  r,mm=fit(q,ys,xs,inter,'pair');results[tag]=r
  if mm:mom[tag]=mm
 tree=Tree(P/'v221_trees/GBOTB.tre')
 for label,l in [('baseline',base),('expanded',pd.concat([base,extra]).drop_duplicates())]:
  # Globally contradictory guild mappings cannot enter composition estimate.
  bad=l[['visitor_key','guild']].drop_duplicates();bad=set(bad[bad.visitor_key.duplicated(False)].visitor_key);l=l[~l.visitor_key.isin(bad)]
  l=l.merge(n[['island_id','species','status_known','strict','reg']],on=['island_id','species'],how='inner',validate='many_to_one')
  l=l[l.guild.isin(G)]
  if label=='expanded':l.to_csv(O/'named_expanded222.csv.gz',index=False)
  vv=l.groupby(['island_id','species']).visitor_key.agg(set).to_dict();ct=l.groupby(['island_id','species','guild']).visitor_key.nunique().unstack(fill_value=0).reindex(columns=G,fill_value=0);deg=ct.sum(axis=1);pr=ct.div(deg,axis=0);prof={k:x for k,x in zip(pr.index,pr.to_numpy())}
  f=fixed.copy();f['n1']=[len(vv.get((i,s),set())) for i,s in zip(f.i,f.sa)];f['n2']=[len(vv.get((i,s),set())) for i,s in zip(f.j,f.sb)]
  f['measured_gap']=[gap(prof[i,s],prof[j,t]) if (i,s) in prof and (j,t) in prof else np.nan for i,j,s,t in zip(f.i,f.j,f.sa,f.sb)]
  f['identity_gap']=[1-len(vv[i,s]&vv[j,t])/len(vv[i,s]|vv[j,t]) if (i,s) in vv and (j,t) in vv else np.nan for i,j,s,t in zip(f.i,f.j,f.sa,f.sb)]
  if label=='expanded':f.to_csv(O/'fixed_sisters222.csv.gz',index=False)
  summ[label]={'named_links':len(l),'plant_island_profiles':len(vv),'islands':int(l.island_id.nunique()),'blocks':int(l.reg.nunique()),'fixed_pairs':len(f),'fixed_both':int(f.measured_gap.notna().sum()),'fixed_both2':int((f.n1.ge(2)&f.n2.ge(2)).sum()),'fixed_between_both':int((f.between&f.measured_gap.notna()).sum()),'fixed_volcanic_sensitivity_n':int(f.block.ne('New Caledonia').sum()),'fixed_volcanic_both':int((f.block.ne('New Caledonia')&f.measured_gap.notna()).sum()),'fixed_pairs_observed':f[f.measured_gap.notna()][['block','between','age','n1','n2','measured_gap','identity_gap']].to_dict('records')}
  # Global congener carrier, both observed, separate intra/inter-island and actual sisters.
  # Nonfocal pool deliberately removes the entire focal genus.
  ls={i:w for i,w in l.groupby('island_id')};ctx={}
  def pool(i,gen):
   k=(i,gen)
   if k not in ctx:
    w=ls[i];w=w[w.genus.ne(gen)];v=w[['visitor_key','guild']].drop_duplicates();N=len(v)
    if N>=8 and w.genus.nunique()>=3 and w.species.nunique()>=5 and len(w)>=10:
     counts=v.guild.value_counts().reindex(G,fill_value=0).to_numpy();ctx[k]=(1-np.sum(counts*(counts-1))/(N*(N-1)),np.log1p(N),counts/N)
    else:ctx[k]=(np.nan,np.nan,np.full(len(G),np.nan))
   return ctx[k]
  d=n[n.status_known&n.species.isin(tree.tips)&pd.MultiIndex.from_frame(n[['island_id','species']]).isin(pr.index)].copy()
  rows=[]
  for (reg,gen),w in d.groupby(['reg','genus']):
   for x,y in itertools.combinations(w.itertuples(index=False),2):
    if x.species==y.species:continue
    i,j=x.island_id,y.island_id;s,t=x.species,y.species
    if (i,s)>(j,t):i,j,s,t=j,i,t,s;x,y=y,x
    gi,gj=geo.loc[i],geo.loc[j];fd1,r1,u=pool(i,gen);fd2,r2,v=pool(j,gen);cx=climate.get((i,s),{});cy=climate.get((j,t),{})
    clim=float(np.mean([(cx[k+'_res']-cy[k+'_res'])**2 for k in ENV])) if cx and cy else np.nan
    flor=float(np.mean([1-len(set(a.split('|'))&set(b.split('|')))/len(set(a.split('|'))|set(b.split('|'))) for a,b in zip(sig[s],sig[t])])) if s in sig and t in sig else np.nan
    d1,d2=len(vv[i,s]),len(vv[j,t]);lat1,lat2=np.radians([gi.island_latitude,gj.island_latitude]);dlon=np.radians(gj.island_longitude-gi.island_longitude)
    dist=6371*2*np.arcsin(min(1,np.sqrt(np.sin((lat1-lat2)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin(dlon/2)**2)))
    rows.append(dict(block=gi.archipelago,origin=gi.ori,genus=gen,pair=i+'|'+j,i=i,j=j,sa=s,sb=t,between=i!=j,strict=float(x.strict and y.strict),guild=gap(prof[i,s],prof[j,t]),visitor_tax=1-len(vv[i,s]&vv[j,t])/len(vv[i,s]|vv[j,t]),flower=flor,clim=clim,fd=(fd1+fd2)/2,poolrich=(r1+r2)/2,poolgap=tv(u,v),area=(gi.area+gj.area)/2,outer=(gi.outer+gj.outer)/2,frag=(gi.frag250+gj.frag250)/2,het=(gi.het+gj.het)/2,dist=np.log1p(dist),degree=np.log1p(min(d1,d2)),imbalance=abs(np.log1p(d1)-np.log1p(d2)),min_degree=min(d1,d2)))
  d=pd.DataFrame(rows);age,sister=tree.pairage(d.sa,d.sb);d['age']=age;d['sister']=sister;d=d[d.age.gt(.001)].copy();d['logage']=np.log(d.age);d['oceanic']=d.origin.eq('oceanic').astype(float)
  for meth,a0 in [('BM',0),('OU10',np.log(2)/10)]:
   den=2*d.age if not a0 else -np.expm1(-2*a0*d.age)/a0
   d['guild_'+meth]=np.log1p(2*d.guild/den)
   d['clim_'+meth]=np.log1p(d.clim/den)
  d['flower_rate']=np.log1p(d.flower/(2*d.age))
  if label=='expanded':d.to_csv(O/'direct_pairs222.csv.gz',index=False)
  for ori,z in [('all',d),('oceanic',d[d.origin.eq('oceanic')]),('oceanic_noNC',d[d.origin.eq('oceanic')&d.block.ne('New Caledonia')])]:
   for scale,w in [('within',z[~z.between]),('between',z[z.between])]:
    if w.empty:continue
    for gate,q in [('all',w),('both2',w[w.min_degree.ge(2)])]:
     if q.empty:continue
     tag=f'{label}/{ori}/{scale}/{gate}'
     summ[tag]={'support':support(q),'sisters':int(q.sister.sum()),'strict_pairs':int(q.strict.sum()),'mean_distances':{k:float(q[k].mean()) if q[k].notna().any() else None for k in ['guild','visitor_tax','flower','clim']}}
     geo_x=['logage','area','outer','frag','het','degree','imbalance']+(['dist','poolgap'] if scale=='between' else [])+(['oceanic'] if ori=='all' else [])
     for ys,sub in [(['strict','guild','visitor_tax'],'visitor'),(['strict','guild','flower'],'flower'),(['strict','guild_BM','clim_BM'],'BM'),(['strict','guild_OU10','clim_OU10'],'OU10')]:
      # Group by island-pair & genus AFTER common-complete selection.
      xx=geo_x+['fd','poolrich'];q0=q.dropna(subset=ys+xx)
      t=q0.groupby(['block','origin','genus','pair','i','j'],as_index=False)[ys+xx].mean()
      add(tag+'/'+sub,t,ys,xx)
      # Low-dimensional oceanic-only sensitivity, not full adjustment.
      if ori.startswith('oceanic'):
       xs=['fd','poolrich','logage','degree','area']+(['dist'] if scale=='between' else [])
       q1=q.dropna(subset=ys+xs);t1=q1.groupby(['block','origin','genus','pair','i','j'],as_index=False)[ys+xs].mean()
       add(tag+'/'+sub+'/light',t1,ys,xs)
  print(label,summ[label], 'pair rows',len(d),'fits',len(mom),flush=True)
 # Same climate/branching units under stricter geologic rule.
 d=pd.read_csv(P/'v221_owner/rates221.csv.gz',low_memory=False)
 c=pd.read_csv(P/'v221_owner/coverage221.csv.gz');d=d.merge(c[['tree','gate','scale','panel','i','genus','tree_cov']],on=['tree','gate','scale','panel','i','genus'],validate='one_to_one')
 d=d[d.origin.eq('oceanic')&d.panel.eq('climate')].copy()
 d['logn']=np.log(d.n);d['logage']=np.log(d.age)
 for c in ['branch','strict_branch','clim_BM','clim_OU10']:d[c+'_r']=np.log1p(10*d[c])
 for (tr,gt,sc),w in d.groupby(['tree','gate','scale']):
  for ori,q in [('current',w),('noNC',w[w.block.ne('New Caledonia')])]:
   xx=['area','outer','frag250','het','abs_lat','coverage','tree_cov','logn','logage','cells']+(['nearest'] if sc=='arch' else [])
   for meth in ['BM','OU10']:
    add(f'geo/{tr}/{gt}/{sc}/{ori}/{meth}',q,['strict_branch_r','branch_r','clim_'+meth+'_r'],xx)
 out={'receipt':{'new_manual_matched':len(man),'new_globi_matched':len(gl),'new_candidate_links':len(extra),'novel_keys_vs_all_old':int(extra[['island_id','species','visitor_key']].drop_duplicates().merge(old[['island_id','species','visitor_key']].drop_duplicates(),how='left',indicator=True)._merge.eq('left_only').sum()),'nc':new_nc,'fixed_sisters_total':len(fixed),'fixed_sisters_noNC':int(fixed.block.ne('New Caledonia').sum()),'source':'v216 native & named, v221 dated trees & climate, Kato & Kawakita 2004 Table 2, direct source records'},'summaries':summ,'models':results,'moments':mom}
 (O/'result222.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0));print('receipt',out['receipt'],'fits',len(mom),flush=True)
if __name__=='__main__':main()
