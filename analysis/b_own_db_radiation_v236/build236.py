"""Native roster, exact tree partitions and observed functional opportunity.
Private inputs only. Never push membership or species-level records."""
from pathlib import Path
import sys,json,zipfile,collections,os
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.spatial.distance import pdist
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v236_owner';O.mkdir(exist_ok=True)
for v in ['226','224','221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from tree221 import Tree
from rates221 import geo_data,getclim,ENV
from model226 import Pools
from model220 import fit
def maps():
 z=zipfile.ZipFile(P/'restore_v197/v197_experiments.zip')
 r=pd.read_csv(z.open('rodger/S3_pc_publish.csv'),encoding='latin1',low_memory=False)
 r=r[r.alien.eq('native')].copy();r['species']=r['genus.species'].str.replace('_',' ',regex=False)
 # Independent fruit and seed endpoints; zero open is not estimable.
 out={}
 for key,ends in [('fruit',['fs']),('seed',['spfr','spofl','spofr','spfl','spp'])]:
  a=[]
  for e in ends:
   w=r[['species','study',f'auto.{e}.x',f'open.{e}.x']].dropna().copy()
   w=w[(w.iloc[:,2]>=0)&(w.iloc[:,3]>0)]
   w['retained']=(w.iloc[:,2]/w.iloc[:,3]).clip(0,1)
   a.append(w[['species','study','retained']])
  out[key]=pd.concat(a).groupby(['species','study']).retained.median().groupby('species').median().to_dict()
 z=zipfile.ZipFile(P/'master.zip')
 d=pd.read_csv(z.open('tmp/all_master_trait_ledger/all_species_trait_value_channels.csv.gz'),compression='gzip',low_memory=False)
 d=d[d.field.eq('pollination_guild')&d.selected_origin.eq('reported')]
 # Animal versus wind-only mode, NOT dependence; ambiguous mixed or self excluded.
 ani={'bees','bumblebees','birds','butterflies','flies','moths'}
 out['mode']={s:0. if k in ani else 1. for s,k in zip(d.species,d.reported_value) if k in ani|{'wind'}}
 d=pd.DataFrame(json.loads(zipfile.ZipFile('/mnt/data/island_DB2_v24_source_repair_checkpoint_20270102.zip').read('run40/integrated/owner_direct_plus_source.json')))
 d=d[d.resolved_for_primary.eq(True)]
 x=d[d.trait_name.eq('autonomous_selfing_capacity')]
 out['capacity']={s:0. if k=='absent' else 1. for s,k in zip(x.accepted_species,x.canonical_signature) if k in ('absent','autonomous')}
 fl={k:w.set_index('accepted_species').canonical_signature.to_dict() for k,w in d.groupby('trait_name') if k in ['flower_primary_color','floral_symmetry','floral_form','tube_depth_class','flower_size_class']}
 a=pd.read_csv(P/'restore_v212/v212_owner/raz_bag_cross.csv.gz')
 af=dict(zip(a.species,a.value))
 return out,fl,af
def categorical(values):
 a=[x for x in values if np.isfinite(x)]
 if not len(a):return 'unknown',0
 if all(x<=.2 for x in a):return 'D',len(a)
 if all(x>=.8 for x in a):return 'I',len(a)
 return 'mixed',len(a)
def tree_groups(t,sp):
 # Exact full-backbone monophyletic observed native clades, same genus.
 cnt=collections.Counter()
 for s in sp:
  x=t.tips[s]
  while x>=0:
   cnt[x]+=1;x=int(t.p[x])
 q=collections.defaultdict(list)
 for s in sp:
  x=t.tips[s]
  while t.p[x]>=0 and cnt[int(t.p[x])]==t.nleaf[int(t.p[x])]:x=int(t.p[x])
  q[x].append(s)
 assert sorted(sum(q.values(),[]))==sorted(sp)
 return q
def jacc(a,b):
 a=set(a.split('|'));b=set(b.split('|'));return 1-len(a&b)/len(a|b)
def main():
 n=pd.read_csv(P/'v216_owner/native216.csv.gz').drop_duplicates(['island_id','species'])
 n=n[n.species.str.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+')].copy()
 geo,ag=geo_data();geo=geo.set_index('island_id');ag=ag.set_index('reg')
 n=n.merge(geo[['archipelago','ori','reg']].reset_index(),on='island_id',how='left',validate='many_to_one')
 n['island_block']=n.archipelago.fillna(n.island_id)
 # all islands for stage inventory, documented origin subset for inference
 traits,fl,af=maps();print('traits', {k:len(v) for k,v in traits.items()},flush=True)
 c500,c1000=getclim();ce=[e+'_res' for e in ENV]
 l=pd.read_csv(P/'v224_owner/named224.csv.gz');l=l[['island_id','species','genus','visitor_key','guild']].drop_duplicates()
 # update by already reconciled observations, retaining only non-conflicting guilds
 g=l[['visitor_key','guild']].drop_duplicates();bad=set(g[g.visitor_key.duplicated(False)].visitor_key);l=l[~l.visitor_key.isin(bad)]
 pools=Pools(l,['island_id'])
 vv=l.groupby(['island_id','species','guild']).visitor_key.nunique().unstack(fill_value=0)
 deg=vv.sum(axis=1);vv=vv.div(deg,axis=0);vv['degree']=deg;vv=vv.reset_index()
 guildcols=[x for x in vv if x not in ['island_id','species','degree']]
 # Build species-by-unit niche tables on actual observed profiles; never fill missing guild profiles.
 nd=n.merge(c500[['island_id','species']+ce+['n_cells']],on=['island_id','species'],how='left',validate='one_to_one').merge(vv,on=['island_id','species'],how='left',validate='one_to_one')
 rosters={i:w for i,w in n.groupby('island_id')}
 @lru_cache(None)
 def ctx(i,gen):
  p=pools.pool((i,),(gen,))
  w=rosters[i];w=w[w.genus.ne(gen)].copy();w['af']=w.species.map(af);a=w.dropna(subset=['af'])
  if p is None or a.genus.nunique()<3:return None
  return {k:p[k] for k in ['fd','backup','backup_excess','pooldegree','poolrich']}|{'af':float(a.groupby('genus').af.mean().mean()),'af_n':len(a)}
 records=[];nr=[];rec={};members={}
 # Fast exact partition using native incidence dictionaries; no per-unit pandas slicing.
 from collections import defaultdict
 n0=n[['island_id','species','genus','status_known','strict','reg','ori','island_block']]
 for sc in ['island','arch']:
  groups=defaultdict(dict);meta={};locations=defaultdict(set);resident=defaultdict(set)
  for x in n0.itertuples(index=False):
   u=x.island_id if sc=='island' else x.reg
   if pd.isna(u):continue
   k=(u,x.genus);z=groups[k];k0,s0=z.get(x.species,(True,False))
   z[x.species]=(k0 and x.status_known,s0 or x.strict)
   meta[u]=(x.ori if pd.notna(x.ori) else 'unknown',x.island_block)
   locations[k].add(x.island_id);resident[u].add(x.species)
  for version in ['genus','GBOTB','GBMB']:
   t=None
   if version!='genus':
    t=Tree(P/'v221_trees'/f'{version}.tre');t.nleaf=np.zeros(len(t.p),int);t.nleaf[t.leaf]=1;t.childmap=defaultdict(list)
    for j in range(1,len(t.p)):t.childmap[int(t.p[j])].append(j)
    for j in range(len(t.p)-1,0,-1):t.nleaf[t.p[j]]+=t.nleaf[j]
   sub=0;total=0
   for (u,gen),z in groups.items():
    sp=list(z) if t is None else [s for s in z if s in t.tips]
    if not sp:continue
    gg0={-1:sp} if t is None else tree_groups(t,sp)
    origin,block=meta[u]
    for node,ss in gg0.items():
     kind={'scale':sc,'tree':version,'pair':u,'i':u,'j':u,'block':block,'origin':origin,'genus':gen,'n':len(ss),'roster':len(z),'known':sum(z[s][0] for s in ss),'strict':sum(z[s][1] for s in ss),'node':node,'stem_age':float(t.height-t.dep[t.p[node]]) if t is not None and t.p[node]>=0 else np.nan}
     for k,m in traits.items():
      state,nt=categorical([m.get(s,np.nan) for s in ss]);kind[k]=state;kind[k+'_n']=nt
     if t is not None:
      par=int(t.p[node]);other=t.childmap[par] if par>=0 and t.children[par]==2 else []
      if len(other)==2:
       sib=other[0] if other[1]==node else other[1]
       if t.children[sib]==0:
        name=t.lab[sib].replace('_',' ') if t.lab[sib] else ''
        if name not in resident[u] and name in native_species:
         for k,m in traits.items():kind['sister_'+k]=categorical([m.get(name,np.nan)])[0]
     records.append(kind);total+=len(ss);sub+=1
     if len(ss)>=2 and any((i,) in pools.tables for i in locations[(u,gen)]):
      members.setdefault((sc,u,gen),[]).append((kind,ss))
   rec[sc+'/'+version]={'units':sub,'species_unit_incidences':total}
   print(sc,version,sub,total,flush=True)
  del groups,locations,resident
 pd.DataFrame(records).to_csv(O/'lineages.csv.gz',index=False)
 rec['native']={'islands':int(n.island_id.nunique()),'species':int(n.species.nunique()),'incidences':len(n),'strict_incidences':int(n.strict.sum()),'geo_islands':int(n[n.reg.notna()].island_id.nunique()),'assay_species':{k:len(m) for k,m in traits.items()}}
 (O/'build_receipt.json').write_text(json.dumps(rec,indent=2));print('stage saved',flush=True)
 # Only form pandas niche groups with actual network context and at least 2 lineage members.
 for sc,key in [('island','island_id'),('arch','reg')]:
  keys={(u,g) for sc0,u,g in members if sc0==sc}
  d=nd if sc=='island' else nd[nd.reg.notna()]
  d=d[[ (u,g) in keys for u,g in zip(d[key],d.genus)]]
  for (u,gen),w in d.groupby([key,'genus'],sort=False):
   if sc=='island':
    if u not in geo.index:continue
    z=w.set_index('species');gg=geo.loc[u];islands=[u]
   else:
    z=w.groupby('species').agg({**{a:'mean' for a in ce+guildcols+['n_cells']},'degree':'min','strict':'max','status_known':'all'})
    gg=ag.loc[u];islands=w.island_id.unique().tolist()
   cc=[ctx(i,gen) for i in islands if i in rosters and (i,) in pools.tables];cc=[x for x in cc if x is not None]
   if not cc:continue
   co={k:float(np.mean([x[k] for x in cc])) for k in cc[0]};co['network_coverage']=len(cc)/len(islands)
   geom={k:float(gg[k]) for k in ['area','outer','frag250','het','nearest','abs_lat']}
   for kind,ss in members[(sc,u,gen)]:
    a=z.loc[ss];base=kind|co|geom
    for panel in ['climate','guild','flower','joint']:
     b=a[a.status_known].copy()
     if panel in ('climate','joint'):b=b.dropna(subset=ce)
     if panel in ('guild','joint'):b=b[b.degree.ge(2)].dropna(subset=guildcols)
     if panel=='flower':b=b.loc[[s for s in b.index if all(s in fl.get(k,{}) for k in ['flower_primary_color','floral_symmetry'])]]
     if len(b)<2:continue
     out=base|{'panel':panel,'sample_n':len(b),'sample_strict':int(b.strict.sum()),'sample_cov':len(b)/len(a)}
     if panel in ('climate','joint'):out['clim']=float(pdist(b[ce],metric='sqeuclidean').mean()/len(ce))
     if panel in ('guild','joint'):out['guild']=float(pdist(np.sqrt(b[guildcols]),metric='sqeuclidean').mean()/2)
     if panel=='flower':
      ssb=b.index.tolist();axes=['flower_primary_color','floral_symmetry'];out['flower']=float(np.mean([jacc(fl[k][x],fl[k][y]) for j,x in enumerate(ssb) for y in ssb[j+1:] for k in axes]))
     nr.append(out)
   # incremental collection kept private
  print('niches',sc,len(nr),flush=True)
 pd.DataFrame(nr).to_csv(O/'niches.csv.gz',index=False)
 rec['native']['niche_rows']=len(nr);(O/'build_receipt.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':
 native_species=set(pd.read_csv(P/'v216_owner/native216.csv.gz',usecols=['species']).species);main()
