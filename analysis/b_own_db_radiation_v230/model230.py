"""Observed pollination guild turnover, within-guild measured trait disparity,
and geographic plant turnover. No floral/guild or trait imputation.
"""
from pathlib import Path
import sys,itertools,json,gzip,hashlib
from functools import lru_cache
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v230_owner';O.mkdir(exist_ok=True)
for v in ['228','226','224','221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from model224 import G
from rates221 import geo_data
from tree221 import Tree
from model220 import fit,summary,support
from model228 import clean
# Each family uses the same physical trait within each guild; no cross-guild trait comparisons.
AXIS_GROUP={'bombus':'bee','non_bombus_bees':'bee','diptera':'fly','lepidoptera':'lep','flower_visiting_birds':'bird'}
FAMILIES={
 'mouth':{'bee':'bee_tongue','fly':'fly_proboscis','lep':'lep_proboscis','bird':'bird_bill'},
 'body':{'bee':'bee_itd','fly':'fly_length','bird':'bird_mass'},
 'body_wing':{'bee':'bee_itd','fly':'fly_length','bird':'bird_mass','lep':'lep_wingspan'},
 'direct_move_typical':{'bee':'bee_move_typical'},
 'direct_move_max':{'bee':'bee_move_max'},
 'bee_itd':{'bee':'bee_itd'},'bee_tongue':{'bee':'bee_tongue'},
 'fly_length':{'fly':'fly_length'},'fly_proboscis':{'fly':'fly_proboscis'},
 'lep_wingspan':{'lep':'lep_wingspan'},'lep_proboscis':{'lep':'lep_proboscis'},
 'bird_bill':{'bird':'bird_bill'},'bird_hwi':{'bird':'bird_hwi'},
 'mobility_class':{'fly':'fly_mobility_class','lep':'lep_mobility_class'},
}
def hav(a,b):
 p,q=np.radians([a.island_latitude,b.island_latitude]);d=np.radians(a.island_longitude-b.island_longitude)
 return 6371*2*np.arcsin(min(1,np.sqrt(np.sin((p-q)/2)**2+np.cos(p)*np.cos(q)*np.sin(d/2)**2)))
def main():
 geo,_=geo_data();ge=geo.set_index('island_id');n=pd.read_csv(P/'v216_owner/native216.csv.gz').drop_duplicates(['island_id','species']);nat=n.set_index(['island_id','species'])
 l=pd.read_csv(P/'v224_owner/named224.csv.gz');z=pd.read_csv(P/'v216_owner/named216.csv.gz').merge(l[['island_id','species','visitor_key','guild']].drop_duplicates(),on=['island_id','species','visitor_key','guild'],how='inner')
 z=clean(z[['island_id','study','species','genus','visitor_key','guild']].drop_duplicates())
 p=l[['island_id','species','genus','visitor_key','guild']].drop_duplicates().assign(study='island_pooled')
 t=pd.read_csv(O/'traits230.csv.gz');R={ax:dict(zip(q.key,q['rank'])) for ax,q in t.groupby('axis')};L={ax:dict(zip(q.key,q['log'])) for ax,q in t.groupby('axis')}
 @lru_cache(maxsize=250000)
 def distance(ax,a,b):
  # Exact one-dimensional Wasserstein of measured visitor distributions.
  # Null retains measured taxon identity & sample sizes, permutes morphology across observed union.
  kk=sorted(set(a)|set(b));aa=set(a);bb=set(b);w=np.array([float(k in aa)/len(aa)-float(k in bb)/len(bb) for k in kk])
  x=np.array([R[ax][k] for k in kk]);u=np.array([L[ax][k] for k in kk]);ix=np.argsort(x);dx=np.diff(x[ix]);obs=float(abs(np.cumsum(w[ix])[:-1])@dx)
  iu=np.argsort(u);raw=float(abs(np.cumsum(w[iu])[:-1])@np.diff(u[iu]))
  seed=int.from_bytes(hashlib.sha256((ax+'|'+','.join(kk)).encode()).digest()[:8],'big');rng=np.random.default_rng(seed)
  if len(w)<2 or np.allclose(w,0):return obs,raw,0.
  # Permute signed weights over sorted trait values (equivalent to permuting ranks over taxa).
  perm=np.argsort(rng.random((64,len(kk))),axis=1);nu=float((abs(np.cumsum(w[perm],axis=1)[:,:-1])@dx).mean())
  return obs,raw,nu
 @lru_cache(maxsize=150000)
 def pairmetrics(a,b):
  # a,b are sorted (guild, tuple of observed named taxa).
  a,b=dict(a),dict(b);da=sum(map(len,a.values()));db=sum(map(len,b.values()))
  ca={g:len(a.get(g,()))/da for g in G};cb={g:len(b.get(g,()))/db for g in G}
  overlaps={g:min(ca[g],cb[g]) for g in G if min(ca[g],cb[g])>0}
  total=sum(overlaps.values());idtv=1-sum(len(set(a[g])&set(b[g]))*min(1/da,1/db) for g in overlaps)
  gg=1-total;assert idtv>=gg-1e-9
  common=dict(guild_tv=gg,identity_tv=idtv,within_tax_mass=idtv-gg,shared_guild_mass=total)
  results={}
  for fam,axs in FAMILIES.items():
   eligible=0.;ms=[]
   for g,mass in overlaps.items():
    ax=axs.get(AXIS_GROUP.get(g))
    if ax is None:continue
    eligible+=mass;ma=tuple(k for k in a[g] if k in R[ax]);mb=tuple(k for k in b[g] if k in R[ax])
    cov=min(len(ma)/len(a[g]),len(mb)/len(b[g]))
    if ma and mb and cov>=.5:
     obs,raw,nu=distance(ax,ma,mb);ms.append((mass,obs,raw,nu,cov,min(len(ma),len(mb))))
   if not ms:continue
   w=np.array(ms);tot=w[:,0].sum();av=np.average(w[:,1:],weights=w[:,0],axis=0)
   if tot<.5*eligible:continue
   results[fam]=dict(within=av[0],within_rawlog=av[1],within_null=av[2],within_excess=av[0]-av[2],within_measured_mass=tot,eligible_mass=eligible,covered_fraction=tot/eligible,coverage=av[3],min_measured=w[:,5].min(),within_lower=av[0]*tot)
  return common,results
 trees={k:Tree(P/'v221_trees'/f'{k}.tre') for k in ['GBOTB','GBMB']}
 rows=[];base_rec={}
 for mode,d in [('pooled',p),('study',z)]:
  pools={k:w for k,w in d.groupby(['island_id','study'])}
  @lru_cache(maxsize=60000)
  def pool(i,stud,gens):
   w=pools[(i,stud)];w=w[~w.genus.isin(gens)]
   q=w[['visitor_key','guild']].drop_duplicates();N=len(q)
   if N<5 or w.genus.nunique()<3:return np.nan,np.nan
   c=q.guild.value_counts().to_numpy();return 1-sum(c*(c-1))/(N*(N-1)),np.log1p(N)
  # No climate complete-case filter, retain strictly defined native profiles.
  prof={}
  for (i,stud),w in pools.items():
   if i not in ge.index:continue
   pp={}
   for sp,y in w.groupby('species'):
    if (i,sp) not in nat.index:continue
    q=tuple(sorted((g,tuple(sorted(set(v.visitor_key)))) for g,v in y.groupby('guild')))
    if len(q):pp[sp]=q
   if pp:prof[(i,stud)]=pp
  gr={}
  for i,stud in prof:gr.setdefault((ge.loc[i].archipelago,ge.loc[i].ori,stud),[]).append(i)
  base=0
  for (block,origin,stud),islands in gr.items():
   for i,j in itertools.combinations_with_replacement(sorted(islands),2):
    a,b=prof[i,stud],prof[j,stud];gi,gj=ge.loc[i],ge.loc[j]
    pairlist=list(itertools.combinations(sorted(a),2)) if i==j else list(itertools.product(sorted(a),sorted(b)))
    if not pairlist:continue
    # Both molecular trees: distinct species must be dated, same species age is not fitted as zero.
    tree=trees['GBOTB'];pl=[(u,v) for u,v in pairlist if u==v or (u in tree.tips and v in tree.tips)]
    if not pl:continue
    px=[(u,v) for u,v in pl if u!=v];ages,sis=tree.pairage([u for u,v in px],[v for u,v in px]) if px else ([],[])
    dd={s:(float(age),bool(si)) for s,age,si in zip(px,ages,sis)}
    tree2=trees['GBMB'];px2=[(u,v) for u,v in px if u in tree2.tips and v in tree2.tips]
    ages2,sis2=tree2.pairage([u for u,v in px2],[v for u,v in px2]) if px2 else ([],[])
    dd2={s:(float(age),bool(si)) for s,age,si in zip(px2,ages2,sis2)}
    for u,v in pl:
     same=u==v;age,sister=dd[(u,v)] if not same else (np.nan,False)
     age2,sister2=dd2.get((u,v),(np.nan,False))
     gens=tuple(sorted(set((u.split()[0],v.split()[0]))));cong=len(gens)==1
     if not same and (not np.isfinite(age) or age<=0 or (not cong and age>20)):continue
     aa,bb=a[u],b[v];da=sum(len(x) for _,x in aa);db=sum(len(x) for _,x in bb)
     cm,mm=pairmetrics(aa,bb)
     if not mm:continue
     na,nb=nat.loc[(i,u)],nat.loc[(j,v)]
     known=bool(na.status_known and nb.status_known);strict=bool(na.strict and nb.strict);disj=bool(i!=j and (j,u) not in nat.index and (i,v) not in nat.index and not same)
     x1,y1=pool(i,stud,gens);x2,y2=pool(j,stud,gens)
     common=dict(mode=mode,study=stud,block=block,origin=origin,consensus=bool(gi.origin_gift=='oceanic' and gi.origin_manual=='oceanic' and gj.origin_gift=='oceanic' and gj.origin_manual=='oceanic'),i=i,j=j,pair=i+'|'+j,sa=u,sb=v,genus='|'.join(gens),between=i!=j,congener=cong,conspecific=same,sister=sister,sister2=sister2,age=age,age2=age2,logage=np.log(age) if not same else np.nan,strict=bool(strict and known),strict_known=known,disjoint=disj,separate=bool(disj and strict and known),degree=np.log1p(min(da,db)),min_degree=min(da,db),imbalance=abs(np.log1p(da)-np.log1p(db)),dist=np.log1p(hav(gi,gj)),fd=(x1+x2)/2,poolrich=(y1+y2)/2,**cm)
     for c in ['area','outer','frag250','het','relief']:common[c]=(gi[c]+gj[c])/2
     base+=1
     for fam,m in mm.items():rows.append(dict(common,family=fam,**m))
  base_rec[mode]={'eligible_pairs':base,'profiles':sum(len(x) for x in prof.values()),'islands':len(set(i for i,s in prof)),'studies':len(set(s for i,s in prof))}
  print(mode,base,'rows',len(rows),flush=True)
 d=pd.DataFrame(rows);d.to_csv(O/'pairs230.csv.gz',index=False)
 rec={'trait_sources':json.loads((O/'trait_receipt.json').read_text()),'base':base_rec,'families':{}}
 for (mode,fam),v in d.groupby(['mode','family']):
  rec['families'][mode+'/'+fam]={'rows':len(v),'distinct_pairs':v[['i','j','sa','sb']].drop_duplicates().shape[0],'plants':len(set(v.sa)|set(v.sb)),'islands':len(set(v.i)|set(v.j)),'blocks':v.block.nunique(),'oceanic_rows':int(v.consensus.sum()),'within':int((~v.between).sum()),'between':int(v.between.sum()),'same_between':int(v.conspecific.sum()),'separate':int(v.separate.sum()),'strict':int(v.strict.sum())}
 (O/'carrier230.json').write_text(json.dumps(rec,indent=2));print('receipt',len(d),len(rec['families']),flush=True)
if __name__=='__main__':main()
