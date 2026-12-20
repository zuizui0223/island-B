"""Use FD's pinned visitation source and B's floral reference. Private row-level inputs."""
from pathlib import Path
import itertools,pickle,json
from collections import Counter
import numpy as np,pandas as pd
from scipy.stats import hypergeom
from scipy.special import comb
from functools import lru_cache
root=Path('v35')
v=pd.read_csv(root/'visits.csv')
a=pd.read_csv('B3_space_v32.csv',keep_default_na=False)
a['plant']=a.accepted_species.str.lower();a=a.set_index('plant')
trees=pickle.load(open('v29/trees.pkl','rb'))[2]
anc={s.lower():v for s,v in trees['ALLMB'].items()}
@lru_cache(None)
def pdist(s,t):
 x,y=anc[s],anc[t];k=next(k for k in x if k in y);return x[k]+y[k]
axes=['flower_primary_color','floral_form','floral_symmetry']
profiles=pd.read_csv('v32/profiles.csv')
pairrows=[];focalrows=[];support=[]
for model,cols in [('legacy',axes),('six',axes+['petals','corolla','unit'])]:
 q=profiles[profiles.model.eq(model)]
 rare=set(q.loc[q.rare,'profile']);common=set(q.loc[q.genera>=26,'profile'])
 code=a[cols].apply(tuple,axis=1).to_dict()
 def hamming(x,y):return sum(i!=j for i,j in zip(code[x],code[y]))
 for key,g in v.groupby(['Study_id','year','Network_id','Latitude','Longitude']):
  st,yr,net,lat,lon=key
  info=g.iloc[0]
  rosters=g.groupby('plant').visitor.agg(set).to_dict()
  pool=set().union(*rosters.values());n=len(pool);p=len(rosters)
  if p<4 or n<5:continue
  meta=[model,st,yr,net,lat,lon,info.component,info.geo,info.land,info.broad,info.Bioregion,info.Sampling_method,p,n]
  families=g.drop_duplicates('visitor').set_index('visitor').family.to_dict()
  for x,y in itertools.combinations(sorted(rosters),2):
   A,B=rosters[x],rosters[y]; k,l=len(A),len(B);h=len(A&B)
   j=h/(k+l-h)
   lo=max(0,k+l-n);hi=min(k,l);xx=np.arange(lo,hi+1)
   j_null=float(np.sum(xx/(k+l-xx)*hypergeom.pmf(xx,n,k,l)))
   # Equal species weights by visitor family, Bray-Curtis similarity.
   ca,cb=Counter(families[z] for z in A),Counter(families[z] for z in B)
   f=sum(min(ca[z]/k,cb[z]/l) for z in ca.keys()&cb.keys() if isinstance(z,str))
   pairrows.append([*meta,x,y,hamming(x,y),int(x.split()[0]==y.split()[0]),k,l,j,j-j_null,f,pdist(x,y) if x in anc and y in anc else np.nan])
  for x,A in rosters.items():
   prof='/'.join(code[x]);category='rare' if prof in rare else ('common' if prof in common else 'other')
   others=set(rosters)-{x};near={y for y in others if hamming(x,y)<=1}
   counts=[sum(z in rosters[y] for y in near) for z in A]
   any_counts=[sum(z in rosters[y] for y in others) for z in A]
   # Probability that a recorded visitor has >=1 morphologically close alternative plant
   # in a fixed random sample of 3 other trait-characterized plant species.
   k=3
   standardized=np.mean([1-comb(len(others)-c,k)/comb(len(others),k) for c in counts])
   # Visitor redundancy proxy: proportion of visitor species with another recorded
   # species in the same family (distinct species, not inferred functional equivalence).
   fam=Counter(families[z] for z in A if isinstance(families[z],str))
   famredundancy=sum(v for v in fam.values() if v>=2)/len(A)
   focalrows.append([*meta,x,category,len(A),len(near),np.mean(counts),np.mean(np.array(counts)>0),standardized,np.mean(np.array(any_counts)>0),famredundancy])
keys='model study year net lat lon component geo land broad bioregion method nplants nvisitors'.split()
pairs=pd.DataFrame(pairrows,columns=keys+'plant_a plant_b distance congeneric k l jaccard adjusted family phylo'.split())
focal=pd.DataFrame(focalrows,columns=keys+'plant category degree near alternatives shared standardized any_shared family_redundancy'.split())
pairs.to_csv(root/'pairs.csv',index=False);focal.to_csv(root/'focal.csv',index=False)
print('PAIR SUPPORT',pairs.groupby(['model','geo','broad']).agg(pairs=('distance','size'),groups=('component','nunique'),webs=('net','nunique')).to_string())
print('RARE',focal.query("category=='rare'").groupby(['model','geo','broad']).agg(n=('plant','size'),plants=('plant','nunique'),groups=('component','nunique'),land=('land','nunique'),webs=('net','nunique'),shared=('shared','mean'),std=('standardized','mean')).to_string())
