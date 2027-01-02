"""B v220: island assemblage turnover, shared species carrier.
Exact owner DB, no extrapolation from global visitor networks to local links."""
from pathlib import Path
import sys,json,math,itertools,collections,functools
import numpy as np,pandas as pd
P=Path('private_inputs');O=P/'v220_owner';H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent/'b_own_db_radiation_v216'))
from traits216 import trait_maps
from collections import Counter
def norm(c):
 s=sum(c.values());return {k:v/s for k,v in c.items()} if s else {}
def tv(a,b):return .5*sum(abs(a.get(k,0)-b.get(k,0)) for k in a.keys()|b.keys())
def avgprof(ids,prof):
 c=Counter()
 for s in ids:c.update(prof[s])
 return {k:v/len(ids) for k,v in c.items()}
@functools.lru_cache(maxsize=100000)
def dist(a,b):
 return np.mean([1-len(set(x.split('|'))&set(y.split('|')))/len(set(x.split('|'))|set(y.split('|'))) for x,y in zip(a,b)])
def cross(c,d):
 return sum(v*w*dist(a,b) for a,v in c.items() for b,w in d.items())/(sum(c.values())*sum(d.values()))
def poolnull(u,sg):
 c=Counter(sg[s] for s in u);n=len(u)
 return sum(v*w*dist(a,b) for a,v in c.items() for b,w in c.items())/(n*(n-1))
def hav(a,b):
 p,q=np.radians([a.lat,b.lat]);d=np.radians(b.lon-a.lon)
 return 6371*2*np.arcsin(min(1,np.sqrt(np.sin((p-q)/2)**2+np.cos(p)*np.cos(q)*np.sin(d/2)**2)))
def main():
 n=pd.read_csv(P/'v216_owner/native216.csv.gz').drop_duplicates(['island_id','species'])
 g=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').drop_duplicates('island_id');g=g[g.origin.notna()&g.archipelago.notna()&g.strict_area.eq(1)]
 g['ori']=np.where(g.origin.eq('oceanic'),'oceanic','continental')
 ge=pd.read_csv(P/'corrected_geo.csv',usecols=['island_id','area_km2','island_latitude','island_longitude','distance_to_continent_km']).rename(columns={'island_latitude':'lat','island_longitude':'lon'})
 t=pd.read_csv(P/'island_raster_metrics_v1461.csv.gz');vc=['bio1_var','bio4_var','bio12_var','bio15_var'];z=np.log1p(t[vc].clip(lower=0));t['het']=((z-z.mean())/z.std()).mean(axis=1,skipna=False)
 g=g.merge(ge,on='island_id',validate='one_to_one').merge(t[['island_id','frag250','frag500','het','elev_p10','elev_p90','mask_area_fraction','dem_polygon_fraction','climate_polygon_fraction']],on='island_id',how='left',validate='one_to_one')
 n=n[n.island_id.isin(g.island_id)];g=g[g.island_id.isin(n.island_id)]
 roster={i:{j:set(x.species) for j,x in w.groupby('genus')} for i,w in n.groupby('island_id')}
 status=n.set_index(['island_id','species'])[['strict','status_known']].to_dict('index')
 m,_,tr=trait_maps();a=['flower_primary_color','floral_symmetry'];sg={s:tuple(m[k][s] for k in a) for s in set(m[a[0]])&set(m[a[1]])};flowerprof={s:{str(j)+'_'+k:1/len(v.split('|'))/len(a) for j,v in enumerate(sig) for k in v.split('|')} for s,sig in sg.items()}
 l=pd.read_csv(P/'v216_owner/named216.csv.gz');l=l[l.island_id.isin(roster)];l=l[l.guild.ne('unresolved')][['island_id','genus','species','visitor_key','guild']].drop_duplicates()
 # Remove ambiguous visitor identities globally and per profile (no invented categories).
 bad=l[['visitor_key','guild']].drop_duplicates();bad=set(bad[bad.visitor_key.duplicated(False)].visitor_key);l=l[~l.visitor_key.isin(bad)]
 prof={};ctx={}
 for i,w in l.groupby('island_id'):
  prof[i]={}
  for s,x in w.groupby('species'):
   u=x[['visitor_key','guild']].drop_duplicates();prof[i][s]=(len(u),norm(Counter(u.visitor_key)),norm(Counter(u.guild)))
  for genus in roster[i]:
   z=w[w.genus.ne(genus)];v=z[['visitor_key','guild']].drop_duplicates()
   if len(v)<8 or z.species.nunique()<5 or z.genus.nunique()<3 or len(z)<10:continue
   k=Counter(v.guild);N=len(v);ctx[i,genus]=(1-sum(a*(a-1) for a in k.values())/(N*(N-1)),math.log1p(N),norm(k))
 print('roster',len(n),len(g),n.species.nunique(),'network',len(l),len(prof),'ctx',len(ctx),flush=True)
 rows=[];dr=[];pairs=0
 for (arch,ori),w in g.groupby(['archipelago','ori']):
  if len(w)<2:continue
  for aa,bb in itertools.combinations(w.itertuples(index=False),2):
   i,j=aa.island_id,bb.island_id;pi,pj=roster[i],roster[j];distkm=hav(aa,bb)
   if distkm<=0:continue
   pairs+=1
   geo={'block':arch,'origin':ori,'i':i,'j':j,'pair':i+'|'+j,'dist':math.log1p(distkm),'area':np.mean(np.log1p([aa.area_km2,bb.area_km2])),'area_asym':abs(np.log1p(aa.area_km2)-np.log1p(bb.area_km2)),'outer':np.mean(np.log1p([aa.distance_to_continent_km,bb.distance_to_continent_km])),'frag250':np.mean([aa.frag250,bb.frag250]),'frag500':np.mean([aa.frag500,bb.frag500]),'het':np.mean([aa.het,bb.het]),'relief':np.mean(np.log1p([aa.elev_p90-aa.elev_p10,bb.elev_p90-bb.elev_p10]))}
   for genus in sorted(pi.keys()&pj.keys()):
    A,B=pi[genus],pj[genus];ca,cb=ctx.get((i,genus)),ctx.get((j,genus))
    r={**geo,'genus':genus,'roster_a':len(A),'roster_b':len(B),'tax_all':1-len(A&B)/max(len(A),len(B))}
    if ca and cb:r.update(fd=(ca[0]+cb[0])/2,poolrich=(ca[1]+cb[1])/2,poolgap=tv(ca[2],cb[2]))
    def endpoints(X,Y,r):
     u=X|Y;c=X&Y
     ss=[status[i,s] for s in X]+[status[j,s] for s in Y];known=[e for e in ss if e['status_known']]
     return {**r,'n_a':len(X),'n_b':len(Y),'coverage':(len(X)/len(A)+len(Y)/len(B))/2,'tax':1-len(c)/max(len(X),len(Y)),'strict_frac':np.mean([e['strict'] for e in known]) if known else np.nan,'known_frac':len(known)/len(ss),'shared':len(c),'replace':bool(X-Y and Y-X)}
    X,Y=A&sg.keys(),B&sg.keys()
    if len(X)>=2 and len(Y)>=2:
     z=endpoints(X,Y,r);z['flower']=tv(avgprof(X,flowerprof),avgprof(Y,flowerprof))
     if z['replace']:
      z['flower_cross']=cross(Counter(sg[s] for s in X-Y),Counter(sg[s] for s in Y-X));z['flower_null']=poolnull(X|Y,sg);z['flower_excess']=z['flower_cross']-z['flower_null']
     rows.append(z)
    pa,pb=prof.get(i,{}),prof.get(j,{})
    if not pa or not pb:continue
    for gate in [1,2]:
     U={s for s in X if pa.get(s,(0,))[0]>=gate};V={s for s in Y if pb.get(s,(0,))[0]>=gate}
     if not U or not V:continue
     z=endpoints(U,V,r);z['gate']=gate
     z['flower']=tv(avgprof(U,flowerprof),avgprof(V,flowerprof))
     z['visitor_tax']=tv(avgprof(U,{s:pa[s][1] for s in U}),avgprof(V,{s:pb[s][1] for s in V}))
     z['guild']=tv(avgprof(U,{s:pa[s][2] for s in U}),avgprof(V,{s:pb[s][2] for s in V}))
     z['degree']=np.mean([np.log1p(pa[s][0]) for s in U]+[np.log1p(pb[s][0]) for s in V])
     if z['replace']:
      z['flower_cross']=cross(Counter(sg[s] for s in U-V),Counter(sg[s] for s in V-U));z['flower_null']=poolnull(U|V,sg);z['flower_excess']=z['flower_cross']-z['flower_null']
     dr.append(z)
  print(arch,ori,len(w),'broad',len(rows),'direct',len(dr),flush=True)
 d=pd.DataFrame(rows);v=pd.DataFrame(dr)
 d.to_csv(O/'broad220.csv.gz',index=False);v.to_csv(O/'direct220.csv.gz',index=False)
 r={'source_roster':{'incidences':int(len(n)),'species':int(n.species.nunique()),'genera':int(n.genus.nunique()),'islands':int(n.island_id.nunique()),'oceanic_islands':int(g.ori.eq('oceanic').sum()),'candidate_island_pairs':pairs},'trait':tr,'broad':len(d),'direct':len(v),'classified_links':len(l),'named_net_islands':len(prof),'nonfocal_contexts':len(ctx)}
 (O/'carrier_receipt.json').write_text(json.dumps(r,indent=2));print(r)
if __name__=='__main__':main()
