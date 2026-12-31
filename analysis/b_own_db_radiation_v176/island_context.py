"""Actual occupied-island nonfocal community context, distinct from regional pooling."""
import argparse,pathlib,json,sys,collections
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
from carrier import readmaster,ident,prep,profile,pair_profiles,fd
def main(p):
    q=pd.read_csv(p/'v176_pairs.csv.gz');n,_=readmaster(p)
    names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda s:ident('plant',s))
    s=p/'v176_network';local=pd.read_csv(s/'local.csv.gz',keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one');local=local[local.plant_genus.eq(local.genus)].merge(n,on=['island_id','species','genus'],validate='many_to_one')
    gm=local[['visitor_key','guild']].drop_duplicates();gm=gm[~gm.guild.isin(['unresolved',''])];gm=gm[~gm.visitor_key.duplicated(keep=False)];local=prep(local,gm.set_index('visitor_key').guild.to_dict())
    groups={i:d for i,d in local.groupby('island_id')}
    traits=pd.read_csv(s/'visitor_traits.csv.gz').set_index('visitor_key')[['itd','body_length']].where(lambda x:x>0).dropna();traits=np.log(traits);traits=(traits-traits.mean())/traits.std(ddof=0)
    # Cache each exact island × nonfocal genus context once.
    cache={}
    def get(i,g):
        k=(i,g)
        if k not in cache:cache[k]=fd(groups[i][groups[i].genus.ne(g)],'FD_island',traits) if i in groups else {}
        return cache[k]
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str});a=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(a[:,0])*np.cos(a[:,1]),np.cos(a[:,0])*np.sin(a[:,1]),np.sin(a[:,0])];Z=linkage(pdist(xyz),method='complete')
    rows=[]
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
        nr=n.assign(region=n.island_id.map(rm));lr=local.assign(region=local.island_id.map(rm))
        for ri,dd in q[q.protocol.eq('range'+str(dist))].groupby('region'):
            occ=nr[nr.region.eq(ri)].groupby('species').island_id.agg(set).to_dict();pp=profile(lr[lr.region.eq(ri)])
            for i,r in dd.iterrows():
                u,v=r.pair_key.split('|');o={'index':i}
                # Min-one recorded visitor sensitivity is explicitly not the primary
                # recorded partner repertoire outcome (high false absence).
                o.update(pair_profiles(pp.get(u),pp.get(v),'local_min1',1,1,traits))
                a,b=occ[u],occ[v]
                aa=[get(k,r.genus) for k in a];bb=[get(k,r.genus) for k in b]
                aa=[x for x in aa if x];bb=[x for x in bb if x]
                if aa and bb:
                    o.update(pd.concat([pd.DataFrame(aa).mean().rename('a'),pd.DataFrame(bb).mean().rename('b')],axis=1).dropna().mean(axis=1).to_dict())
                    o['FD_island_coverage']=(len(aa)/len(a)+len(bb)/len(b))/2
                rows.append(o)
    d=pd.DataFrame(rows).set_index('index').sort_index();assert len(d)==len(q)
    # Save separate carrier so existing primary fit can finish without race.
    d.to_csv(p/'v176_island_context.csv.gz',index=False)
    print('island support',d.filter(regex='^FD_island$|^local_min1_guild$').count().to_dict(),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);main(a.parse_args().private)
