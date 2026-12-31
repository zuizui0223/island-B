"""Rebuild measured and same-plant projected context on expanded local evidence only."""
import argparse,hashlib,itertools,json,pathlib,sys
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v180'))
from calibrate import readmaster,ident,prep,alpha,beta,conditional_null

def compare(a,b,ag,bg,registry):
    shared=np.intersect1d(a,b,assume_unique=True)
    s=np.bincount(registry[shared],minlength=len(ag)).astype(float)
    c=ag+bg-2*s
    assert np.all(c>=0)
    nu=conditional_null(s,c,len(a)-len(shared))
    be=beta(ag,bg)
    j=(len(a)+len(b)-2*len(shared))/(len(a)+len(b)-len(shared))
    return np.array([j,be,nu,be-nu])

def main(p,out):
    d=pd.read_csv(p/'v179_alpha_beta_pairs.csv.gz')
    assert len(d)==5424
    n,_=readmaster(p);names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda z:ident('plant',z))
    def match(f):
        q=pd.read_csv(p/'v183_network'/f,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
        return q[q.plant_genus.eq(q.genus)].drop(columns='plant_genus')
    glob=match('global.csv.gz');allloc=match('local.csv.gz')
    loc=allloc.merge(n,on=['island_id','species','genus'],validate='many_to_one')
    gm=pd.concat([glob[['visitor_key','guild']],loc[['visitor_key','guild']]]).drop_duplicates();gm=gm[~gm.guild.isin(['unresolved',''])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
    registry=gm.set_index('visitor_key').guild.to_dict();glob=prep(glob,registry);loc=prep(loc,registry)
    guilds=sorted(set(registry.values()));gmap={k:i for i,k in enumerate(guilds)}
    vi={v:i for i,v in enumerate(registry)};vg=np.array([gmap[registry[v]] for v in vi],dtype=np.int8)
    plant={v:i for i,v in enumerate(names.species)}
    print('matched',len(glob),len(loc),flush=True)
    fields=['island_id','species','genus','visitor_key','guild']
    la=loc[fields].drop_duplicates();edges=glob[['species','genus','visitor_key','guild']].drop_duplicates()
    non=edges.merge(allloc[['species','visitor_key']].drop_duplicates().assign(local=True),on=['species','visitor_key'],how='left');non=non[non.local.isna()].drop(columns='local')
    common=la[['island_id','species','genus']].drop_duplicates();common=common[common.species.isin(edges.species)]
    # Match actual and projected profiles on same plant and island set.
    tables={};plant_tables={}
    def build(k,q):
        tt={}
        for i,z in q.groupby('island_id',sort=False):
            l=z[['species','genus','visitor_key','guild']].drop_duplicates()
            cl=l[l.guild.ne('unresolved')].copy();cl['vid']=cl.visitor_key.map(vi).astype(int)
            vc=cl[['genus','vid']].drop_duplicates()
            ids=np.sort(vc.vid.unique())
            only=vc[~vc.vid.duplicated(keep=False)]
            removed={g:np.sort(a.vid.to_numpy()) for g,a in only.groupby('genus')}
            tab=l.groupby('genus').agg(links=('species','size'),plants=('species','nunique'))
            tab['classified']=cl.groupby('genus').size();tab['classified']=tab.classified.fillna(0)
            pl={g:np.sort(np.array([plant[s] for s in q1.species.unique()],dtype=int)) for g,q1 in l.groupby('genus')}
            allpl=np.sort(np.array([plant[s] for s in l.species.unique()],dtype=int))
            tt[i]=(ids,len(l),len(cl),len(allpl),tab,removed,allpl,pl)
        tables[k]=tt;print(k,'islands',len(tt),flush=True)
    build('local',la.merge(common,on=['island_id','species','genus'],validate='many_to_one'))
    build('sampled',common.merge(edges,on=['species','genus'],validate='many_to_many'))
    # The whole native flora is separate from documented partner portfolios.
    for i,z in n.groupby('island_id'):
        a=np.sort(np.array([plant[s] for s in z.species.unique()],dtype=int))
        sub={g:np.sort(np.array([plant[s] for s in q.species.unique()],dtype=int)) for g,q in z.groupby('genus')}
        plant_tables[i]=a,sub
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
    Z=linkage(pdist(xyz),method='complete')
    @lru_cache(maxsize=60000)
    def get(k,i,g):
        ids,nl,nc,np_,tab,removed,allpl,pl=tables[k][i]
        if g in tab.index:
            x=tab.loc[g];nl-=int(x.links);nc-=int(x.classified);np_-=int(x.plants)
        if g in removed:ids=np.setdiff1d(ids,removed[g],assume_unique=True)
        if g in pl:allpl=np.setdiff1d(allpl,pl[g],assume_unique=True)
        if nl<10 or np_<2 or len(ids)<5 or nc/nl<.5:return None
        return ids,np.bincount(vg[ids],minlength=len(guilds)).astype(float),allpl,np_,nl,nc/nl
    def key(k,i,g):return (k,i,g if g in tables[k][i][4].index else '')
    @lru_cache(maxsize=200000)
    def pair(k1,k2):
        a,b=get(*k1),get(*k2)
        z=compare(a[0],b[0],a[1],b[1],vg)
        # observed/represented plant richness is matched by design where relevant
        pshared=len(np.intersect1d(a[2],b[2],assume_unique=True))
        pj=(len(a[2])+len(b[2])-2*pshared)/(len(a[2])+len(b[2])-pshared)
        return np.r_[z,pj]
    @lru_cache(maxsize=60000)
    def native(i,g):
        a,sub=plant_tables[i];return np.setdiff1d(a,sub[g],assume_unique=True) if g in sub else a
    @lru_cache(maxsize=200000)
    def nativepair(i,j,g):
        a,b=native(i,g),native(j,g);h=len(np.intersect1d(a,b,assume_unique=True))
        return (len(a)+len(b)-2*h)/(len(a)+len(b)-h) if len(a)+len(b)>h else np.nan
    rows=[]
    for dist in [250,500]:
        reg=geo.set_index('island_id').assign(region=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')).region.map(lambda x:f'{dist}:{x}')
        rr=n[['island_id']].drop_duplicates().assign(region=lambda x:x.island_id.map(reg)).groupby('region').island_id.agg(list).to_dict()
        for ri,z in d[d.protocol.eq('range'+str(dist))].groupby('region'):
            for g,zz in z.groupby('genus'):
                for scope,ks in [('matched',['local','sampled'])]:
                    islands=[i for i in rr[ri] if all(i in tables[k] and get(*key(k,i,g)) is not None for k in ks)]
                    if len(islands)<2:continue
                    row=dict(distance=dist,protocol='range'+str(dist),region=ri,genus=g,scope=scope,islands=len(islands),n_total_islands=len(rr[ri]),block=str(zz.block.iloc[0]),pair_rows=len(zz))
                    comb=list(itertools.combinations(sorted(islands),2))
                    row['native_plant_turnover']=float(np.mean([nativepair(i,j,g if g in plant_tables[i][1] or g in plant_tables[j][1] else '') for i,j in comb]))
                    for k in ks:
                        pre=k+'_';values=np.array([pair(key(k,i,g),key(k,j,g)) for i,j in comb])
                        for a,v in zip(['identity','beta','null_beta','excess_beta','plant_turnover'],values.mean(axis=0)):row[pre+a]=float(v)
                        a=[get(*key(k,i,g)) for i in islands];row[pre+'alpha']=float(np.mean([alpha(u[1]) for u in a]))
                        row[pre+'mean_visitors']=float(np.mean([np.log1p(len(u[0])) for u in a]))
                        row[pre+'mean_plants']=float(np.mean([np.log1p(u[3]) for u in a]))
                        row[pre+'mean_links']=float(np.mean([np.log1p(u[4]) for u in a]))
                        row[pre+'mean_classified']=float(np.mean([u[5] for u in a]))
                    rows.append(row)
        print(dist,'contexts',len(rows),flush=True)
    C=pd.DataFrame(rows);C.to_csv(p/'v183_local_context.csv.gz',index=False)
    prev=pd.read_csv(p/'v182_local_context.csv.gz');prev=prev[prev.scope.eq('matched')]
    rec={'fixed_rows':len(d),'local_source_sha256':hashlib.sha256((p/'v183_network/local.csv.gz').read_bytes()).hexdigest(),'supports':{}}
    for dist in [250,500]:
        q=C[C.distance.eq(dist)].copy();old=prev[prev.distance.eq(dist)]
        q['realization_alpha']=q.local_alpha-q.sampled_alpha
        q['realization_beta']=q.local_beta-q.sampled_beta
        q['realization_identity']=q.local_identity-q.sampled_identity
        w=d[d.protocol.eq('range'+str(dist))].merge(q.drop(columns=['block']),on=['protocol','region','genus'],how='inner',validate='many_to_one')
        # Recompute independent geographical blocks after occupancy gate.
        w=w[w.feasible_width.gt(0)]
        m=q.merge(old,on=['protocol','region','genus'],suffixes=('_expanded','_strict'),validate='one_to_one')
        from calibrate import summary
        r=summary(q,'genus',['realization_alpha','realization_beta','realization_identity'])
        r.update({'pair_rows':int(q.pair_rows.sum()),'baseline_contexts':len(old),'added_contexts':len(q)-len(m),'informative_rows':len(w),'informative_geographic_blocks':w.block.nunique(),'informative_regions':w.region.nunique(),'same_contexts':len(m)})
        rec['supports'][str(dist)]=r
    (out/'local_receipt.json').write_text(json.dumps(rec,indent=2,allow_nan=False,default=lambda x:x.item()))
    print(json.dumps(rec,indent=2,default=lambda x:x.item()),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);z=a.parse_args();main(z.private,z.out)
