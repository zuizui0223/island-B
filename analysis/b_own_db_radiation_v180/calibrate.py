"""Same support calibration of projected guild turnover and direct within-species turnover."""
import argparse, hashlib, itertools, json, pathlib, sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist,squareform
from scipy.stats import t,binomtest
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v176'))
from carrier import readmaster,ident,prep

def profile(q,guilds,g=None):
    if g is not None:q=q[q.genus.ne(g)]
    l=q[['species','visitor_key','guild']].drop_duplicates()
    c=l[l.guild.ne('unresolved')]
    v=c[['visitor_key','guild']].drop_duplicates()
    if len(l)<10 or l.species.nunique()<2 or len(v)<5 or len(c)/len(l)<.5:return None
    return v.guild.value_counts().reindex(guilds,fill_value=0).to_numpy(float)

def alpha(c):
    n=c.sum();return 1-(c*(c-1)).sum()/(n*(n-1))
def beta(a,b):
    return float(1-(a/a.sum())@(b/b.sum())-(alpha(a)+alpha(b))/2)
def multibeta(a):
    return float(np.mean([beta(x,y) for x,y in itertools.combinations(a,2)]))
def conditional_null(s,c,x):
    # Randomize island assignment of exclusive recorded partners; shared IDs fixed.
    # Multivariate hypergeometric first/second moments yield exact expected beta.
    m=c.sum();ka=s.sum()+x;kb=s.sum()+m-x
    if m:
        pr=c/m;mu=x*pr;var=x*(m-x)/(m-1)*pr*(1-pr) if m>1 else np.zeros_like(pr)
    else:mu=var=np.zeros_like(c,dtype=float)
    a=s+mu;b=s+c-mu
    cross=1-((a*b-var).sum())/(ka*kb)
    aa=1-((a*a+var-a).sum())/(ka*(ka-1))
    ab=1-((b*b+var-b).sum())/(kb*(kb-1))
    return float(cross-(aa+ab)/2)
def exact_example():
    ss=np.array([1,0,0]);labels=np.array([0,0,1,2,2]);c=np.bincount(labels,minlength=3)
    for x in range(1,5):
        val=[]
        for a in itertools.combinations(range(len(labels)),x):
            ca=np.bincount(labels[list(a)],minlength=3);val.append(beta(ss+ca,ss+c-ca))
        assert np.isclose(np.mean(val),conditional_null(ss,c,x))
def summary(d,level,metrics):
    # Equal geographical block weight; first average by genus or plant species
    # within block, then by block, to avoid repeated species as independent rows.
    if not len(d):return {'rows':0,'blocks':0,'metrics':{}}
    vals=d.groupby(['block',level])[metrics].mean().groupby(level=0).mean()
    out={'rows':len(d),'blocks':len(vals),('genera' if level=='genus' else 'species'):d[level].nunique(),'metrics':{}}
    for k in metrics:
        a=vals[k].dropna().to_numpy();m=len(a);mu=float(a.mean()) if m else None
        se=float(a.std(ddof=1)/np.sqrt(m)) if m>1 else None
        ci=[mu-t.ppf(.975,m-1)*se,mu+t.ppf(.975,m-1)*se] if m>1 else None
        pos=int((a>0).sum());neg=int((a<0).sum())
        out['metrics'][k]={'mean':mu,'ci':ci,'positive':pos,'negative':neg,'blocks':m,'sign_p':float(binomtest(pos,pos+neg).pvalue) if pos+neg else None,
            'sum':float(a.sum()),'sum2':float(a@a)}
    return out
def main(p,out):
    exact_example();d=pd.read_csv(p/'v179_occupancy_pairs.csv.gz')
    n,_=readmaster(p);names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda s:ident('plant',s))
    s=p/'v180_network'
    def match(f):
        x=pd.read_csv(s/f,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
        return x[x.plant_genus.eq(x.genus)].drop(columns='plant_genus')
    glob=match('global.csv.gz');allloc=match('local.csv.gz')
    loc=allloc.merge(n,on=['island_id','species','genus'],validate='many_to_one')
    gm=pd.concat([glob[['visitor_key','guild']],loc[['visitor_key','guild']]]).drop_duplicates();gm=gm[~gm.guild.isin(['unresolved',''])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
    registry=gm.set_index('visitor_key').guild.to_dict();glob=prep(glob,registry);loc=prep(loc,registry)
    guilds=sorted(set(registry.values()));print('native local',len(loc),loc.island_id.nunique(),flush=True)
    # Strict sensitivity removes every observed geographically assigned plant-visitor
    # link (not just duplicate source IDs) from all global projections.
    loci=allloc[['species','visitor_key']].drop_duplicates().assign(local=True)
    non=glob.merge(loci,on=['species','visitor_key'],how='left');non=non[non.local.isna()].drop(columns='local')
    fields=['island_id','species','genus','visitor_key','guild']
    la=loc[fields].drop_duplicates();edges=glob[['species','genus','visitor_key','guild']].drop_duplicates()
    # Exact plant sets available in both source scopes; local and projected data
    # use identical island and plant identities.
    roster=la[['island_id','species','genus']].drop_duplicates()
    common=roster[roster.species.isin(edges.species)]
    local=la.merge(common,on=['island_id','species','genus'],validate='many_to_one')
    proj=common.merge(edges,on=['species','genus'],validate='many_to_many')
    allp=n[n.island_id.isin(common.island_id)].merge(edges,on=['species','genus'],validate='many_to_many')
    nonedge=non[['species','genus','visitor_key','guild']].drop_duplicates()
    common2=common[common.species.isin(nonedge.species)]
    ln=local.merge(common2,on=['island_id','species','genus'],validate='many_to_one')
    pn=common2.merge(nonedge,on=['species','genus'],validate='many_to_many')
    # Precomputed exact leave-genus-out counts (same definition as v179).
    tables={}
    for k,q in [('local',local),('sampled',proj),('all',allp),('local_non',ln),('projected_non',pn)]:
        tt={}
        for i,z in q.groupby('island_id'):
            l=z[['species','genus','visitor_key','guild']].drop_duplicates()
            c=l[l.guild.ne('unresolved')]
            vc=c[['genus','visitor_key','guild']].drop_duplicates()
            tot=vc[['visitor_key','guild']].drop_duplicates().guild.value_counts().reindex(guilds,fill_value=0).to_numpy(float)
            only=vc[~vc.visitor_key.duplicated(keep=False)]
            removed=only.groupby(['genus','guild']).size().unstack(fill_value=0).reindex(columns=guilds,fill_value=0)
            tab=l.groupby('genus').agg(links=('species','size'),plants=('species','nunique'))
            tab['classified']=c.groupby('genus').size();tab['classified']=tab.classified.fillna(0)
            tt[i]=(tot,len(l),len(c),l.species.nunique(),tab,removed)
        tables[k]=tt;print('profiles',k,len(tt),flush=True)
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    a=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(a[:,0])*np.cos(a[:,1]),np.cos(a[:,0])*np.sin(a[:,1]),np.sin(a[:,0])]
    Z=linkage(pdist(xyz),method='complete');gxy=dict(zip(geo.island_id,xyz))
    ca={}
    def get(k,i,g):
        if i not in tables[k]:return None
        tot,nl,nc,np_,tab,removed=tables[k][i]
        if g not in tab.index:g='__none__'
        key=(k,i,g)
        if key in ca:return ca[key]
        if g in tab.index:
            x=tab.loc[g];nl-=int(x.links);nc-=int(x.classified);np_-=int(x.plants)
        count=tot-(removed.loc[g].to_numpy(float) if g in removed.index else 0)
        ca[key]=count if nl>=10 and np_>=2 and count.sum()>=5 and nc/nl>=.5 else None
        return ca[key]
    results={};cal=[];spout=[]
    # Same species recorded on two islands. Retain at least 2 classified distinct
    # visitors per island, at least 50% classified, and use all available records.
    spp={}
    for (sp,i),q in la.groupby(['species','island_id']):
        allv=set(q.visitor_key);v=set(q.loc[q.guild.ne('unresolved'),'visitor_key'])
        if len(v)>=2 and len(v)/len(allv)>=.5 and i in gxy:spp.setdefault(sp,{})[i]=v
    def vec(v):return np.array([sum(registry[x]==g for x in v) for g in guilds],float)
    for dist in [250,500]:
        reg=geo.set_index('island_id').assign(region=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')).region.map(lambda x:f'{dist}:{x}')
        # Preserve v179 region definition; count geographic blocks once, each
        # island in one region; same area-weighted 15-degree grid as v175.
        rr=n[['island_id']].drop_duplicates().assign(region=lambda x:x.island_id.map(reg)).groupby('region').island_id.agg(list).to_dict()
        # Existing blocks when applicable, else use same grid of centroid coords.
        bmap=d[d.protocol.eq('range'+str(dist))].groupby('region').block.first().to_dict()
        from functools import lru_cache
        @lru_cache(None)
        def block(ri):
            if ri in bmap:return str(bmap[ri])
            zz=geo.loc[reg.reindex(geo.island_id).to_numpy()==ri]
            center=np.average(xyz[zz.index],weights=zz.area_km2,axis=0)
            lat=np.rad2deg(np.arctan2(center[2],np.hypot(center[0],center[1])));lon=np.rad2deg(np.arctan2(center[1],center[0]))
            return f'{int((lat+90)//15)}:{int((lon+180)//15)}'
        for ri,z in d[d.protocol.eq('range'+str(dist))].groupby('region'):
            for g,zz in z.groupby('genus'):
                for mode,ks in [('matched',['local','sampled','all']),('nonlocal',['local_non','projected_non'])]:
                    profiles=[]
                    for i in rr[ri]:
                        first=get(ks[0],i,g)
                        if first is None:continue
                        profiles.append([first]+[get(k,i,g) for k in ks[1:]])
                    profiles=[x for x in profiles if all(v is not None for v in x)]
                    if len(profiles)<2:continue
                    aa=np.array(profiles).transpose(1,0,2)
                    row={'distance':dist,'mode':mode,'region':ri,'block':block(ri),'genus':g,'islands':len(profiles),'pair_rows':len(zz),'informative_rows':int(zz.feasible_width.gt(0).sum())}
                    for k,x in zip(ks,aa):row[k+'_beta']=multibeta(x);row[k+'_alpha']=float(np.mean([alpha(v) for v in x]))
                    row['realization_beta']=row[ks[0]+'_beta']-row[ks[1]+'_beta'];row['realization_alpha']=row[ks[0]+'_alpha']-row[ks[1]+'_alpha']
                    if mode=='matched':row['plant_sampling_beta']=row['sampled_beta']-row['all_beta']
                    cal.append(row)
        for sp,isl in spp.items():
            for i,j in itertools.combinations(sorted(isl),2):
                if reg.get(i)!=reg.get(j) or reg.get(i) not in rr:continue
                av,bv=isl[i],isl[j];shared=av&bv;exc=av^bv
                sv,cv=vec(shared),vec(exc);x=len(av-shared)
                bb=beta(vec(av),vec(bv));null=conditional_null(sv,cv,x)
                spout.append({'distance':dist,'region':reg[i],'block':block(reg[i]),'species':sp,
                    'island1':i,'island2':j,'min_visitors':min(len(av),len(bv)),'shared':len(shared),
                    'beta':bb,'null_beta':null,'excess_beta':bb-null,'identity_turnover':len(exc)/len(av|bv)})
        print('distance',dist,'cal',len(cal),'species',len(spout),flush=True)
    C=pd.DataFrame(cal);S=pd.DataFrame(spout)
    for dist in [250,500]:
        res={}
        for mode in ['matched','nonlocal']:
            q=C[C.distance.eq(dist)&C['mode'].eq(mode)]
            metrics=['realization_beta','realization_alpha']
            metrics+=['local_beta','sampled_beta','all_beta','plant_sampling_beta'] if mode=='matched' else ['local_non_beta','projected_non_beta']
            res[mode]=summary(q,'genus',metrics)
            res[mode].update({'pair_rows':int(q.pair_rows.sum()),'informative_rows':int(q.informative_rows.sum()),'regions':q.region.nunique()})
        for cutoff in [2,3,5]:
            q=S[S.distance.eq(dist)&S.min_visitors.ge(cutoff)]
            rel=summary(q,'species',['beta','null_beta','excess_beta','identity_turnover'])
            rel.update({'regions':q.region.nunique(),'islands':len(set(q.island1)|set(q.island2)),'island_pairs':q[['island1','island2']].drop_duplicates().shape[0]})
            res['same_species_min'+str(cutoff)]=rel
        results[str(dist)]=res
    C.to_csv(p/'v180_matched_calibration.csv.gz',index=False);S.to_csv(p/'v180_same_species_turnover.csv.gz',index=False)
    receipt={'source_sha256':{k:hashlib.sha256((s/k).read_bytes()).hexdigest() for k in ['local.csv.gz','global.csv.gz']},
      'native_local_edges':len(la),'native_local_islands':la.island_id.nunique(),'native_local_plants':la.species.nunique(),'matched_island_plants':len(common),'matched_nonlocal_island_plants':len(common2),'guilds':guilds,'results':results}
    out.mkdir(parents=True,exist_ok=True);(out/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False,default=lambda x:x.item()))
    print(json.dumps(receipt,indent=2,default=lambda x:x.item()),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);z=a.parse_args();main(z.private,z.out)
