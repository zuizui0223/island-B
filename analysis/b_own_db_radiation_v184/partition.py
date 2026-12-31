"""Observed native plant dyads, same island AND source study. No projected edges."""
import argparse, hashlib, itertools, json, pathlib, sys
from functools import lru_cache
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v180'))
from calibrate import readmaster,ident,prep,alpha,beta,conditional_null,exact_example
from carrier import floral,assurance
from parse_sources import species

def run(p,out):
    exact_example()
    n,e=readmaster(p)
    names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda z:ident('plant',z))
    def match(f):
        q=pd.read_csv(p/'v183_network'/f,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
        return q[q.plant_genus.eq(q.genus)].drop(columns='plant_genus')
    glob=match('global.csv.gz');loc=match('local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
    gm=pd.concat([glob[['visitor_key','guild']],loc[['visitor_key','guild']]]).drop_duplicates()
    gm=gm[~gm.guild.isin(['unresolved',''])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
    registry=gm.set_index('visitor_key').guild.to_dict();loc=prep(loc,registry)
    guilds=sorted(set(registry.values()));gmap={g:i for i,g in enumerate(guilds)}
    vi={v:i for i,v in enumerate(registry)};vg=np.array([gmap[registry[v]] for v in vi],dtype=np.int8)
    F,_=floral(p,e,n);ass,_=assurance(p,n); arank=ass.assurance_rank.dropna().to_dict()
    raw=pd.read_excel(p/'v182_sources/threatened_AF_2633_upload.xlsx','PL_data')
    raw['species']=raw.Species_accepted_names.map(lambda x:species(str(x).replace('_',' ')))
    raw['code']=raw.AF.map({'yes':1.,'no':0.})
    s=raw.dropna(subset=['species','code']).groupby('species').code.agg(['nunique','first']);AF=s[s['nunique'].eq(1)]['first'].to_dict()
    pairfile=pd.read_csv(p/'v182_af_coded_pairs.csv.gz')
    fixed=set(pairfile.pair_key);print('matched',len(loc),loc.species.nunique(),loc.island_id.nunique(),flush=True)
    loc=loc[['island_id','study','species','genus','visitor_key','guild','relation']].drop_duplicates()
    rows=[];support={}
    for scope,source in [('visitation',loc),('explicit_pollination',loc[loc.relation.eq('pollination')])]:
        source=source[source.groupby(['island_id','study']).species.transform('nunique').ge(5)]
        for (island,study),q in source.groupby(['island_id','study'],sort=False):
            q=q.drop(columns='relation').drop_duplicates()
            if q.species.nunique()<5:continue
            cc=q[q.guild.ne('unresolved')].copy();cc['vid']=cc.visitor_key.map(vi).astype(int)
            genus=q[['species','genus']].drop_duplicates().set_index('species').genus.to_dict()
            sizes=q.groupby('species').size()
            P={}
            for sp,z in cc.groupby('species'):
                a=np.sort(z.vid.unique())
                if len(a)>=2 and len(a)/sizes[sp]>=.5:P[sp]=(a,np.bincount(vg[a],minlength=len(guilds)).astype(float),len(a)/sizes[sp])
            if len(P)<2:continue
            # Remove both focal genera from community exposure, including
            # nonfocal congeners; background includes unclassified links for coverage.
            gstats=q.groupby('genus').agg(links=('species','size'),plants=('species','nunique'))
            gstats['classified']=cc.groupby('genus').size();gstats=gstats.fillna(0)
            gstats={k:v.to_numpy(float) for k,v in gstats.iterrows()}
            total=np.array([len(q),q.species.nunique(),len(cc)],float)
            allc=np.bincount(vg[cc.vid.unique()],minlength=len(guilds)).astype(float)
            removed={}
            for vid,gs in cc[['vid','genus']].drop_duplicates().groupby('vid').genus:
                a=tuple(sorted(gs))
                if len(a)<=2:
                    if a not in removed:removed[a]=np.zeros(len(guilds))
                    removed[a][vg[vid]]+=1
            zero=np.zeros(len(guilds))
            @lru_cache(maxsize=None)
            def bg(g,h):
                nl,np_,nc=total-gstats[g]-(gstats[h] if h!=g else 0)
                a=allc-removed.get((g,),zero)
                if g!=h:a=a-removed.get((h,),zero)-removed.get((g,h),zero)
                nv=a.sum()
                if np_<3 or nl<10 or nv<5 or nc/nl<.5:return None
                return (alpha(a),np.log1p(nv),np.log1p(np_),np.log1p(nl),nc/nl)
            for sa,sb in itertools.combinations(sorted(P),2):
                g,h=genus[sa],genus[sb];c=bg(*sorted([g,h]))
                if c is None:continue
                a,ag,ac=P[sa];b,bg_,bc=P[sb]
                shared=np.intersect1d(a,b,assume_unique=True);sh=np.bincount(vg[shared],minlength=len(guilds)).astype(float)
                excl=ag+bg_-2*sh
                al=(alpha(ag)+alpha(bg_))/2;be=beta(ag,bg_);nu=conditional_null(sh,excl,len(a)-len(shared))
                key=sa+'|'+sb
                r=dict(scope=scope,island_id=island,study=study,sp_a=sa,sp_b=sb,g_a=g,g_b=h,pair_key=key,sister=key in fixed,same_genus=g==h,background_FD=c[0],bg_visitors=c[1],bg_plants=c[2],bg_links=c[3],bg_classified=c[4],alpha=al,beta=be,cross=al+be,null_beta=nu,excess_beta=be-nu,identity=(len(a)+len(b)-2*len(shared))/(len(a)+len(b)-len(shared)),degree=np.log1p(min(len(a),len(b))),degree_max=np.log1p(max(len(a),len(b))),focal_classified=min(ac,bc))
                for ax in ['color','form','symmetry','display']:
                    m=F[ax]
                    if sa in m and sb in m:r[ax]=1-len(set(m[sa])&set(m[sb]))/len(set(m[sa])|set(m[sb]))
                if sa in AF and sb in AF:r['AF_code']=(AF[sa]+AF[sb])/2
                if sa in arank and sb in arank:r['AF_rank']=(arank[sa]+arank[sb])/2
                rows.append(r)
        print(scope,len(rows),flush=True)
    d=pd.DataFrame(rows)
    d.to_csv(p/'v184_dyads_pregeo.csv.gz',index=False)
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    geo['block']=(np.floor((geo.island_latitude+90)/15).astype(int).astype(str)+':'+np.floor((geo.island_longitude+180)/15).astype(int).astype(str))
    # nearest other island centroid distance, from fixed all-island geography;
    # not physical sea-gap or within-island barrier.
    from scipy.spatial import cKDTree
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
    geo['nearest_island']=np.log1p(2*6371*np.arcsin(np.clip(cKDTree(xyz).query(xyz,k=2)[0][:,1]/2,0,1)))
    geo['area']=np.log(geo.area_km2);geo['outer_gap']=np.log1p(geo.distance_to_continent_km);geo['abs_lat']=abs(geo.island_latitude)
    dem=pd.read_csv(p/'island_raster_metrics_v1461.csv.gz',dtype={'island_id':str})
    dem['relief']=np.log1p((dem.elev_p90-dem.elev_p10).clip(lower=0)).where(dem.dem_polygon_fraction.ge(.6));dem['fragment']=dem.frag250.where(dem.dem_polygon_fraction.ge(.6))
    v=['bio1','bio4','bio12','bio15'];sc=dem[[x+'_mean' for x in v]].std().to_numpy();va=dem[[x+'_var' for x in v]].to_numpy()/sc**2
    dem['climate_heterogeneity']=pd.Series(np.log1p(va.sum(axis=1)),index=dem.index).where(dem.climate_polygon_fraction.ge(.6))
    geo=geo.merge(dem[['island_id','relief','fragment','climate_heterogeneity']],on='island_id',how='left',validate='one_to_one')
    d=d.merge(geo[['island_id','block','area','outer_gap','nearest_island','abs_lat','relief','fragment','climate_heterogeneity']],on='island_id',how='left',validate='many_to_one')
    assert d.block.notna().all()
    d.to_csv(p/'v184_observed_dyads.csv.gz',index=False)
    def count(x):
        return {'dyads':len(x),'unique_pairs':x.pair_key.nunique(),'plants':len(set(x.sp_a)|set(x.sp_b)),'networks':len(x[['island_id','study']].drop_duplicates()),'islands':x.island_id.nunique(),'studies':x.study.nunique(),'blocks':x.block.nunique()}
    for scope,q in d.groupby('scope'):
        support[scope]={'all':count(q),'same_genus':count(q[q.same_genus]),'sister':count(q[q.sister]),'axes':{k:count(q[q[k].notna()]) for k in ['color','form','symmetry','display','AF_code','AF_rank']}}
    # Attach strictly same-study/island realized pair differences to fixed
    # region roster; disjoint pairs cannot be measured on a shared island.
    rr=[]
    for dist in [250,500]:
        Z=linkage(pdist(xyz),method='complete')
        region=geo.set_index('island_id').assign(region=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')).region.map(lambda x:f'{dist}:{x}')
        q=d[d.sister&d.scope.eq('visitation')].assign(region=lambda x:x.island_id.map(region))
        g=q.groupby(['region','pair_key']).agg(obs_networks=('study','nunique'),obs_islands=('island_id','nunique'),obs_alpha=('alpha','mean'),obs_excess_beta=('excess_beta','mean'),obs_beta=('beta','mean'),obs_background_FD=('background_FD','mean')).reset_index()
        f=pairfile[pairfile.protocol.eq('range'+str(dist))].merge(g,on=['region','pair_key'],how='left',validate='one_to_one')
        hit=f[f.obs_networks.notna()];assert not hit.disjoint.any()
        rr.append(f)
        support[str(dist)]={'fixed_rows':len(f),'observed_pair_rows':len(hit),'observed_pairs':hit.pair_key.nunique(),'observed_blocks':hit.block.nunique(),'informative_rows':int(hit.feasible_width.gt(0).sum()),'disjoint_observed_rows':int(hit.disjoint.sum())}
    pd.concat(rr).to_csv(p/'v184_fixed_pairs.csv.gz',index=False)
    rec={'source_sha256':hashlib.sha256((p/'v183_network/local.csv.gz').read_bytes()).hexdigest(),'native_roster_islands':n.island_id.nunique(),'native_roster_species':n.species.nunique(),'native_local_claims':len(loc),'guilds':guilds,'support':support}
    (out/'support.json').write_text(json.dumps(rec,indent=2,default=lambda x:x.item(),allow_nan=False));print(json.dumps(rec,indent=2,default=lambda x:x.item()),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);v=a.parse_args();run(v.private,v.out)
