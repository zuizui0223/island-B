"""Owner-side single-area ancestral endpoint reconstruction on geographic island groups."""
import argparse,collections as C,json,pathlib,subprocess,sys
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist,squareform
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v166'))
import carrier as c
K=['island_id','genus']
def induced(t, species):
    ids={t.byname[s]:s for s in species};root=t.crown(list(ids));edges=set()
    for u in ids:
        for v in t.ancestors(u):
            if v==root:break
            edges.add(v)
    count=C.Counter(t.parent[v] for v in edges)
    keep=set(ids)|{root}|{v for v,n in count.items() if n>=2}
    idx={u:i+1 for i,u in enumerate(sorted(keep))}
    rows=[]
    for u in sorted(keep):
        if u==root:parent=0;length=float(t.length[u])
        else:
            a=t.parent[u]
            while a not in keep:a=t.parent[a]
            parent=idx[a];length=float(t.depth[u]-t.depth[a])
        rows.append((parent,length,ids.get(u)))
    return rows
def main(p,exe):
    dest=p/'v171_regional';dest.mkdir(exist_ok=True)
    a=c.paths(p);t,_=c.mod.latest.load(a.latest)
    n=pd.read_csv(p/'v161_carrier/native.csv.gz',dtype={'island_id':str})
    k=pd.read_csv(p/'v161_carrier/known.csv.gz',dtype={'island_id':str})
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    ras=pd.read_csv(p/'island_raster_metrics_v1461.csv.gz',dtype={'island_id':str})
    eff=pd.read_csv(p/'effort.csv',dtype={'island_id':str}).set_index('island_id').n_records
    rank=pd.read_csv(p/'v168_context/rank_union_all_endpoints.csv.gz',dtype={'island_id':str})
    fd=pd.read_csv(p/'v166_context/projected_FD.csv.gz',dtype={'island_id':str})
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
    Z=linkage(pdist(xyz),method='complete');geo=geo.merge(ras.drop(columns='area_km2'),on='island_id',how='left',validate='one_to_one')
    pools={g:set(q.species)&t.byname.keys() for g,q in n.groupby('genus')}
    full=C.defaultdict(set)
    for s in t.byname:full[s.split()[0]].add(s)
    occur={s:set(q.island_id) for s,q in n.groupby('species')}
    surv=set(n.island_id);end=k[k.is_endemic.eq(1)]
    panels,_,_=c.r.load_centroids(a,k);cent,meta=panels[500];cent=cent[cent.n_cells.ge(3)]
    env=meta['env'];sd=np.array(meta['sd'] if isinstance(meta['sd'],list) else [meta['sd'][v] for v in env])
    print('tree',len(t.byname),'centroids',len(cent),'sd',sd,flush=True)
    fields=['bio1','bio4','bio12','bio15'];pc=['climate_pc'+str(i) for i in range(1,5)]
    receipt={'tree':t.taxonomy_audit,'thresholds':{},'protocols':{}}
    cases=[];cache={}
    f=open(dest/'cases.txt','w')
    def append(prot,g,rows,loc,outside,strict,info,mode=0,uncertain=False):
        masks={s:sum(1<<i for i in ii) | int(s in outside or (uncertain and s not in strict)) for s,ii in loc.items()}
        j=len(cases);f.write(f'{j} {len(rows)+1} {info["k"]} {mode} 0.05\n-1 0 0\n')
        f.writelines(f'{pa} {length:.12g} {0 if s is None else masks.get(s,1)}\n' for pa,length,s in rows)
        cases.append(dict(info,protocol=prot,genus=g,n_species=len(loc),endemic_n_matched=len(set(loc)&strict),case=j))
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')
        regionmap=geo.set_index('island_id').region
        nn=n.assign(region=n.island_id.map(regionmap));kk=k.assign(region=k.island_id.map(regionmap));ee=end.assign(region=end.island_id.map(regionmap))
        ce=cent.assign(region=cent.island_id.map(regionmap))
        contexts=[]
        for q in [rank,fd]:
            q=q.assign(region=q.island_id.map(regionmap))
            cols=[x for x in q if x not in K+['region']]
            contexts.append(q.groupby(['region','genus'])[cols].mean())
        by={i:q for i,q in nn.groupby('region')};byk={i:q for i,q in kk.groupby('region')};bye={i:q for i,q in ee.groupby('region')};byc={i:q for i,q in ce.groupby('region')}
        nregion=ngeo=nsurvey=nskip=0
        for rid,gg in geo.groupby('region'):
            locis=sorted(set(gg.island_id)&surv)
            if len(locis)<2:continue
            if len(locis)>62:nskip+=1;continue
            nregion+=1;ngeo+=len(gg);nsurvey+=len(locis)
            il={s:i+1 for i,s in enumerate(locis)};members=set(gg.island_id);q=by[rid];qk=byk.get(rid,k.iloc[:0]);qe=bye.get(rid,end.iloc[:0]);qc=byc.get(rid,cent.iloc[:0])
            union=set(q.species);strict={s for s in set(qe.species) if occur[s]<=members}
            al=gg.area_km2.to_numpy();total=al.sum();coords=xyz[gg.index]
            center=np.average(coords,weights=al,axis=0);lat=np.rad2deg(np.arctan2(center[2],np.hypot(center[0],center[1])));lon=np.rad2deg(np.arctan2(center[1],center[0]))
            dm=squareform(pdist(coords));np.fill_diagonal(dm,np.inf);gap=np.median(2*6371*np.arcsin(np.clip(dm.min(axis=1)/2,0,1)))
            def weighted(col,valid,w):
                return float(np.average(col[valid],weights=w[valid])) if valid.any() and w[valid].sum()>0 else np.nan
            dv=gg[['elev_p10','elev_p90','frag250','dem_area_km2']].notna().all(axis=1);dw=gg.dem_area_km2
            cv=gg[[x+y for x in fields for y in ['_mean','_var']]+['climate_area_km2']].notna().all(axis=1);cw=gg.climate_area_km2
            dcover=dw[dv].sum()/total;ccover=cw[cv].sum()/total
            op=np.nan
            if ccover>=.6 and cv.any():
                mu=gg.loc[cv,[x+'_mean' for x in fields]].to_numpy()/sd
                va=gg.loc[cv,[x+'_var' for x in fields]].to_numpy()/sd**2
                w=cw[cv].to_numpy();op=float(np.sum(np.average(va+mu**2,weights=w,axis=0)-np.average(mu,weights=w,axis=0)**2))
            info=dict(island_id=f'{dist}:{rid}',k=len(locis)+1,block=f'{int((lat+90)//15)}:{int((lon+180)//15)}',area=np.log(total),outer_gap=np.log1p(gg.distance_to_continent_km.min()),inner_gap=np.log1p(gap),within_relief=np.log1p(weighted(gg.elev_p90-gg.elev_p10,dv,dw)) if dcover>=.6 else np.nan,within_fragment=weighted(gg.frag250,dv,dw) if dcover>=.6 else np.nan,within_climate=np.log1p(op),abs_lat=abs(lat),effort=np.log1p(eff.reindex(locis).sum()),survey_coverage=gg.loc[gg.island_id.isin(locis),'area_km2'].sum()/total,island_coverage=len(locis)/len(gg),n_islands=len(locis),status_coverage=len(set(qk.species))/len(union),dem_coverage=dcover,clim_coverage=ccover)
            for x in pc:info[x]=weighted(gg[x],gg[x].notna(),al)
            climat={g:z.groupby('species')[env].mean() for g,z in qc.groupby('genus')}
            for g,z in q.groupby('genus'):
                pool=pools[g];local={s:tuple(il[i] for i in zz.island_id.unique()) for s,zz in z[z.species.isin(pool)].groupby('species')}
                if len(local)<2:continue
                o={s for s in local if not occur[s]<=members}
                gi=dict(info,tree_coverage=len(local)/z.species.nunique(),log_native_other=np.log1p(len(union)-z.species.nunique()),occupied_islands=len(set(i for ii in local.values() for i in ii)))
                for ctx in contexts:
                    if (rid,g) in ctx.index:gi.update(ctx.loc[(rid,g)].to_dict())
                # Use one genus-wide observed tree per genus, cached across regions.
                key=(g,'observed')
                if key not in cache:cache[key]=induced(t,pool)
                rows=cache[key];append('primary250' if dist==250 else 'distance500',g,rows,local,o,strict,gi)
                if dist==250:
                    append('uncertain250',g,rows,local,o,strict,gi,uncertain=True)
                    append('likelihood250',g,rows,local,o,strict,gi,mode=1)
                    key=(g,'full')
                    if key not in cache:cache[key]=induced(t,pool|full[g])
                    append('full250',g,cache[key],local,o,strict,gi)
                if g in climat and np.isfinite(op) and op>0:
                    cd=climat[g];sp=set(local)&set(cd.index)
                    if len(sp)>=3:
                        lc={s:local[s] for s in sp};arr=cd.loc[sorted(sp)].to_numpy();D=float(2*np.var(arr,axis=0,ddof=1).sum())
                        ci=dict(gi,climate_absolute=np.log1p(D),climate_relative=np.log1p(D/(2*op)),coordinate_coverage=len(sp)/len(local))
                        rr=induced(t,pool-(set(local)-sp))
                        append('climate250' if dist==250 else 'climate500',g,rr,lc,o,strict,ci)
        receipt['thresholds'][str(dist)]=dict(regions=nregion,geographic_islands=ngeo,surveyed_islands=nsurvey,skipped_large_state_space=nskip)
        print('cases',dist,len(cases),receipt['thresholds'][str(dist)],flush=True)
    f.close()
    with open(dest/'cases.txt') as f,open(dest/'out.txt','w') as o:subprocess.run([str(exe)],stdin=f,stdout=o,check=True)
    q=pd.DataFrame(cases);res=pd.read_csv(dest/'out.txt',sep=' ',header=None,names=['case','entry','exit','move','branch','regional_split','same_split','local_tips','changes','score'])
    d=q.merge(res,on='case',validate='one_to_one');assert len(d)==len(q)
    for prot,z in d.groupby('protocol'):
        receipt['protocols'][prot]=dict(rows=len(z),regions=z.island_id.nunique(),genera=z.genus.nunique(),**{x:float(z[x].sum()) for x in ['n_species','endemic_n_matched','entry','exit','move','branch','regional_split','same_split','local_tips','changes']},multi_island_rows=int(z.occupied_islands.gt(1).sum()))
    d.to_csv(dest/'recon.csv.gz',index=False);(dest/'receipt.json').write_text(json.dumps(receipt,indent=2));print('done',receipt['protocols'],flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--private',type=pathlib.Path,required=True);ap.add_argument('--exe',type=pathlib.Path,required=True);args=ap.parse_args();main(args.private,args.exe)
