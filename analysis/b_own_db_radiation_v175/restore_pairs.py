"""Rebuild fixed v174 sister pairs from owner source snapshots; expand matched niche axes only."""
import argparse, ast, collections, hashlib, io, json, pathlib, re, sys, zipfile
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist, squareform
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v160'),str(ROOT/'b_own_db_radiation_v148')]
from tree_index import Tree
from seal import decrypt
C=collections
def reuse(v,file,names):
    """Reuse exact prior functions without invoking their unrelated analysis imports."""
    src=ast.parse((ROOT/f'b_own_db_radiation_v{v}'/file).read_text())
    nodes=[n for n in src.body if (isinstance(n,ast.FunctionDef) and n.name in names) or (isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id in names for t in n.targets))]
    exec(compile(ast.Module(body=nodes,type_ignores=[]),file,'exec'),globals())
def sha(x):return hashlib.sha256(x).hexdigest()
def ident(prefix,x):return sha((prefix+':'+x).encode())
reuse(148,'private_joint.py',{'labels'})
reuse(160,'latest.py',{'PIN','TREE','normalize','load'})
reuse(171,'reconstruct.py',{'induced'})
# Each reused PIN is bound at call time; isolate overlapping SHA constants.
load_tree=load; TREE_PIN=PIN
reuse(157,'joint_replay.py',{'PINS','EXPECTED','load_centroids'})
reuse(159,'gift_structural_fit.py',{'SPECS','source','PIN'})
gift_source=source; GIFT_PIN=PIN
reuse(158,'trait_ontology.py',{'FIELDS','norm','source_traits','globi_portfolios'})
def convert(d,m,base):
    d=d.copy()
    for x in base['env']:d[x]=(d[x]*m['sd'][x]+m['mean'][x]-base['mean'][x])/base['sd'][x]
    return d
def union_centroids(d,e):
    ix=['island_id','species']
    extra=e.merge(d[ix],on=ix,how='left',indicator=True)
    return pd.concat([d,extra[extra._merge.eq('left_only')].drop(columns='_merge')],ignore_index=True)
def region_metrics(gg,xyz,locis,eff,sd):
    al=gg.area_km2.to_numpy();total=al.sum();coords=xyz[gg.index]
    center=np.average(coords,weights=al,axis=0)
    lat=np.rad2deg(np.arctan2(center[2],np.hypot(center[0],center[1])));lon=np.rad2deg(np.arctan2(center[1],center[0]))
    dm=squareform(pdist(coords));np.fill_diagonal(dm,np.inf)
    gap=np.median(2*6371*np.arcsin(np.clip(dm.min(axis=1)/2,0,1)))
    def weighted(col,valid,w):
        return float(np.average(col[valid],weights=w[valid])) if valid.any() and w[valid].sum()>0 else np.nan
    dv=gg[['elev_p10','elev_p90','frag250','dem_area_km2']].notna().all(axis=1);dw=gg.dem_area_km2
    fields=['bio1','bio4','bio12','bio15'];cv=gg[[x+y for x in fields for y in ['_mean','_var']]+['climate_area_km2']].notna().all(axis=1);cw=gg.climate_area_km2
    dcover=dw[dv].sum()/total;ccover=cw[cv].sum()/total;op=np.nan
    if ccover>=.6 and cv.any():
        mu=gg.loc[cv,[x+'_mean' for x in fields]].to_numpy()/sd;va=gg.loc[cv,[x+'_var' for x in fields]].to_numpy()/sd**2;w=cw[cv].to_numpy()
        op=float(np.sum(np.average(va+mu**2,weights=w,axis=0)-np.average(mu,weights=w,axis=0)**2))
    return dict(block=f'{int((lat+90)//15)}:{int((lon+180)//15)}',area=np.log(total),outer_gap=np.log1p(gg.distance_to_continent_km.min()),inner_gap=np.log1p(gap),within_relief=np.log1p(weighted(gg.elev_p90-gg.elev_p10,dv,dw)) if dcover>=.6 else np.nan,within_fragment=weighted(gg.frag250,dv,dw) if dcover>=.6 else np.nan,within_climate=np.log1p(max(op,0)) if np.isfinite(op) else np.nan,abs_lat=abs(lat),effort=np.log1p(eff.reindex(locis).sum()),survey_coverage=gg.loc[gg.island_id.isin(locis),'area_km2'].sum()/total,island_coverage=len(locis)/len(gg),n_islands=len(locis),**{x:weighted(gg[x],gg[x].notna(),al) for x in ['climate_pc1','climate_pc2','climate_pc3','climate_pc4']})
def fs_source(p):
    with zipfile.ZipFile(p/'v168_artifact.zip') as z:x=z.read('s3_ncomms13313-s2.xlsx')
    assert sha(x)=='cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0'
    d=pd.read_excel(io.BytesIO(x),sheet_name='Razanajatovo_etal_data');d['species']=d.Species.str.replace('_',' ',regex=False).str.strip()
    assert d.species.nunique()==1752
    cols=['Autofertility_index_FS','Autofertility_index_SFL'];a={}
    for c in cols:
        d[c]=pd.to_numeric(d[c],errors='coerce');q=d.dropna(subset=[c,'Data_source','species']);assert q[c].between(0,1).all()
        a[c]=q.groupby(['species','Data_source'])[c].median().groupby('species').median()
    return a
def main(p):
    global PIN
    a=SimpleNamespace(key=p/'key.pem',gift=p/'v159_gift_structural.zip',sealed_zip=p/'v157_centroid_sealed.zip',recovery_zip=p/'v157_centroid_recovery.zip',flower_archive=p/'v158_species_links.zip')
    PIN=TREE_PIN;t,_=load_tree(p/'v160_carruthers_tree.zip')
    with zipfile.ZipFile(p/'master.zip') as z:
        el=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',low_memory=False)
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    s,k,_=labels(p/'chapter1_status_flora.csv.gz',eligible);n=s[s.origin_status.eq('native')][['island_id','species','genus']]
    print('ledger',len(n),n.species.nunique(),n.island_id.nunique(),len(k),flush=True)
    panels,_,meta=load_centroids(a,k);c0,m0=panels[500];c1,m1=panels[1000]
    env=m0['env'];c0=c0[c0.n_cells.ge(3)];c1=convert(c1[c1.n_cells.ge(3)],m1,m0)
    ce={'climate500':c0,'climate1000':c1,'climate_union':union_centroids(c0,c1)}
    key=serialization.load_pem_private_key(a.key.read_bytes(),None)
    with zipfile.ZipFile(a.sealed_zip) as z:raw=decrypt(z.read('derived_centroids.sealed'),key)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        em={m['unc']:m for m in meta['panels'] if m['name']=='elevation'}
        ed={u:pd.read_csv(z.open(m['member'])).merge(k[['island_id','species','genus']],on=['island_id','species'],validate='one_to_one') for u,m in em.items()}
    e0=ed[500][ed[500].n_cells.ge(3)];e1=convert(ed[1000][ed[1000].n_cells.ge(3)],em[1000],em[500]);ce['elevation_union']=union_centroids(e0,e1)
    PIN=GIFT_PIN;traits,_,_=gift_source(a,k);D={}
    for field in ['height_max','seed_mass_mean','SLA_mean']:
        q=traits[field].copy();q['value']=(q.value-q.value.mean())/q.value.std(ddof=0);D[field]=q[['value']]
    D['structural_all']=pd.concat([D[k].value.rename(k) for k in D],axis=1).dropna()
    # Additional categorical niche proxies, not evolutionary rates on a continuous trait.
    cat={x:traits[x].value for x in ['woodiness','growth_form','dispersal']}
    N,audit=source_traits(p/'master.zip')
    for x in ['floral_symmetry','floral_form','flower_primary_color','pollen_vector_mode','sex_system']:
        cat[x]=N[x].dropna()
    po,_=globi_portfolios(a,k,'any_flower')
    for mn in [1,2]:
        q=po[po.observed_partner_n.ge(mn)&po.observed_study_n.ge(mn)]
        guilds=sorted(set(x for a0 in q.guild_portfolio for x in a0))
        D['partner_portfolio'+str(mn)]=pd.DataFrame([[float(x in a0)/np.sqrt(len(a0)) for x in guilds] for a0 in q.guild_portfolio],index=q.index,columns=guilds)
    fs=fs_source(p)
    print('sources',{k:len(v) for k,v in ce.items()},{k:len(v) for k,v in D.items()},{k:len(v) for k,v in cat.items()},{k:len(v) for k,v in fs.items()},flush=True)
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str});ras=pd.read_csv(p/'island_raster_metrics_v1461.csv.gz',dtype={'island_id':str})
    eff=pd.read_csv(p/'effort.csv',dtype={'island_id':str}).set_index('island_id').n_records
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
    Z=linkage(pdist(xyz),method='complete')
    geo=geo.merge(ras.drop(columns='area_km2'),on='island_id',how='left',validate='one_to_one')
    pools={g:set(q.species)&t.byname.keys() for g,q in n.groupby('genus')}
    surv=set(n.island_id);cache={}
    for g,pool in pools.items():
        if len(pool)<2:continue
        tree=[(-1,0,None)]+induced(t,pool);pa,ln,sp=zip(*tree);ch=[[] for _ in pa]
        for u in range(1,len(pa)):ch[pa[u]].append(u)
        cache[g]=[(sp[a],sp[b],ln[a]+ln[b]) for a,b in [c for c in ch if len(c)==2 and not any(ch[u] for u in c)] if ln[a]+ln[b]>=.01]
    records=[]
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region
        nn=n.assign(region=n.island_id.map(rm));kk=k.assign(region=k.island_id.map(rm))
        cls={x:d.assign(region=d.island_id.map(rm)).groupby(['region','species'])[(['elevation'] if x.startswith('elevation') else env)].mean() for x,d in ce.items()}
        for ri,gg in geo.groupby('region'):
            locis=set(gg.island_id)&surv
            if not 2<=len(locis)<=62:continue
            z=nn[nn.region.eq(ri)];k0=kk[kk.region.eq(ri)]
            info=region_metrics(gg,xyz,list(locis),eff,np.array([m0['sd'][x] for x in env]))
            native=z.groupby('species').island_id.agg(set).to_dict();spall=set(native)
            context={}
            for field,vals in fs.items():
                zz=vals[vals.index.isin(spall)];context[field]=zz
            cl={x:d.xs(ri,level=0) for x,d in cls.items() if ri in d.index.get_level_values(0)}
            for g,g0 in z.groupby('genus'):
                if g not in cache:continue
                loc=set(g0.species);gfs={}
                for field,vals in context.items():
                    a0=vals[~vals.index.isin(loc)];tag='FS' if field.endswith('_FS') else 'SFL'
                    if len(a0)>=3 and len(set(x.split()[0] for x in a0.index))>=2:gfs[tag]=a0.mean();gfs[tag+'_n']=np.log1p(len(a0))
                for u,v,age in cache[g]:
                    if u not in loc or v not in loc:continue
                    aa,bb=native[u],native[v];ov=bool(aa&bb)
                    r=dict(info,**gfs,protocol='range'+str(dist),region=f'{dist}:{ri}',genus=g,pair_key='|'.join(sorted([u,v])),disjoint=int(not ov),strict=int(aa==bb and len(aa)==1),patristic=age,logage=np.log(age/2),status_coverage=k0.species.nunique()/len(spall),log_native_other=np.log1p(len(spall-loc)),tree_coverage=len(loc&pools[g])/len(loc))
                    for name,d in {**cl,**D}.items():
                        if u in d.index and v in d.index:r[name]=float(np.mean((d.loc[u].to_numpy(float)-d.loc[v].to_numpy(float))**2))
                    for name,d in cat.items():
                        if u in d.index and v in d.index:
                            a,b=set(d[u]),set(d[v]);r[name]=1-len(a&b)/len(a|b)
                    for field,vals in fs.items():
                        if u in vals.index and v in vals.index:
                            tag='FS' if field.endswith('_FS') else 'SFL';r['focal_'+tag]=(vals[u]+vals[v])/2
                    records.append(r)
        print('pairs',dist,len(records),flush=True)
    d=pd.DataFrame(records)
    for prot,N0,D0,C0,CD0 in [('range250',2388,188,445,16),('range500',3036,255,679,25)]:
        q=d[d.protocol.eq(prot)];print(prot,len(q),q.disjoint.sum(),q.strict.sum(),q.climate500.count(),q.loc[q.climate500.notna(),'disjoint'].sum(),flush=True)
        assert (len(q),q.disjoint.sum(),q.climate500.count(),q.loc[q.climate500.notna(),'disjoint'].sum())==(N0,D0,C0,CD0)
    d.to_csv(p/'v175_pairs.csv.gz',index=False)
    receipt={'source_rows':{x:len(v) for x,v in ce.items()},'axes':list(ce)+list(D)+list(cat),'source_trait_audit':audit,'panels':{}}
    for prot,q in d.groupby('protocol'):
        receipt['panels'][prot]={'total':len(q),'disjoint':int(q.disjoint.sum()),'regions':q.region.nunique(),'unique_pairs':q.pair_key.nunique(),'axes':{x:{'rows':int(q[x].count()),'disjoint':int(q.loc[q[x].notna(),'disjoint'].sum()),'regions':q.loc[q[x].notna(),'region'].nunique(),'unique_pairs':q.loc[q[x].notna(),'pair_key'].nunique()} for x in receipt['axes'] if x in q},'FS_rows':int(q.FS.count())}
    (p/'v175_receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt['panels'],indent=2),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--private',type=pathlib.Path,required=True);main(ap.parse_args().private)
