"""v163 measured pollen supplementation, exclusion and positive visitor portfolios.
Owner-local raw joins; aggregate-only outputs. No transfer of observations to local sites.
"""
import argparse, hashlib, json, pathlib, sys
import pandas as pd, numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v162'))
import moderation as m
from parse_sources import points,species
net,r=m.net,m.r
K=['island_id','genus']
PL='natural_adequacy'; AUTO='autonomous_capacity'; PART='visitor_guild_partition'
PSHA='264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
    b=p.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def audit(x):
    return {'rows':len(x),'species':int(x.species.nunique()),'studies':int(x.study.nunique()),'islands':int(x.island_id.nunique()) if 'island_id' in x else None}
def pl_data(private,native):
    folder=private/'v163_glopl';p=folder/'GloPL.csv'
    assert sha(p)==PSHA
    d=pd.read_csv(p,encoding='latin1');assert len(d)==2969 and d.Species_accepted_names.nunique()==1265
    q=d.copy();q['species']=q.Species_accepted_names.map(species)
    q['study']=q.DOI.fillna(q.Author+'|'+q.Year.astype(str))
    q['latitude']=q.Latitude;q['longitude']=q.Longitude
    q[PL]=-q.PL_Effect_Size
    sup=q[q.PL_Effect_Size_Type2.eq('Sup')&~q.Constant_added].copy()
    sup['natural']=[x[k] for x,k in zip(sup.to_dict('records'),'Natural_X_'+sup.PL_Effect_Size_Type1)]
    sup['augmented']=[x[k] for x,k in zip(sup.to_dict('records'),'Sup_X_'+sup.PL_Effect_Size_Type1)]
    sup=sup[sup.natural.gt(0)&sup.augmented.gt(0)].copy()
    assert np.allclose(sup[PL],np.log(sup.natural/sup.augmented),atol=1e-9)
    primary=sup[sup.Included_Bennett_et_al_meta_analysis.eq('yes')&sup.species.notna()].copy()
    strict=primary[primary.Emasculated_treatment.eq('no')].copy()
    local=points(primary,str(private/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'))
    loc0=local.merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
    gp=primary.merge(native[['island_id','species','genus']],on='species',validate='many_to_many')
    gs=strict.merge(native[['island_id','species','genus']],on='species',validate='many_to_many')
    return loc0,gp,gs,{'source_sha256':sha(p),'source_records':len(q),'accepted_species':int(q.Species_accepted_names.nunique()),'direct_sup_all':int(q.PL_Effect_Size_Type2.eq('Sup').sum()),'hand_outcross_bagged_not_autonomous':int(q.PL_Effect_Size_Type2.eq('Bagout').sum()),'direct_positive_no_constant_all':audit(sup),'primary':audit(primary),'explicit_nonemasculated':audit(strict),'exact_island_point':audit(local),'exact_native_site':audit(loc0),'native_species_projection':audit(gp),'strict_native_species_projection':audit(gs)}
def auto_data(private,native):
    p=private/'v163_glopl'/'S3_pc_publish.csv'
    assert sha(p)=='38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a'
    d=pd.read_csv(p,encoding='latin1');assert len(d)==1528
    d['species']=d['genus.species'].map(species)
    a=np.array([x['auto.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')])
    o=np.array([x['open.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')])
    ok=np.isfinite(a)&np.isfinite(o)&(o>0)&(a>=0)
    assert ok.sum()==1504 and np.allclose(np.clip(1-a[ok]/o[ok],0,1),d.loc[ok,'pc.comb.r'])
    d[AUTO]=np.nan;d.loc[ok,AUTO]=np.clip(a[ok]/o[ok],0,1)
    # Ratio at outcome selected by original authors; zero natural output cannot imply assurance.
    d['latitude']=d.latitude.astype(float);d['longitude']=d.longitude.astype(float)
    t=d[d.alien.eq('native')&d.species.notna()&d[AUTO].notna()&d.study.notna()].copy()
    l=points(t,str(private/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'))
    loc=l.merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
    z=t.merge(native[['island_id','species','genus']],on='species',validate='many_to_many')
    return loc,z,{'source_sha256':sha(p),'source_records':len(d),'species':int(d.species.nunique()),'source_studies':int(d.study.nunique()),'raw_ratio_verified':int(ok.sum()),'zero_open_excluded':int((o==0).sum()),'native_measured':audit(t),'exact_island_point':audit(l),'exact_native_site':audit(loc),'native_species_projection':audit(z)}
def measure_context(d,keys,metric,prefix):
    # Equal study weighting within species; equal species within nonfocal flora.
    t=d.groupby(K+['species','study'],as_index=False)[metric].median()
    z=t.groupby(K+['species'],as_index=False)[metric].median()
    g=z.groupby(K).agg(n=(metric,'size'),s=(metric,'sum')).reset_index()
    a=g.groupby('island_id').agg(n=('n','sum'),s=('s','sum'),ng=('genus','size')).reset_index()
    x=keys.merge(a,on='island_id').merge(g,on=K,how='left',suffixes=('_all','_focal'))
    n=x.n_all-x.n_focal.fillna(0);s=x.s_all-x.s_focal.fillna(0);ng=x.ng-x.n_focal.notna()
    ok=(n>=3)&(ng>=2);x=x.loc[ok,K].copy();x[metric]=(s/n)[ok].values;x[prefix+'_log_species']=np.log1p(n[ok].values)
    # Exact unique nonfocal studies, not sum of per-species study counts.
    ds={i:g0[['genus','study']].drop_duplicates() for i,g0 in t.groupby('island_id',sort=False)}
    x[prefix+'_log_studies']=[np.log1p(ds[i].loc[ds[i].genus.ne(g),'study'].nunique()) for i,g in x[K].itertuples(index=False,name=None)]
    return x
def edges(d):
    # Same policy as v161 union, optimized vectorized. Guild resolution by visitor within island.
    a=d[['island_id','plant_key','plant_genus','visitor_key','guild']].drop_duplicates()
    b=a[['plant_key','plant_genus']].drop_duplicates();b=b[~b.plant_key.duplicated(keep=False)]
    c=a.loc[~a.guild.isin(['','unresolved']),['island_id','visitor_key','guild']].drop_duplicates()
    c=c[~c.duplicated(['island_id','visitor_key'],keep=False)]
    z=a[['island_id','plant_key','visitor_key']].drop_duplicates().merge(b,on='plant_key',validate='many_to_one').merge(c,on=['island_id','visitor_key'],how='left',validate='many_to_one')
    return z
def partition(a):
    # Mean within-plant unbiased collision minus mean between-plant collision;
    # equals mean half squared L2 separation for known independent partner draws.
    # Binary positive incidence only; unknown links not counted as absent.
    n=a.sum(axis=1);p=a/n[:,None];w=(a*(a-1)).sum(axis=1)/(n*(n-1))
    u=(p*p).sum(axis=1);m=len(a)
    return float(w.mean()-((p.sum(axis=0)**2).sum()-u.sum())/(m*(m-1)))
def network_context(raw,keys):
    e=edges(raw);z=e[e.guild.notna()].copy()
    source={'claims':len(raw),'unique_edges':len(e),'classified_edges':len(z),'islands':int(e.island_id.nunique()),'plant_species':int(e.plant_key.nunique()),'visitor_species':int(e.visitor_key.nunique())}
    # Nonfocal exact recomputation; fast per-island matrices and cached no-focal.
    ec={i:g for i,g in e.groupby('island_id',sort=False)}
    rc={i:g[['plant_genus','study']].drop_duplicates() for i,g in raw.groupby('island_id',sort=False)}
    grouped={i:g.droplevel(0) for i,g in z.groupby(['island_id','plant_genus','plant_key','guild']).size().unstack(fill_value=0).groupby(level=0,sort=False)}
    rr=[]
    for i,kk in keys.groupby('island_id',sort=False):
        if i not in ec or i not in grouped:continue
        q=grouped[i];raw0=rc[i]
        er=ec[i];g0=set(er.plant_genus);cache=None
        for g in kk.genus:
            if g not in g0 and cache is not None:
                if cache:rr.append((i,g,*cache))
                continue
            t=q[q.index.get_level_values(0)!=g];t=t[t.sum(axis=1).ge(2)]
            ef=er[er.plant_genus.ne(g)]
            v=ef[ef.guild.notna()];n=len(ef);nv=len(v);result=()
            if len(t)>=5 and len(set(t.index.get_level_values(0)))>=2 and t.to_numpy().sum()>=20 and n and nv/n>=.5 and v.visitor_key.nunique()>=5:
                a=t.to_numpy(float);counts=v[['visitor_key','guild']].drop_duplicates().guild.value_counts().to_numpy()
                pool=1-(counts*(counts-1)).sum()/(counts.sum()*(counts.sum()-1))
                result=(partition(a),float(pool),np.log1p(n),np.log1p(ef.plant_key.nunique()),np.log1p(raw0[raw0.plant_genus.ne(g)].study.nunique()),nv/n,float(np.log(a.sum(axis=1)).mean()))
                rr.append((i,g,*result))
            if g not in g0:cache=result
    cols=[PART,'visitor_pool_guild_fd','network_log_links','network_log_plants','network_log_studies','network_classified_fraction','network_mean_log_degree']
    return pd.DataFrame(rr,columns=K+cols),source,e
def fit(base,ctx,y,x,target):
    d=base.merge(ctx,on=K,validate='one_to_one')
    eff=[k for k in ctx.columns if k not in K+target]
    # Exclude other focal biotic metrics from single-factor controls.
    eff=[k for k in eff if k not in [PL,AUTO,PART]]
    z=r.v.clean(d,y,x+target+eff)
    # Only omit constant non-target columns; constant outcomes or target columns remain not estimable.
    xx=[k for k in x+eff if not len(z) or z[k].nunique()>1]
    gg={k:[u for u in vals if u in xx] for k,vals in r.v.GROUPS.items()};gg={k:v for k,v in gg.items() if v}
    a=r.model(z,y,xx,gg,False);b=r.model(z,y,xx+target,{**gg,**{k:[k] for k in target}},True)
    return {'baseline':a,'extended':b,'targets':target,'dropped_constant_nuisance':[k for k in x+eff if k not in xx]}
def main(a):
    private=pathlib.Path(a.private);c=private/'v161_carrier';s=private/'v161_sources'
    rec=json.loads((c/'receipt.json').read_text())
    designs=[(p['axis'],pd.read_csv(c/(p['axis']+'.csv.gz'),dtype={'island_id':str}),p['y'],p['x']) for p in rec['panels']]
    guild=private/'v163_guild_carrier.csv.gz'
    if guild.exists():
        d=pd.read_csv(guild,dtype={'island_id':str});xs=[k for v in r.v.GROUPS.values() for k in v]+r.v.BASE+['tree_coverage','trait_coverage']
        ys=['endemic','split_density','climate_BM','climate_OU10','climate_relative_BM','climate_relative_OU10','guild_BM','guild_OU10']
        designs.append(('reported_guild',d,ys,xs))
    ids=pd.concat([d[K] for _,d,_,_ in designs]).drop_duplicates()
    native=net.read(c/'native.csv.gz');assert not native.duplicated(['island_id','species']).any()
    all_local,all_pl,all_strict,pa=pl_data(private,native);local_auto,all_auto,aa=auto_data(private,native)
    native=native[native.island_id.isin(ids.island_id)]
    contexts={}
    pp={'site_measured':all_local,'species_projection_not_local':all_pl,'species_projection_explicit_nonemasculated':all_strict}
    for n,d in pp.items():contexts[n]=measure_context(d[d.island_id.isin(ids.island_id)],ids,PL,'pl')
    ac=measure_context(all_auto[all_auto.island_id.isin(ids.island_id)],ids,AUTO,'auto')
    alc=measure_context(local_auto[local_auto.island_id.isin(ids.island_id)],ids,AUTO,'auto')
    print('GloPL',pa,'exclusion',aa,'contexts',{n:(len(d),d.island_id.nunique()) for n,d in contexts.items()},'auto',len(ac),ac.island_id.nunique(),'local auto',len(alc),alc.island_id.nunique(),flush=True)
    f=pd.concat([net.older(private,k) for k in ['flower','eu','wol']]+[net.read(s/'noori_local.csv.gz')],ignore_index=True)
    f=net.native_context(f[f.island_id.isin(ids.island_id)],native)
    p=pd.concat([net.read(s/k) for k in ['globi_global.csv.gz','noori_global.csv.gz','fontaine_positive.csv.gz']],ignore_index=True)
    p=p[['plant_key','plant_genus','visitor_key','guild','study','provider']].drop_duplicates()
    from emln import read as read_emln
    gm=pd.concat([f[['visitor_key','guild']],p[['visitor_key','guild']]]).drop_duplicates()
    gm=gm[~gm.guild.isin(['','unresolved'])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
    emloc,emglob,em_audit=read_emln(private,dict(zip(gm.visitor_key,gm.guild)))
    emlocal=net.native_context(emloc[emloc.island_id.isin(ids.island_id)],native)
    f0=edges(f);f=pd.concat([f,emlocal],ignore_index=True);f1=edges(f)
    em_audit['native_rate_carrier_unique_edges_added']=len(f1)-len(f0)
    p=pd.concat([p,emglob[p.columns]],ignore_index=True).drop_duplicates()
    print('new EMLN',em_audit,flush=True)
    p=native[['island_id','plant_key','genus']].merge(p,on='plant_key',validate='many_to_many')
    p=p[p.genus.eq(p.plant_genus)].drop(columns='genus')
    nc={};na={}
    for n,d in [('site_measured',f),('species_projection_not_local',p)]:
        nc[n],na[n],e=network_context(d,ids)
        print('network',n,na[n],len(nc[n]),nc[n].island_id.nunique(),flush=True)
    # Optional owner-local context cache, never exported. 
    cache=private/'v163_context_cache';cache.mkdir(exist_ok=True)
    for n,d in contexts.items():d.to_csv(cache/('pl_'+n+'.csv.gz'),index=False)
    ac.to_csv(cache/'auto.csv.gz',index=False);alc.to_csv(cache/'auto_local.csv.gz',index=False)
    for n,d in nc.items():d.to_csv(cache/('net_'+n+'.csv.gz'),index=False)
    # Save only audit and aggregate moments; never export raw study joins/identifiers.
    out={'scope':'v163 fixed v160.1 dated species carriers; positive hand supplementation vs open reproductive output, direct exclusion/open fecundity ratio separately, nonfocal native visitor portfolio guild differentiation. Local points and globally projected documented species values never conflated. No pollination efficiency, historical cause or net speciation inferred; BM and OU fixed 10 Ma effective diffusion.','input_audit':{'GloPL':pa,'Rodger':aa,'network':na,'new_emln_originals':em_audit},'carrier_support':{n:m.support(b) for n,b,y,x in designs},'context_support':{**{'pl_'+n:{'rows':len(d),'islands':int(d.island_id.nunique())} for n,d in contexts.items()},'autonomous_projection':{'rows':len(ac),'islands':int(ac.island_id.nunique())},'autonomous_site':{'rows':len(alc),'islands':int(alc.island_id.nunique())},**{'net_'+n:{'rows':len(d),'islands':int(d.island_id.nunique())} for n,d in nc.items()}},'panels':[]}
    tests=[]
    for scope,p0,n0 in [('local','site_measured','site_measured'),('local_network_projected_pl','species_projection_not_local','site_measured'),('projected','species_projection_not_local','species_projection_not_local'),('projected_nonemasculated','species_projection_explicit_nonemasculated','species_projection_not_local')]:
        pc=contexts[p0];cc=nc[n0];aut=alc if scope=='local' else ac
        specs=[('joint',pc.merge(aut,on=K).merge(cc,on=K),[PL,AUTO,PART])]
        if scope in ['local','projected']:
            specs += [('adequacy_only',pc,[PL]),('partition_only',cc,[PART]),('adequacy_partition',pc.merge(cc,on=K),[PL,PART])]
        if scope in ['local','projected']:specs += [('autonomy_only',aut,[AUTO])]
        for name,b,y,x in designs:
            for typ,ctx,target in specs:
                z=fit(b,ctx,y,x,target)
                out['panels'].append({'scope':scope,'axis':name,'design':typ,**z})
                print(scope,name,typ,z['extended']['support'],z['extended']['result']['status'],flush=True)
                if scope in ['local','projected'] and name in ['coordinate_only','height_max'] and typ=='joint':
                    tests.extend(t for t in z['extended']['result'].get('models',[]) if t['predictor'] in target)
        pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':')))
    # All prespecified joint-model slopes and contrasts for two primary endpoints families.
    h=0
    for i,t in enumerate(sorted(tests,key=lambda z:z.get('p',1))):
        h=max(h,min(1,(len(tests)-i)*t.get('p',1)));t['p_holm_primary_family']=h
    out['primary_estimable_tests']=len(tests)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':')))
def selftest():
    # Pure nonoverlap=1; identical specialist portfolios=0; finite sampling correction can be negative.
    assert np.isclose(partition(np.array([[2,0],[0,2]])),1)
    assert np.isclose(partition(np.array([[2,0],[2,0]])),0)
    assert partition(np.array([[1,1],[1,1]]))<0
    print('PASS positive incidence partition and finite-sample correction')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private');p.add_argument('--output');p.add_argument('--selftest',action='store_true');a=p.parse_args()
    selftest()
    if not a.selftest:main(a)
