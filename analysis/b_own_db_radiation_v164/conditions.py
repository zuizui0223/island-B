"""Assurance × isolation/heterogeneity on frozen common dated carriers; no site projection masquerading as observation."""
import argparse,pathlib,json,sys
import numpy as np,pandas as pd
from sources import a,assay,additional_network,emln,receipt
net,r,m=a.net,a.r,a.m
K=a.K
MOD=['outer_gap','inner_gap','within_fragment','within_climate']
TARGET=[a.AUTO+'__'+k for k in MOD]
def audit(d):
    return dict(rows=len(d),islands=int(d.island_id.nunique()))
def model_panel(b,ctx,y,x,targets):
    d=b.merge(ctx,on=K,validate='one_to_one')
    e=[k for k in ctx.columns if k not in K+[a.PL,a.AUTO,a.PART]]
    predictors=x+e+targets
    z=r.v.clean(d,y,predictors)
    xx=[k for k in predictors if k in targets+MOD or not len(z) or z[k].nunique()>1]
    g={k:[u for u in v if u in xx] for k,v in r.v.GROUPS.items()};g={k:v for k,v in g.items() if v}
    g.update({k:[k] for k in targets})
    for k,t in zip(MOD,TARGET):z[t]=m.prod(z,k,a.AUTO) if len(z) else np.nan
    z=r.v.clean(z,y,xx+TARGET)
    base=r.model(z,y,xx,g,False)
    ex=r.model(z,y,xx+TARGET,{**g,'assurance_conditions':TARGET},True)
    for q in (base,ex):
        zz=q['result']
        if zz['status']=='fit':
            zz['models']=[t for t in zz['models'] if t['predictor'] in targets+TARGET and (t['response'] in ['split_density','climate_BM','climate_OU10','climate_relative_BM','climate_relative_OU10'] or t['response'].startswith('split_density minus climate_'))]
    ss={}
    if ex['result']['status']=='fit':
        w=1/z.groupby('island_id').island_id.transform('size')
        for k,t in zip(MOD,TARGET):
            p=z[t].to_numpy();sd=np.sqrt(np.average((p-np.average(p,weights=w))**2,weights=w))
            ss[k]={h:{'low':B[a.AUTO]-B[t]/sd,'mean':B[a.AUTO],'high':B[a.AUTO]+B[t]/sd} for h,B in ex['result']['driver_blocks']['slopes'].items() if h in y}
    return {'baseline':base,'extended':ex,'targets':targets,'moderators':MOD,'simple_slopes':ss,'before_repeated_genus_gate':audit(d)}
def main(p,out):
    c=p/'v161_carrier';s=p/'v161_sources';folder=p/'v164_sources';rr=receipt(folder)
    rec=json.loads((c/'receipt.json').read_text())
    designs=[(z['axis'],pd.read_csv(c/(z['axis']+'.csv.gz'),dtype={'island_id':str}),z['y'],z['x']) for z in rec['panels']]
    guild=pd.read_csv(p/'v163_guild_carrier.csv.gz',dtype={'island_id':str})
    designs.append(('reported_guild',guild,rec['panels'][0]['y']+['guild_BM','guild_OU10'],rec['panels'][0]['x']+['trait_coverage']))
    ids=pd.concat([b[K] for n,b,y,x in designs]).drop_duplicates()
    native=net.read(c/'native.csv.gz');assert not native.duplicated(['island_id','species']).any()
    gpkg=str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
    lp,pp,sp,pa=a.pl_data(p,native);la,aa,au=a.auto_data(p,native)
    src,new,sa=assay(folder,gpkg)
    matched=new.merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
    la0=pd.concat([la,matched],ignore_index=True);lp0=pd.concat([lp,matched[matched[a.PL].notna()]],ignore_index=True)
    # Projection is a separate nonlocal estimand; never used to augment local observations.
    proj=src.drop(columns=['latitude','longitude']).merge(native[['island_id','species','genus']],on='species',validate='many_to_many')
    aa0=pd.concat([aa,proj],ignore_index=True);pp0=pd.concat([pp,proj[proj[a.PL].notna()]],ignore_index=True)
    sa.update({'native_site_matches':a.audit(matched),'native_site_supplementation_matches':a.audit(matched[matched[a.PL].notna()]),'native_site_matches_on_rate_islands':a.audit(matched[matched.island_id.isin(ids.island_id)]),'native_projected_matches_not_local':a.audit(proj)})
    print('ASSAYS',sa,flush=True)
    local=pd.concat([net.older(p,k) for k in ['flower','eu','wol']]+[net.read(s/'noori_local.csv.gz')],ignore_index=True)
    pool=pd.concat([net.read(s/k) for k in ['globi_global.csv.gz','noori_global.csv.gz','fontaine_positive.csv.gz']],ignore_index=True)
    gm=pd.concat([local[['visitor_key','guild']],pool[['visitor_key','guild']]]).drop_duplicates();gm=gm[~gm.guild.isin(['','unresolved'])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
    registry=dict(zip(gm.visitor_key,gm.guild))
    from emln import read as previous_emln
    # sources.emln function shadows module only as imported function; original v163 emln is imported above via path.
    old,_,_=previous_emln(p,registry)
    f0=net.native_context(pd.concat([local,old],ignore_index=True),native)
    # Avoid counting the previously incorporated EMLN sources twice by edge and study ID.
    nw,na=additional_network(folder,gpkg,registry);em,ea=emln(folder,gpkg,registry)
    newnet=net.native_context(pd.concat([nw,em],ignore_index=True),native)
    f=pd.concat([f0,newnet],ignore_index=True).drop_duplicates(subset=['island_id','plant_key','visitor_key','guild','study','provider'])
    e0=a.edges(f0);e1=a.edges(f)
    def nd(x):return {'edges':len(x),'islands':int(x.island_id.nunique()),'plants':int(x.plant_key.nunique())}
    na.update({'all_native_old':nd(e0),'all_native_expanded':nd(e1),'new_source_native':nd(a.edges(newnet)), 'new_unique_native_edges':len(e1)-len(e0),'new_unique_rate_island_edges':len(e1[e1.island_id.isin(ids.island_id)])-len(e0[e0.island_id.isin(ids.island_id)]),'emln_original_scan':ea})
    print('NETWORK',na,flush=True)
    lc=a.measure_context(la0,ids,a.AUTO,'auto');pc=a.measure_context(lp0,ids,a.PL,'pl')
    ap=a.measure_context(aa0,ids,a.AUTO,'auto');pp=a.measure_context(pp0,ids,a.PL,'pl')
    nc,network_audit,_=a.network_context(f[f.island_id.isin(ids.island_id)],ids)
    np0=pd.read_csv(p/'v163_context_cache/net_species_projection_not_local.csv.gz',dtype={'island_id':str})
    contexts={
      'all_local_joint':(lc.merge(pc,on=K).merge(nc,on=K),[a.AUTO,a.PL,a.PART]),
      'local_autonomy_only':(lc,[a.AUTO]),
      'local_both_assays':(lc.merge(pc,on=K),[a.AUTO,a.PL]),
      'local_autonomy_network':(lc.merge(nc,on=K),[a.AUTO,a.PART]),
      'projected_assays_local_network':(ap.merge(pp,on=K).merge(nc,on=K),[a.AUTO,a.PL,a.PART]),
      'all_projected_not_local':(ap.merge(pp,on=K).merge(np0,on=K),[a.AUTO,a.PL,a.PART])}
    result={'scope':'v164 frozen dated carriers, expanding named-island and point-verified original experiments and observed positive local flower visitation; direct and projected evidence separated. Sampled split density not speciation; centroid diffusion not niche breadth or literal expansion. Genus FE and two-way genus/spatial clustered inference, equal island weights, common rows.','sources':[{'source':q['source'],'status':q['status'],'files':len(q['files']),'failures':q['failures']} for q in rr],'assays':sa,'network':na,'local_network_audit':network_audit,
      'context_support':{n:audit(d) for n,d in [('local_auto',lc),('local_PL',pc),('local_net',nc),('projected_auto',ap),('projected_PL',pp)]+[(n,d) for n,(d,t) in contexts.items()]},'panels':[]}
    print('CONTEXT',result['context_support'],flush=True)
    out.write_text(json.dumps(result,allow_nan=False,separators=(',',':')))
    for scope,(ctx,targets) in contexts.items():
        for name,b,y,x in designs:
            z=model_panel(b,ctx,y,x,targets)
            result['panels'].append({'scope':scope,'axis':name,**z})
            print(scope,name,z['extended']['support'],z['extended']['result']['status'],flush=True)
        out.write_text(json.dumps(result,allow_nan=False,separators=(',',':')))
    tests=[];sec=[]
    for z in result['panels']:
        ts=[t for t in z['extended']['result'].get('models',[]) if t['predictor'] in TARGET]
        (tests if z['axis'] in ['coordinate_only','seed_mass_mean'] and z['scope'] in ['all_local_joint','all_projected_not_local'] else sec).extend(ts)
    for tt in [tests,sec]:
        h=0
        for i,t in enumerate(sorted(tt,key=lambda t:t['p'])):
            h=max(h,min(1,(len(tt)-i)*t['p']));t['p_holm']=h
    result['primary_tests']=len(tests);result['secondary_tests']=len(sec)
    out.write_text(json.dumps(result,allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--output',required=True)
    q=p.parse_args();main(pathlib.Path(q.private),pathlib.Path(q.output))
