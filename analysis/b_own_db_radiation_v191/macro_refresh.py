"""Fixed v190 native carrier; recompute observed pool with new positive links."""
import argparse,pathlib,json,gzip,sys
import numpy as np,pandas as pd
HERE=pathlib.Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'b_own_db_radiation_v190'),str(HERE.parent/'b_own_db_radiation_v189')]
from pool import native,load_network,registry,pool_context,portfolio,context,fit,GEO,K,ident
from observed_niche import build
from matched_refresh import adequate
from recover import recover
def run(p,o,external=None,locality=None):
    n=native(p);l,reg,_=load_network(p,n,True)
    extra,a=recover(p,n,l,external)
    l=pd.concat([l,extra],ignore_index=True)
    if locality:
        loc=pd.read_csv(locality,keep_default_na=False,dtype={'island_id':str})
        keys=['island_id','plant_key','visitor_key']
        loc=loc.merge(l[keys].drop_duplicates(),on=keys,how='left',indicator=True)
        l=pd.concat([l,loc[loc._merge.eq('left_only')][l.columns]],ignore_index=True)
    g=pd.read_csv(p/'recovered_176/v176_network/global.csv.gz',keep_default_na=False)
    names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
    g=g.merge(names,on='plant_key',validate='many_to_one');g=g[g.plant_genus.eq(g.genus)]
    reg=registry(g,l)
    ctx=pool_context(n,l,reg)
    baseline=pd.read_csv(p/'v190_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    # Pool-only revision; never modify outcomes or original DB.
    d=baseline.drop(columns=[x for x in ctx if x not in K]).merge(ctx,on=K,how='left',validate='many_to_one')
    assert len(d)==len(baseline) and d[['panel']+K+['n_species','endemic_n','climate','BM','OU']].equals(baseline[['panel']+K+['n_species','endemic_n','climate','BM','OU']])
    d.to_csv(o/'v191_macro.csv.gz',index=False)
    s=pd.read_csv(p/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    s=s[s.origin_status.eq('native')&s.endemic_status.isin(['endemic','nonendemic'])].copy();s['endemic']=s.endemic_status.eq('endemic');s=s[['island_id','species','endemic']].drop_duplicates().merge(n[['island_id','species']],on=['island_id','species'],validate='one_to_one')
    assert len(s)==135873
    models={};mom={}
    def add(key,z,y,c,inter,focus):
        r,m=fit(z,y,c,inter,focus);models[key]=r
        if m is not None:mom[key]=m
    report={'native_species':n.species.nunique(),'native_islands':n.island_id.nunique(),'native_rows':len(n),'native_positive_pairs':len(l[['island_id','plant_key','visitor_key']].drop_duplicates()),'native_local_islands':l.island_id.nunique(),'alias':a,'panels':{},'locality_included':bool(locality)}
    for lev in ['strict','moderate']:
        for panel,z in d[d.panel.isin(['full','climate','dated'])].groupby('panel'):
            z=z[adequate(z,lev)]
            y=['endemic_log']+(['climate_log'] if panel!='full' else [])+(['split_density','BM','OU'] if panel=='dated' else [])
            C=GEO+['pool_log_visitors','pool_log_links','pool_log_genera','pool_log_studies','pool_classified','pool_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            R=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','pool_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            z=z.dropna(subset=C+y+['pool_simp'])
            key=lev+'/'+panel
            report['panels'][key]=dict(rows=len(z),islands=z.island_id.nunique(),blocks=z.block.nunique())
            for label,terms in [('full',C),('reduced',R)]:
                add(key+'/'+label,z,y,terms+['pool_simp'],None,['pool_simp','outer_gap','nearest_island','fragment','climate_heterogeneity'])
                add(key+'/'+label+'_assurance',z,y,terms+['pool_simp','assurance','assurance_n'],('pool_simp','assurance'),['pool_simp','assurance','pool_simp:assurance'])
    geo=d[d.panel.eq('full')][K+GEO+['block','native_n','assurance','assurance_n','pool_simp','pool_log_visitors','pool_log_links','pool_log_genera','pool_log_studies','pool_classified','pool_coverage','plants','genera','visitors','links']]
    w,ns=build(l,reg,s,2,2);report['direct_niche']=ns;w=w.merge(geo,on=K,validate='one_to_one');w['coverage']=w.n_species/w.native_n
    for lev in ['strict','moderate']:
        z=w[adequate(w,lev)]
        y=['endemic_log','visitor_identity_disparity','visitor_guild_disparity']
        C=GEO+['pool_log_visitors','pool_log_links','pool_log_genera','pool_log_studies','pool_classified','pool_coverage','coverage','target_log_degree','target_log_studies','target_classified']
        R=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','pool_coverage','coverage','target_log_degree']
        z=z.dropna(subset=C+y+['pool_simp'])
        report['direct_niche'][lev]=dict(rows=len(z),islands=z.island_id.nunique(),endemic_rows=int(z.endemic_n.sum()))
        for label,terms in [('full',C),('reduced',R)]:add('direct_niche/'+lev+'/'+label,z,y,terms+['pool_simp'],None,['pool_simp'])
    r={'support':report,'attempted':len(models),'fitted':len(mom),'models':models}
    (o/'macro_refresh.json').write_text(json.dumps(r,indent=2,allow_nan=False,default=lambda x:x.item()));(o/'macro_moments.gz').write_bytes(gzip.compress(json.dumps(mom,default=lambda x:x.item(),separators=(',',':'),allow_nan=False).encode(),mtime=0));print(report,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--external',type=pathlib.Path);a.add_argument('--locality',type=pathlib.Path);v=a.parse_args();v.out.mkdir(exist_ok=True,parents=True);run(v.private,v.out,v.external,v.locality)
