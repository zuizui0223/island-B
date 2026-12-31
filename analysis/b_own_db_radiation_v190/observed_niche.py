"""Observed within-island congener visitor differentiation on the same
native, status-resolved plant set used to count endemics. Positive records
alone do not establish exclusive pollination niches or reproductive isolation."""
import argparse,pathlib,sys,json,gzip,itertools
import pandas as pd,numpy as np
HERE=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'b_own_db_radiation_v189'))
from pool import load_network,native,K,fit,GEO
from matched_refresh import adequate

def metrics(a,b):
    # Each element is a distinct classified visitor ID; Hellinger guild
    # distances weight each recorded identity once, not visit frequency.
    av,ac,ast=a;bv,bc,bst=b
    jac=1-len(av&bv)/len(av|bv)
    guilds=set(ac)|set(bc)
    h=np.sqrt(sum((np.sqrt(ac.get(g,0)/len(av))-np.sqrt(bc.get(g,0)/len(bv)))**2 for g in guilds)/2)
    return jac,h,bool(ast&bst)

def build(l,reg,status,minv,minplants):
    t=l.assign(guild=l.visitor_key.map(reg).fillna('unresolved'))
    t=t.merge(status,on=['island_id','species'],validate='many_to_one')
    # Positive edges only, and known endemism. No missing records as zeros.
    plants=[]
    for (i,g,sp),z in t.groupby(['island_id','genus','species']):
        v=z[['visitor_key','guild']].drop_duplicates()
        w=v[v.guild.ne('unresolved')]
        if len(w)<minv or len(w)/len(v)<.5:continue
        plants.append({'island_id':i,'genus':g,'species':sp,'endemic':bool(z.endemic.iloc[0]),
                       'profile':(set(w.visitor_key),w.guild.value_counts().to_dict(),set(z.study)),
                       'degree':len(w),'studies':z.study.nunique(),'classified':len(w)/len(v)})
    pp=pd.DataFrame(plants);out=[]
    if not len(pp):return pd.DataFrame(),{}
    for (i,g),z in pp.groupby(K):
        if len(z)<minplants:continue
        pairs=[metrics(a,b) for a,b in itertools.combinations(z.profile,2)]
        v=np.array(pairs,float)
        out.append(dict(island_id=i,genus=g,n_species=len(z),endemic_n=int(z.endemic.sum()),endemic_log=np.log1p(z.endemic.sum()),log_n=np.log(len(z)),n_pairs=len(v),
                        visitor_identity_disparity=v[:,0].mean(),visitor_guild_disparity=v[:,1].mean(),shared_study_pair_fraction=v[:,2].mean(),
                        target_log_degree=np.log1p(z.degree).mean(),target_log_studies=np.log1p(z.studies).mean(),target_classified=z.classified.mean()))
    w=pd.DataFrame(out)
    return w,{'qualified_plant_island_profiles':len(pp),'plant_species':pp.species.nunique(),'islands_with_qualified_plants':pp.island_id.nunique(),
              'congener_rows':len(w),'congener_islands':w.island_id.nunique() if len(w) else 0,'congener_matched_species_island_rows':int(w.n_species.sum()) if len(w) else 0,
              'congener_endemic_rows':int(w.endemic_n.sum()) if len(w) else 0,'pairs':int(w.n_pairs.sum()) if len(w) else 0}

def main(p,o):
    n=native(p);l,reg,_=load_network(p,n,True)
    s=pd.read_csv(p/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    s=s[s.origin_status.eq('native')&s.endemic_status.isin(['endemic','nonendemic'])].copy()
    s['endemic']=s.endemic_status.eq('endemic');s=s[['island_id','species','endemic']].drop_duplicates()
    assert not s.duplicated(['island_id','species']).any()
    s=s.merge(n[['island_id','species']],on=['island_id','species'],validate='one_to_one')
    assert len(s)==135873
    macro=pd.read_csv(p/'v190_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    cols=K+GEO+['block','native_n','assurance','assurance_n','pool_simp','pool_equal_simp','pool_dominance','pool_log_visitors','pool_log_links','pool_log_genera','pool_log_studies','pool_classified','pool_coverage','plants','genera','visitors','links']
    geo=macro[macro.panel.eq('full')][cols];assert not geo.duplicated(K).any()
    r={};m={};support={}
    def add(key,z,y,c,inter,focus):
        a,b=fit(z,y,c,inter,focus);r[key]=a
        if b is not None:m[key]=b
    for minv,minplants in [(2,2),(3,2),(2,3)]:
        tag=f'{minv}visitors_{minplants}plants'
        w,receipt=build(l,reg,s,minv,minplants);support[tag]=receipt
        if not len(w):continue
        w=w.merge(geo,on=K,validate='one_to_one')
        w['coverage']=w.n_species/w.native_n
        assert w.coverage.le(1+1e-10).all()
        for lev in ['strict','moderate']:
            z=w[adequate(w,lev)].copy()
            y=['endemic_log','visitor_identity_disparity','visitor_guild_disparity']
            full=GEO+['pool_log_visitors','pool_log_links','pool_log_genera','pool_log_studies','pool_classified','pool_coverage','coverage','target_log_degree','target_log_studies','target_classified']
            red=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','pool_coverage','coverage','target_log_degree']
            z=z.dropna(subset=full+y+['pool_simp'])
            pp=f'{tag}/{lev}/'
            support[tag][lev]={'rows':len(z),'islands':z.island_id.nunique(),'species_island_rows':int(z.n_species.sum()),'endemic_rows':int(z.endemic_n.sum()),'pairs':int(z.n_pairs.sum()),'mean_shared_bibliography_pair_fraction':float(z.shared_study_pair_fraction.mean()) if len(z) else None}
            for mode,c in [('base',full),('reduced',red)]:
                add(pp+mode,z,y,c+['pool_simp'],None,['pool_simp','outer_gap','nearest_island','fragment','climate_heterogeneity'])
                add(pp+mode+'_size',z,y,c+['pool_simp','log_n'],None,['pool_simp'])
                add(pp+mode+'_assurance',z,y,c+['pool_simp','assurance','assurance_n'],('pool_simp','assurance'),['pool_simp','assurance','pool_simp:assurance'])
        print(tag,support[tag],flush=True)
    out={'support':support,'attempted':len(r),'fitted':len(m),'models':r}
    default=lambda x:x.item()
    (o/'observed_niche.json').write_text(json.dumps(out,indent=2,default=default,allow_nan=False))
    raw=gzip.compress(json.dumps(m,default=default,separators=(',',':'),allow_nan=False).encode(),mtime=0)
    for f in o.glob('niche_moments.gz.part*'):f.unlink()
    for i in range(0,len(raw),45000):(o/f'niche_moments.gz.part{i//45000:02d}').write_bytes(raw[i:i+45000])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
