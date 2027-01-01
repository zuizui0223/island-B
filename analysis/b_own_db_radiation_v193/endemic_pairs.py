"""Global distinct-island endemic congener and frozen sampled sister-pair analysis.
Nonfocal observed guild diversity, not projected species distributions.
"""
import ast, argparse, itertools, json, gzip, pathlib, sys, zipfile, functools
import numpy as np
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
for version in [189,190,191]:
    sys.path.insert(0,str(ROOT/f'b_own_db_radiation_v{version}'))
from pool import native,load_network,pool_context
from paired_excess import model
from observed_niche import metrics

def extract(path,names,env):
    tree=ast.parse(path.read_text())
    nodes=[n for n in tree.body if (isinstance(n,ast.FunctionDef) and n.name in names) or (isinstance(n,ast.Assign) and any(isinstance(x,ast.Name) and x.id in names for x in n.targets))]
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),env)
def floral(p,n):
    env=dict(np=np,pd=pd,json=json,zipfile=zipfile)
    extract(ROOT/'b_own_db_radiation_v158/trait_ontology.py',{'FIELDS','norm','source_traits'},env)
    extract(ROOT/'b_own_db_radiation_v176/carrier.py',{'CMAP','SMAP','FMAP','DMAP','floral'},env)
    with zipfile.ZipFile(p/'master.zip') as z:
        f=next(i for i in z.namelist() if i.endswith('/all_species_trait_evidence.csv.gz'))
        e=pd.read_csv(z.open(f),compression='gzip',low_memory=False)
    return env['floral'](p,e,n)
def dist(a,b):
    return 1-len(set(a)&set(b))/len(set(a)|set(b))
def hav(a,b):
    lat1,lon1,lat2,lon2=np.radians([a[0],a[1],b[0],b[1]])
    t=np.sin((lat2-lat1)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin((lon2-lon1)/2)**2
    return 12742*np.arcsin(np.sqrt(np.clip(t,0,1)))
def main(p,o,extra=None):
    o.mkdir(parents=True,exist_ok=True)
    n=native(p); l,reg,_=load_network(p,n,True)
    addons=[p/'v191_owner/alias_new.csv.gz',p/'v192_owner/locality_new.csv.gz']+([extra] if extra else [])
    for f in addons:
        q=pd.read_csv(f,dtype={'island_id':str},keep_default_na=False)
        if len(q):
            assert set(l.columns).issubset(q.columns)
            l=pd.concat([l,q[l.columns]],ignore_index=True)
    known=l[~l.guild.isin(['unresolved',''])][['visitor_key','guild']].drop_duplicates()
    old=pd.DataFrame(reg.items(),columns=['visitor_key','guild'])
    known=pd.concat([known,old]).drop_duplicates()
    known=known[~known.visitor_key.duplicated(keep=False)]
    reg=known.set_index('visitor_key').guild.to_dict()
    s=pd.read_csv(p/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    s=s[s.origin_status.eq('native')&s.endemic_status.eq('endemic')][['island_id','species']].drop_duplicates()
    s=s.merge(n,on=['island_id','species'],validate='one_to_one')
    z=n.groupby('species').island_id.nunique()
    s=s[s.species.map(z).eq(1)].copy()
    rr={'native_links':len(l[['island_id','plant_key','visitor_key']].drop_duplicates()),'native_network_islands':l.island_id.nunique(),'single_island_endemic_species':s.species.nunique(),'endemic_islands':s.island_id.nunique(),'endemic_genera':s.genus.nunique(),'multi_island_genera':int(s.groupby('genus').island_id.nunique().gt(1).sum())}
    print(rr,flush=True)
    F,fr=floral(p,n)
    rr['floral_coverage']=fr
    C=pool_context(n,l,reg)
    C=C[C.plants.ge(5)&C.genera.ge(3)&C.visitors.ge(8)&C.links.ge(10)&C.pool_classified.ge(.5)].copy()
    C['strict']=C.plants.ge(10)&C.genera.ge(5)&C.visitors.ge(10)&C.links.ge(20)
    C['fd']=1-C.pool_simp
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str}).drop_duplicates('island_id').set_index('island_id')
    gcols=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief','effort']
    mm=pd.read_csv(p/'v190_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    mm=mm[mm.panel.eq('full')][['island_id','genus']+gcols+['assurance']].drop_duplicates(['island_id','genus'])
    C=C.merge(mm,on=['island_id','genus'],validate='one_to_one')
    ss=s.merge(C,on=['island_id','genus'],validate='many_to_one')
    pool_links={i:q[['genus','visitor_key']].drop_duplicates().assign(guild=lambda z:z.visitor_key.map(reg)).dropna(subset=['guild']) for i,q in l.groupby('island_id')}
    @functools.lru_cache(maxsize=None)
    def pool_profile(i,g):
        q=pool_links[i];q=q[q.genus.ne(g)][['visitor_key','guild']].drop_duplicates()
        return set(q.visitor_key),q.guild.value_counts().to_dict(),set()
    rr['pool_supported_endemic_species']=ss.species.nunique();rr['pool_supported_islands']=ss.island_id.nunique()
    rr['pool_supported_cross_island_genera']=int(ss.groupby('genus').island_id.nunique().gt(1).sum())
    ll=l.merge(s[['island_id','species']],on=['island_id','species'],validate='many_to_one')
    rr['endemic_observed_links']=len(ll[['island_id','plant_key','visitor_key']].drop_duplicates());rr['endemic_observed_species']=ll.species.nunique();rr['endemic_observed_islands']=ll.island_id.nunique()
    profiles={}
    for (i,sp),q in ll.groupby(['island_id','species']):
        v=q[['visitor_key']].drop_duplicates().copy();v['guild']=v.visitor_key.map(reg).fillna('unresolved');w=v[v.guild.ne('unresolved')]
        if len(w) and len(w)/len(v)>=.5:
            profiles[(i,sp)]=(set(w.visitor_key),w.guild.value_counts().to_dict(),set(q.study))
    sisters=pd.read_csv(p/'recovered_176/v176_pairs.csv.gz',low_memory=False)
    sisters=sisters[sisters.protocol.eq('range500')].drop_duplicates('pair_key').set_index('pair_key')
    nhm=['flower_color_augmented','flower_form_augmented','flower_symmetry_augmented','flower_orientation_augmented','flower_corolla_length_nhm','flower_petal_width_nhm']
    # Cross-island species pairing is within genus and independent of trait observations.
    rows=[]
    for genus,g in ss.groupby('genus'):
        for (ia,a),(ib,b) in itertools.combinations(g.groupby('island_id'),2):
            if ia not in geo.index or ib not in geo.index:continue
            ga,gb=geo.loc[ia],geo.loc[ib]
            pt=['island_latitude','island_longitude']; aa,bb=ga[pt].to_numpy(float),gb[pt].to_numpy(float)
            km=hav(aa,bb)
            if not np.isfinite(km) or km>1000:continue
            x,y=a.iloc[0],b.iloc[0];midlat=(aa[0]+bb[0])/2;midlon=aa[1]+((bb[1]-aa[1]+180)%360-180)/2;midlon=(midlon+180)%360-180
            cd=[f'climate_pc{k}' for k in range(1,5)]
            env=np.linalg.norm(ga[cd].to_numpy(float)-gb[cd].to_numpy(float))
            base=dict(island_id=ia+'|'+ib,genus=genus,block=f'{int((midlat+90)//15)}:{int((midlon+180)//15)}',km=km,log_distance=np.log1p(km),climate_distance=env,strict=bool(x.strict and y.strict),fd=(x.fd+y.fd)/2,fd_difference=abs(x.fd-y.fd))
            base['pool_identity_turnover'],base['pool_guild_turnover'],_=metrics(pool_profile(ia,genus),pool_profile(ib,genus))
            for c in gcols+['pool_log_visitors','pool_coverage','pool_log_studies','assurance']:
                base[c]=(x[c]+y[c])/2
            for sa,sb in itertools.product(a.species,b.species):
                k='|'.join(sorted([sa,sb]));r=dict(base,species_pair=k,sister=k in sisters.index)
                for trait,lookup in F.items():
                    if sa in lookup and sb in lookup:r[trait]=dist(lookup[sa],lookup[sb])
                for k2 in ['color_form','color_symmetry']:
                    axes=k2.split('_')
                    if all(t in r for t in axes):r[k2]=np.mean([r[t] for t in axes])
                if r['sister']:
                    row=sisters.loc[k]
                    for c in nhm+['patristic']:r[c]=row[c]
                pa,pb=profiles.get((ia,sa)),profiles.get((ib,sb))
                if pa is not None and pb is not None:
                    r['jaccard'],r['hellinger'],r['shared_study']=metrics(pa,pb)
                    r['min_degree']=min(len(pa[0]),len(pb[0]));r['log_degree']=(np.log1p(len(pa[0]))+np.log1p(len(pb[0])))/2
                    r['log_studies']=(np.log1p(len(pa[2]))+np.log1p(len(pb[2])))/2
                rows.append(r)
    d=pd.DataFrame(rows)
    print('all rows',len(d),'sisters',d.sister.sum(),'direct',d.hellinger.notna().sum() if 'hellinger' in d else 0,flush=True)
    d.to_csv(o/'private_endemic_pairs.csv.gz',index=False)
    models={};mom={};support={}
    axes=['color','form','symmetry','color_form','color_symmetry','color_strict','form_strict','symmetry_strict']+nhm
    for scope in ['congeners','sisters']:
      for radius in [500,1000]:
       for lev in ['moderate','strict']:
        dd=d[d.km.le(radius)]
        if scope=='sisters':dd=dd[dd.sister]
        if lev=='strict':dd=dd[dd.strict]
        key=f'{scope}/{radius}/{lev}'
        support[key]={'pairs':len(dd),'island_pairs':dd.island_id.nunique(),'genera':dd.genus.nunique(),'blocks':dd.block.nunique(),'direct_profiles':int(dd.hellinger.notna().sum()) if 'hellinger' in dd else 0,'outcomes':{}}
        for y in axes+['hellinger','jaccard']:
            if y not in dd:continue
            panels=[('all',dd)]
            if 'hellinger' in dd and 'min_degree' in dd:
                panels += [('matched2',dd[dd.min_degree.ge(2)]),('matched3',dd[dd.min_degree.ge(3)])]
            for panel,zz in panels:
                if y in ['hellinger','jaccard'] and panel=='all':panel='matched1'
                zz=zz.dropna(subset=[y])
                k3=f'{y}/{panel}'
                support[key]['outcomes'][k3]=dict(species_pairs=len(zz),geographic_pairs=zz.island_id.nunique(),genera=zz.genus.nunique(),blocks=zz.block.nunique(),mean=float(zz[y].mean()) if len(zz) else None)
                if not len(zz):continue
                base=['fd','log_distance','climate_distance','pool_log_visitors','pool_coverage']
                if scope=='sisters':base+=['patristic']
                terms={'fd':['fd'],'turnover':['pool_guild_turnover'],'joint':['fd','pool_guild_turnover'],'distance_joint':['fd','pool_guild_turnover','log_distance','climate_distance'],'adjusted':base,'turnover_adjusted':base+['pool_guild_turnover'],'geography':base+['area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']}
                if panel.startswith('matched'):terms['adjusted']+=['log_degree','log_studies']
                cols=list(dict.fromkeys([y]+[k for v in terms.values() for k in v]))
                u=zz.groupby(['island_id','genus','block'])[cols].mean().reset_index()
                for spec,tt in terms.items():
                    k4=f'{key}/{k3}/{spec}'
                    res,m=model(u,y,tt,['fd','pool_guild_turnover']);models[k4]=res
                    if m is not None:mom[k4]=m
    # Exploratory descriptive slopes: cluster-balanced units even if global
    # inference is underidentified. No p-values from sparse regional samples.
    descriptive={}
    for radius in [500,1000]:
      dd=d[d.km.le(radius)]
      for y in ['color','hellinger','jaccard']:
       for label,w in [('available',dd),('two_visitors',dd[dd.min_degree.ge(2)])]:
        if y not in w:continue
        q=w.dropna(subset=[y]);u=q.groupby(['island_id','genus','block'])[['fd','pool_guild_turnover',y]].mean().reset_index()
        def stats(z):
            return {'units':len(z),'island_pairs':z.island_id.nunique(),'genera':z.genus.nunique(),'blocks':z.block.nunique(),'mean':float(z[y].mean()) if len(z) else None,'fd_correlation':float(z.fd.corr(z[y])) if len(z)>=3 and z.fd.std()>0 and z[y].std()>0 else None,'pool_turnover_correlation':float(z.pool_guild_turnover.corr(z[y])) if len(z)>=3 and z.pool_guild_turnover.std()>0 and z[y].std()>0 else None}
        descriptive[f'{radius}/{y}/{label}']={'all':stats(u),'by_block':{k:stats(z) for k,z in u.groupby('block')}}
    common={}
    for mn in [1,2,3]:
      for y in ['color','form','symmetry']:
        if y not in d:continue
        z=d[d.min_degree.ge(mn)].dropna(subset=[y,'hellinger'])
        common[f'{mn}/{y}']={'species_pairs':len(z),'genera':z.genus.nunique(),'island_pairs':z.island_id.nunique(),'blocks':z.block.nunique()}
    result=dict(receipt=rr,support=support,models=models,attempted=len(models),fitted=len(mom),exploratory=descriptive,common_outcomes=common)
    (o/'endemic_pairs.json').write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda x:x.item()))
    (o/'endemic_moments.gz').write_bytes(gzip.compress(json.dumps(mom,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
    print('models',len(mom),'/',len(models),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--extra',type=pathlib.Path);v=a.parse_args();main(v.private,v.out,v.extra)
