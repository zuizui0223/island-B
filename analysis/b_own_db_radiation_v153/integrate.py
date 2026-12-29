"""B v153: source-overlap-safe island documentary interaction union.
This is complementary to v151 study-balanced and v152 exact co-survey analyses.
A unioned positive edge is one taxon pair, not a count of independent studies.
Only aggregate source receipts/support/covariances are published.
"""
import argparse,hashlib,io,itertools,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v152'),str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v150')]
import compare_drivers as v
from globi_source import ident,PIN,NROW
from fit_realized_niches import metric,GUILDS
from fit_globi import subsets
j=v.j
K=['island_id','plant_key','visitor_key']
FOCUS='union_nonfocal_visitor_entropy'
EFF=['union_log_links','union_log_plants','union_classified_fraction']
MODES=['all_sources','globi_only','field_networks_only','omit_largest_globi_provider']
AXES=[('reported','coordinate_only',3),('reported','coordinate_only',2),('reported','pollination',3),('reported','pollination',2),('strict','pollination',3),('reported','color',3),('reported','shape',3),('reported','compatibility',3)]
def load_sources(a):
    receipts={};ds={}
    for name in ('eu','wol','globi'):
        p=getattr(a,name);rp=getattr(a,name+'_receipt')
        if not p:continue
        r=json.loads(pathlib.Path(rp).read_text());assert hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()==r['exact_match']['matched_csv_sha256']
        if name=='globi':assert r['complete_scan'] and r['archive_sha256']==PIN and r['source_rows']['raw_rows']==NROW
        d=pd.read_csv(p,dtype={'island_id':str})
        assert len(d)==r['exact_match']['positive_site_link_claims']
        assert d.island_id.nunique()==r['exact_match']['islands']
        ds[name]=d;receipts[name]=r
    assert ds
    return ds,receipts
def union(sources):
    # Sources share studies and even sites. De-duplicate at the estimand's
    # complete key (island, exact plant species, exact visitor species).
    # This deliberately discards claimed source replication.
    if not sources:return pd.DataFrame(columns=K+['plant_genus','guild'])
    z=pd.concat([x[K+['plant_genus','guild']].drop_duplicates() for x in sources],ignore_index=True)
    # Plant genus is available alongside the same hashed exact plant species.
    # Ambiguous genus annotations cannot enter a focal/nonfocal comparison.
    genus=z.groupby('plant_key').plant_genus.agg(lambda a:tuple(sorted(set(a))))
    good=genus[genus.map(len).eq(1)].map(lambda a:a[0]);good.name='plant_genus'
    z=z[z.plant_key.isin(good.index)].copy()
    # Single taxonomic classification per island and visitor species. Conflicting
    # resolved guild annotations become unknown; no source votes by row count.
    guilds=z.groupby(['island_id','visitor_key']).guild.agg(lambda a:tuple(sorted(set(a)&set(GUILDS))))
    guilds=guilds.map(lambda a:a[0] if len(a)==1 else 'unresolved').rename('guild')
    d=z[K].drop_duplicates().merge(good,on='plant_key',validate='many_to_one').merge(guilds,on=['island_id','visitor_key'],validate='many_to_one')
    assert not d.duplicated(K).any()
    return d
def coverage(d):
    return {'deduplicated_positive_island_links':len(d),'islands':int(d.island_id.nunique()),'plant_island_pairs':int(d[['island_id','plant_key']].drop_duplicates().shape[0]),
            'classified_links':int(d.guild.isin(GUILDS).sum()),'distinct_plant_genera':int(d.plant_genus.nunique())}
def overlap(sources):
    out={}
    for a,b in itertools.combinations(sources,2):
        x=sources[a][K].drop_duplicates();y=sources[b][K].drop_duplicates()
        share=x.merge(y,on=K,validate='one_to_one')
        out[a+'__'+b]={'shared_exact_island_taxon_links':len(share),'shared_islands':int(share.island_id.nunique()),'one_source_links':len(x),'other_source_links':len(y)}
    return out
def context(d,q):
    rows=[]
    for island,t in d.groupby('island_id',sort=False):
        focal=q.loc[q.island_id.eq(island),'genus'].unique()
        if not len(focal):continue
        for gen in focal:
            z=t[t.plant_genus.ne(gen)];n=len(z);y=z[z.guild.isin(GUILDS)];c=y.guild.value_counts()
            if n<10 or len(y)<10 or len(y)/n<.5 or y.plant_genus.nunique()<2 or y.visitor_key.nunique()<5:continue
            p=c/c.sum();H=float(-(p*np.log(p)).sum())
            rows.append((island,gen,H,np.log1p(n),np.log1p(z.plant_key.nunique()),len(y)/n))
    return pd.DataFrame(rows,columns=['island_id','genus',FOCUS]+EFF)
def fit_context(q,ys,xs,u,store=False):
    z=q.merge(context(u,q),on=['island_id','genus'],validate='one_to_one')
    # Drop only truly constant ancillary measurements, never a driver.
    cs=[k for k in EFF if z[k].nunique(dropna=True)>1]
    common=v.clean(z,ys,xs+cs+[FOCUS])
    base=v.fit_panel(common,ys,xs+cs,v.GROUPS,with_cv=True)
    plus=v.fit_panel(common,ys,xs+cs+[FOCUS],{**v.GROUPS,'observed_interaction_union':[FOCUS]},with_cv=True,store_moment=store)
    assert base['fit']['n']==plus['fit']['n']
    return {'coverage_before_repeat_genus':{'rows':len(z),'islands':int(z.island_id.nunique())},'same_support_baseline':base,'extended':plus,'constant_ancillary_controls':[k for k in EFF if k not in cs]}
def observed(d,cent,env,counts,fields,min_congeners,minvis,coords):
    # Island-documented co-occurrence, NOT a shared survey or true local
    # utilization frequency. Every species contributes an observed partner set.
    # Availability-adjusted descriptive null uses the island's documented pool.
    resolved=d[d.guild.isin(GUILDS)];pools=resolved.groupby('island_id').visitor_key.nunique()
    carrier=cent.merge(resolved[['island_id','plant_key']].drop_duplicates(),on=['island_id','plant_key'],validate='one_to_one')
    data=resolved.merge(carrier[['island_id','plant_key','genus']],on=['island_id','plant_key'],validate='many_to_one')
    data=data.groupby(['island_id','plant_key']).filter(lambda x:x.visitor_key.nunique()>=minvis)
    carrier=carrier.merge(data[['island_id','plant_key']].drop_duplicates(),on=['island_id','plant_key'],validate='one_to_one')
    carrier=carrier.dropna(subset=list(fields))
    q,sp=j.build(carrier,env,counts,fields,min_congeners)
    if q.empty:return q,{'island_genus_rows':0,'islands':0,'eligible_documented_island_species_rows':len(carrier)}
    records=[];by_island={i:z for i,z in data.groupby('island_id',sort=False)}
    for (island,gen),x in carrier.groupby(['island_id','genus']):
        keys=set(x.plant_key)
        if len(keys)<min_congeners:continue
        t=by_island[island];t=t[t.plant_key.isin(keys)]
        vv={p:dict(y[['visitor_key','guild']].itertuples(index=False,name=None)) for p,y in t.groupby('plant_key')}
        assert len(vv)==len(keys)
        vals=[metric(vv[a],vv[b],pools[island]) for a,b in itertools.combinations(sorted(keys),2)]
        val=np.mean(np.array(vals),axis=0)
        records.append((island,gen,len(vals),*val))
    pairs=pd.DataFrame(records,columns=['island_id','genus','pair_count','visitor_sorensen','visitor_excess','visitor_guild_js','source_log_link_effort','source_log_pool'])
    q=q.merge(pairs,on=['island_id','genus'],validate='one_to_one').merge(coords,on=['island_id','genus'],validate='one_to_one')
    q['coordinate_coverage']=q.n_coord_full/q.known_n
    q['interaction_coverage']=q.n_species/q.n_coord_full
    q['trait_coverage']=q.n_species/q.n_coord_full
    assert q.n_species.le(q.n_coord_full).all()
    sp.update({'median_coord_coverage':float(q.coordinate_coverage.median()),'median_interaction_coverage':float(q.interaction_coverage.median()),'median_trait_coverage':float(q.trait_coverage.median()) if fields else None,'island_genus_rows':len(q),'islands':int(q.island_id.nunique()),'distinct_pairs':int(q.pair_count.sum()),'mean_sorensen':float(q.visitor_sorensen.mean()),'mean_excess':float(q.visitor_excess.mean()),'mean_guild_js':float(q.visitor_guild_js.mean())})
    return q,sp
def main(a):
    for k,h in v.PINS.items():assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==h,k
    sources,receipts=load_sources(a)
    allu=union(list(sources.values())) if 'globi' in sources else None
    modes={'field_networks_only':union([sources[k] for k in ('eu','wol') if k in sources])}
    if 'globi' in sources:modes={'all_sources':allu,**modes}
    omission={}
    if 'globi' in sources:
        gset,omission=subsets(sources['globi'])
        modes['globi_only']=union([sources['globi']])
        modes['omit_largest_globi_provider']=union([gset['omit_largest_provider_and_its_studies']]+[sources[k] for k in ('eu','wol') if k in sources])
    r={'source_pins':v.PINS,'source_receipts':receipts,'globi_full_scan_integrated':'globi' in sources,'source_overlap':overlap(sources),'per_source_union_coverage':{k:coverage(union([d])) for k,d in sources.items()},'union_coverage':{k:coverage(u) for k,u in modes.items()},'provider_omission':omission,
       'scope':'Positive island-by-plant-by-visitor taxon edge union across overlapping source providers; provenance retained separately, no claimed independent study counts. Exclude focal genus entirely from independent visitor entropy predictor, require >=10 classified links and >=50% classified, >=2 nonfocal genera and >=5 visitor species. Source link/plant effort controlled. The direct visitor response uses identical documented plant species sets for endemic count and climate measures; union can include different studies/sites, not co-survey. v152 co-survey results are separate, stronger evidence. No absences inferred.','context_panels':[],'realized_panels':[]}
    s,known,c,T,g,data=j.load(a);g=v.geo_extend(g,a.raster)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        m=next(x for x in json.loads(z.read('receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
        cent=pd.read_csv(z.open(m['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    cent=cent[cent.n_cells.ge(3)].copy();cent['plant_key']=cent.species.map(lambda x:ident('plant',x));cent['island_id']=cent.island_id.astype(str);c['island_id']=c.island_id.astype(str)
    coords=cent.groupby(['island_id','genus']).size().rename('n_coord_full').reset_index()
    for trait_mode,axis,min_congeners in AXES:
        fields=() if axis=='coordinate_only' else j.AXES[axis]
        base=cent.merge(T[trait_mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        q,_=j.build(base,m['env'],c,fields,min_congeners)
        q=q.merge(g,on='island_id',validate='many_to_one');q=v.bio.background(s,T[trait_mode],q,threshold=10)
        ys=['endemic','raw','excess']+(['functional'] if fields else [])
        xs=[k for z in v.GROUPS.values() for k in z]+v.BASE+(['trait_coverage'] if fields else [])
        for mode,u in modes.items():
            if not len(u):continue
            p={'source_mode':mode,'axis':axis,'trait_mode':trait_mode,'min_congeners':min_congeners,**fit_context(q,ys,xs,u,store=(mode=='all_sources' and trait_mode=='reported' and axis in ('coordinate_only','pollination') and min_congeners==3))}
            r['context_panels'].append(p);f=p['extended']['fit'];print('UNION_CONTEXT',mode,axis,trait_mode,min_congeners,f['n'],f['neighborhoods'],f['status'],flush=True)
            # Predefined direct visitor outcome subset only, not chosen on effects.
            if axis not in ('coordinate_only','pollination') or (trait_mode=='strict' and min_congeners!=3):continue
            zz,sp=observed(u,base,m['env'],c,fields,min_congeners,2,coords)
            out={'source_mode':mode,'axis':axis,'trait_mode':trait_mode,'min_congeners':min_congeners,'min_classified_visitors':2,'support':sp}
            if zz.empty:out['geographic_model']={'fit':{'status':'no documented matched congener pairs','n':0,'neighborhoods':0}}
            else:
                zz=zz.merge(g,on='island_id',validate='many_to_one');zz=v.bio.background(s,T[trait_mode],zz,threshold=10)
                ry=ys+['visitor_sorensen','visitor_excess','visitor_guild_js']
                anc=['interaction_coverage','source_log_link_effort','source_log_pool','log_n_species']
                # avoid redundant interaction and trait coverage (same rows).
                rx=[t for t in xs if t!='trait_coverage']+[t for t in anc if zz[t].nunique(dropna=True)>1]
                out['geographic_model']=v.fit_panel(zz,ry,rx,v.GROUPS,with_cv=True,store_moment=(mode=='all_sources' and trait_mode=='reported' and min_congeners==3))
                out['actual_nonfocal_context_model']=fit_context(zz,ry,rx,u,store=False)
            r['realized_panels'].append(out);f=out['geographic_model']['fit'];print('UNION_REALIZED',mode,axis,trait_mode,min_congeners,f['n'],f['neighborhoods'],f['status'],flush=True)
    # Fixed planned families; unavailable source modes/panels remain p=1.
    ptop=len(MODES)*len(AXES)*4;ppair=len(MODES)*len(AXES)*6
    r['planned_context_slope_family']=ptop;r['planned_context_paired_family']=ppair
    for kind,n in [('slope',ptop),('paired_difference',ppair)]:
        arr=[x for p in r['context_panels'] for x in p['extended']['fit'].get('models',[]) if x['type']==kind and x['predictor']==FOCUS]
        running=0
        for i,m in enumerate(sorted(arr,key=lambda x:x.get('p',1))):
            running=max(running,min(1,(n-i)*m.get('p',1)));m['p_holm_union_family']=running
    # Direct realized response contrasts include all geographic groups.
    direct_n=4*5*sum(len(x) for x in v.GROUPS.values())*21
    r['planned_realized_paired_family']=direct_n
    arr=[x for p in r['realized_panels'] for x in p['geographic_model']['fit'].get('models',[]) if x['type']=='paired_difference']
    running=0
    for i,m in enumerate(sorted(arr,key=lambda x:x.get('p',1))):
        running=max(running,min(1,(direct_n-i)*m.get('p',1)));m['p_holm_realized_union_family']=running
    pathlib.Path(a.output).write_text(json.dumps(r,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x,separators=(',',':')))
def selftest():
    rows=[]
    for gen,guild in [('Alpha','bombus'),('Beta','diptera'),('Focal','lepidoptera')]:
        for i in range(6):rows.append(('I',gen+str(i),guild+str(i),gen,guild))
    d=pd.DataFrame(rows,columns=K+['plant_genus','guild'])
    u=union([d,d]);assert len(u)==len(d)
    z=context(u,pd.DataFrame({'island_id':['I'],'genus':['Focal']}))
    assert len(z)==1 and abs(z[FOCUS].iloc[0]-np.log(2))<1e-12
    y=d.copy();y.loc[y.visitor_key.eq('bombus0'),'guild']='diptera';u=union([d,y]);assert len(u)==len(d) and u.loc[u.visitor_key.eq('bombus0'),'guild'].iloc[0]=='unresolved'
    print('PASS island exact-edge union, source deduplication, conflicting taxonomy and focal genus exclusion')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ('status','traits','geo','raster','effort','key','sealed','output','eu','eu-receipt','wol','wol-receipt','globi','globi-receipt'):p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
