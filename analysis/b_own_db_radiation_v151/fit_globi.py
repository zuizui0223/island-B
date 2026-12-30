"""Matched species panel and source-only documentary interaction composition.
Exact polygon match is performed by v150 match_external_geography.py.
Source gaps are unobserved, never zero. No coordinate, taxon, study or island
identifier is written to the result. Do not infer pollination effectiveness.
"""
import argparse,hashlib,io,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v150'))
import compare_drivers as v
j=v.j
AXES=[('reported','coordinate_only'),('reported','pollination'),('strict','pollination'),('reported','color'),('reported','shape'),('reported','compatibility')]
MODES=['all_documented','omit_largest_provider_and_its_studies','pollination_claims_only']
FOCUS='observed_visitor_composition_entropy'
CONTROLS=['source_study_effort','source_mean_link_effort','source_classified_coverage']
def subsets(d):
    # Fix largest archive by number of distinct study-site pair claims, not effect.
    p=d[['provider','study','island_id','plant_key','visitor_key']].drop_duplicates().provider.value_counts()
    big=sorted(p[p.eq(p.max())].index)[0]
    omit=set(d.loc[d.provider.eq(big),'study'])
    return {MODES[0]:d,MODES[1]:d[~d.study.isin(omit)],MODES[2]:d[d.relation.eq('pollination')]},{'largest_source_share':float(p.max()/p.sum()),'largest_provider_study_keys':len(omit),'study_keys_in_multiple_archives':int(d.groupby('study').provider.nunique().gt(1).sum())}
def background(df,q):
    # Study identity, not record/provider/coordinate counts, is the replication
    # unit. Deduplicate plant x visitor within island-study across all sites and
    # providers. Taxonomically contradictory guilds become unresolved.
    rows=[]
    for island,t in df.groupby('island_id',sort=False):
        focal=q.loc[q.island_id.eq(island),'genus'].unique()
        counts=(t[['study','plant_genus','plant_key','visitor_key','guild']].drop_duplicates())
        # Same visitor key with conflicting taxonomy on an island/study cannot
        # count more than once. Unresolved plus one known taxon retains known;
        # disagreements among classified categories become unresolved.
        x=counts.groupby(['study','visitor_key']).guild.agg(lambda x: sorted(set(x)-{'unresolved'}))
        g=x.map(lambda a:a[0] if len(a)==1 else 'unresolved').rename('guild')
        counts=counts.drop(columns='guild').drop_duplicates().merge(g,on=['study','visitor_key'],validate='many_to_one')
        # Removing a focal genus cannot increase classified-link counts, so a
        # study with fewer than five classified links before exclusion cannot
        # pass any focal comparison. Preserve the same gate and avoid iterating
        # thousands of single-occurrence citation keys.
        possible=counts.loc[counts.guild.ne('unresolved')].groupby('study').size()
        counts=counts[counts.study.isin(possible[possible.ge(5)].index)]
        if counts.empty:continue
        for gen in focal:
            z=counts[counts.plant_genus.ne(gen)]
            hs=[];links=[];cov=[];genera=set()
            for study,s in z.groupby('study',sort=False):
                n=len(s);freq=s.loc[s.guild.ne('unresolved'),'guild'].value_counts()
                ncl=int(freq.sum())
                if ncl<5 or ncl/n<.5:continue
                prop=freq/ncl
                hs.append(float(-(prop*np.log(prop)).sum()));links.append(n);cov.append(ncl/n);genera.update(s.plant_genus)
            if len(hs)<3 or len(genera)<2:continue
            rows.append((island,gen,float(np.mean(hs)),np.log1p(len(hs)),np.log1p(np.mean(links)),float(np.mean(cov))))
    return pd.DataFrame(rows,columns=['island_id','genus',FOCUS]+CONTROLS)
def source_summary(d):
    return {'exact_islands':int(d.island_id.nunique()),'positive_claims':len(d),'distinct_studies':int(d.study.nunique()),
            'distinct_providers':int(d.provider.nunique()),'islands_with_at_least_3_studies':int(d.groupby('island_id').study.nunique().ge(3).sum()),
            'distinct_island_plant_species_pairs':int(d[['island_id','plant_key']].drop_duplicates().shape[0])}
def main(a):
    for k,s in v.PINS.items():assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==s,k
    source_receipt=json.loads(pathlib.Path(a.source_receipt).read_text())
    assert source_receipt['complete_scan'] and source_receipt['source_rows']['raw_rows']==24577183
    from globi_source import PIN
    assert source_receipt['archive_sha256']==PIN
    d=pd.read_csv(a.globi,dtype={'island_id':str})
    assert {'island_id','plant_genus','plant_key','visitor_key','study','provider','guild','relation'}<=set(d)
    assert not d.empty
    ds,omission=subsets(d)
    r={'source_receipt':source_receipt,'source_pins':v.PINS,'matched_source_sha256':hashlib.sha256(pathlib.Path(a.globi).read_bytes()).hexdigest(),
       'source_coverage':{k:source_summary(z) for k,z in ds.items()},'provider_omission':omission,'panels':[],
       'estimand':'Equal-study entropy of taxonomic visitor groups in positive documented links of nonfocal plant genera, minimum 3 studies with >=5 classified links and >=50% taxonomic classification, >=2 nonfocal genera. Contemporary citation coordinates not actual sampling locations independently verified. No undocumented interactions treated as absent.',
       'planned_slope_family':69,'planned_paired_family':99}
    s,known,c,T,g,data=j.load(a);g=v.geo_extend(g,a.raster)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        meta=next(x for x in json.loads(z.read('receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
        cent=pd.read_csv(z.open(meta['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    for trait_mode,axis in AXES:
        fields=() if axis=='coordinate_only' else j.AXES[axis]
        base=cent[cent.n_cells.ge(3)].merge(T[trait_mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        q,_=j.build(base,meta['env'],c,fields,3)
        q=q.merge(g,on='island_id',validate='many_to_one');q=v.bio.background(s,T[trait_mode],q,threshold=10);q['island_id']=q.island_id.astype(str)
        ys=['endemic','raw','excess']+(['functional'] if fields else [])
        xs=[x for vs in v.GROUPS.values() for x in vs]+v.BASE+(['trait_coverage'] if fields else [])
        for name,df in ds.items():
            extra=background(df,q);cc=q.merge(extra,on=['island_id','genus'],validate='one_to_one')
            clean=v.clean(cc,ys,xs+CONTROLS+[FOCUS])
            basefit=v.fit_panel(clean,ys,xs+CONTROLS,v.GROUPS,with_cv=True)
            plus=v.fit_panel(clean,ys,xs+CONTROLS+[FOCUS],{**v.GROUPS,'observed_interaction_composition':[FOCUS]},with_cv=True,
                             store_moment=(name==MODES[0] and trait_mode=='reported' and axis in ('coordinate_only','pollination')))
            assert basefit['fit']['n']==plus['fit']['n']
            r['panels'].append({'source_mode':name,'axis':axis,'trait_mode':trait_mode,'coverage_before_repeat_genus':{'rows':len(cc),'islands':int(cc.island_id.nunique())},
                                'same_support_baseline':basefit,'extended':plus})
            print('SOURCE_MATCH',name,trait_mode,axis,plus['fit']['n'],plus['fit']['neighborhoods'],plus['fit']['status'],flush=True)
    # Slots for unsupported tests remain in the multiplicity family.
    for kind,planned in [('slope',69),('paired_difference',99)]:
        arr=[m for p in r['panels'] for m in p['extended']['fit'].get('models',[]) if m['type']==kind and m['predictor']==FOCUS]
        running=0
        for i,m in enumerate(sorted(arr,key=lambda q:q.get('p',1))):
            running=max(running,min(1,(planned-i)*m.get('p',1)));m['p_holm_globi_family']=running
    pathlib.Path(a.output).write_text(json.dumps(r,allow_nan=False,default=lambda q:q.item() if isinstance(q,np.generic) else q,separators=(',',':')))
def selftest():
    rows=[]
    for study in ('a','b','c'):
        for genus,guild in [('Alpha','bombus'),('Beta','diptera'),('Focal','lepidoptera')]:
            for i in range(5):rows.append(('I',study,genus,genus+str(i),guild+str(i),guild,'p','flower_visit'))
    d=pd.DataFrame(rows,columns=['island_id','study','plant_genus','plant_key','visitor_key','guild','provider','relation'])
    q=pd.DataFrame({'island_id':['I'],'genus':['Focal']})
    x=background(pd.concat([d,d]),q)
    assert len(x)==1 and abs(x[FOCUS].iloc[0]-np.log(2))<1e-12 and abs(x[CONTROLS[0]].iloc[0]-np.log(4))<1e-12
    assert background(d[d.study.ne('a')],q).empty
    print('PASS duplicate-source edge deduplication, focal-genus exclusion, equal-study entropy and supported-study gate')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','effort','key','sealed','output','globi','source-receipt']:p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
