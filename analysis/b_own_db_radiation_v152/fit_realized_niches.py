"""B v152 exact positive co-survey visitor niches vs common-pair climate niches.
Species and exact source site identities remain protected in owner-local fit.
Positive links are documentation, not frequency, effectiveness or absence.
"""
import argparse,collections,hashlib,io,itertools,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v150')]
import compare_drivers as v
from globi_source import ident
from fit_globi import background as interaction_background,FOCUS,CONTROLS
j=v.j
GUILDS=['bombus','non_bombus_bees','lepidoptera','flower_visiting_birds','diptera','beetle','nonbee_hymenoptera','mammal']
def guilddist(a,b):
    p=np.array([sum(x==g for x in a.values()) for g in GUILDS],float);q=np.array([sum(x==g for x in b.values()) for g in GUILDS],float)
    p/=p.sum();q/=q.sum();m=(p+q)/2
    def kl(a,b):
        k=a>0;return float(np.sum(a[k]*np.log2(a[k]/b[k])))
    return float(np.sqrt(max(0,(kl(p,m)+kl(q,m))/2)))
def metric(a,b,pool):
    A=set(a);B=set(b);n=len(A);m=len(B);c=len(A&B)
    assert n and m and pool>=max(n,m) and len(A|B)<=pool
    return 1-2*c/(n+m),(n*m/pool-c)/min(n,m),guilddist(a,b),np.log1p((n+m)/2),np.log1p(pool)
def pairs(source,carrier,min_visitors=2):
    # A source visitor with conflicting resolved guild labels at a site is
    # unknown rather than counted in two channels; unknowns excluded from BOTH
    # taxonomic and guild disparity for identical positive-link support.
    d=source[['island_id','site','study','plant_key','visitor_key','guild']].drop_duplicates()
    t=d.groupby(['island_id','site','visitor_key']).guild.agg(lambda a: tuple(sorted(set(a)&set(GUILDS)))).rename('resolved')
    t=t[t.map(len).eq(1)].map(lambda a:a[0]).rename('guild')
    d=d.drop(columns='guild').drop_duplicates().merge(t,on=['island_id','site','visitor_key'],validate='many_to_one')
    rows=[]
    # Sites with only one recorded plant cannot identify a congener pair.
    d=d.groupby(['island_id','site']).filter(lambda z:z.plant_key.nunique()>=2)
    carrier_map={i:z.set_index('plant_key')['genus'] for i,z in carrier.groupby('island_id',sort=False)}
    for (island,site),s in d.groupby(['island_id','site'],sort=False):
        pool=s.visitor_key.nunique()
        if island not in carrier_map:continue
        mapping=carrier_map[island]
        z=s[s.plant_key.isin(mapping.index)]
        if z.empty:continue
        z=z.assign(genus=z.plant_key.map(mapping))
        for gen,x in z.groupby('genus'):
            vv={p:dict(t[['visitor_key','guild']].drop_duplicates().itertuples(index=False,name=None)) for p,t in x.groupby('plant_key') if t.visitor_key.nunique()>=min_visitors}
            for a,b in itertools.combinations(sorted(vv),2):
                # Same plant pair, same source site. A study is the equal-weight
                # unit across repeated sites. No cross-site union pretending co-survey.
                rows.append((island,gen,a,b,s.study.iloc[0],site,*metric(vv[a],vv[b],pool)))
    cols=['island_id','genus','plant_a','plant_b','study','site','visitor_sorensen','visitor_excess','visitor_guild_js','source_log_link_effort','source_log_pool']
    return pd.DataFrame(rows,columns=cols)
def compare(source,carrier,env,counts,fields,min_visitors,min_congeners,full_coord_counts):
    p=pairs(source,carrier,min_visitors)
    if p.empty:return pd.DataFrame(),{'co_sampled_pair_site_rows':0,'islands':0,'island_genus_rows':0}
    keys=['island_id','genus','plant_a','plant_b'];metrics=['visitor_sorensen','visitor_excess','visitor_guild_js','source_log_link_effort','source_log_pool']
    q=p.groupby(keys+['study'])[metrics].mean().reset_index()
    q=q.groupby(keys)[metrics].mean().reset_index().merge(p.groupby(keys).study.nunique().rename('source_studies').reset_index(),on=keys,validate='one_to_one')
    core=['island_id','plant_key','species','n_cells','M','V','is_endemic']+env+list(fields)
    for side in ('a','b'):
        x=carrier[core].rename(columns={k:'plant_'+side if k=='plant_key' else k+'_'+side for k in core if k!='island_id'})
        q=q.merge(x,on=['island_id','plant_'+side],validate='many_to_one')
    assert np.allclose(q.V_a,q.V_b) and q.M_a.eq(q.M_b).all()
    q['raw']=sum((q[x+'_a']-q[x+'_b'])**2 for x in env)
    q['excess']=q.raw/(2*q.V_a)-.5*(1/q.n_cells_a+1/q.n_cells_b)+1/q.M_a
    if fields:q['functional']=np.mean([[j.jd(a,b) for a,b in zip(q[f+'_a'],q[f+'_b'])] for f in fields],axis=0)
    out=[]
    for (i,g),z in q.groupby(['island_id','genus']):
        sp=pd.concat([z[['plant_'+side,'species_'+side,'is_endemic_'+side,'n_cells_'+side]].rename(columns={k+'_'+side:k for k in ('plant','species','is_endemic','n_cells')}) for side in ('a','b')]).drop_duplicates('plant')
        if len(sp)<min_congeners:continue
        row={'island_id':i,'genus':g,'n_species':len(sp),'endemic_n_matched':int(sp.is_endemic.sum()),'endemic':float(np.log1p(sp.is_endemic.sum())),'endemic_fraction':float(sp.is_endemic.mean()),'log_n_species':float(np.log(len(sp))),'pair_count':len(z),'source_log_studies':float(np.log1p(z.source_studies.mean())),'mean_log_cells':float(np.log(sp.n_cells).mean()),'log_pool':float(np.log1p(z.M_a.iloc[0]))}
        for k in metrics+['raw','excess']+(['functional'] if fields else []):row[k]=float(z[k].mean())
        out.append(row)
    if not out:return pd.DataFrame(),{'co_sampled_pair_site_rows':len(p),'distinct_pairs':len(q),'islands':0,'island_genus_rows':0}
    d=pd.DataFrame(out).merge(counts,on=['island_id','genus'],validate='one_to_one').merge(full_coord_counts,on=['island_id','genus'],validate='one_to_one')
    assert d.n_species.le(d.n_coord).all() and d.n_coord.le(d.known_n).all()
    d['status_coverage']=d.known_n/d.all_n;d['coordinate_coverage']=d.n_coord/d.known_n
    d['interaction_coverage']=d.n_species/d.n_coord
    rep={'co_sampled_pair_site_rows':len(p),'distinct_pairs_before_congener_gate':len(q),'island_genus_rows':len(d),'islands':int(d.island_id.nunique()),'genera':int(d.genus.nunique()),'co_sampled_species_rows':int(d.n_species.sum()),'endemic_species_rows':int(d.endemic_n_matched.sum()),'distinct_pairs_after_congener_gate':int(d.pair_count.sum()),'mean_genus_island_visitor_sorensen':float(d.visitor_sorensen.mean()),'mean_genus_island_visitor_excess':float(d.visitor_excess.mean()),'mean_genus_island_visitor_guild_js':float(d.visitor_guild_js.mean())}
    return d,rep
def main(a):
    for k,h in v.PINS.items():assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==h,k
    s,known,c,T,g,data=j.load(a);g=v.geo_extend(g,a.raster)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        meta=next(x for x in json.loads(z.read('receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
        cent=pd.read_csv(z.open(meta['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    cent=cent[cent.n_cells.ge(3)].copy();cent['plant_key']=cent.species.map(lambda x:ident('plant',x));cent['island_id']=cent.island_id.astype(str);c['island_id']=c.island_id.astype(str)
    coords=cent.groupby(['island_id','genus']).size().rename('n_coord').reset_index()
    result={'source_pins':v.PINS,'scope':'Exact native species status and observed climate centroids with positive plant-visitor links at the very same source network/study site. Pair climate distance calculated ONLY for the same observed plant pairs; endemic counts over union of those plants. Unclassified visitor taxa excluded from both measures. Equal site weights within studies and equal study weights for every pair. Guild distance is Jensen-Shannon metric (base 2), taxon distance Sorensen, excess taxon dissimilarity (expected overlap ab/P under uniform sampled visitor pool minus observed overlap)/min(a,b). Null is descriptive; frequency and pollen transfer not measured. No source pooling or missing-equals-absence. GloBI shared bibliography key and coordinate are only co-documented site evidence, not independently verified shared field survey or publication.','sources':{},'panels':[]}
    for name in ['eu','wol','globi']:
        path=getattr(a,name,None);rp=getattr(a,name+'_receipt',None)
        if not path:continue
        r=json.loads(pathlib.Path(rp).read_text());assert hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()==r['exact_match']['matched_csv_sha256']
        d=pd.read_csv(path,dtype={'island_id':str});assert d.site.notna().all()
        native=d.merge(known[['island_id','species','is_endemic']].assign(plant_key=lambda x:x.species.map(lambda y:ident('plant',y)))[['island_id','plant_key','is_endemic']],on=['island_id','plant_key'],validate='many_to_one')
        matched=d.merge(cent[['island_id','plant_key','species','is_endemic']],on=['island_id','plant_key'],validate='many_to_one')
        result['sources'][name]={'receipt':r,'native_status_exact_island_plant_pairs':int(native[['island_id','plant_key']].drop_duplicates().shape[0]),'known_native_islands':int(native.island_id.nunique()),'climate_and_status_island_plant_pairs':int(matched[['island_id','plant_key']].drop_duplicates().shape[0]),'climate_and_status_islands':int(matched.island_id.nunique())}
        for mode,fields,min_vis,min_congeners in [('observed',(),2,2),('strict_visitors',(),3,2),('three_congeners',(),2,3),('reported_pollination',('pollination_guild',),2,2),('strict_pollination',('pollination_guild',),2,2)]:
            q=cent
            if fields:q=q.merge(T['strict' if mode=='strict_pollination' else 'reported'][list(fields)],left_on='species',right_index=True,how='left',validate='many_to_one').dropna(subset=list(fields))
            # Only candidate island rows, not full centroids, enter the pair loop.
            q=q[q.island_id.isin(d.island_id)]
            tab,support=compare(d,q,meta['env'],c,fields,min_vis,min_congeners,coords)
            ans={'source':name,'mode':mode,'min_classified_visitors':min_vis,'min_congeners':min_congeners,'support':support}
            if tab.empty:
                ans['geographic_model']={'fit':{'status':'no matched co-survey congener pairs','n':0,'neighborhoods':0}}
            else:
                tab=tab.merge(g,on='island_id',validate='many_to_one');tab=v.bio.background(s,T['reported'],tab,threshold=10)
                ys=['endemic','raw','excess','visitor_sorensen','visitor_excess','visitor_guild_js']+(['functional'] if fields else [])
                xs=[k for vs in v.GROUPS.values() for k in vs]+v.BASE+['interaction_coverage','source_log_studies','source_log_link_effort','source_log_pool','log_n_species']
                # Omit only exactly constant ancillary effort covariates, not
                # any geographic/biotic driver (no data-dependent sign selection).
                ancillary=['interaction_coverage','source_log_studies','source_log_link_effort','source_log_pool','log_n_species']
                constant=[k for k in ancillary if tab[k].nunique(dropna=True)<=1];xs=[k for k in xs if k not in constant]
                ans['constant_ancillary_controls']=constant
                ans['geographic_model']=v.fit_panel(tab,ys,xs,v.GROUPS,with_cv=True,store_moment=(mode=='observed'))
                if mode=='observed':
                    bg=interaction_background(d,tab)
                    ext=tab.merge(bg,on=['island_id','genus'],validate='one_to_one')
                    add=[k for k in CONTROLS if ext[k].nunique(dropna=True)>1]
                    fit=v.fit_panel(ext,ys,xs+add+[FOCUS],{**v.GROUPS,'observed_interaction_composition':[FOCUS]},with_cv=True)
                    ans['actual_nonfocal_source_composition_model']=fit
            result['panels'].append(ans)
            print('REALIZED_PAIR_MATCH',name,mode,support,'model',ans['geographic_model']['fit']['status'],flush=True)
    # Primary family includes all potential driver-outcome contrasts, even unavailable panels.
    planned=3*5*sum(len(x) for x in v.GROUPS.values())*21
    result['planned_paired_contrasts']=planned;arr=[]
    for p in result['panels']:arr.extend(m for m in p['geographic_model']['fit'].get('models',[]) if m['type']=='paired_difference')
    running=0
    for i,m in enumerate(sorted(arr,key=lambda m:m.get('p',1))):
        running=max(running,min(1,(planned-i)*m.get('p',1)));m['p_holm_realized_family']=running
    pathlib.Path(a.output).write_text(json.dumps(result,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x,separators=(',',':')))
def selftest():
    a={'a':'bombus','b':'diptera'};b={'a':'bombus','c':'diptera'}
    d,e,g,_,_=metric(a,b,4);assert d==.5 and e==0 and g==0
    assert guilddist({'a':'bombus'},{'b':'diptera'})==1
    s=pd.DataFrame([('I','site1','study1','p1','a','bombus'),('I','site1','study1','p1','b','diptera'),('I','site1','study1','p2','a','bombus'),('I','site1','study1','p2','c','diptera'),('I','site2','study1','p3','d','diptera'),('I','site2','study1','p3','e','diptera')],columns=['island_id','site','study','plant_key','visitor_key','guild'])
    c=pd.DataFrame({'island_id':['I']*3,'plant_key':['p1','p2','p3'],'genus':['C']*3})
    p=pairs(pd.concat([s,s]),c,2);assert len(p)==1 and p.plant_a.iloc[0]=='p1' and p.plant_b.iloc[0]=='p2'
    print('PASS same-site plant pairs, duplicate exclusion, uniform pool null and guild metric')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ('status','traits','geo','raster','effort','key','sealed','output','eu','eu-receipt','wol','wol-receipt','globi','globi-receipt'):p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
