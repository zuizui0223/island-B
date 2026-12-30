"""Matched species full raster island-area climate opportunity sensitivity.
Compare absolute climate disparity, sampled-cell correction, and full-island
raster population variance correction. Actual raster is the exact same product
and four source raster hashes as the GBIF point extraction.
"""
import argparse,hashlib,json,pathlib,sys,zipfile,numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v158'))
import trait_ontology as o
from trait_ontology import f,j,v,KEYS,load_centroids,model
def opportunity(a,sd):
    with zipfile.ZipFile(a.raster_archive) as z:
        a0=z.read('raster_source_receipt.json');r=z.read('island_raster_metrics.csv.gz')
    with zipfile.ZipFile(a.recovery_zip) as z:a1=z.read('point_raster_receipt.json')
    assert a0==a1 and hashlib.sha256(r).hexdigest()==v.PINS['raster']
    r=json.loads(a0);assert r['climate_provider']=='WorldClim_2.1_1970-2000'
    bio=[1,4,12,15];cols=[f'bio{k}_var' for k in bio]
    d=pd.read_csv(a.raster,usecols=['island_id','n_climate_cells','max_native_stride','climate_polygon_fraction']+cols)
    assert d.island_id.is_unique
    d['raster_V']=(d[cols].to_numpy(float)/np.array([sd[f'clim{k}']**2 for k in bio])).sum(axis=1)
    d=d[d.raster_V.gt(1e-12)&d.n_climate_cells.ge(8)&d.climate_polygon_fraction.between(.6,1.5)].copy()
    return d[['island_id','raster_V']],{'provider':r['climate_provider'],'shared_point_polygon_source_receipt_sha256':hashlib.sha256(a0).hexdigest(),'raster_sha256':{str(k):r[f'bio{k}']['raster_sha256'] for k in bio},'qualified_islands':len(d),'scale_sd':sd}
def endpoints(q):
    q=q.copy();q['raster_relative']=q.raw/(2*q.raster_V)
    # For independent area-weighted draws with replacement, E[raw]=2V mean(1/n).
    # Approximation; polygon cells may be spatially autocorrelated / not accessible.
    q['raster_excess']=q.raster_relative-q.mean_inv_cells
    q['raster_excess_absolute']=q.raw-2*q.raster_V*q.mean_inv_cells
    return q
def main(a):
    s,known,c,T,g=f.load_public_own(a);panels,rr,meta=load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=j.build(cent,m['env'],c,(),3);q=f.attach(q,g,s,T['reported'])
    xs=[k for z in v.GROUPS.values() for k in z]+v.BASE
    q=v.clean(q,['endemic','raw','excess'],xs)
    assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    roster=cent.merge(q[KEYS],on=KEYS,validate='many_to_one')
    ctx=q[KEYS+['block','group']+[x for x in xs if x not in ['mean_log_cells','coordinate_coverage','status_coverage','log_pool']]].copy()
    op,r=opportunity(a,m['sd'])
    N,_=o.source_traits(a.traits)
    P,_=o.globi_portfolios(a,known,'any_flower')
    P=P[P.observed_partner_n.ge(2)&P.observed_study_n.ge(2)].copy()
    for k in ['observed_partner_n','observed_study_n','observed_provider_n']:P['log_'+k]=np.log1p(P[k])
    E={'coordinate_only':(None,None),'legacy_guild':(T['reported'],'pollination_guild'),'source_sex_system':(N,'sex_system'),'source_pollen_vector':(N,'pollen_vector_mode'),'source_guild':(N,'pollination_functional_guild'),'global_partner_min2':(P,'guild_portfolio')}
    out={'scope':'Fixed v157 coordinate reference. Actual area-weighted polygon raster population variance on the same four original WorldClim source rasters and archived point SD. Relative disparity divided by twice full-polygon trace; correction subtracts independent area-weighted with-replacement expected centroid disparity conditional on species cell count. Also unscaled excess to avoid ratio-only inference. Entire island climate is an opportunity envelope, not accessible habitat. Ratio denominator shares climate with environmental heterogeneity predictor, so interpretation is descriptive. No inference on speciation or adaptation.','source':r,'reference':{'rows':1858,'species_island_rows':10132,'endemic_rows':622},'panels':[]}
    for axis,(t,field) in E.items():
        base=roster if field is None else roster.merge(t[[field]],left_on='species',right_index=True,how='left',validate='many_to_one')
        z,_=j.build(base,m['env'],c,() if field is None else (field,),3)
        d=z.merge(ctx,on=KEYS,validate='one_to_one').merge(op,on='island_id',validate='many_to_one')
        x=xs+(['trait_coverage'] if field else [])
        if axis=='global_partner_min2':
            cols=[k for k in P if k.startswith('log_')];e=base.dropna(subset=[field]).merge(P[cols],left_on='species',right_index=True,how='left',validate='many_to_one')
            d=d.merge(e.groupby(KEYS)[cols].mean().reset_index(),on=KEYS,validate='one_to_one');x+=cols
        d=endpoints(d)
        ys=['endemic','raw','excess','raster_relative','raster_excess','raster_excess_absolute']+(['functional'] if field else [])
        mo=model(d,ys,x,v.GROUPS,True)
        out['panels'].append({'axis':axis,'before_raster_join_rows':len(z),'model':mo})
        print(axis,mo['support'],mo['result']['status'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
def selftest():
    x=endpoints(pd.DataFrame({'raw':[4.],'raster_V':[2.],'mean_inv_cells':[.25]}));assert np.isclose(x.raster_relative.iloc[0],1) and np.isclose(x.raster_excess.iloc[0],.75) and np.isclose(x.raster_excess_absolute.iloc[0],3)
    print('PASS full raster population variance correction')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','raster-archive','effort','key','sealed-zip','recovery-zip','flower-archive','output']:p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
