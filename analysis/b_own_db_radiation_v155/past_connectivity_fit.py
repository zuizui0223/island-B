"""Historical mainland connection, independent covariate; own protected flora response.
Conservative GADM centroid-in-GSHHG polygon + area agreement + one-to-one match.
Not a geological oceanic classification; past mainland connection is a bathymetric model.
"""
import argparse,hashlib,json,pathlib,sys,tempfile,subprocess,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v154'))
from robustness import v,j,fit
from past_connectivity_source import FILES,DOI
def load_public_own(a):
    for k in ('status','traits','geo','raster','effort'):
        assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==v.PINS[k],k
    with zipfile.ZipFile(a.traits) as z:
        def read(s):
            n=next(n for n in z.namelist() if n.endswith('/'+s));return pd.read_csv(z.open(n),compression='gzip',low_memory=False)
        el=read('acquisition_status_by_species.csv.gz');e=read('all_species_trait_evidence.csv.gz');ch=read('all_species_trait_value_channels.csv.gz')
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    s,known,c=j.prior.labels(a.status,eligible);T={k:j.normalized_traits(j.b.traits(e,ch,k)) for k in ['reported','strict']}
    g=v.geo_extend(j.prior.n.contexts(a.geo,a.raster,a.effort),a.raster)
    return s,known,c,T,g
def spatial_match(a,g):
    raw=pathlib.Path(a.source).read_bytes();assert hashlib.md5(raw).hexdigest()==FILES['Weigelt_etal_2013_PNAS_islanddata.csv']
    d=pd.read_csv(a.source,encoding='latin1',usecols=['ID','Long','Lat','Area','GMMC'])
    assert len(d)==17883 and d.ID.is_unique and set(d.GMMC)=={0,1} and d.Area.gt(0).all()
    d=d.rename(columns={'Long':'longitude','Lat':'latitude','Area':'source_area','ID':'external_id'})
    with tempfile.TemporaryDirectory() as t:
        p=pathlib.Path(t)/'points.csv';m=pathlib.Path(t)/'result.csv';d.to_csv(p,index=False)
        # GDAL/OGR exact strict containment; no nearest-neighbour or name matching.
        subprocess.run(['/usr/bin/python3',str(ROOT/'b_own_db_radiation_v150'/'match_external_geography.py'),'--gpkg',a.gpkg,'--source',str(p),'--output',str(m)],check=True)
        z=pd.read_csv(m)
    z=z.merge(g[['island_id','area_km2']],on='island_id',validate='many_to_one')
    z['area_ratio']=np.minimum(z.source_area,z.area_km2)/np.maximum(z.source_area,z.area_km2)
    out={}
    for th in [.9,.95,.8]:
        q=z[z.area_ratio.ge(th)];q=q[~q.island_id.duplicated(keep=False)&~q.external_id.duplicated(keep=False)].copy()
        q['no_lgm_connection']=1-q.GMMC
        out[str(th)]=q[['island_id','no_lgm_connection']]
    audit={'doi':DOI,'source_rows':len(d),'source_lgm_connected':int(d.GMMC.sum()),'centroid_in_single_polygon_and_geo_rows':len(z),'match_thresholds':{k:{'islands':len(q),'no_lgm_connection':int(q.no_lgm_connection.sum())} for k,q in out.items()}}
    return out,audit
def attach(q,g,s,T):
    q=q.merge(g,on='island_id',validate='many_to_one');return v.bio.background(s,T,q,threshold=10)
def mk_full(c):
    q=c.copy();q['n_species']=q.known_n;q['endemic_n_matched']=q.endemic_n;q['endemic_full']=np.log1p(q.endemic_n);q['native_full']=np.log1p(q.known_n);q['endemic_fraction']=q.endemic_n/q.known_n;q['status_coverage']=q.known_n/q.all_n
    return q
def traits_carrier(known,c,T,minn,field='pollination_guild'):
    d=known.merge(T[[field]],left_on='species',right_index=True,how='left',validate='many_to_one').dropna(subset=[field]);keys=['island_id','genus']
    d=d.groupby(keys).filter(lambda x:len(x)>=minn)
    q=d.groupby(keys).agg(n_species=('species','size'),endemic_n_matched=('is_endemic','sum'),functional=(field,j.dist)).reset_index().merge(c,on=keys,validate='one_to_one')
    q['endemic']=np.log1p(q.endemic_n_matched);q['endemic_fraction']=q.endemic_n_matched/q.n_species;q['log_n_species']=np.log(q.n_species);q['status_coverage']=q.known_n/q.all_n;q['trait_coverage']=q.n_species/q.known_n;assert q.n_species.le(q.known_n).all()
    return q
GROUPS={**v.GROUPS,'past_connectivity':['no_lgm_connection']}
def model(z,ys,xs,weights,groups=GROUPS,store=True):
    return fit(z,ys,xs,weights,groups=groups,moment=store)
def panel(q,ys,xs,link,store=True):
    d=q.merge(link,on='island_id',validate='many_to_one');xx=xs+['no_lgm_connection'];d=v.clean(d,ys,xx)
    # Every baseline and expanded fit uses identical rows, after repeated-genus gate.
    out={'support':{'rows':len(d),'islands':int(d.island_id.nunique()),'islands_by_lgm_status':{str(k):int(t.island_id.nunique()) for k,t in d.groupby('no_lgm_connection')}},'fits':[]}
    for weight in [False,True]:
        for with_past in [False,True]:
            r=model(d,ys,xx if with_past else xs,weight,GROUPS if with_past else v.GROUPS,store)
            out['fits'].append({'island_equal':weight,'with_past':with_past,'result':r})
    if len(d) and min(out['support']['islands_by_lgm_status'].values())>=20 and len(out['support']['islands_by_lgm_status'])==2:
        # Product of centered present gaps and the binary no-LGM indicator.
        for x in ['outer_gap','inner_gap']:
            d[x+'_x_no_lgm']=(d[x]-d[x].mean())*(d.no_lgm_connection-d.no_lgm_connection.mean())
        groups={**GROUPS,'past_x_current':['outer_gap_x_no_lgm','inner_gap_x_no_lgm']}
        out['interactions']=model(d,ys,xx+groups['past_x_current'],True,groups,store)
    return out
def main(a):
    s,known,c,T,g=load_public_own(a);links,audit=spatial_match(a,g)
    base=[k for z in v.GROUPS.values() for k in z]+v.b.PC+['abs_lat','effort','status_coverage','guild_coverage_other','log_native_other']
    out={'scope':'Own documented native flora and own traits; GADM external centroid located inside exactly one original GSHHG polygon; reciprocal one-to-one IDs and area ratio gate; GMMC is potential mainland connection at LGM assuming -122m sea level, not geological origin. No predicted species richness imported. Same support baseline and historical connectivity expansion; equal island weight plus genus fixed effects, two-way clustered intervals. No raw matched rows exported.','source_pins':{k:v.PINS[k] for k in ['status','traits','geo','raster','effort']},'match_audit':audit,'panels':[]}
    q=attach(mk_full(c),g,s,T['reported'])
    for th,link in links.items():
        for minn in [1,3]:
            for name,ys,xs in [('count',['endemic_full','native_full'],base),('fraction',['endemic_fraction'],base+['native_full'])]:
                p=panel(q[q.known_n.ge(minn)],ys,xs,link,th=='.9' or th=='0.9');out['panels'].append({'axis':name,'min_species':minn,'area_ratio':th,**p});print('PAST',th,name,minn,p['support'],flush=True)
        for mode in ['reported','strict']:
            zz=attach(traits_carrier(known,c,T[mode],3),g,s,T[mode]);p=panel(zz,['endemic','functional'],base+['trait_coverage'],link,th=='0.9')
            out['panels'].append({'axis':'pollination_trait','trait_mode':mode,'min_species':3,'area_ratio':th,**p});print('PAST',th,mode,p['support'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
    if a.match_output:
        # Exact link table stays private to allow subsequent same-coordinate carrier.
        links['0.9'].to_csv(a.match_output,index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','source','gpkg','output']:p.add_argument('--'+k,required=True)
    p.add_argument('--match-output');main(p.parse_args())
