import json, math, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import numpy as np
import pandas as pd
from shapely.geometry import shape,Point
from shapely import STRtree
from shapely.ops import nearest_points
from pyproj import Geod
import pyreadr
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
GEO=Geod(ellps='WGS84')
def session():
    s=requests.Session()
    s.mount('https://',HTTPAdapter(max_retries=Retry(total=1,backoff_factor=.6,status_forcelist=[429,500,502,503,504],respect_retry_after_header=False)))
    s.headers['User-Agent']='Island-B-v69 research coastal affinity audit'
    return s
def load_geog(land,wgs,wcvp):
    fs=json.load(open(land))['features']; polys=[]
    for f in fs:
        g=shape(f['geometry']).buffer(0)
        for p in (g.geoms if g.geom_type=='MultiPolygon' else [g]):
            if p.area>100:polys.append(p)
    assert 3<=len(polys)<=15, len(polys)
    f=json.load(open(wgs))['features']; rg=[shape(x['geometry']).buffer(0) for x in f]
    codes=[x['properties'].get('LEVEL3_COD') or x['properties'].get('level3_cod') for x in f]
    n=pyreadr.read_r(str(wcvp/'wcvp_names.rda'));n=n[next(iter(n))]
    ids=n[n.taxon_status.eq('Accepted')&n.taxon_rank.eq('Species')].drop_duplicates('taxon_name',keep=False).set_index('taxon_name').plant_name_id.astype(str)
    d=pyreadr.read_r(str(wcvp/'wcvp_distributions.rda'));d=d[next(iter(d))]
    d=d[d.extinct.astype(float).eq(0)&d.location_doubtful.astype(float).eq(0)].dropna(subset=['area_code_l3']);d['intro']=d.introduced.astype(float);d['id']=d.plant_name_id.astype(str)
    d=d.groupby(['id','area_code_l3']).intro.max().reset_index();d=d[d.intro.eq(0)]
    native=d.groupby('id').area_code_l3.agg(set).to_dict()
    return polys,STRtree(polys),rg,STRtree(rg),codes,ids,native

def pages(n):
    return sorted({0,max(0,(min(n,99999)-300)//2),max(0,min(n,99999)-300)})

def sample_species(spp,geo):
    polys,pt,rg,rt,codes,ids,native=geo
    out=dict(species=spp,status='missing',n_cells=0,gbif_key=None,n_api=0,n_sample=0,n_native_mainland=0,unknown_uncertainty=0,coast25=np.nan,coast50=np.nan,coast100=np.nan)
    try:
        ses=session()
        def get(path,params):
            r=ses.get('https://api.gbif.org/v1/'+path,params=params,timeout=(12,20));r.raise_for_status();return r.json()
        ma=get('species/match',{'name':spp,'strict':'true','rank':'SPECIES'})
        canonical=ma.get('canonicalName','')
        if ma.get('matchType')!='EXACT' or canonical.casefold()!=spp.casefold() or ma.get('rank')!='SPECIES' or ma.get('family')!='Fabaceae':
            out['status']='taxon_unresolved';return out
        key=ma.get('acceptedUsageKey',ma.get('usageKey'));out['gbif_key']=key
        if not key:out['status']='taxon_unresolved';return out
        allowed=native.get(ids.get(spp),set())
        if not allowed:out['status']='no_native_regions';return out
        params=dict(taxonKey=key,hasCoordinate='true',hasGeospatialIssue='false',occurrenceStatus='PRESENT',year='2010,2025',decimalLatitude='-23.5,23.5',limit=300)
        j=get('occurrence/search',dict(params,offset=0));n=int(j['count']);out['n_api']=n
        records=list(j['results'])
        for p in pages(n)[1:]:records+=get('occurrence/search',dict(params,offset=p))['results']
        out['n_sample']=len(records)
        cells={}
        for z in records:
            x=z.get('decimalLongitude');y=z.get('decimalLatitude')
            if x is None or y is None or abs(y)>23.5 or abs(x)>180:continue
            u=z.get('coordinateUncertaintyInMeters')
            if u is not None and (u<0 or u>10000):continue
            p=Point(x,y);ii=pt.query(p,predicate='within')
            if len(ii)!=1:continue
            jj=rt.query(p,predicate='within')
            if not any(codes[j] in allowed for j in jj):continue
            out['n_native_mainland']+=1
            out['unknown_uncertainty']+=int(u is None)
            q=nearest_points(p,polys[int(ii[0])].boundary)[1]
            _,_,dist=GEO.inv(x,y,q.x,q.y)
            cells.setdefault((math.floor(x*4),math.floor(y*4)),[]).append(dist/1000)
        ds=np.array([np.median(v) for v in cells.values()])
        out['n_cells']=len(ds)
        if len(ds)<10:out['status']='insufficient_cells';return out
        for th in [25,50,100]:out['coast'+str(th)]=float(np.mean(ds<=th))
        out['status']='ok';return out
    except Exception as e:
        out['status']='api_or_schema_error:'+type(e).__name__;return out

def run(spp,land,wgs,wcvp):
    geo=load_geog(land,wgs,wcvp)
    with ThreadPoolExecutor(max_workers=6) as ex:
        rows=list(ex.map(lambda s:sample_species(s,geo),sorted(set(spp))))
    return pd.DataFrame(rows)
