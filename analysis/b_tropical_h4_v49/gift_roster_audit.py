"""Owner-local supplemental checklist roster audit; GIFT status is NOT independent."""
import argparse, hashlib,json,os,pickle,zipfile
from pathlib import Path
import requests, pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor

API='https://gift.uni-goettingen.de/api/extended/index2.0.php'
def fetch(cache,name,params):
    p=cache/(name+'.json')
    if not p.exists():
        r=requests.get(API,params=params,timeout=30);r.raise_for_status()
        data=r.json();assert isinstance(data,list)
        p.write_bytes(r.content)
    return pd.read_json(p)
def main(p,archive,cache,out):
    assert os.environ.get('GITHUB_ACTIONS','').lower()!='true'
    with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
    ids,_,_,_,flor,focus,donors,_,env,_=pickle.load(open(p,'rb'))
    z=zipfile.ZipFile(archive)
    cr=pd.read_csv(z.open('fixed/canonical/input/chapter1_status_flora.csv.gz'),compression='gzip',usecols=['island_id','accepted_species','origin_status','status_source'])
    full=cr.groupby('island_id').accepted_species.agg(set).to_dict()
    native=cr[cr.origin_status.eq('native')].groupby('island_id').accepted_species.agg(set).to_dict()
    lists=fetch(cache,'gift_lists',{'query':'lists'})
    # Tracheophyta, suitable exact-island entities, native-capable primary checklist types.
    l=lists.query("entity_class=='Island' and suit_geo==1 and restricted==0 and taxon_ID==2 and (native_indicated==1 or subset=='native') and subset in ['all','native','native and naturalized'] and type in ['Checklist','Flora','Survey','Catalogue','Report']").copy()
    e=l[['entity_ID','geo_entity']].drop_duplicates('entity_ID')
    for q in ['area','longitude','latitude']:
        d=fetch(cache,'gift_'+q,{'query':'geoentities_env_misc','envvar':q})
        e=e.merge(d[['entity_ID',q]],on='entity_ID',validate='one_to_one')
    e=e.dropna()
    # Pre-outcome matching: unique one-to-one centroid+area candidate, no trait results used;
    # not a verified polygon overlap. Treat it as provisional.
    cand=[]
    for i in focus:
        lat=env.at[i,'island_latitude'];lon=env.at[i,'island_longitude'];area=env.at[i,'area_km2']
        delta_lon=(e.longitude-lon+180)%360-180
        dist=2*6371*np.arcsin(np.minimum(1,np.sqrt(np.sin(np.radians(e.latitude-lat)/2)**2+np.cos(np.radians(lat))*np.cos(np.radians(e.latitude))*np.sin(np.radians(delta_lon)/2)**2)))
        ok=(dist<=min(30,max(5,.1*np.sqrt(area))))&(e.area/area>=.8)&(e.area/area<=1.25)
        for j in e.loc[ok,'entity_ID']:cand.append((i,int(j)))
    c=pd.DataFrame(cand,columns=['island','entity'])
    c=c[~c.island.duplicated(False)&~c.entity.duplicated(False)]
    print('provisional unique alignments',c.island.map(env.analysis_regime).value_counts().to_dict(),flush=True)
    tasks=l[l.entity_ID.isin(c.entity)].drop_duplicates('list_ID')
    print('public checklist requests',len(tasks),flush=True)
    def take(row):
        try:
            d=fetch(cache,'gift_checklist_'+str(row.list_ID),{'query':'checklists','listid':int(row.list_ID),'taxonid':2,'namesmatched':0,'filter':'native'})
            if d.empty:return row.entity_ID,row.list_ID,set(),'empty'
            assert d.entity_ID.eq(row.entity_ID).all() and d.list_ID.eq(row.list_ID).all()
            d=d[d.native.eq(1)]
            return row.entity_ID,row.list_ID,set(d.work_species.dropna().astype(str)),'ok'
        except Exception:return row.entity_ID,row.list_ID,set(),'failed'
    with ThreadPoolExecutor(max_workers=8) as ex:
        ret=list(ex.map(take,tasks.itertuples(index=False)))
    print('request status',pd.Series([x[3] for x in ret]).value_counts().to_dict(),flush=True)
    data=[]
    for i,j in c.itertuples(index=False):
        rr=[r for r in ret if r[0]==j];s=set().union(*(r[2] for r in rr));t=full.get(i,set());n=native.get(i,set())
        if not s:continue
        # Exact accepted-name matching only; apparent missingness includes synonym mismatch.
        data.append(dict(island=i,region=env.at[i,'analysis_regime'],block=env.at[i,'spatial_block'],source=donors[i][0],n_lists=len(rr),n_ok=sum(r[3]=='ok' for r in rr),roster_recall=len(s&t)/len(s),native_recall=len(s&n)/len(s),trait_coverage=len(s&ids.keys())/len(s),observed_coverage=len(s&flor[i])/len(s),roster_jaccard=len(s&t)/len(s|t)))
    d=pd.DataFrame(data)
    rows=[]
    for reg in ['tropical','northern_midlatitude']:
        t=d[d.region.eq(reg)]
        rows.append(dict(region=reg,provisional_matches=int(c.island.map(env.analysis_regime).eq(reg).sum()),islands=len(t),blocks=t.block.nunique(),sources=t.source.nunique(),checklists_attempted=t.n_lists.sum(),checklists_ok=t.n_ok.sum(),**{k+'_median':t[k].median() for k in ['roster_recall','native_recall','trait_coverage','observed_coverage','roster_jaccard']},native_independent=False,geometry_verified=False))
    a=pd.DataFrame(rows);a.to_csv(out/'GIFT_ROSTER_AUDIT.csv',index=False);print(a.to_string(index=False))
    # Local rerun input only; no private checklist memberships exported.
    d[['island']].to_csv(cache/'gift_provisional_islands.csv',index=False)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('pickle',type=Path);a.add_argument('archive',type=Path);a.add_argument('cache',type=Path);a.add_argument('output',type=Path);v=a.parse_args();main(v.pickle,v.archive,v.cache,v.output)
