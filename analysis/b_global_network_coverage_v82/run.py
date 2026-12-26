"""v82: exact WOL tropical local network audit and Dore coverage (geography unknown until metadata verified)."""
import argparse,hashlib,importlib.util,io,json,re,zipfile
from pathlib import Path
import numpy as np,pandas as pd,requests
ROOT=Path(__file__).resolve().parents[1]
sp=importlib.util.spec_from_file_location('v79',ROOT/'b_bbtd_behavior_v79'/'run.py')
v79=importlib.util.module_from_spec(sp);sp.loader.exec_module(v79)
v73=v79.v73;v76=v79.v76;v74=v79.v74;clean=v79.clean
WOL='0159fdd0e827d272aa51ce6a1ffa159feed262e63bb888731183f8a9d62eb3e6'
DORE='2ecc62e8e0faf65ac889f77be7ad4c3f3c21dfd84aa2ef5b13cbc3f71bb734f7'
def get(url,digest):
    r=requests.get(url,timeout=(25,120));r.raise_for_status();b=r.content
    assert hashlib.sha256(b).hexdigest()==digest,'source changed; do not silently update pin'
    return b
def key_registry(t):
    q=t[['name','family']].drop_duplicates()
    q=q[~q.name.duplicated(keep=False)]
    return q.set_index('name').family
def build_wol(n,e,t,mapping):
    # Coordinates and pollination type are original network metadata, not island occurrence positions.
    n=n.copy();n['network']=clean(n.network);assert not n.network.duplicated().any()
    lat=pd.to_numeric(n.latitude,errors='coerce');lon=pd.to_numeric(n.longitude,errors='coerce')
    poll=clean(n.interaction_type).eq('pollination')
    valid=lat.between(-23.5,23.5)&lon.between(-180,180)&~(lat.eq(0)&lon.eq(0))
    n['tropical']=valid;n['ref']=clean(n.doi).replace('',np.nan).fillna(clean(n.reference))
    sel=n[poll&valid&n.ref.ne('')].set_index('network')
    t=t.copy();t['name']=clean(t.species);t['family']=clean(t.family)
    fam=key_registry(t[t.family.ne('')&v73.binomial(t.species.str.strip())])
    a=e.copy();a['network']=clean(a.network);a=a[a.network.isin(sel.index)].copy()
    a=a[pd.to_numeric(a.strength,errors='coerce').gt(0)]
    rows=[]
    for p,b,pr,br in [('row_species','column_species','row_role','column_role'),('column_species','row_species','column_role','row_role')]:
        pp=a[p].str.strip();bb=a[b].str.strip();plant=clean(pp).map(mapping);bf=clean(bb).map(fam)
        mask=v73.binomial(pp)&v73.binomial(bb)&plant.notna()&bf.isin(v76.FAMILIES)
        y=pd.DataFrame({'plant':plant,'plant_id':clean(plant),'bee':clean(bb),'bee_family':bf,'reference':a.network.map(sel.ref),'site':a.network,'behavior':'unclassified network visit','shape':'','plant_role':clean(a[pr]),'bee_role':clean(a[br])})
        rows.append(y[mask])
    x=pd.concat(rows,ignore_index=True).drop_duplicates()
    flow={'all_networks':len(n),'pollination_networks':int(poll.sum()),'tropical_pollination_networks_with_reference':len(sel),'tropical_positive_edges':len(a),'exact_botanical_bee_edges':len(x),'exact_networks':int(x.site.nunique()),'role_label_pairs':x.groupby(['plant_role','bee_role']).size().reset_index(name='rows').to_dict('records')}
    return x,flow
def summarize(x,pools,traits):
    result={}
    for name,names in pools.items():
        q=x[x.plant.isin(names)]
        r={'counts':v79.count(q),'units_with_3_observed_bees':int(sum(g.bee.nunique()>=3 for _,g in q.groupby(['reference','site','plant_id']))),'trait_panels':{}}
        for k,t in traits.items():
            m=v73.measured(q,t);r['trait_panels'][k]={'counts':v79.count(m),'local_all':v79.metrics(q,x,t),'local_noBombus':v79.metrics(q,x,t,True)}
        result[name]=r
    return result
def full_name(genus,species):
    g=genus.str.strip();s=species.str.strip()
    # Accept an exact full binomial with distinct matching genus, or a single epithet with genus.
    single=s.str.fullmatch(r'[a-z][a-zA-Z-]+',na=False)
    candidate=s.where(~single,g+' '+s)
    ok=v73.binomial(candidate)&clean(candidate.str.split().str[0]).eq(clean(g))
    return clean(candidate).where(ok,'')
def dore_coverage(d,mapping,pools,traits):
    pn=full_name(d.plantgenus,d.plantspecies);bn=full_name(d.pollinatorgenus,d.pollinatorspecies)
    # The raw archive lacks sites' coordinates and family metadata. Only bees whose exact name is in a referenced measured trait registry enter coverage.
    q=pd.DataFrame({'plant':pn.map(mapping),'bee':bn,'reference':clean(d.Complete_ref),'site':clean(d.id_network),'aggregate':clean(d.id_network_aggreg),'order':clean(d.pollinatororder)})
    q=q[q.plant.notna()&q.bee.ne('')&q.reference.ne('')&q.site.ne('')&q.order.isin(['hymenoptera'])].copy()
    result={}
    for name,names in pools.items():
        x=q[q.plant.isin(names)];r={'exact_hymenoptera_rows_before_bee_trait_filter':len(x),'traits':{}}
        for k,t in traits.items():
            m=x.join(t[['family','mm']].rename(columns={'family':'bee_family'}),on='bee',how='inner')
            m=m[m.bee_family.isin(v76.FAMILIES)]
            r['traits'][k]={'counts':v79.count(m),'aggregated_network_labels':int(m.loc[m['aggregate'].ne(''),'aggregate'].nunique()),'units_with_3_measured_bees':int(sum(g.bee.nunique()>=3 for _,g in m.groupby(['reference','site','plant'])))}
        result[name]=r
    return {'raw_rows':len(d),'network_labels':int(clean(d.id_network).replace('',np.nan).nunique()),'order_counts':clean(d.pollinatororder).value_counts().to_dict(),'cohorts':result,'scope':'global observed network coverage only, no location or independent pollination effectiveness, no family inference beyond exact observed trait registry.'}
def dore_metadata():
    # Inventory author repository metadata for future explicit geographic join.
    u='https://api.github.com/repos/MaelDore/Pollination_networks/git/trees/e87fb80d59ae66041977e70a035155d8c2ae6dc3?recursive=1'
    r=requests.get(u,timeout=60);r.raise_for_status();z=r.json();assert not z.get('truncated',False)
    return [dict(path=f['path'],sha=f['sha'],size=f.get('size')) for f in z['tree'] if f['type']=='blob' and f['path'].startswith('Data/') and f['path'].lower().endswith(('.csv','.txt','.rds','.rdata','.xlsx'))]
def main():
    p=argparse.ArgumentParser()
    for k in ['native','geography','islands','tree','wcvp','fd','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);tmp=a.out.parent
    mapping,pools=v73.load_rosters(a);assert list(map(len,pools.values()))==[2882,637,223]
    new,audit=v79.bbtd()
    r=requests.get('https://api.figshare.com/v2/articles/7100525/versions/4',timeout=60);r.raise_for_status();f={i['name']:i for i in r.json()['files']}
    bp=tmp/'brazil.csv';v74.download(f['Brazilian_bees_traits.csv'],bp,v74.TRAIT_MD5,230011);br,_=v73.brazil(bp)
    fd,_=v73.fd_traits(a.fd)
    traits={'BBTD_worker_or_female_as_recorded':new['female_or_worker'],'BBTD_average_sex_unspecified':new['average'],'Borges_unsexed':br,'FD_female_worker':fd}
    out={'scope':'Exploratory observed floral interaction coverage, network-level comparator, not measured pollination effectiveness; no causal inference or island occurrence regression. Do not pool sources or count duplicated networks as independent.','pins':{'wol':WOL,'dore':DORE},'bbtd_audit':audit}
    try:
        b=get('https://www.web-of-life.es/download/everything/',WOL)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            n,e,t=[pd.read_csv(io.BytesIO(z.read(f)),encoding='utf-8-sig',dtype=str,keep_default_na=False) for f in ['networks.csv','interactions.csv','species.csv']]
        assert (len(n),len(e),len(t))==(330,71291,15673)
        x,flow=build_wol(n,e,t,mapping);out['wol']={'status':'verified','flow':flow,'coverage':summarize(x,pools,traits)}
    except Exception as e:out['wol']={'status':'blocked','error':str(e)[:500]}
    try:
        r=requests.get('https://zenodo.org/api/records/4300427',timeout=60);r.raise_for_status();f=next(f for f in r.json()['files'] if f['key']=='network interaction data.txt')
        d=pd.read_csv(io.BytesIO(get(f['links']['self'],DORE)),sep='\t',encoding='cp1252',dtype=str,keep_default_na=False)
        assert len(d)==55276;out['dore']={'status':'verified',**dore_coverage(d,mapping,pools,traits)}
    except Exception as e:out['dore']={'status':'blocked','error':str(e)[:500]}
    try:out['dore_metadata_inventory']=dore_metadata()
    except Exception as e:out['dore_metadata_inventory']={'status':'blocked','error':str(e)[:400]}
    (a.out/'V82.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('V82_RESULT',json.dumps(out,allow_nan=False),flush=True)
def fixture():
    n=pd.DataFrame([dict(network='n',latitude='-12',longitude='100',interaction_type='Pollination',doi='doi',reference='ref')])
    e=pd.DataFrame([dict(network='n',row_species='Plant foo',column_species='Bombus terrestris',strength='2',row_role='Plant',column_role='Pollinator')])
    t=pd.DataFrame([dict(species='Bombus terrestris',family='Apidae')])
    x,f=build_wol(n,e,t,{'plant foo':'Plant foo'});assert len(x)==1 and f['exact_networks']==1
    a=full_name(pd.Series(['Bombus','Bombus','Bombus']),pd.Series(['terrestris','Bombus terrestris','Apis mellifera']));assert a.tolist()==['bombus terrestris','bombus terrestris','']
if __name__=='__main__':
    fixture()
    import sys
    if '--self-test' not in sys.argv:main()
