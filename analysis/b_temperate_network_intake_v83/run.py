"""Outcome-blind temperate network expansion, separate from FD regression branch."""
import argparse,hashlib,importlib.util,io,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd,requests,pyreadr
root=Path(__file__).resolve().parents[1]
sp=importlib.util.spec_from_file_location('v82',root/'b_global_network_coverage_v82'/'run.py')
v82=importlib.util.module_from_spec(sp);sp.loader.exec_module(v82)
v79=v82.v79;v73=v82.v73;v76=v82.v76;v74=v82.v74;clean=v82.clean;key_registry=v82.key_registry
def build_wol(n,e,t,mapping,domain):
    # Coordinates and pollination type are original network metadata, not island occurrence positions.
    n=n.copy();n['network']=clean(n.network);assert not n.network.duplicated().any()
    lat=pd.to_numeric(n.latitude,errors='coerce');lon=pd.to_numeric(n.longitude,errors='coerce')
    poll=clean(n.interaction_type).eq('pollination')
    valid=(lat.between(35,60)&lon.between(-30,45) if domain=='europe' else lat.gt(23.5)&lat.le(66.5)&lon.between(-180,180))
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
    flow={'all_networks':len(n),'pollination_networks':int(poll.sum()),'domain_pollination_networks_with_reference':len(sel),'domain_positive_edges':len(a),'exact_botanical_bee_edges':len(x),'exact_networks':int(x.site.nunique()),'role_label_pairs':x.groupby(['plant_role','bee_role']).size().reset_index(name='rows').to_dict('records')}
    return x,flow

def rosters(a,mapping):
    alln=pd.read_pickle(a.native);alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam']).drop_duplicates(['island_id','acc'])
    N=alln.groupby('island_id').acc.nunique()
    geo=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2','island_latitude','island_longitude']).drop_duplicates('island_id').set_index('island_id')
    geo=geo.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+v73.v65.PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(N.rename('N'))
    geo=geo[geo.analysis_regime.eq('northern_midlatitude')&geo.N.ge(50)&geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)]
    geo=geo.join(alln[['island_id','l3']].drop_duplicates().set_index('island_id'),how='inner')
    out={}
    for domain in ['europe','north_midlatitude']:
        h=geo.copy()
        if domain=='europe':h=h[h.island_latitude.between(35,60)&h.island_longitude.between(-30,45)]
        reg=h.groupby('l3').distance_to_continent_km.agg(['size','nunique']);h=h[h.l3.isin(reg[(reg['size']>=5)&(reg['nunique']>=2)].index)]
        p=set(alln[alln.wfam.eq('Fabaceae')&alln.island_id.isin(h.index)].acc)
        out[domain]={'islands':len(h),'species':p}
    return out
def meta(tmp):
    url='https://raw.githubusercontent.com/MaelDore/Pollination_networks/e87fb80d59ae66041977e70a035155d8c2ae6dc3/Data/Filtered_Datasets/aggreg.webs_full.RData'
    r=requests.get(url,timeout=60);r.raise_for_status();b=r.content;assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()=='21148eddc3c632557440091e4eb82fcf57fd7490'
    p=tmp/'dore_meta.RData';p.write_bytes(b);d=pyreadr.read_r(str(p))
    return {'objects':{str(k):{'rows':len(v),'columns':list(map(str,v.columns)),'index_name':str(v.index.name)} for k,v in d.items()},'pin':'21148eddc3c632557440091e4eb82fcf57fd7490','scope':'Schema only; do not infer coordinate-to-network join until key verified.'}
def main():
    p=argparse.ArgumentParser()
    for k in ['native','geography','islands','tree','wcvp','fd','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);tmp=a.out.parent
    mapping,_=v73.load_rosters(a);ro=rosters(a,mapping)
    assert ro['europe']['islands']==440 and ro['north_midlatitude']['islands']==1274,[(k,v['islands']) for k,v in ro.items()]
    fd,fa=v73.fd_traits(a.fd);new,_=v79.bbtd();traits={'FD_female_worker':fd,'BBTD_worker_or_female':new['female_or_worker']}
    b=v82.get('https://www.web-of-life.es/download/everything/',v82.WOL)
    with zipfile.ZipFile(io.BytesIO(b)) as z:n,e,t=[pd.read_csv(io.BytesIO(z.read(f)),encoding='utf-8-sig',dtype=str,keep_default_na=False) for f in ['networks.csv','interactions.csv','species.csv']]
    out={'scope':'Coverage only. Independent original-study overlap unverified; Europe source bounds 35-60N/-30 to45E; northern source band 23.5-66.5N. Island rosters from temperate FD v79; no island result fit.','domains':{}}
    for domain,v in ro.items():
        x,flow=build_wol(n,e,t,mapping,domain);q=x[x.plant.isin(v['species'])]
        r={'islands':v['islands'],'roster_species':len(v['species']),'flow':flow,'coverage':v82.summarize(x,{'temperate_roster':v['species']},traits),'nominal_genus_and_source_support':{}}
        for k,tr in traits.items():
            m=v73.measured(q,tr);r['nominal_genus_and_source_support'][k]={'species_3_networks_2_reference_labels':int(sum(g.site.nunique()>=3 and g.reference.nunique()>=2 for _,g in m.groupby('plant'))),'genera':int(m.plant.str.split().str[0].nunique())}
        out['domains'][domain]=r
    try:out['dore_meta']=meta(tmp)
    except Exception as e:out['dore_meta']={'status':'blocked','error':str(e)[:500]}
    (a.out/'V83.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('V83_RESULT',json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':
    import sys
    if '--self-test' not in sys.argv:main()
