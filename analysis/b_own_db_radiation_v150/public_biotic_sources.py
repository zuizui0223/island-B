"""Acquire independent animal/interaction-side public sources; encrypted summaries only.
No own-flora status, coordinate records or traits are read in this public runner.
Three independent source families remain distinct; pollinator checklist is not visits,
plant-pollen supplementation is not pollinator abundance, WOL is observed links.
"""
import argparse,concurrent.futures,hashlib,io,json,pathlib,re,sys,tempfile,zipfile
import numpy as np,pandas as pd,requests
from cryptography.hazmat.primitives import serialization
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v148'))
from seal import encrypt
ZEN='https://zenodo.org/api/records/23222636'
BEE_SHA='76c05d284c6c2b7d6766f6f779b5e5746baab8d5c2da45725422251ac9e1224f'
GLOPL='https://raw.githubusercontent.com/idiv-biodiversity/pollen-limitation-data-descriptor/abbe193770981b2c61713e75a0f01e004bdded8e/Output/GloPL.csv'
GLOPL_SHA='264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de'
WOL='https://www.web-of-life.es'
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url,cap=18000000):
    with requests.get(url,timeout=(20,90),stream=True,headers={'User-Agent':'island-B source validation/1.0','Accept':'*/*'}) as r:
        r.raise_for_status();buf=bytearray()
        for x in r.iter_content(1024*1024):
            buf.extend(x)
            if len(buf)>cap:raise ValueError('source size cap')
        return bytes(buf)
def csv(b):
    for enc in ['utf-8-sig','latin-1']:
        try:return pd.read_csv(io.BytesIO(b),encoding=enc,low_memory=False)
        except UnicodeDecodeError:continue
    raise ValueError('source text encoding')
def idnorm(x):
    s=x.astype(str).str.strip()
    assert s.str.fullmatch(r'\d+(?:\.0+)?').all()
    return s.str.replace(r'\.0+$','',regex=True).astype(int)
def names(x):return x.astype('string').str.strip().str.casefold().str.replace(r'\s+',' ',regex=True)
def bee():
    import geopandas as gpd
    j=json.loads(get(ZEN));assert j['doi']=='10.5281/zenodo.23222636'
    f=next(x for x in j['files'] if x['key']=='Data.zip')
    data=get(f['links']['self'],300000000);assert len(data)==int(f['size']) and sha(data)==BEE_SHA
    with zipfile.ZipFile(io.BytesIO(data)) as z,tempfile.TemporaryDirectory() as wd:
        assert sum(i.file_size for i in z.infolist())<2_000_000_000
        for n in z.namelist():
            p=pathlib.PurePosixPath(n)
            if p.is_absolute() or '..' in p.parts or '\\' in n:raise ValueError('unsafe ZIP member')
            if p.name.startswith('islands.') or p.name in ('islandspecieslist.csv','model_table.csv'):
                pathlib.Path(wd,p.name).write_bytes(z.read(n))
        root=pathlib.Path(wd);g=gpd.read_file(root/'islands.shp').to_crs(4326)
        c=csv((root/'islandspecieslist.csv').read_bytes());m=csv((root/'model_table.csv').read_bytes())
        assert (len(g),len(c),len(m))==(309,11424,305)
        for q in (g,c,m):q['sid']=idnorm(q.OBJECTID_1)
        assert m.sid.is_unique
        g=g[~g.sid.duplicated(keep=False)].copy()
        cn=c.assign(nm=names(c.IslandName)).groupby('sid').nm.agg(lambda v:v.dropna().unique().tolist())
        m['nm']=names(m.IslandName)
        valid=m.apply(lambda v:len(cn.get(v.sid,[]))==1 and cn[v.sid][0]==v.nm,axis=1)
        valid&=m.sid.isin(g.sid)
        if 'IslandName' in g:valid&=m.sid.map(names(g.set_index('sid').IslandName)).eq(m.nm)
        for k in ['FinalRichNat','n_records','Cov','coverage_adj']:m[k]=pd.to_numeric(m[k],errors='coerce')
        valid&=m.FinalRichNat.ge(0)
        m=m.loc[valid,['sid','FinalRichNat','n_records','Cov','coverage_adj']]
        assert len(m)==289
        gg=g[['sid','geometry']].merge(m,on='sid',validate='one_to_one')
        return {'bee_geometries.geojson':gg.to_json().encode()}, {'source':'Marshall et al., DOI 10.5281/zenodo.23222636, CC BY 4.0; original Data.zip verified','archive_sha256':sha(data),'source_features':309,'checklist_rows':11424,'model_units':305,'eligible_unique_ids_and_names':len(gg),'note':'Native bee checklist richness, not realized interaction; exact mutual polygon coverage must be applied locally.'}
def glopl():
    data=get(GLOPL,100000000);assert sha(data)==GLOPL_SHA
    d=csv(data)
    needed=['Latitude','Longitude','PL_Effect_Size','Species_accepted_names']
    assert set(needed)<=set(d)
    # DOI then author/year, consistent with previously authenticated source.
    doi=next((k for k in ['DOI','Doi','doi'] if k in d),None)
    author=next((k for k in ['Author','Authors','Author_name','Author(s)'] if k in d),None)
    year=next((k for k in ['Year','Publication_year','Pub_year'] if k in d),None)
    if doi is None or author is None or year is None:raise ValueError('publication identity fields unavailable '+str([c for c in d if re.search('doi|author|year',c,re.I)]))
    v=d[needed].copy()
    for k in needed[:3]:v[k]=pd.to_numeric(v[k],errors='coerce')
    dkeys=d[doi].fillna('').astype(str).str.strip().str.lower()
    fall=d[author].fillna('').astype(str).str.strip().str.lower()+'|'+d[year].fillna('').astype(str).str.strip()
    dkeys=dkeys.where(dkeys.ne('')&~dkeys.isin(['nan','na','none','n/a']),fall.where(fall.ne('|')))
    v['study']=dkeys.map(lambda s:sha(str(s).encode()) if pd.notna(s) else None)
    v['plant_genus']=v.Species_accepted_names.astype(str).str.extract(r'^\s*([A-Z][a-zA-Z-]+)[_\s]+[a-z]',expand=False)
    v=v.dropna(subset=needed[:3]+['study','plant_genus'])
    v=v[np.isfinite(v.PL_Effect_Size)&v.Latitude.between(-90,90)&v.Longitude.between(-180,180)]
    w=v.groupby(['Latitude','Longitude','study','plant_genus'],as_index=False).PL_Effect_Size.agg(['mean','size']).reset_index(drop=False)
    # groupby above may create an index column in some pandas versions: select exact names.
    w=w[['Latitude','Longitude','study','plant_genus','mean','size']]
    if not len(w):raise ValueError('no finite keyed study-site-genus effects')
    return {'glopl_site_study_genus.csv':w.to_csv(index=False).encode()}, {'source':'GloPL locked raw source '+GLOPL,'source_sha256':sha(data),'rows':len(d),'finite_site_genus_effect_rows':len(v),'derived_study_site_genus_cells':len(w),'publication_keys':int(v.study.nunique()),'note':'Contemporary experimental pollen supplementation, not abundance or historical selection; exclude entire focal plant genus locally.'}
BEE={'apidae','andrenidae','halictidae','colletidae','megachilidae','melittidae','stenotritidae'}
BUTTER={'nymphalidae','papilionidae','pieridae','lycaenidae','hesperiidae','riodinidae'}
BIRD={'trochilidae','nectariniidae','meliphagidae','zosteropidae','promeropidae','drepanididae','dicaeidae','philepittidae'}
def guild(order,family):
    o=str(order).lower().strip();f=str(family).lower().strip()
    if f in BEE:return 'bee'
    if f in BUTTER:return 'butterfly'
    if f in BIRD:return 'bird'
    if f=='sphingidae':return 'hawkmoth'
    if o=='lepidoptera':return 'other_moth'
    if o=='diptera':return 'fly'
    if o=='coleoptera':return 'beetle'
    if o=='hymenoptera' and f not in BEE and f not in ('','nan'):return 'nonbee_hymenoptera'
    return 'unresolved'
def summary_edges(edges,species):
    assert {'row_species','column_species','row_role','column_role'}<=set(edges)
    key='species' if 'species' in species else 'name'
    assert key in species
    tax={str(x[key]).strip():(x.get('order',''),x.get('family','')) for _,x in species.iterrows()}
    cols=['weight','value','frequency','interaction_weight']
    positive=next((x for x in cols if x in edges),None)
    if positive:edges=edges[pd.to_numeric(edges[positive],errors='coerce').gt(0)]
    roles={'plant','plants','plantae','flower','flowers'}
    records=set()
    for x in edges.itertuples(index=False):
        a=str(x.row_species).strip();b=str(x.column_species).strip()
        p=str(x.row_role).lower().strip() in roles;q=str(x.column_role).lower().strip() in roles
        if p==q:continue
        plant,visitor=(a,b) if p else (b,a)
        if not re.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+(?: .*)?',plant):continue
        genus=plant.split()[0]
        records.add((genus,plant,visitor,guild(*tax.get(visitor,('','')))))
    # Per network and plant genus, only taxonomic groups/aggregate unique links.
    # Retain genus internally for excluding focal genus; no raw edges or visitor names exported.
    return records
def wol():
    err=[]
    for url in [WOL+'/api/v1/networks.csv',WOL+'/get_network_info.php']:
        try:
            raw=get(url);d=csv(raw)
            ids=next(k for k in ['network','network_name','id'] if k in d)
            kind=next((k for k in ['interaction_type','network_type'] if k in d),None)
            assert {'latitude','longitude'}<=set(d)
            d['nid']=d[ids].astype(str);sel=d.nid.str.match(r'^M_PL_\d+$')
            if kind:sel|=d[kind].astype(str).str.contains('pollina',case=False)
            d=d[sel].copy();d['latitude']=pd.to_numeric(d.latitude,errors='coerce');d['longitude']=pd.to_numeric(d.longitude,errors='coerce')
            d=d[d.latitude.between(-90,90)&d.longitude.between(-180,180)]
            d=d[~d.nid.duplicated(keep=False)].sort_values('nid')
            break
        except Exception as e:err.append(type(e).__name__);d=None
    if d is None:return {},{'status':'catalogue_unavailable_or_schema_unsupported','errors':err}
    def one(t):
        i,lat,lon=t
        if not re.fullmatch(r'[A-Za-z0-9_-]+',i):return [],'invalid_id'
        try:
            e=get(WOL+'/api/v1/networks/'+i+'/edges.csv');s=get(WOL+'/api/v1/networks/'+i+'/species.csv')
            rec=summary_edges(csv(e),csv(s))
            if not rec:return [],'no_explicit_plant_role_edges'
            q=pd.DataFrame(list(rec),columns=['plant_genus','plant','visitor','guild'])
            # Source network × plant genus × guild positive unique link counts.
            g=q.groupby(['plant_genus','guild']).size().reset_index(name='positive_links')
            g['network']=i;g['latitude']=lat;g['longitude']=lon
            return g.to_dict('records'),'verified_positive_links'
        except Exception as e:return [],type(e).__name__
    from collections import Counter
    rows=[];counts=Counter()
    cand=list(d[['nid','latitude','longitude']].itertuples(index=False,name=None))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:
        for z,s in e.map(one,cand[:350]):rows.extend(z);counts[s]+=1
    return ({'wol_network_genus_guild.csv':pd.DataFrame(rows).to_csv(index=False).encode()} if rows else {}),{'source':'Web of Life declared pollination network catalogue (source site precision and cross-aggregator duplicate-study status not independently certified)','catalogue_sha256':sha(raw),'declared_georeferenced_networks':len(cand),'attempted':min(350,len(cand)),'deferred':max(0,len(cand)-350),'results':dict(counts),'aggregate_records':len(rows),'note':'Positive source edges; no effective pollen transfer, no pseudoabsence, no raw visitors exported.'}
def main():
    p=argparse.ArgumentParser();p.add_argument('--source',choices=['bee','glopl','wol'],required=True);p.add_argument('--out',required=True);p.add_argument('--public-key',required=True);a=p.parse_args()
    dest=pathlib.Path(a.out);dest.mkdir(parents=True,exist_ok=True)
    try:
        files,receipt={'bee':bee,'glopl':glopl,'wol':wol}[a.source]()
        if files:
            buf=io.BytesIO()
            with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
                for k,v in files.items():z.writestr(k,v)
            key=serialization.load_pem_public_key(pathlib.Path(a.public_key).read_bytes())
            out=encrypt(buf.getvalue(),key);(dest/'source_summary.sealed').write_bytes(out)
            receipt['sealed_sha256']=sha(out);receipt['status']='derived_source_ready'
        else:receipt['status']=receipt.get('status','no_eligible_rows')
    except Exception as e:
        receipt={'status':'source_unavailable_or_validation_failed','error':type(e).__name__+': '+str(e)[:300]}
    receipt['source_family']=a.source;receipt['own_flora_inputs_read']=False
    (dest/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False));print(json.dumps(receipt,allow_nan=False))
if __name__=='__main__':main()
