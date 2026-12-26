"""Rhizobia source/coverage audit, not causal island colonization inference."""
import argparse,hashlib,io,json,re
from pathlib import Path
import pandas as pd,requests,pyreadr
from lxml import etree,html
p=argparse.ArgumentParser()
for k in ['native','geography','islands','wcvp','fd','out']:p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
def get(url):
    r=requests.get(url,timeout=(25,90));r.raise_for_status();return r
def digest(b):return hashlib.sha256(b).hexdigest()
def norm(s):return re.sub(r'\s+',' ',str(s).strip().lower())
w=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));w=w[next(iter(w))]
w=w[w.taxon_rank.eq('Species')&w.accepted_plant_name_id.notna()]
aa=w[w.taxon_status.eq('Accepted')].drop_duplicates('plant_name_id').set_index('plant_name_id').taxon_name
w['acc']=w.accepted_plant_name_id.map(aa);w['key']=w.taxon_name.map(norm);w=w[w.acc.notna()]
z=w[['key','acc']].drop_duplicates();reg=z[~z.key.duplicated(keep=False)].set_index('key').acc
native=pd.read_pickle(a.native);native=native[native.origin_status.eq('native')].dropna(subset=['acc','wfam']).drop_duplicates(['island_id','acc'])
N=native.groupby('island_id').acc.nunique();g=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','area_km2','island_latitude','island_longitude']).drop_duplicates('island_id').set_index('island_id')
g=g.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km','climate_pc1','climate_pc2','climate_pc3','climate_pc4']).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(N.rename('N'))
g=g[g.N.ge(50)&g.area_km2.gt(0)&g.distance_to_continent_km.ge(0)]
leg=native[native.wfam.eq('Fabaceae')]
rosters={}
for label,gg in [('tropical',g[g.analysis_regime.eq('tropical')]),('north_midlatitude',g[g.analysis_regime.eq('northern_midlatitude')]),('europe',g[g.analysis_regime.eq('northern_midlatitude')&g.island_latitude.between(35,60)&g.island_longitude.between(-30,45)])]:
    if label!='tropical':
        gg=gg.join(native[['island_id','l3']].drop_duplicates().set_index('island_id'),how='inner')
        q=gg.groupby('l3').distance_to_continent_km.agg(['size','nunique']);gg=gg[gg.l3.isin(q[(q['size']>=5)&(q['nunique']>=2)].index)]
    rosters[label]=set(leg[leg.island_id.isin(gg.index)].acc)
    print('ROSTER',label,len(gg),len(rosters[label]),flush=True)
fd={}
for k in ['size_all','joint_measured']:
    x=pd.read_csv(a.fd/k/'FD_SPECIES.csv');x=x[x['mode'].eq('all')&x.webs.ge(3)&x.sources.ge(2)]
    fd[k]=set(x.plant.map(norm).map(reg).dropna())
# USGS CC0 data release, item identity from catalog DOI 10.5066/P1MFBVHK.
import zipfile
def key(s):return re.sub(r'[^a-z0-9]+','_',str(s).lower()).strip('_')
def pick(cols,options):
    d={key(c):c for c in cols}
    return next((d[k] for k in options if k in d),None)
base='https://www.sciencebase.gov/catalog'
item='66a97365d34e07a119db3a30'
out={'scope':'Direct field nitrogen fixation data; BNF per area is not species-level fixation capacity; NDFA is realized contextual proportion. Missing is not negative. No inferred host specificity or causation.','doi':'10.5066/P1MFBVHK','source_item':item,'roster_sizes':{k:len(v) for k,v in rosters.items()},'source_files':[]}
try:
    root=get(f'{base}/item/{item}?format=json').json()
    assert 'nitrogen fixation' in root.get('title','').lower(),root.get('title')
    children=get(f'{base}/items?parentId={item}&format=json&max=100').json().get('items',[])
    objs=[root]
    for c in children:
        objs.append(get(f'{base}/item/{c["id"]}?format=json').json())
    tables={}
    for obj in objs:
        for f in obj.get('files',[]):
            name=f.get('name','');url=f.get('downloadUri')
            out['source_files'].append({'name':name,'size':f.get('size'),'item':obj.get('id')})
            if not url or not (name.lower().endswith('.zip') or name.upper() in ['SPECIES.CSV','NDFA.CSV','BNF_AREA.CSV','METADATA.CSV','SITE.CSV','REFERENCES.CSV']):continue
            if f.get('size',0)>100_000_000:continue
            b=get(url).content
            out['source_files'][-1]['sha256']=digest(b)
            if name.lower().endswith('.zip'):
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    files={Path(k).name.upper():z.read(k) for k in z.namelist() if Path(k).name.upper() in ['SPECIES.CSV','NDFA.CSV','BNF_AREA.CSV','METADATA.CSV','SITE.CSV','REFERENCES.CSV']}
            else:files={name.upper():b}
            for k,v in files.items():
                if k in tables:assert digest(v)==tables[k][0],f'conflicting file {k}'
                tables[k]=(digest(v),pd.read_csv(io.BytesIO(v),encoding='utf-8-sig',dtype=str,keep_default_na=False))
    out['schemas']={k:{'sha256':d,'rows':len(t),'columns':list(t.columns)} for k,(d,t) in tables.items()}
    assert 'SPECIES.CSV' in tables,'species file not recovered'
    sp=tables['SPECIES.CSV'][1]
    idcols=['record_identification_code','record_id','record_code','recordid','id','record_identification']
    sid=pick(sp.columns,idcols);scol=pick(sp.columns,['species','species_name','taxon','scientific_name','n_fixer_species']);gcol=pick(sp.columns,['genus','genus_name']);fcol=pick(sp.columns,['family','family_name'])
    assert sid and scol,(sid,scol,list(sp.columns))
    raw=sp[scol].map(norm)
    if gcol:
        raw=raw.where(raw.str.contains(' '),sp[gcol].map(norm)+' '+raw)
    exact=raw.str.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+')
    sp=sp.assign(raw=raw,acc=raw.where(exact).map(reg))
    if fcol:sp=sp.assign(is_fab=sp[fcol].map(norm).eq('fabaceae'))
    else:sp=sp.assign(is_fab=sp.acc.isin(set(leg.acc)))
    host=set(sp.loc[sp.is_fab&sp.acc.notna(),'acc'])
    out['species_coverage']={'rows':len(sp),'exact_binomial_rows':int(exact.sum()),'accepted_legume_species':len(host),'cohorts':{k:{'species':len(host&v),'joint_fd':len(host&v&fd['joint_measured']),'size_fd':len(host&v&fd['size_all'])} for k,v in rosters.items()}}
    # Do not assign a community estimate to every species listed at that record.
    grouped=sp.groupby(sid);support=grouped.agg(raw_count=('raw','nunique'),accepted_count=('acc','nunique'),all_resolved=('acc',lambda x:x.notna().all()),acc=('acc','first'))
    support=support[support.raw_count.eq(1)&support.accepted_count.eq(1)&support.all_resolved&support.acc.isin(host)]
    out['unique_species_record_keys']=len(support)
    out['endpoint_coverage']={}
    for fname in ['NDFA.CSV','BNF_AREA.CSV']:
        if fname not in tables:continue
        t=tables[fname][1];tid=pick(t.columns,idcols)
        if not tid:
            out['endpoint_coverage'][fname]={'status':'no_explicit_id'};continue
        z=t.join(support[['acc']],on=tid,how='inner',validate='many_to_one')
        v=set(z.acc);out['endpoint_coverage'][fname]={'rows_single_accepted_legume':len(z),'species':len(v),'cohorts':{k:{'species':len(v&rr),'joint_fd':len(v&rr&fd['joint_measured']),'size_fd':len(v&rr&fd['size_all'])} for k,rr in rosters.items()},'interpretation':'coverage only; assay unit and measure type must be verified before modelling'}
    out['status']='source_coverage_verified'
except Exception as e:out['status']='blocked';out['error']=str(e)[:500]
(a.out/'V89.json').write_text(json.dumps(out,indent=2,default=str)+'\n');print('V89_RESULT',json.dumps(out,default=str),flush=True)
