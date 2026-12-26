"""v73: species-exact coverage census, not pollination dependence inference."""
import argparse, hashlib, importlib.util, json, math, re, sys
from pathlib import Path
from collections import Counter
import numpy as np, pandas as pd, pyreadr, requests
from Bio import Phylo
root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('v67',root/'b_legume_taxonomy_v67'/'run.py')
v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
v66=v67.v66;v65=v66.v65
GLOBI_MD5='a8e280aad62f2f6d99ff00f84ef30cd1'
BRAZIL_MD5='41330dd3eb540de886b5df3666a08ec5'
S=requests.Session();S.headers['User-Agent']='Island-B-v73 coverage audit'
def retrieve(url,p,size,digest):
    h=hashlib.md5();n=0
    with S.get(url,stream=True,timeout=(25,180)) as r:
        r.raise_for_status()
        with p.open('wb') as f:
            for b in r.iter_content(1024*1024):
                if b:n+=len(b);assert n<=size;h.update(b);f.write(b)
    assert n==size and h.hexdigest()==digest,(p,n,h.hexdigest())
def key(x):return re.sub(r'[^a-z0-9]','',str(x).casefold())
def norm(s):return s.astype('string').str.strip().str.replace(r'\s+',' ',regex=True).str.casefold()
def binomial(s):return s.astype('string').str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+',na=False)
def pick(cols,aliases,required=False):
    for a in aliases:
        matches=[c for c in cols if key(c)==key(a)]
        if len(matches)>1:raise ValueError('ambiguous column '+a)
        if matches:return matches[0]
    if required:raise ValueError('missing required '+str(aliases))
    return None
def load_rosters(a):
    d=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));mapping=v67.registry(d[next(iter(d))]);del d
    alln=pd.read_pickle(a.native);alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam'])
    n=alln.drop_duplicates(['island_id','acc']).groupby('island_id').acc.nunique()
    g=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
    g=g.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+v65.PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(n.rename('N'))
    g=g[g.analysis_regime.eq('tropical')&g.N.ge(50)&g.area_km2.gt(0)&g.distance_to_continent_km.ge(0)].copy()
    g['li']=np.log10(g.distance_to_continent_km+1);g['la']=np.log10(g.area_km2);g['ln']=np.log10(g.N)
    aliases=alln[alln.wfam.eq('Fabaceae')&alln.island_id.isin(g.index)]
    o=aliases.drop_duplicates(['island_id','acc'])
    z,g,o=v66.remote_scores(o,g,alln[alln.island_id.isin(g.index)])
    z=z[z.records.ge(3)&z.blocks.ge(2)].copy();assert len(z)==637,len(z)
    tree=Phylo.read(a.tree,'newick');m=v67.enhanced_match(mapping)(tree,aliases)
    pools={'regional_native':set(aliases.acc),'fixed_637':set(z.index),'fixed_tree':set(z.index)&set(m)}
    return mapping,pools
def brazil(p):
    x=pd.read_csv(p,dtype=str,encoding='utf-8-sig',keep_default_na=False);x.columns=x.columns.str.strip()
    s=x.Genus.str.strip()+' '+x['Specific epithet'].str.strip()
    raw=x.ITDmeasured.str.strip().str.replace(',','.',regex=False)
    v=pd.to_numeric(raw.where(raw.str.fullmatch(r'[0-9]+(?:\.[0-9]+)?')),errors='coerce')
    q=pd.DataFrame({'name':norm(s),'family':norm(x.Family),'mm':v});q=q[binomial(s)&q.mm.between(.1,30)&q.family.ne('')]
    q=q.drop_duplicates();bad=q.groupby('name').size();q=q[q.name.isin(bad[bad.eq(1)].index)]
    return q.set_index('name')[['family','mm']],{'raw_rows':len(x),'valid_species':len(q),'conflicting_species':int(bad.gt(1).sum()),'definition':'scalar species ITDmeasured, sex/caste unknown; not pooled with FD female/worker measurements'}
def fd_traits(path):
    sys.path.insert(0,str(path/'scripts'))
    from external_eupolltrait_size_turnover import load_traits
    from external_eupolltrait_size_qc_family import corrected_traits
    tax,m,_,pins=load_traits();v,audit=corrected_traits(m,'bee')
    x=tax[tax.name.isin(v)][['name','family']].drop_duplicates().copy()
    x['mm']=x.name.map(v).map(lambda t:2**t);x['name']=norm(x.name);x['family']=norm(x.family)
    x=x[~x.name.duplicated(keep=False)].set_index('name')
    return x,{'source_pins':pins,'audit':audit,'valid_species':len(x)}
def coalesce(frame,cols):
    v=pd.Series('',index=frame.index,dtype='string')
    for c in cols:
        if c:
            z=frame[c].astype('string').fillna('').str.strip()
            z=z.mask(z.str.contains('\ufffd',regex=False),'')
            v=v.mask(v.eq(''),z)
    return v
def read_records(path,mapping,pools):
    cols=list(pd.read_csv(path,nrows=0,encoding='utf-8',encoding_errors='replace').columns)
    assert all('\ufffd' not in c for c in cols),'malformed header'
    C={}
    for k,a,req in [
        ('bee',['scientificName','bee_species','beeScientificName'],True),('plant',['plant_species','plantSpecies'],True),
        ('family',['plant_family','plantFamily'],True),('bee_family',['bee_family','beeFamily'],True),
        ('level',['plant_level','plantLevel'],False),
        ('type',['interactionTypeName','interactionType','interaction_type','interaction','interaction_type_name','interactionTypeLabel'],False),
        ('lat',['decimalLatitude','latitude','lat','y'],False),('lon',['decimalLongitude','longitude','long','lon','x'],False),
        ('source_doi',['sourceDOI'],False),('archive',['sourceArchiveURI'],False),('source_citation',['sourceCitation'],False),
        ('reference_doi',['referenceDoi'],False),('reference_citation',['referenceCitation'],False),('reference_url',['referenceUrl'],False),('ref',['ref'],False)]:
        C[k]=pick(cols,a,req)
    print('V73_SCHEMA',json.dumps({'columns':cols,'selected':C}),flush=True)
    use=list(dict.fromkeys(c for c in C.values() if c));pieces=[];total=0;types=Counter();levels=Counter();flow=Counter();encoding_fields=Counter()
    for x in pd.read_csv(path,usecols=use,dtype=str,keep_default_na=False,chunksize=50000,low_memory=False,encoding='utf-8',encoding_errors='replace'):
        total+=len(x)
        bad=pd.DataFrame({c:x[c].str.contains('\ufffd',regex=False,na=False) for c in use})
        flow['rows_with_replacement_in_selected_fields']+=int(bad.any(axis=1).sum())
        encoding_fields.update({c:int(n) for c,n in bad.sum().items() if n})
        # Corrupt taxonomic or interaction labels cannot be silently normalized into valid labels.
        critical=[C[k] for k in ['bee','plant','family','bee_family','level','type'] if C[k]]
        reject=bad[critical].any(axis=1);flow['rows_rejected_corrupt_identity_or_type']+=int(reject.sum())
        x=x[~reject].copy();fam=norm(x[C['family']]).isin(['fabaceae','leguminosae']);flow['fabaceae_rows']+=int(fam.sum())
        x=x[fam].copy()
        if C['type']:types.update(x[C['type']].value_counts().to_dict())
        if C['level']:levels.update(x[C['level']].value_counts().to_dict())
        pl=x[C['plant']].str.strip();bee=x[C['bee']].str.strip()
        ok=binomial(pl)&binomial(bee)
        if C['level']:ok &= norm(x[C['level']]).eq('species_level')
        x=x[ok].copy();flow['species_level_rows']+=len(x)
        x['plant_acc']=norm(x[C['plant']]).map(mapping)
        x=x[x.plant_acc.isin(pools['regional_native'])].copy();flow['matched_tropical_island_roster']+=len(x)
        t=x[C['type']].map(key) if C['type'] else pd.Series('',index=x.index)
        lat=pd.to_numeric(x[C['lat']],errors='coerce') if C['lat'] else pd.Series(np.nan,index=x.index)
        lon=pd.to_numeric(x[C['lon']],errors='coerce') if C['lon'] else pd.Series(np.nan,index=x.index)
        valid=lat.between(-90,90)&lon.between(-180,180)&~(lat.eq(0)&lon.eq(0))
        r=pd.DataFrame({'plant':x.plant_acc,'bee':norm(x[C['bee']]),'bee_family':norm(x[C['bee_family']]),
            'kind':np.select([t.isin(['visitsflowersof','visitsflowerof']).to_numpy(dtype=bool),t.eq('pollinates').to_numpy(dtype=bool)],['explicit_visit','labelled_pollination'],default='other_or_unknown'),
            'geo':np.select([(valid&lat.abs().le(23.5)).to_numpy(dtype=bool),valid.to_numpy(dtype=bool)],['tropical','extratropical'],default='unknown'),
            'source':coalesce(x,[C['source_doi'],C['archive'],C['source_citation']]),
            'reference':coalesce(x,[C['reference_doi'],C['reference_citation'],C['reference_url'],C['ref']])})
        pieces.append(r.drop_duplicates())
    out=pd.concat(pieces,ignore_index=True).drop_duplicates()
    return out,{'raw_records':total,'matches_published_rows':total==981982,'flow':dict(flow),'type_counts_fabaceae':dict(types),'plant_level_counts_fabaceae':dict(levels),'encoding_replacement_counts_by_field':dict(encoding_fields),'encoding_policy':'UTF-8 replacement detected and counted; invalid identity/type row excluded; invalid source/reference field omitted before coalescing. Invalid coordinates not parsed. No guessed repair.','schema':C}
def counts(x):
    return {'plants':int(x.plant.nunique()),'genera':int(x.plant.str.split().str[0].nunique()),'bees':int(x.bee.nunique()),'pairs':int(x[['plant','bee']].drop_duplicates().shape[0]),'source_labels':int(x.loc[x.source.ne(''),'source'].nunique()),'reference_labels':int(x.loc[x.reference.ne(''),'reference'].nunique())}
def measured(x,trait):
    q=x.join(trait.rename(columns={'family':'trait_family'}),on='bee',how='inner')
    return q[q.bee_family.eq(q.trait_family)].copy()
def summarize(x,pools,traits):
    out={};rows=[]
    for pool,names in pools.items():
        d=x[x.plant.isin(names)].copy()
        for panel,q in [('all_associations',d),('explicit_global',d[d.kind.ne('other_or_unknown')]),('explicit_tropical',d[d.kind.ne('other_or_unknown')&d.geo.eq('tropical')]),('visits_tropical',d[d.kind.eq('explicit_visit')&d.geo.eq('tropical')])]:
            r={'roster_species':len(names),'roster_genera':len({a.split()[0] for a in names}),'all':counts(q),'traits':{}}
            for label,tr in traits.items():
                m=measured(q,tr);c=counts(m)
                groups=[]
                for g,s in m.assign(genus=m.plant.str.split().str[0]).groupby('genus'):
                    allg=q[q.plant.str.split().str[0].eq(g)];src=s.loc[s.source.ne(''),'source'].nunique()
                    ref=s.loc[s.reference.ne(''),'reference'].nunique()
                    nb=s.bee.nunique();np_=s.plant.nunique()
                    # Screening only; source identifiers are not independent study groups.
                    admitted=np_>=2 and nb>=5 and src>=3
                    groups.append(admitted)
                    rows.append({'pool':pool,'panel':panel,'trait':label,'genus':g,'plants':np_,'measured_bees':nb,'all_bees':allg.bee.nunique(),'source_labels':src,'reference_labels':ref,'screen_pass':bool(admitted),'measured_bees_noBombus':int(s.loc[~s.bee.str.startswith('bombus '),'bee'].nunique())})
                c['screened_genera']=int(sum(groups));c['noBombus']=counts(m[~m.bee.str.startswith('bombus ')])
                r['traits'][label]=c
            out[pool+'/'+panel]=r
    return out,pd.DataFrame(rows)
def main():
    p=argparse.ArgumentParser()
    for k in ['native','geography','islands','tree','wcvp','fd','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);tmp=a.out.parent
    mapping,pools=load_rosters(a)
    print('V73_ROSTERS',json.dumps({k:len(v) for k,v in pools.items()}),flush=True)
    zm=S.get('https://zenodo.org/api/records/18303036',timeout=60);zm.raise_for_status();z=zm.json()
    f=next(f for f in z['files'] if f['key']=='GloBI_Curated.csv');assert f['size']==611932610 and f['checksum']=='md5:'+GLOBI_MD5 and z['metadata']['license']['id']=='cc-by-4.0'
    glob=tmp/'globi.csv';retrieve(f['links']['self'],glob,f['size'],GLOBI_MD5)
    fm=S.get('https://api.figshare.com/v2/articles/7100525/versions/4',timeout=60);fm.raise_for_status()
    f=next(f for f in fm.json()['files'] if f['name']=='Brazilian_bees_traits.csv');assert f['size']==230011 and f['computed_md5']==BRAZIL_MD5
    bp=tmp/'brazil.csv';retrieve(f.get('downloadUrl') or f['download_url'],bp,f['size'],BRAZIL_MD5)
    br,ba=brazil(bp);traits={'brazil_unsexed':br};audits={'brazil':ba}
    try:tr,fa=fd_traits(a.fd);traits['external_female_worker']=tr;audits['fd']=fa
    except Exception as e:audits['fd']={'status':'source_blocker','error':type(e).__name__,'detail':str(e)[:250]}
    x,flow=read_records(glob,mapping,pools);s,rows=summarize(x,pools,traits)
    out={'pins':{'globi_md5':GLOBI_MD5,'brazil_md5':BRAZIL_MD5},'source_audit':audits,'record_audit':flow,'coverage':s,'scope':'Source-label coverage only; actual pollination effectiveness, local bee availability, independence, and abundance are unverified. No imputation and no biological model fit.'}
    rows.to_csv(a.out/'V73_GENUS_COVERAGE.csv',index=False)
    (a.out/'V73.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('V73_RESULT',json.dumps(out,allow_nan=False),flush=True)
def fixture():
    assert key('visitsFlowersOf')=='visitsflowersof'
    assert binomial(pd.Series(['Bombus terrestris','Bombus sp.','Bombus terrestris x'])).tolist()==[True,False,False]
    assert pick(['decimalLatitude','plant_species'],['latitude','decimalLatitude'])=='decimalLatitude'
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'fixture.csv'
        p.write_bytes(b'bee_species,bee_family,plant_species,plant_family,plant_level,interactionTypeName,x,y,sourceDOI,sourceCitation\nBombus terrestris,Apidae,Medicago sativa,Fabaceae,species_level,visitsFlowersOf,130,10,test-doi,bad\xfa\nBombus terrestris,Apidae,Medicago sativa,Fabaceae,species_level,visit\xfasFlowersOf,130,10,test-doi,ok\n')
        d,a=read_records(p,{'medicago sativa':'Medicago sativa'},{'regional_native':{'Medicago sativa'}})
        assert len(d)==1 and d.iloc[0].kind=='explicit_visit' and d.iloc[0].geo=='tropical' and d.iloc[0].source=='test-doi'
        assert a['flow']['rows_with_replacement_in_selected_fields']==2 and a['flow']['rows_rejected_corrupt_identity_or_type']==1
    print('V73 schema, taxonomy and encoding fixtures passed')
if __name__=='__main__':
    fixture()
    if '--self-test' not in sys.argv:main()
