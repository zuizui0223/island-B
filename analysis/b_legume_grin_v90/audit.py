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
# Official AU public form: observed v88 fields. Each query has a fresh session and state;
# no login, access-control bypass, or inferred absence.
import zipfile
url='https://apg.pir.sa.gov.au/gringlobal/taxon/nodulation'
out={'scope':'Published positive and negative root-nodulation reports are not verified nitrogen fixation rates. Root and stem outcomes separate, conflict retained, missing unknown. No genus imputation.','roster_sizes':{k:len(v) for k,v in rosters.items()},'queries':{}}
def normalized(x):return re.sub(r'[^a-z0-9]+','_',str(x).lower()).strip('_')
def extract(r):
    b=r.content
    if b[:2]==b'PK':
        return pd.read_excel(io.BytesIO(b),sheet_name=None,dtype=str)
    if b[:8]==bytes.fromhex('d0cf11e0a1b11ae1'):
        return pd.read_excel(io.BytesIO(b),sheet_name=None,dtype=str)
    if 'csv' in r.headers.get('Content-Type','').lower():
        return {'csv':pd.read_csv(io.BytesIO(b),dtype=str)}
    try:return {str(i):t for i,t in enumerate(pd.read_html(io.StringIO(r.text)))}
    except ValueError:return {}
def query(endpoint,control):
    ss=requests.Session();r=ss.get(url,timeout=60);r.raise_for_status();doc=html.fromstring(r.content)
    f=doc.xpath('//form[.//select[@name="ctl00$MainContent$lstFamily"]]');assert len(f)==1
    f=f[0];opts=f.xpath('.//select[@name="ctl00$MainContent$lstFamily"]/option[normalize-space(.)="Fabaceae"]');assert len(opts)==1
    names={x.get('name') for x in f.xpath('.//input[@name]')}
    assert control in names and 'ctl00$MainContent$btnExport' in names
    data={x.get('name'):x.get('value','') for x in f.xpath('.//input[@type="hidden"][@name]')}
    data['ctl00$MainContent$lstFamily']=opts[0].get('value')
    data[control]='on';data['ctl00$MainContent$btnExport']='Export to Excel'
    rr=ss.post(url,data=data,timeout=120);rr.raise_for_status()
    tabs=extract(rr);audit={'download_sha256':digest(rr.content),'content_type':rr.headers.get('Content-Type'),'tables':[]}
    taxa=set()
    for k,t in tabs.items():
        cols={normalized(c):c for c in t.columns};audit['tables'].append({'name':k,'rows':len(t),'columns':list(map(str,t.columns))})
        # Accept only taxon-specific scientific name columns and explicit cited nodulation references.
        nc=next((cols[x] for x in ['scientific_name','species_name','taxon_name','species','taxon','name'] if x in cols),None)
        ref=next((cols[x] for x in ['reference','references','citation','citations','literature','source'] if x in cols),None)
        if nc is None or ref is None:continue
        q=t[t[ref].notna()&t[ref].astype(str).str.strip().ne('')]
        # GRIN may append authors; do not strip them without verified binomial fields.
        a=q[nc].map(norm);a=a.where(a.str.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+')).map(reg).dropna()
        taxa.update(a)
    audit['exact_accepted_species']=len(taxa)
    audit['status']='parsed_cited_taxa' if taxa else 'schema_or_evidence_unresolved'
    return taxa,audit
allsets={}
for endpoint,control in [('positive_root','ctl00$MainContent$cbpr'),('negative_root','ctl00$MainContent$cbnr')]:
    try:
        s,audit=query(endpoint,control);allsets[endpoint]=s;out['queries'][endpoint]=audit
    except Exception as e:out['queries'][endpoint]={'status':'blocked','error':str(e)[:500]}
positive=allsets.get('positive_root',set());negative=allsets.get('negative_root',set());conflict=positive&negative
out['conflicting_species']=len(conflict);positive-=conflict;negative-=conflict
out['cohort_support']={k:{'positive_root':len(v&positive),'negative_root':len(v&negative),'positive_joint_fd':len(v&positive&fd['joint_measured']),'negative_joint_fd':len(v&negative&fd['joint_measured'])} for k,v in rosters.items()}
(a.out/'V90.json').write_text(json.dumps(out,indent=2,default=str)+'\n');print('V90_RESULT',json.dumps(out,default=str),flush=True)
