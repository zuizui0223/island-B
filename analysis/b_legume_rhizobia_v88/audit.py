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
out={'scope':'Root nodule isolation is observed association, not experimentally verified nitrogen fixation or functional substitution. No missing-as-negative and no genus imputation. No island fit without paired measured coverage.','roster_sizes':{k:len(v) for k,v in rosters.items()},'source_audit':{}}
# Source data table in open paper, validated expected 55 isolates / 24 host species.
try:
    r=get('https://www.ebi.ac.uk/europepmc/webservices/rest/MED/37695875/fullTextXML') if False else get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10495000/fullTextXML')
    root=etree.fromstring(r.content);tbl=[v for v in root.xpath('.//table-wrap') if ''.join(v.xpath('./label//text()')).strip()=='Table 1'];assert len(tbl)==1
    t=pd.read_html(io.StringIO(etree.tostring(tbl[0],encoding='unicode')))[0]
    assert {'Strain','Host Species','Isolate'}<=set(t.columns),list(t.columns)
    assert len(t)==55 and t['Host Species'].nunique()==24,(len(t),t['Host Species'].nunique())
    t['acc']=t['Host Species'].map(norm).map(reg);t['strain']=t.Strain.astype(str).str.strip();assert t.strain.str.fullmatch(r'JA\d+').all()
    z=t[t.acc.notna()].drop_duplicates(['acc','strain']);hosts=set(z.acc)
    h=z.groupby('acc').strain.nunique();s=z.groupby('strain').acc.nunique()
    out['source_audit']['Oahu']={'paper':'10.1371/journal.pone.0291250','sha256':digest(r.content),'isolates':len(t),'source_hosts':t['Host Species'].nunique(),'matched_hosts':len(hosts),'matched_host_strain_pairs':len(z),'strains':len(s),'observed_strain_count_per_host_distribution':{str(k):int(v) for k,v in h.value_counts().items()},'cohort_overlap':{k:{'hosts':len(hosts&v),'joint_fd_hosts':len(hosts&v&fd['joint_measured']),'size_fd_hosts':len(hosts&v&fd['size_all'])} for k,v in rosters.items()},'caution':'One island, heterogeneous isolate counts, positive records only; no inference of host specificity or true redundancy.'}
except Exception as e:out['source_audit']['Oahu']={'status':'blocked','error':str(e)[:500]}
# Official GRIN form fields are logged for a subsequent measured positive/negative intake.
for label,url in [('GRIN_US','https://npgsweb.ars-grin.gov/gringlobal/taxon/nodulation'),('GRIN_AU','https://apg.pir.sa.gov.au/gringlobal/taxon/nodulation')]:
    try:
        r=get(url);doc=html.fromstring(r.content);forms=[]
        for f in doc.xpath('//form'):
            fields=[]
            for y in f.xpath('.//input|.//select|.//button'):
                if y.get('type')=='hidden':continue
                fields.append({'tag':y.tag,'name':y.get('name'),'id':y.get('id'),'type':y.get('type'),'value':y.get('value'),'options':[{'value':o.get('value'),'label':o.text_content().strip()} for o in y.xpath('./option') if 'fabaceae' in o.text_content().lower()][:5]})
            forms.append({'method':f.get('method'),'action':f.get('action'),'fields':fields})
        out['source_audit'][label]={'status':'form_inspected','sha256':digest(r.content),'forms':forms}
    except Exception as e:out['source_audit'][label]={'status':'blocked','error':str(e)[:300]}
try:
    r=get('https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.625tn');j=r.json()
    out['source_audit']['Afkhami']={'status':'manifest','title':j.get('title'),'links':j.get('_links'),'license':j.get('license'),'scope':'genus-level status, not species-level measurements'}
except Exception as e:out['source_audit']['Afkhami']={'status':'blocked','error':str(e)[:300]}
try:
    r=get('https://doi.org/10.15156/bio/587469');doc=html.fromstring(r.content)
    out['source_audit']['NodDB']={'status':'landing_page','url':r.url,'sha256':digest(r.content),'candidate_download_links':[{'text':x.text_content().strip()[:100],'href':x.get('href')} for x in doc.xpath('//a[@href]') if re.search('download|xlsx|csv|dataset',x.text_content()+' '+x.get('href',''),re.I)][:30]}
except Exception as e:out['source_audit']['NodDB']={'status':'blocked','error':str(e)[:300]}
(a.out/'V88.json').write_text(json.dumps(out,indent=2,default=str)+'\n');print('V88_RESULT',json.dumps(out,default=str),flush=True)
