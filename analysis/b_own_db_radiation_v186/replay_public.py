"""Public source re-fetch + independent arithmetic replay; private geo-ledger joins remain local."""
import json,hashlib,urllib.request,pathlib,io
import pandas as pd,numpy as np
from scipy.stats import t
from weighted import loss
D=pathlib.Path(__file__).parent
r=json.loads((D/'results/weighted_support.json').read_text())
l=json.loads((D/'results/local_support.json').read_text())
receipt=json.loads((D/'results/source_receipt.json').read_text())
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'island-B research','Accept':'*/*'}),timeout=90) as f:return f.read()
a=json.loads(get('https://api.figshare.com/v2/articles/16160265'))
f=next(x for x in a['files'] if x['name'].endswith('.csv'));raw=get(f.get('downloadUrl') or f['download_url'])
assert hashlib.sha256(raw).hexdigest()=='e28ebe99e0dfb27b73fbe6638e568bf98fa95b92c920e1d3d981e8eaea27519a'
d=pd.read_csv(io.BytesIO(raw));assert len(d)==r['source_rows']
for c in ['latitude','longitude','effectiveness.average','visit.value']:d[c]=pd.to_numeric(d[c],errors='coerce')
d=d[d['visit.metric'].isin(['number of visits per unit time per unit area','number of flowers visited per unit time per unit area'])&d['effectiveness.average'].ge(0)&d['visit.value'].ge(0)]
assert len(d)==r['usable_rate_rows'];z=[];amb=one=zero=0
for k,w in d.groupby(['studyID','study.year','latitude','longitude','plant.species','effectiveness.metric','visit.metric'],dropna=False):
    if w['pollinator.taxon'].duplicated().any():amb+=1;continue
    w=w[w['visit.value'].gt(0)]
    if len(w)<2:one+=1;continue
    df=pd.DataFrame({'count':1.,'visits':w['visit.value'],'eff':w['visit.value']*w['effectiveness.average'],'guild':w['pollinator.group'].replace({'butterfly/moth':'lepidoptera','butterfly':'lepidoptera','moth':'lepidoptera'})})
    q=loss(df)
    if q is None:zero+=1;continue
    z.append({'study':k[0],**q})
assert [amb,one,zero]==[r[k] for k in ['ambiguous_duplicate_profiles','singleton_or_zero_visit_profiles','zero_total_effectiveness_profiles']]
z=pd.DataFrame(z);a=z.groupby('study').mean();pub=r['summary']['all'];assert (len(z),len(a))==(pub['profiles'],pub['units'])
for k,v in pub['metrics'].items():
    m=a[k].mean();se=a[k].std(ddof=1)/np.sqrt(len(a));ci=[m-t.ppf(.975,len(a)-1)*se,m+t.ppf(.975,len(a)-1)*se]
    assert np.allclose([m,*ci],[v['mean'],*v['ci']],atol=1e-12),k
# Independent edge weights checks, no private/native species identities on runner.
f=receipt['seychelles_files'][0];raw=get(receipt['seychelles_links'][0]);assert hashlib.sha256(raw).hexdigest()==f['sha256']
x=pd.ExcelFile(io.BytesIO(raw));u=pd.read_excel(x,'64 networks_no.visits');v=pd.read_excel(x,'64 networks_visitfreq')
assert (len(u),u['Network ID'].nunique())==(r['seychelles']['source_rows'],r['seychelles']['source_networks'])
assert u.iloc[:,:6].equals(v.iloc[:,:6]);assert (u.iloc[:,6:].gt(0)==v.iloc[:,6:].gt(0)).all().all()
assert sum(a['profiles'] for a in r['seychelles']['by_treatment'].values())==r['seychelles']['matched_profiles']
assert all(b['plant_islands']<=b['matched_rows']<=b['valid_local_experiment_rows'] for a in l.values() for b in a['arms'].values())
print('Public source replay verified:',len(z),'profiles',len(a),'study units;',len(u),'network rows; private-join aggregates checked for consistency (not recreated remotely).')
