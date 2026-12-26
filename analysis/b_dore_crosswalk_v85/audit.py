"""Find a documented Doré site/aggregate ID coordinate crosswalk, no row-number assumption."""
import argparse,hashlib,io,json,re
from pathlib import Path
import pandas as pd,requests
p=argparse.ArgumentParser();p.add_argument('--rmeta',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=True)
def norm(x):return re.sub(r'[^a-z0-9]+','_',str(x).strip().lower()).strip('_')
def clean(s):return s.fillna('').astype(str).str.strip()
def fetch(f):
    q=requests.get(f['links']['self'],timeout=(30,120));q.raise_for_status();b=q.content
    typ,expected=f['checksum'].split(':',1);assert hashlib.new(typ,b).hexdigest()==expected
    return b
def table(b,name):
    if name.lower().endswith(('.xlsx','.xls')):return pd.read_excel(io.BytesIO(b),sheet_name=None,dtype=str)
    for enc in ['utf-8-sig','cp1252']:
        try:
            b.decode(enc)
            break
        except UnicodeDecodeError:continue
    return {'table':pd.read_csv(io.BytesIO(b),sep=None,engine='python',encoding=enc,dtype=str,keep_default_na=False)}
r=requests.get('https://zenodo.org/api/records/4300427',timeout=60);r.raise_for_status();rec=r.json()
f=next(f for f in rec['files'] if f['key']=='network interaction data.txt')
b=fetch(f);assert hashlib.sha256(b).hexdigest()=='2ecc62e8e0faf65ac889f77be7ad4c3f3c21dfd84aa2ef5b13cbc3f71bb734f7'
d=pd.read_csv(io.BytesIO(b),sep='\t',encoding='cp1252',dtype=str,keep_default_na=False);assert len(d)==55276
m=pd.read_csv(a.rmeta,dtype=str,keep_default_na=False)
out={'scope':'ID and coordinate audit only. No inference from rownames, citation names, or similarity; aggregate coordinates cannot be assigned to individual sites.','record':4300427,'files':[dict(name=f['key'],size=f['size'],checksum=f['checksum']) for f in rec['files']],'interaction_keys':{},'rmeta':{'columns':list(m.columns),'rows':len(m)},'tables':[],'explicit_crosswalks':[]}
for k in ['id_network','id_network_aggreg']:
    q=d[clean(d[k]).ne('')]
    out['interaction_keys'][k]={'unique':q[k].nunique(),'sample':q[k].drop_duplicates().head(12).tolist(),'unique_references_per_key_max':int(q.groupby(k).Complete_ref.nunique().max()),'rownames_overlap_diagnostic_only':len(set(clean(q[k]))&set(clean(m['r_rownames'])))}
for f in rec['files']:
    name=f['key']
    if name=='network interaction data.txt' or not name.lower().endswith(('.txt','.csv','.tsv','.xlsx','.xls')) or f['size']>25_000_000:continue
    try:
        b=fetch(f)
        for sheet,t in table(b,name).items():
            cols={norm(c):c for c in t.columns}
            info={'file':name,'sheet':sheet,'rows':len(t),'columns':list(map(str,t.columns)),'sha256':hashlib.sha256(b).hexdigest()};out['tables'].append(info)
            lat=next((cols[k] for k in ['latitude_dec','latitude','lat','latitude_decimal'] if k in cols),None)
            lon=next((cols[k] for k in ['longitude_dec','longitude','lon','long','longitude_decimal'] if k in cols),None)
            if not lat or not lon:continue
            for key in ['id_network','id_network_aggreg']:
                if key not in cols:continue
                z=pd.DataFrame({'key':clean(t[cols[key]]),'lat':pd.to_numeric(t[lat],errors='coerce'),'lon':pd.to_numeric(t[lon],errors='coerce')})
                z=z[z.key.ne('')&z.lat.between(-90,90)&z.lon.between(-180,180)&~(z.lat.eq(0)&z.lon.eq(0))].drop_duplicates()
                conflicts=int(z.loc[z.key.duplicated(False),'key'].nunique());z=z[~z.key.duplicated(False)]
                mm=d.merge(z,left_on=key,right_on='key',how='inner',validate='many_to_one')
                res={'file':name,'sheet':sheet,'key':key,'coordinates_valid_unique':len(z),'conflicting_keys_excluded':conflicts,'matched_interaction_rows':len(mm),'matched_keys':mm[key].nunique(),'europe_keys':mm.loc[mm.lat.between(35,60)&mm.lon.between(-30,45),key].nunique(),'northern_midlatitude_keys':mm.loc[mm.lat.gt(23.5)&mm.lat.le(66.5),key].nunique()}
                out['explicit_crosswalks'].append(res)
    except Exception as e:out['tables'].append({'file':name,'error':str(e)[:300]})
out['status']='explicit_key_candidates_require_author_semantics' if out['explicit_crosswalks'] else 'no_explicit_crosswalk_found'
(a.out/'V85.json').write_text(json.dumps(out,indent=2,default=str)+'\n');print('V85_RESULT',json.dumps(out,default=str),flush=True)
