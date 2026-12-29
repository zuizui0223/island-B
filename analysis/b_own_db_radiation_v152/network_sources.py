"""Independent source-specific positive plant-visitor links. Source only.
No own DB inputs on Actions; encrypted derived site-study-taxon keys.
Network sources and GloBI are never pooled as independent studies.
"""
import argparse,collections,concurrent.futures,hashlib,io,json,pathlib,re,sys,zipfile
import pandas as pd,numpy as np
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v150'),str(ROOT/'b_own_db_radiation_v148')]
from globi_source import ident,guild,sha
from public_biotic_sources import get,csv as read_csv,WOL
from seal import encrypt
BASE='https://raw.githubusercontent.com/joseblanuza/EuPPollNet/v1.3.0/Data/3_Final_data/'
PINS={'Interaction_data.csv.gz':'cde17692dc66946002e19026433d9db429357d28873a369d884941f71131db61','Metadata.csv':'adb396f31e7e7e3257425872b92d56c1051ca05849c6228a39675a71364d4833'}
COLS=['latitude','longitude','plant_genus','plant_key','visitor_key','guild','study','network','provider','relation']
BAD={'cf.','cf','aff.','aff','sp.','sp','spp.','spp','subsp.','subsp','ssp.','ssp','var.','var','forma','f.'}
def binomial(x):
    q=' '.join(str(x).strip().split());t=q.split()
    if len(t)<2 or set(x.lower() for x in t)&BAD or '\ufffd' in q:return None
    if not re.fullmatch(r'[A-Z][a-zA-Z-]+',t[0]) or not re.fullmatch(r'[a-z][a-z-]+',t[1]):return None
    # Exact source species names only (author suffix allowed), not subspecies;
    # no genus-level records promoted to species.
    if len(t)>2 and t[2][0].islower():return None
    return ' '.join(t[:2])
def classify(visitor,order,family,cls=''):
    def tax(x):
        s=str(x).strip()
        return '' if s.casefold() in ('nan','none','unknown','na','n/a','') else s.title()
    r={'vTaxonGenusName':visitor.split()[0],'vTaxonOrderName':tax(order),'vTaxonFamilyName':tax(family),'vTaxonClassName':tax(cls)}
    return guild(r,'v')
def row(lat,lon,plant,visitor,order,family,study,network,provider,cls=''):
    p=binomial(plant);v=binomial(visitor)
    if not p or not v or not str(study).strip() or not str(network).strip():return None
    return (float(lat),float(lon),p.split()[0],ident('plant',p),ident('visitor',v),classify(v,order,family,cls),
            ident('study',provider+'|'+str(study)),ident('network',provider+'|'+str(network)),ident('provider',provider),'flower_visit')
def eu():
    blobs={k:get(BASE+k,8_000_000) for k in PINS}
    assert all(sha(blobs[k])==PINS[k] for k in PINS)
    d=pd.read_csv(io.BytesIO(blobs['Interaction_data.csv.gz']),compression='gzip',encoding='utf-8',encoding_errors='replace',dtype=str,keep_default_na=False)
    m=read_csv(blobs['Metadata.csv']);assert len(d)==623476 and d.Study_id.nunique()==54
    keys=['Study_id','Network_id','Latitude','Longitude','Plant_accepted_name','Pollinator_accepted_name','Pollinator_order','Pollinator_family']
    assert set(keys)<=set(d)
    d=d[keys].copy();d.Latitude=pd.to_numeric(d.Latitude,errors='coerce');d.Longitude=pd.to_numeric(d.Longitude,errors='coerce')
    d=d[d.Latitude.between(-90,90)&d.Longitude.between(-180,180)&d.Study_id.ne('')&d.Network_id.ne('')]
    d=d.drop_duplicates();rows=set()
    for s,n,lat,lon,p,v,o,f in d.itertuples(index=False,name=None):
        z=row(lat,lon,p,v,o,f,s,n,'EuPPollNet'); 
        if z:rows.add(z)
    return rows,{'doi':'10.5281/zenodo.15183272','source_pins':PINS,'source_original_rows':623476,'source_original_studies':54,'source_metadata_rows':len(m),'source_site_species_taxon_rows':len(d),'scope':'Europe only; source study ID is not independently cross-walked to other aggregators'}
def wol():
    raw=get(WOL+'/api/v1/networks.csv');d=read_csv(raw)
    ids=next(k for k in ('network','network_name','id') if k in d)
    kind=next((k for k in ('interaction_type','network_type') if k in d),None)
    assert {'latitude','longitude'}<=set(d)
    d['nid']=d[ids].astype(str);sel=d.nid.str.match(r'^M_PL_\d+$')
    if kind:sel|=d[kind].astype(str).str.contains('pollina',case=False)
    d=d[sel].copy();d.latitude=pd.to_numeric(d.latitude,errors='coerce');d.longitude=pd.to_numeric(d.longitude,errors='coerce')
    d=d[d.latitude.between(-90,90)&d.longitude.between(-180,180)];d=d[~d.nid.duplicated(keep=False)].sort_values('nid')
    def one(t):
        n,lat,lon=t
        if not re.fullmatch(r'[A-Za-z0-9_-]+',n):return [],'invalid_id'
        try:
            e=read_csv(get(WOL+'/api/v1/networks/'+n+'/edges.csv'));s=read_csv(get(WOL+'/api/v1/networks/'+n+'/species.csv'))
            assert {'row_species','column_species','row_role','column_role'}<=set(e)
            key='species' if 'species' in s else 'name';assert key in s
            tax={str(x[key]).strip():(x.get('order',''),x.get('family',''),x.get('class','')) for _,x in s.iterrows()}
            positive=next((k for k in ('weight','value','frequency','interaction_weight') if k in e),None)
            if positive:e=e[pd.to_numeric(e[positive],errors='coerce').gt(0)]
            roles={'plant','plants','plantae','flower','flowers'};out=set()
            for x in e.itertuples(index=False):
                a=str(x.row_species).strip();b=str(x.column_species).strip()
                p=str(x.row_role).lower().strip() in roles;q=str(x.column_role).lower().strip() in roles
                if p==q:continue
                plant,visitor=(a,b) if p else (b,a)
                o,f,c=tax.get(visitor,('','',''))
                z=row(lat,lon,plant,visitor,o,f,n,n,'Web of Life',c)
                if z:out.add(z)
            return out,'positive_resolved_species_links' if out else 'no_resolved_species_links'
        except Exception as e:return [],type(e).__name__
    rows=set();counts=collections.Counter()
    cand=list(d[['nid','latitude','longitude']].itertuples(index=False,name=None))
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as e:
        for z,s in e.map(one,cand[:350]):rows.update(z);counts[s]+=1
    return rows,{'source_catalogue_sha256':sha(raw),'declared_georeferenced_networks':len(cand),'attempted_networks':min(350,len(cand)),'deferred_networks':max(0,len(cand)-350),'source_network_results':dict(counts),'scope':'Global source network IDs are not publication independence; no cross-aggregator independence inferred.'}
def selftest():
    assert binomial('Testus alba L.')=='Testus alba'
    assert binomial('Testus alba subsp. minor') is None and binomial('Testus sp.') is None
    r=row(20,30,'Testus alba','Bombus terrestris','Hymenoptera','Apidae','a','b','c')
    assert r[2]=='Testus' and r[3]==ident('plant','Testus alba') and r[5]=='bombus'
    print('PASS strict species and source identity, eight visitor groups')
def main():
    p=argparse.ArgumentParser();p.add_argument('--source',choices=['eu','wol']);p.add_argument('--out');p.add_argument('--public-key');p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    dest=pathlib.Path(a.out);dest.mkdir(parents=True,exist_ok=True)
    rows,r={'eu':eu,'wol':wol}[a.source]();assert rows
    d=pd.DataFrame(sorted(rows),columns=COLS)
    r.update({'source_family':a.source,'distinct_cited_positive_site_links':len(d),'distinct_network_keys':int(d.network.nunique()),'distinct_study_keys':int(d.study.nunique()),'distinct_plant_keys':int(d.plant_key.nunique()),'distinct_visitor_keys':int(d.visitor_key.nunique()),'guild_counts':{str(k):int(v) for k,v in d.guild.value_counts().items()},'own_db_read':False,'unobserved_links_assigned_zero':False})
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:z.writestr('positive_site_claims.csv',d.to_csv(index=False))
    sealed=encrypt(buf.getvalue(),serialization.load_pem_public_key(pathlib.Path(a.public_key).read_bytes()))
    (dest/'source_summary.sealed').write_bytes(sealed);r['sealed_sha256']=sha(sealed)
    (dest/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False));print(json.dumps(r,allow_nan=False))
if __name__=='__main__':main()
