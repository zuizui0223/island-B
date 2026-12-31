"""Source-only full scan of the frozen GloBI SUPPORTS archive. No own DB on CI."""
import argparse,collections,gzip,hashlib,io,json,math,pathlib,re,sys,tempfile,zipfile
import pandas as pd
import requests
from cryptography.hazmat.primitives import serialization
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v148'))
from seal import encrypt
DOI='10.5281/zenodo.22691479'
PIN='021a206a1459bcca7e251c73f5bd180fc3ac342a09c499855fe42e21fc09edcf'

RO={f'http://purl.obolibrary.org/obo/RO_{k}':v for k,v in {
'0002455':('source','target','pollination'),'0002456':('target','source','pollination'),
'0002622':('source','target','flower_visit'),'0002623':('target','source','flower_visit')}.items()}
BEE={'Andrenidae','Apidae','Colletidae','Halictidae','Megachilidae','Melittidae','Stenotritidae'}
TAX=('TaxonGenusName','TaxonSpeciesName','TaxonFamilyName','TaxonOrderName','TaxonClassName','TaxonKingdomName')
REQ=[p+k for p in ('source','target') for k in TAX]+['interactionTypeId','referenceDoi','referenceCitation','referenceUrl','sourceDOI','sourceArchiveURI','sourceNamespace','sourceCitation','decimalLatitude','decimalLongitude']
def sha(b):return hashlib.sha256(b).hexdigest()
def val(x):return ' '.join(str(x or '').strip().split())
def ident(prefix,x):return sha((prefix+':'+x).encode())
def reference(r):
    d=val(r['referenceDoi']).lower()
    if d:return 'doi:'+re.sub(r'^(?:https?://doi\.org/|doi:\s*)','',d)
    c=val(r['referenceCitation']).lower()
    if c:return 'citation:'+c
    u=val(r['referenceUrl'])
    return 'url:'+u if u else ''
def provider(r):
    a=val(r['sourceArchiveURI']);d=val(r['sourceDOI']).lower()
    n=val(r['sourceNamespace']);c=val(r['sourceCitation'])
    return 'archive:'+a if a else 'doi:'+d if d else 'namespace_citation:'+n+'|'+c if n and c else ''
def guild(r,p):
    g,f,o,c=(val(r[p+'Taxon'+k+'Name']) for k in ('Genus','Family','Order','Class'))
    if g=='Bombus':return 'bombus'
    if f in BEE:return 'non_bombus_bees'
    if o=='Lepidoptera':return 'lepidoptera'
    if c=='Aves':return 'flower_visiting_birds'
    if o=='Diptera':return 'diptera'
    if o=='Coleoptera':return 'beetle'
    if o=='Hymenoptera' and f:return 'nonbee_hymenoptera'
    if c=='Mammalia':return 'mammal'
    return 'unresolved'
def record(r):
    v,p,rel=RO[r['interactionTypeId']]
    if val(r[p+'TaxonKingdomName'])!='Plantae' or val(r[v+'TaxonKingdomName'])!='Animalia':return None,'kingdom'
    g=val(r[p+'TaxonGenusName']);plant=val(r[p+'TaxonSpeciesName']);visitor=val(r[v+'TaxonSpeciesName'])
    if not g or not plant or not visitor:return None,'unresolved_taxon'
    try:lat,lon=float(r['decimalLatitude']),float(r['decimalLongitude'])
    except (ValueError,TypeError):return None,'ungrounded'
    if not(-90<=lat<=90 and -180<=lon<=180) or (lat==0 and lon==0):return None,'ungrounded'
    ref,prov=reference(r),provider(r)
    if not ref or not prov:return None,'missing_bibliography_provider'
    return (lat,lon,g,ident('plant',plant),ident('visitor',visitor),guild(r,v),ident('reference',ref),ident('provider',prov),rel),'eligible'
COLS=['latitude','longitude','plant_genus','plant_key','visitor_key','guild','study','provider','relation']
def acquire(path):
    # DOI metadata resolves the immutable original single archive; exact digest
    # and full row count below prevent silent changes or substitute data.
    with requests.get('https://zenodo.org/api/records/22691479',timeout=90) as r:
        r.raise_for_status();j=r.json()
    assert j['doi']==DOI
    f=[x for x in j['files'] if x['key']=='interactions.tsv.gz']
    if len(f)!=1:raise ValueError('pinned SUPPORTS archive filename missing or ambiguous')
    f=f[0];h=hashlib.sha256();n=0
    with requests.get(f['links']['self'],stream=True,timeout=(30,180),headers={'Accept-Encoding':'identity'}) as r,open(path,'wb') as w:
        r.raise_for_status()
        for block in r.iter_content(2**20):
            if block:w.write(block);h.update(block);n+=len(block)
            if n>int(f['size']):raise ValueError('archive length overflow')
    assert n==int(f['size']) and h.hexdigest()==PIN,(n,h.hexdigest())
    return n
def process(path,out,pub):
    with gzip.open(path,'rt',encoding='utf-8') as f:header=f.readline().rstrip('\r\n').split('\t')
    assert set(REQ)<=set(header),sorted(set(REQ)-set(header))
    counts=collections.Counter();rows=set()
    for frame in pd.read_csv(path,sep='\t',compression='gzip',dtype=str,usecols=REQ,chunksize=200000,keep_default_na=False,low_memory=False):
        counts['raw_rows']+=len(frame)
        sub=frame[frame.interactionTypeId.isin(RO)];counts['four_positive_flower_predicate_rows']+=len(sub)
        # Reject non-georeferenced rows before Python iteration.
        sub=sub[sub.decimalLatitude.ne('')&sub.decimalLongitude.ne('')]
        counts['positive_predicates_with_coordinate_strings']+=len(sub)
        for r in sub.to_dict('records'):
            z,why=record(r);counts[why]+=1
            if z:rows.add(z)
        if counts['raw_rows']%2000000==0:print('SOURCE_SCAN_ROWS',counts['raw_rows'],'derived',len(rows),flush=True)
    assert counts['raw_rows']>0 and len(rows)>0  # immutable source digest + EOF, counts observed not pre-assumed
    d=pd.DataFrame(sorted(rows),columns=COLS)
    tally={'source_doi':DOI,'archive_sha256':PIN,'complete_scan':True,'source_rows':dict(counts),
           'distinct_cited_positive_site_link_claims':len(d),'distinct_source_studies':int(d.study.nunique()),
           'distinct_providers':int(d.provider.nunique()),'distinct_plant_genera':int(d.plant_genus.nunique()),
           'by_relation':{str(k):int(v) for k,v in d.relation.value_counts().items()},
           'guild_counts':{str(k):int(v) for k,v in d.guild.value_counts().items()},
           'coordinate_uncertainty_column_present':any('uncertainty' in z.lower() for z in header),
           'site_precision_verified':False,'own_db_read':False,'unobserved_links_assigned_zero':False}
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        z.writestr('globi_positive_site_claims.csv',d.to_csv(index=False))
    sealed=encrypt(buf.getvalue(),serialization.load_pem_public_key(pathlib.Path(pub).read_bytes()))
    (out/'source_summary.sealed').write_bytes(sealed);tally['sealed_sha256']=sha(sealed)
    return tally
def selftest():
    r=dict.fromkeys(REQ,'')
    r.update(interactionTypeId=next(iter(RO)),sourceTaxonKingdomName='Animalia',targetTaxonKingdomName='Plantae',
             sourceTaxonSpeciesName='Bombus exemplar',sourceTaxonGenusName='Bombus',targetTaxonSpeciesName='Testus alba',
             targetTaxonGenusName='Testus',decimalLatitude='20.2',decimalLongitude='-154.2',referenceDoi='https://doi.org/10.1/test',sourceArchiveURI='https://example.org/archive')
    v,s=record(r);assert s=='eligible' and v[2]=='Testus' and v[5]=='bombus' and v[-1]=='pollination'
    r['interactionTypeId']='http://purl.obolibrary.org/obo/RO_0002623'
    r['sourceTaxonKingdomName']='Plantae';r['targetTaxonKingdomName']='Animalia';r['sourceTaxonSpeciesName']='Testus alba';r['sourceTaxonGenusName']='Testus';r['targetTaxonSpeciesName']='Bombus exemplar';r['targetTaxonGenusName']='Bombus'
    v,s=record(r);assert s=='eligible' and v[5]=='bombus' and v[-1]=='flower_visit'
    r['referenceDoi']='';assert record(r)[1]=='missing_bibliography_provider'
    print('PASS GloBI direct/inverse flower relation, taxonomic guild and independent study gates')
def main():
    p=argparse.ArgumentParser();p.add_argument('--out');p.add_argument('--public-key');p.add_argument('--selftest',action='store_true');a=p.parse_args()
    selftest()
    if a.selftest:return
    out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as wd:
        path=pathlib.Path(wd)/'interactions.tsv.gz';size=acquire(path);r=process(path,out,a.public_key);r['archive_bytes']=size
    (out/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False));print(json.dumps(r,allow_nan=False),flush=True)
if __name__=='__main__':main()

