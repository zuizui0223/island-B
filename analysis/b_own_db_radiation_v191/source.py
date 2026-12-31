"""Frozen public GloBI taxon-map and explicitly named locality acquisition.
No own-DB inputs. Separate jobs so taxonomy can finish before locality scan.
"""
import argparse,collections,gzip,hashlib,io,json,pathlib,re,sys,tempfile,zipfile
import pandas as pd,requests
HERE=pathlib.Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'b_own_db_radiation_v189'),str(HERE.parent/'b_own_db_radiation_v148')]
from globi_source import DOI,RO,TAX,REQ,reference,provider,guild,val,ident,PIN
from seal import encrypt
from cryptography.hazmat.primitives import serialization
BIN=re.compile(r'^[A-Z][A-Za-z-]+ [a-z][a-z-]+$')
def binom(s):
    a=' '.join(val(s).split()[:2]);return a if BIN.fullmatch(a) and a.split()[1] not in {'sp','spp','cf','aff','indet','unknown'} else ''
def acquire(filename,path):
    j=requests.get('https://zenodo.org/api/records/22691479',timeout=90);j.raise_for_status();j=j.json()
    assert j['doi']==DOI
    f=[x for x in j['files'] if x['key']==filename];assert len(f)==1
    f=f[0];h=hashlib.sha256();md=hashlib.md5();n=0
    with requests.get(f['links']['self'],stream=True,timeout=(30,180),headers={'Accept-Encoding':'identity'}) as r,open(path,'wb') as w:
        r.raise_for_status()
        for b in r.iter_content(2**20):
            if b:w.write(b);h.update(b);md.update(b);n+=len(b)
    assert n==int(f['size']) and ('md5:'+md.hexdigest())==f['checksum'],(n,f['size'])
    if filename=='interactions.tsv.gz':assert h.hexdigest()==PIN
    return dict(filename=filename,archive_bytes=n,sha256=h.hexdigest(),zenodo_checksum=f['checksum'])
def aliases(path):
    """Retain authority-resolved, binomial labels; do not assert synonyms yet."""
    s=set();counts=collections.Counter()
    with gzip.open(path,'rt',encoding='utf-8') as f:
        header=f.readline().rstrip('\r\n').split('\t');print('MAP_HEADER',header,flush=True)
        cols=['providedTaxonName','resolvedTaxonId','resolvedTaxonName']
        ix=[header.index(c) for c in cols]
        for line in f:
            counts['raw_rows']+=1
            r=line.rstrip('\r\n').split('\t')
            if len(r)<=max(ix):continue
            name,id_,resolved=(r[i] for i in ix)
            if not re.match(r'^(GBIF|WFO|COL):',id_,re.I):continue
            a,b=binom(name),binom(resolved)
            if a and b:s.add((a,id_,b))
    d=pd.DataFrame(sorted(s),columns=['provided','authority_id','resolved'])
    counts['unique_candidate_mappings']=len(d)
    counts['nonidentity_mappings']=int(d.provided.ne(d.resolved).sum())
    return d,dict(counts)
def locality(path):
    # Only explicit locality fields; never use taxon distribution or bibliographic title.
    with gzip.open(path,'rt',encoding='utf-8') as f:header=f.readline().rstrip('\r\n').split('\t')
    print('INTERACTION_HEADER',header,flush=True)
    loc=[c for c in header if c.lower() in ('localityname','locality','verbatimlocality','locationname','location')]
    if not loc:raise ValueError('No explicit locality field in interpreted archive')
    counts=collections.Counter();rows=set()
    for frame in pd.read_csv(path,sep='\t',compression='gzip',dtype=str,usecols=list(set(REQ+loc)),chunksize=200000,keep_default_na=False,low_memory=False):
        counts['raw_rows']+=len(frame)
        s=frame[frame.interactionTypeId.isin(RO)];counts['positive_rows']+=len(s)
        # only missing coordinates, so no conflict with actual site assignment
        s=s[s.decimalLatitude.eq('')&s.decimalLongitude.eq('') & s[loc].ne('').any(axis=1)]
        counts['named_no_coordinate_rows']+=len(s)
        for r in s.to_dict('records'):
            v,p,rel=RO[r['interactionTypeId']]
            if val(r[p+'TaxonKingdomName'])!='Plantae' or val(r[v+'TaxonKingdomName'])!='Animalia':continue
            plant=val(r[p+'TaxonSpeciesName']);visitor=val(r[v+'TaxonSpeciesName']);g=val(r[p+'TaxonGenusName'])
            if not g or not plant or not visitor:continue
            ref,prov=reference(r),provider(r)
            if not ref or not prov:continue
            names=set(val(r[c]) for c in loc)-{''}
            if len(names)!=1:continue
            rows.add((next(iter(names)),g,ident('plant',plant),ident('visitor',visitor),guild(r,v),ident('reference',ref),ident('provider',prov),rel))
        if counts['raw_rows']%2000000==0:print('SCAN',counts['raw_rows'],len(rows),flush=True)
    d=pd.DataFrame(sorted(rows),columns=['locality','plant_genus','plant_key','visitor_key','guild','study','provider','relation'])
    counts['distinct_named_positive_claims']=len(d)
    return d,dict(counts)
def main():
    a=argparse.ArgumentParser();a.add_argument('kind',choices=['aliases','locality']);a.add_argument('--out',required=True);a.add_argument('--public-key',required=True);v=a.parse_args()
    out=pathlib.Path(v.out);out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as wd:
        f='taxonMap.tsv.gz' if v.kind=='aliases' else 'interactions.tsv.gz';p=pathlib.Path(wd)/f
        receipt=acquire(f,p);d,c=(aliases if v.kind=='aliases' else locality)(p)
        receipt.update(source_doi=DOI,kind=v.kind,complete_scan=True,counts=c,output_rows=len(d),own_db_read=False)
        buf=io.BytesIO()
        with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:z.writestr(v.kind+'.csv',d.to_csv(index=False))
        b=encrypt(buf.getvalue(),serialization.load_pem_public_key(pathlib.Path(v.public_key).read_bytes()));(out/'source.sealed').write_bytes(b)
        receipt['sealed_sha256']=hashlib.sha256(b).hexdigest()
        (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
if __name__=='__main__':main()
