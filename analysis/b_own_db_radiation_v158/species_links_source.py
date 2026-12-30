"""Full GloBI SUPPORTS scan including unlocated species-level positive flower links.
No own species lists on CI. No geographic assignment; no claim of absence.
"""
import argparse,collections,gzip,io,json,pathlib,sys,tempfile,zipfile
import pandas as pd
from cryptography.hazmat.primitives import serialization
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v148')]
import globi_source as g
from seal import encrypt
COLS=['plant_genus','plant_key','visitor_key','guild','study','provider','relation','valid_coordinates']
def extract(r):
    v,p,rel=g.RO[r['interactionTypeId']]
    if g.val(r[p+'TaxonKingdomName'])!='Plantae' or g.val(r[v+'TaxonKingdomName'])!='Animalia':return None,'kingdom'
    genus=g.val(r[p+'TaxonGenusName']);plant=g.val(r[p+'TaxonSpeciesName']);visitor=g.val(r[v+'TaxonSpeciesName'])
    # Exact full species fields only; reject genus placeholders / informal names.
    if not genus or not plant or not visitor or len(plant.split())!=2 or len(visitor.split())!=2 or plant.split()[0]!=genus or plant.split()[1].lower() in ('sp.','sp','spp.','spp','indet.','indet'):return None,'unresolved_taxon'
    if visitor.split()[1].lower() in ('sp.','sp','spp.','spp','indet.','indet'):return None,'unresolved_taxon'
    ref,prov=g.reference(r),g.provider(r)
    if not ref or not prov:return None,'missing_bibliography_provider'
    try:
        lat,lon=float(r['decimalLatitude']),float(r['decimalLongitude'])
        valid=(-90<=lat<=90 and -180<=lon<=180 and (lat!=0 or lon!=0))
    except (ValueError,TypeError):valid=False
    return (genus,g.ident('plant',plant),g.ident('visitor',visitor),g.guild(r,v),g.ident('reference',ref),g.ident('provider',prov),rel,valid),'eligible'
def main(a):
    out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
    rows=set();counts=collections.Counter()
    with tempfile.TemporaryDirectory() as td:
        p=pathlib.Path(td)/'interactions.tsv.gz';size=g.acquire(p)
        with gzip.open(p,'rt') as h:header=h.readline().rstrip('\r\n').split('\t')
        assert set(g.REQ)<=set(header)
        for frame in pd.read_csv(p,sep='\t',compression='gzip',dtype=str,usecols=g.REQ,chunksize=200000,keep_default_na=False,low_memory=False):
            counts['raw_rows']+=len(frame)
            d=frame[frame.interactionTypeId.isin(g.RO)];counts['positive_predicate_rows']+=len(d)
            for r in d.to_dict('records'):
                x,why=extract(r);counts[why]+=1
                if x:rows.add(x)
            if counts['raw_rows']%2000000==0:print('SCAN',counts['raw_rows'],len(rows),flush=True)
    assert counts['raw_rows']==g.NROW and len(rows)>0
    d=pd.DataFrame(sorted(rows),columns=COLS)
    # Deduplicate citations/provider by partner independent of coordinates.
    # Keep an explicit flag distinguishing claims with any valid coordinate.
    d=d.groupby(COLS[:-1],as_index=False).valid_coordinates.max()
    receipt={'scope':'positive species-level documentary partner links; no island assignment; distinct study-provider-plant-visitor-guild-relation claims','source_doi':g.DOI,'archive_sha256':g.PIN,'archive_bytes':size,'complete_scan':True,'source_rows':dict(counts),'distinct_cited_claims':len(d),'with_valid_coordinates':int(d.valid_coordinates.sum()),'distinct_plants':int(d.plant_key.nunique()),'distinct_partners':int(d.visitor_key.nunique()),'distinct_studies':int(d.study.nunique()),'by_relation':{str(k):int(v) for k,v in d.relation.value_counts().items()}}
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:z.writestr('species_claims.csv',d.to_csv(index=False))
    sealed=encrypt(buf.getvalue(),serialization.load_pem_public_key(pathlib.Path(a.public_key).read_bytes()))
    (out/'species_claims.sealed').write_bytes(sealed);receipt['sealed_sha256']=g.sha(sealed)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
def selftest():
    r=dict.fromkeys(g.REQ,'');r.update(interactionTypeId=next(iter(g.RO)),sourceTaxonKingdomName='Animalia',targetTaxonKingdomName='Plantae',sourceTaxonSpeciesName='Bombus exemplar',sourceTaxonGenusName='Bombus',targetTaxonSpeciesName='Testus alba',targetTaxonGenusName='Testus',referenceDoi='10.1/test',sourceArchiveURI='https://example.org/archive')
    x,why=extract(r);assert why=='eligible' and x[-1]==False and x[3]=='bombus'
    r['decimalLatitude']='12';r['decimalLongitude']='20';x,_=extract(r);assert x[-1]==True
    r['targetTaxonSpeciesName']='Testus sp.';assert extract(r)[1]=='unresolved_taxon'
    print('PASS nonlocated species records retained; exact binomials, explicit positive relation, cited source required')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out');p.add_argument('--public-key');p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if not a.selftest:main(a)
