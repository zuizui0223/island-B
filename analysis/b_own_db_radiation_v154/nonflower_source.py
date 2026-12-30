"""Frozen GloBI scan: explicit nonflower plant-partner predicates only.
Source claims, not measures of realized interaction strength or absence.
"""
import argparse,collections,csv,gzip,hashlib,json,pathlib,sqlite3,sys,tempfile,zipfile
import pandas as pd
from cryptography.hazmat.primitives import serialization
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v151'))
from globi_source import DOI,PIN,NROW,REQ,val,ident,reference,provider,acquire,encrypt
# GloBI interactionTypeName controlled labels, direct and inverse; preserve
# actual ontology IDs in receipt. Never promote generic host/interaction/
# symbiont labels to pathogenicity, mutualism or dispersal.
MAP={}
for a,b,rel in [('eats','eatenBy','plant_consumption'),('pathogenOf','hasPathogen','pathogen'),('parasiteOf','hasParasite','parasite'),('dispersalVectorOf','hasDispersalVector','explicit_dispersal')]:
    MAP[a]=('source','target',rel);MAP[b]=('target','source',rel)
COLS=['latitude','longitude','plant_genus','plant_key','partner_key','partner_kingdom','partner_order','partner_class','study','provider','relation']
def record(r):
    p,t,rel=MAP[r['interactionTypeName']]
    pk=val(r[t+'TaxonKingdomName']);ak=val(r[p+'TaxonKingdomName'])
    if pk!='Plantae' or ak not in ('Animalia','Fungi','Bacteria','Chromista','Protozoa','Archaea'):return None,'kingdom'
    if rel in ('plant_consumption','explicit_dispersal') and ak!='Animalia':return None,'kingdom'
    g,plant,partner=val(r[t+'TaxonGenusName']),val(r[t+'TaxonSpeciesName']),val(r[p+'TaxonSpeciesName'])
    if not(g and plant and partner):return None,'unresolved_taxon'
    try:lat,lon=float(r['decimalLatitude']),float(r['decimalLongitude'])
    except (ValueError,TypeError):return None,'ungrounded'
    if not(-90<=lat<=90 and -180<=lon<=180) or (lat==0 and lon==0):return None,'ungrounded'
    ref,prov=reference(r),provider(r)
    if not ref or not prov:return None,'missing_bibliography_provider'
    return (lat,lon,g,ident('plant',plant),ident('partner:'+ak,partner),ak,val(r[p+'TaxonOrderName']),val(r[p+'TaxonClassName']),ident('reference',ref),ident('provider',prov),rel),'eligible'
def process(path,wd,out,pub):
    with gzip.open(path,'rt',encoding='utf8') as f:header=f.readline().rstrip('\r\n').split('\t')
    req=REQ+['interactionTypeName'];assert set(req)<=set(header),sorted(set(req)-set(header))
    db=sqlite3.connect(wd/'claims.sqlite')
    db.execute('CREATE TABLE claims ('+','.join(x+(' REAL' if x in COLS[:2] else ' TEXT')+' NOT NULL' for x in COLS)+',PRIMARY KEY('+','.join(COLS)+')) WITHOUT ROWID')
    counts=collections.Counter();types=collections.Counter();reasons=collections.Counter()
    for frame in pd.read_csv(path,sep='\t',compression='gzip',dtype=str,usecols=req,chunksize=200000,keep_default_na=False,low_memory=False):
        counts['raw_rows']+=len(frame)
        sub=frame[frame.interactionTypeName.isin(MAP)]
        counts['explicit_predicate_rows']+=len(sub)
        for k,v in sub.groupby(['interactionTypeName','interactionTypeId']).size().items():types[k]+=int(v)
        sub=sub[sub.decimalLatitude.ne('')&sub.decimalLongitude.ne('') & ((sub.sourceTaxonKingdomName.eq('Plantae')) | (sub.targetTaxonKingdomName.eq('Plantae')))]
        counts['coordinate_strings_and_plant']+=len(sub);rows=[]
        for r in sub.to_dict('records'):
            z,why=record(r);reasons[(MAP[r['interactionTypeName']][2],why)]+=1
            if z:rows.append(z)
        db.executemany('INSERT OR IGNORE INTO claims VALUES ('+','.join('?' for _ in COLS)+')',rows);db.commit()
        if counts['raw_rows']%2000000==0:print('SOURCE_SCAN_ROWS',counts['raw_rows'],flush=True)
    assert counts['raw_rows']==NROW
    n=db.execute('SELECT COUNT(*) FROM claims').fetchone()[0];assert n>0
    with zipfile.ZipFile(wd/'claims.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        with z.open('nonflower_positive_site_claims.csv','w') as raw:
            import io
            with io.TextIOWrapper(raw,encoding='utf8',newline='') as f:
                w=csv.writer(f);w.writerow(COLS);w.writerows(db.execute('SELECT * FROM claims'))
    sealed=encrypt((wd/'claims.zip').read_bytes(),serialization.load_pem_public_key(pathlib.Path(pub).read_bytes()))
    (out/'source_summary.sealed').write_bytes(sealed)
    return {'source_doi':DOI,'archive_sha256':PIN,'complete_scan':True,'source_rows':dict(counts),'observed_predicate_id_pairs':[{'label':a,'id':b,'rows':n} for (a,b),n in sorted(types.items())],
       'eligibility_by_relation':[{'relation':a,'reason':b,'rows':n} for (a,b),n in sorted(reasons.items())],
       'distinct_cited_positive_site_link_claims':n,'by_relation':[dict(zip(('relation','claims','providers','references','plant_species','partner_species'),x)) for x in db.execute('SELECT relation,COUNT(*),COUNT(DISTINCT provider),COUNT(DISTINCT study),COUNT(DISTINCT plant_key),COUNT(DISTINCT partner_key) FROM claims GROUP BY relation')],
       'coordinate_uncertainty_column_present':any('uncertainty' in x.lower() for x in header),'site_precision_verified':False,'own_db_read':False,'unobserved_links_assigned_zero':False,'sealed_sha256':hashlib.sha256(sealed).hexdigest()}
def selftest():
    r=dict.fromkeys(REQ,'');r.update(interactionTypeName='eats',sourceTaxonKingdomName='Animalia',targetTaxonKingdomName='Plantae',sourceTaxonSpeciesName='Test insect',targetTaxonGenusName='Testus',targetTaxonSpeciesName='Testus alba',decimalLatitude='20',decimalLongitude='-154',referenceDoi='10.1/test',sourceArchiveURI='https://example.org/archive')
    a,s=record(r);assert s=='eligible' and a[-1]=='plant_consumption'
    rev=r.copy()
    for k in REQ:
        if k.startswith('sourceTaxon'):rev[k]=r[k.replace('sourceTaxon','targetTaxon')]
        elif k.startswith('targetTaxon'):rev[k]=r[k.replace('targetTaxon','sourceTaxon')]
    rev['interactionTypeName']='eatenBy';assert record(rev)[0]==a
    r['sourceTaxonKingdomName']='Fungi';assert record(r)[1]=='kingdom';r['interactionTypeName']='pathogenOf';assert record(r)[0][-1]=='pathogen'
    assert 'symbiontOf' not in MAP and 'interactsWith' not in MAP and 'hasHost' not in MAP
    print('PASS direct/inverse explicit nonflower predicates, kingdom filtering and no generic association promotion')
def main():
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true');p.add_argument('--out');p.add_argument('--public-key');a=p.parse_args();selftest()
    if a.selftest:return
    out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as w:
        wd=pathlib.Path(w);path=wd/'interactions.tsv.gz';size=acquire(path);r=process(path,wd,out,a.public_key);r['archive_bytes']=size
    (out/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False));print(json.dumps(r,allow_nan=False),flush=True)
if __name__=='__main__':main()
