"""Species-level exact labels in authority-resolved GloBI taxonomy.
No truncation of infraspecific names or authorships. Plant path required.
"""
import argparse,collections,gzip,hashlib,io,json,pathlib,re,tempfile,zipfile
import pandas as pd
from cryptography.hazmat.primitives import serialization
from source import acquire,encrypt,DOI,BIN
def main():
    a=argparse.ArgumentParser();a.add_argument('--out',required=True);a.add_argument('--public-key',required=True);v=a.parse_args()
    out=pathlib.Path(v.out);out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as wd:
        p=pathlib.Path(wd)/'taxonMap.tsv.gz';r=acquire('taxonMap.tsv.gz',p);counts=collections.Counter();rows=set()
        with gzip.open(p,'rt') as f:
            header=f.readline().rstrip('\r\n').split('\t')
            ix=[header.index(c) for c in ['providedTaxonName','resolvedTaxonId','resolvedTaxonName','resolvedTaxonPath']]
            for line in f:
                counts['raw_rows']+=1
                x=line.rstrip('\r\n').split('\t')
                if len(x)<=max(ix):continue
                a,i,b,path=(x[j] for j in ix)
                if not i.startswith('GBIF:') or not re.search(r'(?<![A-Za-z])Plantae(?![A-Za-z])',path):continue
                counts['gbif_plant_rows']+=1
                if not BIN.fullmatch(a) or not BIN.fullmatch(b):continue
                if a.split()[1] in ('sp','spp','cf','aff','indet','unknown') or b.split()[1] in ('sp','spp','cf','aff','indet','unknown'):continue
                rows.add((a,i,b))
        d=pd.DataFrame(sorted(rows),columns=['provided','authority_id','resolved'])
        counts['exact_plant_labels']=len(d);counts['nonidentity']=int(d.provided.ne(d.resolved).sum())
        r.update(kind='strict_alias',source_doi=DOI,complete_scan=True,counts=dict(counts),output_rows=len(d),own_db_read=False)
        buf=io.BytesIO()
        with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:z.writestr('aliases.csv',d.to_csv(index=False))
        b=encrypt(buf.getvalue(),serialization.load_pem_public_key(pathlib.Path(v.public_key).read_bytes()))
        (out/'source.sealed').write_bytes(b);r['sealed_sha256']=hashlib.sha256(b).hexdigest()
        (out/'receipt.json').write_text(json.dumps(r,indent=2));print(r)
if __name__=='__main__':main()
