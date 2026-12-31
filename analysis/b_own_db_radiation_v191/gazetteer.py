"""GeoNames global island gazetteer. Preserve only source name-point claims.
Ambiguous names shared with other global places are flagged, not assigned.
GeoNames CC BY 4.0, https://www.geonames.org/.
"""
import argparse,collections,hashlib,json,pathlib,tempfile,unicodedata,zipfile
import pandas as pd,requests
URL='https://download.geonames.org/export/dump/allCountries.zip'
def norm(x):return ' '.join(unicodedata.normalize('NFC',x).casefold().split())
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);v=p.parse_args();out=pathlib.Path(v.out);out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        f=pathlib.Path(td)/'allCountries.zip';h=hashlib.sha256();n=0
        with requests.get(URL,stream=True,timeout=(30,180)) as r,open(f,'wb') as w:
            r.raise_for_status()
            for chunk in r.iter_content(2**20):
                if chunk:w.write(chunk);h.update(chunk);n+=len(chunk)
        rows=[];c=collections.Counter()
        with zipfile.ZipFile(f) as z:
            fn='allCountries.txt';assert fn in z.namelist()
            for line in z.open(fn):
                x=line.decode('utf-8').rstrip('\n\r').split('\t');c['raw_rows']+=1
                if len(x)!=19:raise ValueError('unexpected column count')
                if x[6]!='T' or x[7]!='ISL':continue
                c['islands']+=1
                for name in set([x[1],x[2]]+x[3].split(',')):
                    name=norm(name)
                    if name and len(name)>=4:rows.append((x[0],name,x[4],x[5],x[8],x[18]))
            d=pd.DataFrame(rows,columns=['geoname_id','name','latitude','longitude','country','modified']).drop_duplicates()
            candidates=set(d.name);amb=set()
            for line in z.open(fn):
                x=line.decode('utf-8').rstrip('\n\r').split('\t')
                if x[6]=='T' and x[7]=='ISL':continue
                for name in set([norm(x[1]),norm(x[2])]+[norm(a) for a in x[3].split(',') if a]):
                    if name in candidates:amb.add(name)
        d['nonisland_homonym']=d.name.isin(amb)
        d['island_homonym']=d.groupby('name').geoname_id.transform('nunique').gt(1)
        d.to_csv(out/'island_names.csv.gz',index=False)
        rec=dict(source=URL,archive_sha256=h.hexdigest(),archive_bytes=n,counts=dict(c),candidate_rows=len(d),ambiguous_nonisland_names=len(amb),unique_exact_name_rows=int((~d.nonisland_homonym&~d.island_homonym).sum()),complete_scan=True,license='CC BY 4.0 GeoNames')
        (out/'receipt.json').write_text(json.dumps(rec,indent=2));print(rec)
if __name__=='__main__':main()
