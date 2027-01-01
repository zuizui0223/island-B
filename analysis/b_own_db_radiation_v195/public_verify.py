"""Download exact public source versions, validate bytes and reproduce input counts.
No owner data accessed; not independent replication of fitted biology."""
import pathlib,tempfile,hashlib,json,gzip,requests
import pandas as pd
from morph import source_traits
from radiation import parse
sources=[
 ('Bree2026',19183629,'all_radiations_data.csv','4db748987554a69715e0f86f3aff33b2'),
 ('Bree2026',19183629,'Supplementary_Online_Data.pdf','76b091fd11cf0ed2ee242427c0c5e49f'),
 ('bee_morphology_primary',13366989,'Sup Table 4 Morphological Dataset Revised.csv','269dd1691695068817b218e395807c9d'),
 ('Safeguard_european_pollinators',8300431,'bee_trait_20240922.csv','ebff50f16f841882cca330fbb4aa4588')]
p=pathlib.Path(__file__).parent/'results'
a=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('morph*.gzpart')))))
with tempfile.TemporaryDirectory() as t:
    p=pathlib.Path(t)
    for folder,record,name,md5 in sources:
        dst=p/folder/name;dst.parent.mkdir(exist_ok=True)
        url=f'https://zenodo.org/api/records/{record}/files/{name}/content'
        r=requests.get(url,timeout=(30,180));r.raise_for_status()
        assert hashlib.md5(r.content).hexdigest()==md5
        dst.write_bytes(r.content);print('verified',record,name,len(r.content),flush=True)
    _,rec=source_traits(p)
    for k,v in rec.items():assert a['receipt'][k]==v
    d=pd.read_csv(p/'Bree2026/all_radiations_data.csv',sep=';')
    d=d[d.Classification.eq('Plants')&d.Radiation.ne('Adenophorus')]
    m=parse(p/'Bree2026/Supplementary_Online_Data.pdf')
    z=d.merge(m.groupby(['Radiation','Islands']).size().rename('count').reset_index(),on=['Radiation','Islands'],how='left')
    assert len(z)==234 and z['count'].eq(z.SpIsland).all()
    print('PASS source trait counts and all 234 independent radiation cells')
