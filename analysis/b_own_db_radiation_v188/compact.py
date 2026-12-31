"""Compact public aggregate replay records; no island, genus or species identities."""
import pathlib,json,gzip
import numpy as np
P=pathlib.Path(__file__).parent/'results'
r=json.loads((P/'models.json').read_text())
m=json.loads(gzip.decompress(b''.join(x.read_bytes() for x in sorted(P.glob('moments.gz.part*')))))
a={}
for key,M in m.items():
 xx=np.array(M['xx']);iv=np.linalg.inv(xx)
 # Store contracted cluster meat only for reported terms, exact scalar
 # variance components. All full crossproducts stay in private checkpoint.
 v={}
 for f in M['focus']:
  if f not in M['terms']:continue
  j=M['terms'].index(f)
  v[f]={s:[float(iv[j]@np.array(H)@iv[:,j]) for H in mats] for s,mats in M['meat'].items()}
 a[key]={'xx':M['xx'],'xy':M['xy'],'terms':M['terms'],'outcomes':M['outcomes'],'clusters':M['clusters'],'contracted_meat':v}
b=gzip.compress(json.dumps({'result':r,'moments':a},separators=(',',':'),allow_nan=False).encode(),mtime=0)
for f in P.glob('replay.gz.part*'):f.unlink()
for i in range(0,len(b),45000):(P/f'replay.gz.part{i//45000:02d}').write_bytes(b[i:i+45000])
print('compact replay bytes',len(b))

