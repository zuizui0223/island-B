"""Aggregate public replay only: no coordinates or species/island identities."""
import pathlib,json,gzip
import numpy as np
P=pathlib.Path(__file__).parent/'results'
bundle={}
for tag,fn,pat in [('refresh','models.json','moments.gz.part*'),('matched','matched_refresh.json','matched_moments.gz.part*'),('niche','observed_niche.json','niche_moments.gz.part*')]:
    r=json.loads((P/fn).read_text());m=json.loads(gzip.decompress(b''.join(x.read_bytes() for x in sorted(P.glob(pat)))))
    a={}
    for key,M in m.items():
        xx=np.array(M['xx']);iv=np.linalg.inv(xx);v={}
        for f in M['focus']:
            if f not in M['terms']:continue
            j=M['terms'].index(f)
            v[f]={s:[float(iv[j]@np.array(H)@iv[:,j]) for H in mats] for s,mats in M['meat'].items()}
        a[key]={'xx':M['xx'],'xy':M['xy'],'terms':M['terms'],'outcomes':M['outcomes'],'clusters':M['clusters'],'contracted_meat':v}
    bundle[tag]={'result':r,'moments':a}
b=gzip.compress(json.dumps(bundle,separators=(',',':'),allow_nan=False).encode(),mtime=0)
for f in P.glob('replay.gz.part*'):f.unlink()
for i in range(0,len(b),45000):(P/f'replay.gz.part{i//45000:02d}').write_bytes(b[i:i+45000])
print('compact public replay bytes',len(b))
