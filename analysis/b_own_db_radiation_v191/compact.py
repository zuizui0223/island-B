"""Aggregate replay only: no per-island or species observations."""
import argparse,pathlib,json,gzip,numpy as np
def main(p,o):
    bundle={}
    for tag,fn,mf in [('macro','macro_refresh.json','macro_moments.gz'),('pairs','pair_macro.json','pair_moments.gz'),('paired_excess','paired_excess.json','paired_moments.gz')]:
        r=json.loads((p/fn).read_text());m=json.loads(gzip.decompress((p/mf).read_bytes()))
        a={}
        for key,M in m.items():
            xx=np.array(M['xx']);iv=np.linalg.inv(xx);v={}
            if tag=='paired_excess':
                for f in r['models'][key]['coefficients']:
                    j=M['terms'].index(f);v[f]={s:[float(iv[j]@np.array(H)@iv[:,j])] for s,H in M['meat'].items()}
                a[key]={'xx':M['xx'],'xy':[[x] for x in M['xy']],'terms':M['terms'],'outcomes':['contrast'],'clusters':M['clusters'],'contracted_meat':v}
            else:
                for f in M['focus']:
                    if f not in M['terms']:continue
                    j=M['terms'].index(f);v[f]={s:[float(iv[j]@np.array(H)@iv[:,j]) for H in mats] for s,mats in M['meat'].items()}
                a[key]={'xx':M['xx'],'xy':M['xy'],'terms':M['terms'],'outcomes':M['outcomes'],'clusters':M['clusters'],'contracted_meat':v}
        bundle[tag]={'result':r,'moments':a}
    o.mkdir(exist_ok=True,parents=True)
    b=gzip.compress(json.dumps(bundle,separators=(',',':'),allow_nan=False).encode(),mtime=0)
    for f in o.glob('replay.gz.part*'):f.unlink()
    for i in range(0,len(b),45000):(o/f'replay.gz.part{i//45000:02d}').write_bytes(b[i:i+45000])
    print('compact public aggregate bytes',len(b),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private-results',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);v=p.parse_args();main(v.private_results,v.out)
