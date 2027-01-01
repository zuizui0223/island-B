"""Additional geography and nonendemic richness contrast; same v195 carrier."""
import pathlib,sys,json,gzip,argparse
import pandas as pd,numpy as np
from morph import fit,adequate,K,GEO
def main(p,o):
    j=json.load(gzip.open(o/'morph_replay.json.gz','rt'))
    b=pd.read_csv(p/'v194_owner/private_macro.csv.gz',low_memory=False,dtype={'island_id':str});b=b[b.panel.eq('full')].copy()
    assert b.endemic_n.le(b.n_species).all()
    b['nonendemic_log']=np.log1p(b.n_species-b.endemic_n)
    for name in ['itd','joint']:
        m=pd.read_csv(o/f'combined_{name}_context.csv.gz',dtype={'island_id':str})
        d=b.merge(m,on=K,how='left',validate='many_to_one')
        w=d[adequate(d,'moderate')&d.morph_n.ge(3)&d.morph_cov.ge(.5)]
        base=GEO+['pool_log_visitors','pool_coverage','coverage','morph_cov','morph_n','morph_size']
        for f in ['morph','guild_and_morph','joint_backup','wide_backup']:
            x=['morph_fd'] if f=='morph' else ['pool_fd','morph_fd']
            c=base.copy()
            if f.endswith('backup'):
                c+=['local_backup'];x+=['morph_backup' if f=='joint_backup' else 'morph_backup1']
            y=['endemic_log','native_log','nonendemic_log']
            r,m=fit(w,y,c+x,None,x)
            key=f'combined/{name}/moderate/full/0.5/extended_{f}'
            j['results'][key]=r
            if m is not None:j['moments'][key]=m
            print(key,r['status'],r.get('support'),{f:{y:round(v['beta'],3) for y,v in q.items()} for f,q in r.get('coefficients',{}).items()},flush=True)
    with gzip.open(o/'morph_replay.json.gz','wt') as f:json.dump(j,f,allow_nan=False,separators=(',',':'))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
