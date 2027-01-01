"""Fixed measured anchor carrier: matched baseline, focal-selection contrast,
leave-region-out direction checks. No change to pair selection."""
import pathlib,sys,json,gzip
import numpy as np,pandas as pd
p=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(p/'b_own_db_radiation_v191'))
from paired_excess import model
O=pathlib.Path('private_inputs/v198_owner')
d=pd.read_csv(O/'pairs.csv.gz')
keys=['island_id','genus','block']
z=json.load(gzip.open(O/'replay.json.gz','rt'))
def run(m):
    y='rare'+str(m);t=d.dropna(subset=[y]);cons=t[t.conspecific]
    lookup={(r.island_id,r.genus,r.sa):getattr(r,y) for r in cons.itertuples()}
    q=t[~t.conspecific].copy()
    q['anchor']=q.apply(lambda r:np.mean(a) if (a:=[lookup[k] for k in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if k in lookup]) else np.nan,axis=1)
    q['excess']=q[y]-q.anchor
    cols=['excess','fd','local_backup','autofertility','compat','pool_turnover','log_distance','fragment','outer_gap','climate_heterogeneity','pool_log_visitors','log_degree','shared_study']
    for var in ['autofertility','compat']:
        a=q.dropna(subset=['anchor',var,'local_backup']).groupby(keys)[cols].mean().reset_index()
        wt=1/a.groupby('island_id').island_id.transform('size')
        def norm(c):
            mu=np.average(a[c],weights=wt);sd=np.sqrt(np.average((a[c]-mu)**2,weights=wt));return (a[c]-mu)/sd
        a['fd_backup']=norm('fd')*norm('local_backup');a['fd_assurance']=norm('fd')*norm(var)
        base=['fd','pool_turnover','log_distance','local_backup','fd_backup']
        terms=base+[var,'fd_assurance']
        for label,tt in [('same_sample_baseline',base),('geography',terms+['fragment','climate_heterogeneity']),('outer_isolation',terms+['outer_gap','fragment']),('effort',terms+['log_degree','shared_study']),('no_backup', ['fd','pool_turnover','log_distance',var,'fd_assurance'])]:
            tag=f'anchor_sensitivity_{m}/{var}/{label}'
            r,h=model(a,'excess',tt,['fd','fd_backup','fd_assurance',var]);z['results'][tag]=r
            if h is not None:z['moments'][tag]=h
        k=f'anchor_{m}/{var}'
        res=[]
        for block in sorted(a.block.unique()):
            r,h=model(a[a.block.ne(block)],'excess',terms,['fd_assurance','fd_backup'])
            if r['status']=='fit':res.append(r['coefficients'])
        z.setdefault('leave_block_out',{})[k]={c:dict(n=len(res),beta_min=min((v[c]['beta'] for v in res),default=None),beta_max=max((v[c]['beta'] for v in res),default=None),negative=sum(v[c]['beta']<0 for v in res)) for c in ['fd_assurance','fd_backup']}
for m in (2,3):run(m)
(O/'replay.json.gz').write_bytes(gzip.compress(json.dumps(z,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
print('total fits',len(z['moments']),'leave_block_out',z['leave_block_out'])
