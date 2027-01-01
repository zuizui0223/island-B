"""Compare direct observed focal-identity anchored differences with/without
UK-source island pairs, the frozen v198 pair carrier and far-offshore proxy.
Models at geographic pair x genus units, equally weighted geographic pairs."""
import sys,pathlib,gzip,json
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v191'))
sys.path.insert(0,str(R/'b_own_db_radiation_v189'))
from paired_excess import model
from pool import ident
P=pathlib.Path('private_inputs');O=P/'v199_owner'
K=['island_id','genus','block'];I=['island_id','genus','sa','sb']
def anchor(d,m):
    y='rare'+str(m);w=d.dropna(subset=[y]);c=w[w.conspecific];lookup={(r.island_id,r.genus,r.sa):getattr(r,y) for r in c.itertuples()}
    q=w[~w.conspecific].copy()
    q['anchor']=q.apply(lambda r:np.mean(v) if (v:=[lookup[k] for k in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if k in lookup]) else np.nan,axis=1)
    q['excess']=q[y]-q.anchor
    return q.dropna(subset=['anchor'])
def main():
    d0=pd.read_csv(P/'v198_owner/pairs.csv.gz');d1=pd.read_csv(O/'pairs.csv.gz');d2=pd.read_csv(P/'v199_bee_owner/pairs.csv.gz')
    q=pd.read_csv(O/'new_edges.csv.gz',dtype={'island_id':str});uk=set(q[q.provider.eq(ident('provider','DoPI'))].island_id)
    g=pd.read_csv(P/'corrected_geo.csv',dtype={'island_id':str}).set_index('island_id').distance_to_continent_km.to_dict()
    meta={'dopi_touched_islands':len(uk),'far_offshore_threshold_km':100,'not_geologic_oceanic_classification':True}
    out={};mom={};support={}
    for m in [2,3]:
        a,b,c=[anchor(d,m) for d in [d0,d1,d2]]
        fixed=b.merge(a[I].drop_duplicates(),on=I,validate='one_to_one')
        ex=b[b.island_id.map(lambda s:not bool(set(s.split('|'))&uk))]
        far=b[b.island_id.map(lambda s:min(g.get(k,0) for k in s.split('|'))>=100)]
        for tag,q in [('v198',a),('primary',b),('bee_union',c),('no_DoPI_islands',ex),('far_offshore',far),('frozen_v198_pairs',fixed)]:
            prefix=f'{m}/{tag}';support[prefix]=dict(pairs=len(q),units=len(q[K].drop_duplicates()),island_pairs=q.island_id.nunique(),blocks=q.block.nunique(),genera=q.genus.nunique())
            for var in ['autofertility','compat']:
                base=['fd','pool_turnover','log_distance','local_backup','fd_backup']
                cols=['excess','fd','pool_turnover','log_distance','local_backup',var,'area','outer_gap','nearest_island','fragment','climate_heterogeneity']
                for joint in [False,True]:
                    fields=cols if joint else [c for c in cols if c!=var]
                    a1=q.dropna(subset=['excess','fd','local_backup']+([var] if joint else [])).groupby(K)[fields].mean().reset_index()
                    if len(a1):
                        wt=1/a1.groupby('island_id').island_id.transform('size')
                        def norm(c):
                            mu=np.average(a1[c],weights=wt);sd=np.sqrt(np.average((a1[c]-mu)**2,weights=wt));return (a1[c]-mu)/sd if sd>1e-9 else np.nan
                        a1['fd_backup']=norm('fd')*norm('local_backup')
                        if joint:a1['fd_assurance']=norm('fd')*norm(var)
                    else:a1['fd_backup']=np.nan;a1['fd_assurance']=np.nan
                    for spec,extra in [('base',[]),('geography',['area','outer_gap','nearest_island','fragment','climate_heterogeneity']),('terrain_climate',['fragment','climate_heterogeneity'])]:
                        if not joint and var=='compat':continue
                        tt=base+([var,'fd_assurance'] if joint else [])+extra
                        r,h=model(a1,'excess',tt,['fd','fd_backup','fd_assurance',var])
                        k=prefix+'/'+(var if joint else 'backup')+'/'+spec;out[k]=r
                        if h is not None:mom[k]=h
    o=dict(receipt=meta,support=support,results=out,moments=mom)
    (O/'sensitivity.json.gz').write_bytes(gzip.compress(json.dumps(o,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
    print(meta,support,'fits',len(mom),flush=True)
if __name__=='__main__':main()
