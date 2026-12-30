"""Independent global-source-only portfolio and faster exact per-plant indexing.
No site records are introduced as new geographic observations."""
import argparse,pathlib,json
import numpy as np,pandas as pd
from context import a,K,FD,FD_E,guild_union,fd_one,coverage
def context_fast(raw,native,keys):
    e=guild_union(raw,False);claims=raw[['plant_genus','plant_key','study']].drop_duplicates()
    # Index positions by exact plant key once; avoid repeatedly scanning global tables.
    ei=e.groupby('plant_key',sort=False).indices;ci=claims.groupby('plant_key',sort=False).indices
    groups={i:t for i,t in native.groupby('island_id',sort=False)}
    acc=[];edges=islands=maxe=0
    for j,(i,kk) in enumerate(keys.groupby('island_id',sort=False)):
        pl=groups[i][['plant_key','genus']].rename(columns={'genus':'plant_genus'})
        def get(d,ix):
            pp=[ix[k] for k in pl.plant_key if k in ix]
            return pl.merge(d.iloc[np.concatenate(pp)] if pp else d.iloc[:0],on=['plant_key','plant_genus'],validate='one_to_many')
        ed=get(e,ei);cr=get(claims,ci);edges+=len(ed);islands+=int(len(ed)>0);maxe=max(maxe,len(ed))
        z=fd_one(ed,cr,kk)
        if z is not None:acc.append(z)
        if j%50==0:print('SCAN',j,edges,flush=True)
    res=pd.concat(acc,ignore_index=True) if acc else pd.DataFrame(columns=K+[FD]+FD_E)
    return res,{'distinct_edges':edges,'islands_with_edges':islands,'max_edges_per_island':maxe,**coverage(keys,res)}
def main(p):
    s=p/'v161_sources';c=p/'v161_carrier';dest=p/'v166_globalonly';dest.mkdir(exist_ok=True)
    n=a.net.read(c/'native.csv.gz');k=a.net.read(c/'known.csv.gz')[K].drop_duplicates().reset_index(drop=True)
    cols=['plant_genus','plant_key','visitor_key','guild','study','provider']
    raw=pd.concat([a.net.read(s/f)[cols] for f in ['globi_global.csv.gz','noori_global.csv.gz','fontaine_positive.csv.gz']],ignore_index=True).drop_duplicates()
    z,rec=context_fast(raw,n,k);z.to_csv(dest/'projected_FD.csv.gz',index=False)
    (dest/'receipt.json').write_text(json.dumps(rec));print(rec,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);main(pathlib.Path(p.parse_args().private))
