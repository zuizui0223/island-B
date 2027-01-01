"""Direct source-backed own floral axes on same v199 observed pair carrier."""
import sys,pathlib,gzip,json
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v193'))
from endemic_pairs import floral,dist
from pool import native
from paired_excess import model
P=pathlib.Path('private_inputs');O=P/'v199_owner';K=['island_id','genus','block']
def main():
    n=native(P);F,receipt=floral(P,n);d=pd.read_csv(O/'pairs.csv.gz',low_memory=False)
    d=d[~d.conspecific].copy();out={};mom={};support={}
    base=['fd','pool_turnover','log_distance','pool_log_visitors'];geo=['area','outer_gap','nearest_island','fragment','climate_heterogeneity']
    for tr in ['color','form','symmetry','color_strict','form_strict','symmetry_strict']:
        lk=F[tr];z=d[d.sa.isin(lk)&d.sb.isin(lk)].copy();z['trait']=[dist(lk[a],lk[b]) for a,b in zip(z.sa,z.sb)]
        for mode,w in [('strict',z[z.strict]),('observed',z[z.rare2.notna()])]:
            k=tr+'/'+mode;support[k]=dict(pairs=len(w),different=int(w.trait.gt(0).sum()),units=len(w[K].drop_duplicates()),genera=w.genus.nunique(),blocks=w.block.nunique(),rare2=int(w.rare2.notna().sum()),rare3=int(w.rare3.notna().sum()))
            def fit(label,q,y,t):
                q=q.dropna(subset=[y]+t).groupby(K)[[y]+t].mean().reset_index();r,h=model(q,y,t,['mean','fd','trait'])
                out[k+'/'+label]=r
                if h is not None:mom[k+'/'+label]=h
            if w.trait.nunique()>1:
                fit('fd',w,'trait',['fd']);fit('geography',w,'trait',base+geo)
                for m in [2,3]:
                    q=w.dropna(subset=['rare'+str(m)]).copy();q['niche']=q['rare'+str(m)]-q['poolrare'+str(m)]
                    if q.trait.nunique()>1:fit('niche'+str(m),q,'niche',base+['log_degree','trait'])
    dct=dict(receipt=receipt,support=support,results=out,moments=mom)
    (O/'floral.json.gz').write_bytes(gzip.compress(json.dumps(dct,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0));print(receipt,support,'fits',len(mom),flush=True)
if __name__=='__main__':main()
