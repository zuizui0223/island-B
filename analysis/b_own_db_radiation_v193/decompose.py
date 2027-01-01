"""Same matched cross-island genus units; slope on difference is exactly
slope on congeneric absolute minus conspecific absolute. No sample switching.
"""
import argparse,gzip,json,pathlib,sys
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v191'))
from paired_excess import model
def main(p,o):
    out={};mom={};loo={}
    keys=['island_id','genus','block']
    fields=['hellinger','fd','pool_guild_turnover','log_distance','pool_log_visitors','log_degree','shared_study','area','outer_gap','fragment','climate_heterogeneity']
    for m in [2,3]:
        w=pd.read_csv(p/f'private_reference_pairs_{m}.csv.gz')
        a=w[w.different.eq(1)].groupby(keys)[fields].mean().reset_index()
        b=w[w.kind.eq('between_island_same_species')].groupby(keys)[fields].mean().reset_index()
        d=a.merge(b,on=keys,suffixes=('','_same'),validate='one_to_one')
        d['hellinger_excess']=d.hellinger-d.hellinger_same
        for f in ['log_degree','shared_study']:d[f+'_excess']=d[f]-d[f+'_same']
        for spec,terms in [('joint',['fd','pool_guild_turnover']),('adjusted',['fd','pool_guild_turnover','log_distance','pool_log_visitors','log_degree_excess','shared_study_excess']),('geography',['fd','pool_guild_turnover','log_distance','pool_log_visitors','log_degree_excess','shared_study_excess','area','outer_gap','fragment','climate_heterogeneity'])]:
            d0=d.dropna(subset=terms+['hellinger','hellinger_same'])
            for y in ['hellinger','hellinger_same','hellinger_excess']:
                k=f'{m}/{spec}/{y}';a1,b1=model(d0,y,terms,['mean','fd','pool_guild_turnover']);out[k]=a1
                if b1 is not None:mom[k]=b1
                if spec=='adjusted':
                    zz=[]
                    for i,block in enumerate(sorted(d0.block.unique())):
                        a2,b2=model(d0[d0.block.ne(block)],y,terms,['fd','pool_guild_turnover'])
                        tag=f'{k}/leave_block_{i:02d}';out[tag]=a2
                        if b2 is not None:
                            mom[tag]=b2
                            zz.append(a2['coefficients']['fd']['beta'])
                    loo[k]=dict(n=len(zz),positive=sum(b>0 for b in zz),negative=sum(b<0 for b in zz),min=min(zz) if zz else None,max=max(zz) if zz else None)
    o.mkdir(parents=True,exist_ok=True)
    (o/'decomposition.json').write_text(json.dumps({'models':out,'attempted':len(out),'fitted':len(mom),'leave_block_out':loo},indent=2,allow_nan=False,default=lambda x:x.item()))
    (o/'decomposition_moments.gz').write_bytes(gzip.compress(json.dumps(mom,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private-results',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private_results,v.out)
