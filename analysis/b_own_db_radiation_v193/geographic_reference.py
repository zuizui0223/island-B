"""Secondary observational benchmark: on the same island pair and genus,
compare congeneric and conspecific visitor turnover to separate geography from
change in plant identity. Disjoint comparisons are separate, not evidence of
speciation. No inference from absent records. Same v191 spatial-block protocol.
"""
import argparse, pathlib, sys, gzip, json, functools
import pandas as pd, numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
for v in [188,189,190,191]:sys.path.insert(0,str(ROOT/f'b_own_db_radiation_v{v}'))
from pool import native,load_network
from pair_macro import build
from observed_niche import metrics
from paired_excess import model

def main(p,extra,o):
    o.mkdir(parents=True,exist_ok=True)
    n=native(p); l,oldreg,_=load_network(p,n,True)
    for f in [p/'v191_owner/alias_new.csv.gz',p/'v192_owner/locality_new.csv.gz',extra]:
        q=pd.read_csv(f,keep_default_na=False,dtype={'island_id':str})
        l=pd.concat([l,q[l.columns]],ignore_index=True)
    known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(oldreg.items()),columns=['visitor_key','guild'])]).drop_duplicates()
    known=known[~known.guild.isin(['unresolved',''])]
    known=known[~known.visitor_key.duplicated(keep=False)]
    reg=known.set_index('visitor_key').guild.to_dict()
    pools={i:q[['genus','visitor_key']].drop_duplicates().assign(guild=lambda z:z.visitor_key.map(reg)).dropna(subset=['guild']) for i,q in l.groupby('island_id')}
    @functools.lru_cache(maxsize=None)
    def prof(i,g):
        q=pools[i];q=q[q.genus.ne(g)][['visitor_key','guild']].drop_duplicates()
        return set(q.visitor_key),q.guild.value_counts().to_dict(),set()
    result={};mom={};support={}
    for minv in [2,3]:
        w,_,r=build(p,n,l,reg,minv)
        w=w[w.kind.str.startswith('between')].copy()
        w['fd']=1-w.pool_simp
        # Each nonfocal guild distribution is independent of the focal genus.
        q=w[['island_id','genus']].drop_duplicates().copy()
        val=[]
        for pair,g in q.itertuples(index=False,name=None):
            a,b=pair.split('|');val.append(metrics(prof(a,g),prof(b,g))[1])
        q['pool_guild_turnover']=val
        w=w.merge(q,on=['island_id','genus'],validate='many_to_one')
        support[str(minv)]=r
        w.to_csv(o/f'private_reference_pairs_{minv}.csv.gz',index=False)
        keys=['island_id','genus','block']
        fields=['hellinger','jaccard','fd','pool_guild_turnover','log_distance','pool_log_visitors','pool_coverage','log_degree','log_studies','shared_study','classified']
        ref=w[w.kind.eq('between_island_same_species')].groupby(keys)[fields].mean().reset_index()
        for scope,v in [('all_congeners',w[w.different.eq(1)]),('disjoint',w[w.disjoint.eq(1)]),('disjoint_endemic',w[w.disjoint.eq(1)&w.endemic_n.gt(0)])]:
            a=v.groupby(keys)[fields].mean().reset_index();d=a.merge(ref,on=keys,suffixes=('','_same'),validate='one_to_one')
            receipt=dict(units=len(d),island_pairs=d.island_id.nunique(),genera=d.genus.nunique(),blocks=d.block.nunique(),congener_rows=len(v),
                         congener_pairs_islands=v.island_id.nunique(),congener_genera=v.genus.nunique(),congener_blocks=v.block.nunique())
            support[str(minv)][scope]=receipt
            for y in ['hellinger','jaccard']:
                yy=y+'_excess';d[yy]=d[y]-d[y+'_same']
                receipt[yy+'_mean']=float(d[yy].mean()) if len(d) else None
                for field in ['log_degree','shared_study','log_studies','classified']:
                    d[field+'_excess']=d[field]-d[field+'_same']
                for label,terms in [('mean',[]),('FD',['fd']),('turnover',['pool_guild_turnover']),('joint',['fd','pool_guild_turnover']),('adjusted',['fd','pool_guild_turnover','log_distance','pool_log_visitors','log_degree_excess','shared_study_excess'])]:
                    tag=f'{minv}/{scope}/{y}/{label}'
                    a1,b1=model(d,yy,terms,['mean','fd','pool_guild_turnover']);result[tag]=a1
                    if b1 is not None:mom[tag]=b1
            print(minv,scope,receipt,flush=True)
    (o/'reference.json').write_text(json.dumps(dict(support=support,models=result,attempted=len(result),fitted=len(mom)),indent=2,allow_nan=False,default=lambda x:x.item()))
    (o/'reference_moments.gz').write_bytes(gzip.compress(json.dumps(mom,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--extra',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.extra,v.out)
