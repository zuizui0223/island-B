"""Realized nonfocal guild partitioning relative to fixed-degree null.
Distinct visitor identities, classified guilds; no absent link claims.
Separate plant-generic guild partitioning and guild opportunity on same carrier.
"""
import argparse,pathlib,sys,json,gzip
import pandas as pd,numpy as np
from scipy.stats import hypergeom
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v195'))
from morph import network,fit,adequate,K,GEO
from pool import pool_context,portfolio,context
def mean_similarity(A):
    n=len(A)
    return float(((A.sum(axis=0)**2-(A*A).sum(axis=0)).sum())/(n*(n-1)))
def partition(n,l,reg):
    l=l.assign(guild=l.visitor_key.map(reg)).dropna(subset=['guild'])
    rows=[]
    for i,w in l.groupby('island_id',sort=False):
        a=pd.crosstab(w.genus,w.visitor_key).gt(0)
        guilds=pd.Categorical([reg[v] for v in a.columns])
        M=np.eye(len(guilds.categories))[guilds.codes]
        A=a.to_numpy(dtype=float);G=A@M;degree=A.sum(axis=1);names=a.index.to_numpy()
        root=np.sqrt(G/degree[:,None]);native=set(n[n.island_id.eq(i)].genus);exclusive=A.sum(axis=0)==1
        # Fixed-degree null: given visible nonfocal visitor pool, each genus
        # independently selects d distinct identities uniformly. Exact E sqrt(X/d)
        # by hypergeometric marginal, no simulated data or imputed links.
        cache={}
        def exp_root(N,counts,d):
            key=(N,tuple(counts),d)
            if key not in cache:
                values=np.arange(d+1);prob=hypergeom.pmf(values[:,None],N,counts[None,:],d)
                cache[key]=(np.sqrt(values[:,None]/d)*prob).sum(axis=0)
            return cache[key]
        for f in [-1]+[j for j,x in enumerate(names) if x in native]:
            mask=degree>=2
            if f>=0:mask[f]=False
            if mask.sum()<3:continue
            # Every visitor observed on any nonfocal genus enters the pool,
            # even if that genus has only one classified visitor.
            use=np.ones(A.shape[1],dtype=bool) if f<0 else ~(exclusive&(A[f]>0))
            counts=M[use].sum(axis=0).astype(int);N=int(counts.sum())
            deg=degree[mask].astype(int)
            assert N>=deg.max()
            expected=np.stack([exp_root(N,counts,int(d)) for d in deg])
            obs=1-mean_similarity(root[mask]);null=1-mean_similarity(expected)
            row=dict(island_id=i,part_genera=int(mask.sum()),part_pool=N,part_mean_degree=float(deg.mean()),guild_partition=obs,guild_partition_null=null,guild_partition_excess=obs-null)
            if f<0:rows.extend(dict(genus=x,**row) for x in native-set(names))
            else:rows.append(dict(genus=names[f],**row))
    d=pd.DataFrame(rows);assert not d.duplicated(K).any();return d
def main(p,o,extra=None):
    o.mkdir(exist_ok=True,parents=True);n,l,reg,_=network(p)
    initial=len(l[['island_id','plant_key','visitor_key']].drop_duplicates())
    if extra:
        q=pd.read_csv(extra,keep_default_na=False,dtype={'island_id':str});l=pd.concat([l,q[l.columns]],ignore_index=True)
        known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(reg.items()),columns=['visitor_key','guild'])]).drop_duplicates()
        known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)];reg=known.set_index('visitor_key').guild.to_dict()
    ctx=pool_context(n,l,reg);sup=context(n,portfolio(l,reg),3,2)
    q=partition(n,l,reg);q.to_csv(o/'partition_context.csv.gz',index=False)
    b=pd.read_csv(p/'v194_owner/private_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    outcomes=b[['panel']+K+['n_species','endemic_n','climate','BM','OU','floral']].copy()
    cols=(set(ctx)|set(sup)) - set(K);b=b.drop(columns=[c for c in cols if c in b]).merge(ctx,on=K,how='left',validate='many_to_one').merge(sup,on=K,how='left',validate='many_to_one').merge(q,on=K,how='left',validate='many_to_one')
    assert b[outcomes.columns].equals(outcomes)
    b['pool_fd']=1-b.pool_simp;b['native_log']=np.log1p(b.n_species);b['nonendemic_log']=np.log1p(b.n_species-b.endemic_n)
    b['strict_portfolio']=b.local_nprofiles.ge(np.log1p(10)-1e-9)&b.local_ngenera.ge(np.log1p(5)-1e-9)
    b['log_part_genera']=np.log1p(b.part_genera);b['log_part_mean_degree']=np.log1p(b.part_mean_degree)
    r={};mom={};receipt={'initial_edges':initial,'all_edges':len(l[['island_id','plant_key','visitor_key']].drop_duplicates()),'observed_islands':l.island_id.nunique(),'partition_context_rows':len(q),'partition_islands':q.island_id.nunique(),'panels':{}}
    # Full/reduced geography are reported separately. Primary focus is the
    # joint marginal roles and their interaction, not choosing best p-values.
    for lev in ['moderate','strict']:
      for panel in ['full','climate','dated','color_augmented','form_augmented','symmetry_augmented']:
        w=b[b.panel.eq(panel)&adequate(b,lev)&b.part_genera.ge(3)].copy()
        if lev=='strict':w=w[w.strict_portfolio&w.part_genera.ge(5)]
        y=['endemic_log','native_log','nonendemic_log'] if panel=='full' else ['endemic_log','climate_log']+(['split_density','BM','OU'] if panel=='dated' else [])+(['floral'] if panel.endswith('augmented') else [])
        c=GEO+['pool_log_visitors','pool_log_studies','pool_classified','pool_coverage','local_log_degree','local_coverage','coverage','log_part_genera','log_part_mean_degree']+([] if panel=='full' else ['mean_cells'])
        predictors=['pool_fd','local_backup','guild_partition_excess']
        z=w.dropna(subset=y+c+predictors)
        key=f'{lev}/{panel}'
        receipt['panels'][key]={'rows':len(z),'islands':z.island_id.nunique(),'blocks':z.block.nunique()}
        for spec,x,inter in [('joint',predictors,None),('opportunity_x_backup',predictors,('pool_fd','local_backup')),('partition_x_backup',predictors,('guild_partition_excess','local_backup')),('opportunity_x_partition',predictors,('pool_fd','guild_partition_excess'))]:
            name=key+'/'+spec;focus=x+([':'.join(inter)] if inter else [])
            rr,m=fit(z,y,c+x,inter,focus);r[name]=rr
            if m is not None:mom[name]=m
        print(key,receipt['panels'][key],r[key+'/joint']['status'],flush=True)
    d={'receipt':receipt,'results':r,'moments':mom}
    (o/'partition_replay.json.gz').write_bytes(gzip.compress(json.dumps(d,allow_nan=False,separators=(',',':'),default=lambda z:z.item()).encode(),mtime=0))
    print('fits',len(mom),'attempted',len(r),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--extra',type=pathlib.Path);v=a.parse_args();main(v.private,v.out,v.extra)
