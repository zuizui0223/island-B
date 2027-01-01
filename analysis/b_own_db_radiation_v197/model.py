"""Crossed ecological mechanisms on fixed native/outcome carrier.
Different experiment types never pooled as if they estimate the same quantity.
Nonfocal genus exclusion for contextual breeding and network attributes.
"""
import argparse,pathlib,sys,json,gzip,zipfile,re
import pandas as pd,numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
for v in [188,189,190,191,193,195]:sys.path.insert(0,str(ROOT/f'b_own_db_radiation_v{v}'))
from morph import native,adequate,K,GEO
from fit_multi import fit
from scipy.stats import t

def binom(x):
    m=re.match(r'^([A-Z][A-Za-z-]+)[ _]+([a-z][a-z-]+)(?:$|\s)',str(x).strip())
    return ' '.join(m.groups()) if m and m.group(2) not in ('sp','spp','cf','aff','indet','unknown') else None

def master_auto(p):
    with zipfile.ZipFile(p/'master.zip') as z:
        f=next(x for x in z.namelist() if x.endswith('razanajatovo_2016_reproductive_traits/trait_candidates.csv.gz'))
        d=pd.read_csv(z.open(f),compression='gzip')
    x=d[d.trait_name.eq('autonomous_selfing_capacity')&d.candidate_kind.eq('source_backed')&d.evidence_scope.eq('species_direct')&d.name_match_method.isin(['accepted_name_exact','gbif_exact_synonym_to_accepted'])].copy()
    def norm(v):
        try:
            a=[float(i) for i in str(v).split(',')]
            return np.median(np.clip(a,0,1)) if all(np.isfinite(a)) and min(a)>=0 else np.nan
        except ValueError:return np.nan
    x['value']=x.raw_value.map(norm);x=x.dropna(subset=['value'])
    q=x.groupby('accepted_species').value.median();q.index.name='species'
    return q,{'records':len(x),'species':len(q),'zero':int(q.eq(0).sum()),'one':int(q.eq(1).sum())}

def contextual(n,s,var):
    a=n.merge(s.rename(var),left_on='species',right_index=True,how='inner',validate='many_to_one')
    g=a.groupby(K)[var].agg(['sum','size','mean']).reset_index()
    tot=g.groupby('island_id').agg(total=('sum','sum'),count=('size','sum'),ng=('genus','size'),g_sum=('mean','sum'))
    q=n[K].drop_duplicates().merge(tot,on='island_id').merge(g,on=K,how='left',validate='one_to_one')
    has=q['size'].notna();count=q['count']-q['size'].fillna(0);ng=q.ng-has.astype(int)
    q[var]=(q.total-q['sum'].fillna(0))/count.where(count>0)
    q[var+'_equalgenus']=(q.g_sum-q['mean'].fillna(0))/ng.where(ng>0)
    q[var+'_n']=count;q[var+'_genera']=ng
    q.loc[(count<3)|(ng<2),[var,var+'_equalgenus']]=np.nan
    return q[K+[var,var+'_equalgenus',var+'_n',var+'_genera']],{'native_species':a.species.nunique(),'native_islands':a.island_id.nunique(),'native_incidences':len(a),'context_islands':q.loc[q[var].notna(),'island_id'].nunique()}

def run(p,o,sources):
    o.mkdir(parents=True,exist_ok=True)
    n=native(p);a,ar=master_auto(p);s={'autofertility':a};source_receipt={'autofertility':ar}
    if sources:
        from source_experiments import read_sources
        s2,r=read_sources(p,sources,n);s.update(s2);source_receipt.update(r)
    b=pd.read_csv(p/'v194_owner/private_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    q=pd.read_csv(p/'v196_owner/partition_context.csv.gz',dtype={'island_id':str})
    b=b.merge(q,on=K,how='left',validate='many_to_one');b['log_part_genera']=np.log1p(b.part_genera);b['log_part_mean_degree']=np.log1p(b.part_mean_degree)
    for k,v in s.items():
        c,r=contextual(n,v,k);source_receipt[k].update(r);b=b.merge(c,on=K,how='left',validate='many_to_one');b[k+'_log_n']=np.log1p(b[k+'_n']);v.to_csv(o/(k+'_species.csv.gz'));c.to_csv(o/(k+'_context.csv.gz'),index=False)
    b['assurance_log_n']=b.assurance_n
    b['nonendemic_log']=np.log1p(b.n_species-b.endemic_n)
    results={};mom={};support={}
    def add(k,w,y,c,inter,focus):
        r,m=fit(w,y,c,inter,focus);results[k]=r
        if m is not None:mom[k]=m
        print(k,r['status'],r['support']['rows'],r['support']['islands'],flush=True)
    # Primary same-carrier joint model: FD x backup, measured assurance x backup,
    # assurance x topographic fragmentation. Each includes all lower-order terms.
    # Separate 3-way extension including all pair interactions, not selected on p.
    for lev in ['moderate','strict']:
      for panel in ['climate','dated','color_augmented','full']:
        z=b[b.panel.eq(panel)&adequate(b,lev)&b.part_genera.ge(3)].copy()
        if lev=='strict':z=z[z.strict_portfolio&z.part_genera.ge(5)]
        y=['endemic_log','climate_log'] if panel!='full' else ['endemic_log','native_log','nonendemic_log']
        if panel=='dated':y+=['split_density','BM','OU']
        if panel=='color_augmented':y+=['floral']
        c=GEO+['pool_log_visitors','pool_log_studies','pool_classified','pool_coverage','local_log_degree','local_coverage','coverage','log_part_genera','log_part_mean_degree']+([] if panel=='full' else ['mean_cells'])
        x=['pool_fd','local_backup','guild_partition_excess']
        for v in ['assurance']+list(s):
            w=z.dropna(subset=y+c+x+[v,v+'_log_n']).copy()
            if v!='assurance':w=w[w[v+'_n'].ge(5)&w[v+'_genera'].ge(3)]
            w=w[w.groupby('genus').island_id.transform('nunique').ge(2)]
            k=f'{lev}/{panel}/{v}';support[k]={'rows':len(w),'islands':w.island_id.nunique(),'blocks':w.block.nunique(),'genera':w.genus.nunique()}
            f=['pool_fd','local_backup',v,'fragment','outer_gap']
            # Matched baseline to identify sample versus covariate changes.
            inter=[('pool_fd','local_backup')]
            add(k+'/matched_baseline',w,y,c+x,inter,f+[':'.join(a) for a in inter])
            terms=c+x+[v,v+'_log_n']
            inter=[('pool_fd','local_backup'),(v,'local_backup'),(v,'fragment'),(v,'outer_gap')]
            add(k+'/joint',w,y,terms,inter,f+[':'.join(a) for a in inter])
            if panel in ['climate','dated']:
                # Joint three-way, same carrier; all lower-order terms included.
                extra=inter+[(v,'pool_fd'),('pool_fd','local_backup',v)]
                add(k+'/threeway',w,y,terms,extra,f+[':'.join(a) for a in extra])
    obj={'receipt':source_receipt,'support':support,'results':results,'moments':mom}
    (o/'replay.json.gz').write_bytes(gzip.compress(json.dumps(obj,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
    print('complete',len(mom),'of',len(results),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--sources',type=pathlib.Path);v=a.parse_args();run(v.private,v.out,v.sources)
