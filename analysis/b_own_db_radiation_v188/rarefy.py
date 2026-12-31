"""Within well-observed island/genus carrier: measurement degradation diagnostic.
Randomly select one documented plant per other genus and three other genera.
Keep all outcomes, rows and original covariates fixed; replace concentration only.
"""
import pathlib,sys,json, argparse
import numpy as np,pandas as pd
from expand import native,ident,registry,portfolio,source,K
from fit import fit,GEO
def main(p,o,draws=40):
    n=native(p);names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
    def load(f):
        d=pd.read_csv(f,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
        return d[d.plant_genus.eq(d.genus)]
    g=load(p/'recovered_176/v176_network/global.csv.gz')
    l=load(p/'recovered_183/v183_network/local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
    extra,_=source(p,n,l)
    l=pd.concat([l,extra[l.columns]],ignore_index=True)
    prof=portfolio(l,registry(g,l)).merge(n,on=['island_id','species'],validate='one_to_one')
    d=pd.read_csv(p/'v188_macro.csv.gz',low_memory=False)
    d=d[d.local_nprofiles.ge(np.log1p(10)-1e-10)&d.local_ngenera.ge(np.log1p(5)-1e-10)].copy()
    d['endemic_log']=np.log1p(d.endemic_n);d['climate_log']=np.log1p(d.climate/.01);d['local_concentration']=1-d.local_retention
    # Design fixed, same as original fit. Treat the rarefied value as noisy proxy,
    # not evidence for a biological difference in low-support islands.
    designs={}
    for panel,w in d[d.panel.isin(['full','climate'])].groupby('panel'):
        y=['endemic_log']+(['climate_log'] if panel!='full' else [])
        full=GEO+['local_'+k for k in ['log_degree','log_studies','classified','coverage','nprofiles']]+['coverage']+([] if panel=='full' else ['mean_cells'])
        reduced=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','local_log_degree','local_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
        w=w.dropna(subset=y+full+['local_concentration']).copy()
        for mode,terms in [('base',full),('reduced',reduced)]:
            v,_=fit(w,y,terms+['local_concentration'],None,['local_concentration'])
            designs[(panel,mode)]=(w,y,terms,v)
    rng=np.random.default_rng(20261231)
    samples=prof.groupby('island_id',sort=True)
    rec={key:{'full':v,'draws':[]} for key,(_,_,_,v) in designs.items()}
    for j in range(draws):
        c=[]
        for island,grp in samples:
            gg=grp.groupby('genus',sort=True)
            if gg.ngroups<5:continue
            # Randomly select one plant in each genus; random order of genus.
            v=gg.sample(n=1,random_state=int(rng.integers(2**31-1))).set_index('genus')
            v=v.iloc[rng.permutation(len(v))]
            leading=list(v.index[:4]);z=1-v.retention
            common=float(z.iloc[:3].mean())
            # Any focal genus not among first three shares the same context.
            for focal in d.loc[d.island_id.eq(island),'genus'].unique():
                c.append((island,focal,common if focal not in leading[:3] else float(z.loc[[x for x in leading if x!=focal]].mean())))
        x=pd.DataFrame(c,columns=K+['rarefied'])
        for key,(w,y,terms,base) in designs.items():
            q=w.merge(x,on=K,validate='many_to_one');assert len(q)==len(w)
            q['local_concentration']=q.rarefied
            z,_=fit(q,y,terms+['local_concentration'],None,['local_concentration'])
            assert z['status']=='fit' and z['support']==base['support']
            rec[key]['draws'].append({k:v['beta'] for k,v in z['coefficients']['local_concentration'].items()})
    result={}
    for key,v in rec.items():
        a=pd.DataFrame(v['draws']);result['/'.join(key)]={'support':v['full']['support'],'baseline':v['full']['coefficients']['local_concentration'],'draws':v['draws'],'quantiles':{c:[float(x) for x in a[c].quantile([.1,.5,.9])] for c in a},'fraction_positive':{c:float((a[c]>0).mean()) for c in a}}
    (o/'rarefaction.json').write_text(json.dumps({'draws':draws,'seed':20261231,'models':result},indent=2,default=lambda x:x.item(),allow_nan=False))
    for k,v in result.items():print(k,v['quantiles'],v['fraction_positive'])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
