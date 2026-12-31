"""Decompose island visitor-guild diversity into within-island and turnover.
Distinct recorded partners, nonfocal genus exclusion, finite-sample correction.
"""
import argparse,json,pathlib,sys,hashlib,collections
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v176'))
from carrier import readmaster,ident,prep
def main(p):
    d=pd.read_csv(p/'v179_occupancy_pairs.csv.gz')
    n,_=readmaster(p);names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda s:ident('plant',s))
    s=p/'v176_network'
    def match(f):
        x=pd.read_csv(s/f,keep_default_na=False,dtype={'island_id':str})
        x=x.merge(names,on='plant_key',validate='many_to_one');return x[x.plant_genus.eq(x.genus)].drop(columns='plant_genus')
    glob=match('global.csv.gz');loc=match('local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
    gm=pd.concat([glob[['visitor_key','guild']],loc[['visitor_key','guild']]]).drop_duplicates();gm=gm[~gm.guild.isin(['unresolved',''])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
    registry=gm.set_index('visitor_key').guild.to_dict()
    glob=prep(glob,registry);loc=prep(loc,registry)
    # Compact per-island direct and projected ecology; use identical guild dictionary.
    fields=['island_id','species','genus','visitor_key','guild','study']
    proj=n.merge(glob,on=['species','genus'],validate='many_to_many')[fields].drop_duplicates()
    loc=loc[fields].drop_duplicates()
    guilds=sorted(set(proj.guild)|set(loc.guild)-{'unresolved'})
    guilds=[x for x in guilds if x!='unresolved'];print('guilds',guilds,flush=True)
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    a=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(a[:,0])*np.cos(a[:,1]),np.cos(a[:,0])*np.sin(a[:,1]),np.sin(a[:,0])]
    Z=linkage(pdist(xyz),method='complete')
    output=[];rec={}
    for scope,q in [('projected',proj),('local',loc)]:
        # Precompute exact leave-genus-out counts. A visitor/study is removed
        # only if recorded exclusively on that genus on this island.
        tables={};cache={}
        for i,z in q.groupby('island_id'):
            links=z[['species','genus','visitor_key','guild']].drop_duplicates()
            c=links[links.guild.ne('unresolved')]
            vl=links[['genus','visitor_key','guild']].drop_duplicates()
            vc=vl[vl.guild.ne('unresolved')]
            tot=vc[['visitor_key','guild']].drop_duplicates().guild.value_counts().reindex(guilds,fill_value=0).to_numpy(float)
            only=vc[~vc.visitor_key.duplicated(keep=False)]
            removed=only.groupby(['genus','guild']).size().unstack(fill_value=0).reindex(columns=guilds,fill_value=0)
            ss=z[['genus','study']].drop_duplicates();so=ss[~ss.study.duplicated(keep=False)].groupby('genus').size()
            tab=links.groupby('genus').agg(links=('species','size'),plants=('species','nunique'))
            tab['classified']=c.groupby('genus').size();tab['classified']=tab.classified.fillna(0)
            tab['studies']=so.reindex(tab.index,fill_value=0)
            tables[i]=(tot,len(links),len(c),links.species.nunique(),z.study.nunique(),tab,removed)
        def get(i,g):
            if i not in tables:return None
            tot,nl,nc,np_,ns,tab,removed=tables[i]
            if g not in tab.index:g='__none__'
            key=(i,g)
            if key in cache:return cache[key]
            if g in tab.index:
                x=tab.loc[g];nl-=int(x.links);nc-=int(x.classified);np_-=int(x.plants);ns-=int(x.studies)
            count=tot-(removed.loc[g].to_numpy(float) if g in removed.index else 0)
            num=float(count.sum());cl=nc/nl if nl else 0
            if nl<10 or np_<2 or num<5 or cl<.5:
                cache[key]=None;return None
            freq=count/num;alpha=1-float((count*(count-1)).sum()/(num*(num-1)))
            cache[key]=(freq,alpha,num,nl,np_,ns,cl)
            return cache[key]
        for dist in [250,500]:
            geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')
            rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
            nn=n.assign(region=n.island_id.map(rm))
            for ri,z in d[d.protocol.eq('range'+str(dist))].groupby('region'):
                islands=nn[nn.region.eq(ri)].island_id.unique()
                for g,zz in z.groupby('genus'):
                    v=[get(i,g) for i in islands];v=[x for x in v if x is not None]
                    if len(v)<2:continue
                    A=np.array([x[0] for x in v]);M=len(A)
                    alpha=float(np.mean([x[1] for x in v]))
                    cross=float(1-((A.sum(axis=0)**2).sum()-(A*A).sum())/(M*(M-1)))
                    beta=cross-alpha
                    gamma=alpha/M+cross*(1-1/M)
                    assert np.isclose(gamma-alpha,beta*(1-1/M))
                    o={scope+'_alpha':alpha,scope+'_beta':beta,scope+'_gamma':gamma,scope+'_cross':cross,
                       scope+'_covered':M/len(islands),scope+'_log_islands':np.log1p(M)}
                    for k,col in enumerate(['visitors','links','plants','studies','classified'],2):
                        x=np.array([x[k] for x in v]);o[scope+'_mean_'+col]=float(np.log1p(x).mean()) if col!='classified' else float(x.mean())
                    for idx in zz.index:output.append(dict(index=int(idx),**o))
            print(scope,dist,len(output),len(cache),flush=True)
    o=pd.DataFrame(output).groupby('index').first().reindex(d.index)
    d=pd.concat([d,o],axis=1)
    for prot,z in d.groupby('protocol'):
        rec[prot]={}
        for scope in ['projected','local']:
            a=z.dropna(subset=[scope+'_alpha',scope+'_beta'])
            b=a[a.feasible_width.gt(0)]
            rec[prot][scope]={'rows':len(a),'pairs':a.pair_key.nunique(),'regions':a.region.nunique(),'blocks':a.block.nunique(),'informative_rows':len(b),'informative_regions':b.region.nunique(),'informative_blocks':b.block.nunique(),
                'alpha_mean':float(a[scope+'_alpha'].mean()) if len(a) else None,'beta_mean':float(a[scope+'_beta'].mean()) if len(a) else None}
    (p/'v179_alpha_beta_receipt.json').write_text(json.dumps({'sources':{x:hashlib.sha256((s/x).read_bytes()).hexdigest() for x in ['global.csv.gz','local.csv.gz']},'guilds':guilds,'supports':rec},indent=2,allow_nan=False))
    d.to_csv(p/'v179_alpha_beta_pairs.csv.gz',index=False)
    print(json.dumps(rec,indent=2),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);main(a.parse_args().private)
