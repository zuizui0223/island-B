"""Separate flower-resource sharing and observed visitor activity.
Activity is NOT independent animal abundance. Focal records excluded from donor
activity and whole site/month excluded from affinity training. Lagged activity
also avoids contemporaneous outcome coupling.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from mahe_public import read,audit
from models import coef
D=Path(__file__).resolve().parent

def profiles(train,method='context'):
    ans={}
    for code,z in train.groupby('code'):
        z=z[z.visits.gt(0)]
        if z.site.nunique()<2 or z.month.nunique()<2: continue
        a=z.iloc[:,6:150].to_numpy(float)
        ans[code]=(a/a.sum(axis=1,keepdims=True)).mean(axis=0) if method=='context' else a.sum(axis=0)/a.sum()
    return ans

def load(xlsx):
    raw=read(xlsx)
    freq=pd.read_excel(xlsx,'64 networks_visitfreq')
    assert raw.iloc[:,:6].equals(freq.iloc[:,:6])
    n=raw.rename(columns={'Plant species ID':'code','Network ID':'network','Floral abundance':'density','Site':'site','Month':'month'})
    # store community frequency matrix in extra numeric columns keyed by rows
    cols=['f_'+str(k) for k in range(144)]
    n=pd.concat([n,pd.DataFrame(freq.iloc[:,6:].to_numpy(float),columns=cols,index=n.index)],axis=1)
    return raw,n,cols

def assemble(n,cols,excluded_site=None,method='context'):
    rec=[]
    contexts={(s,m):g for (s,m),g in n.groupby(['site','month'])}
    for (s,m),h in contexts.items():
        train=n[n.site.ne(s)&n.month.ne(m)]
        if excluded_site is not None:train=train[train.site.ne(excluded_site)]
        assert not train.site.eq(s).any() and not train.month.eq(m).any()
        p=profiles(train,method)
        dens=h.set_index('code').density.to_dict()
        prior=contexts.get((s,m-1))
        for _,z in h.iterrows():
            c=z.code
            if c not in p: continue
            other=sum(v for q,v in dens.items() if q!=c)
            known={q:v for q,v in dens.items() if q!=c and q in p}
            kd=sum(known.values())
            if other<=0 or kd<=0: continue
            w=p[c]/p[c].max()
            shared=sum(v*np.minimum(p[c],p[q]).sum() for q,v in known.items())
            def activity(g):
                if g is None:return (np.nan,)*5
                g=g[g.code.ne(c)]
                if len(g)<2:return (np.nan,)*5
                f=g[cols].to_numpy(float).sum(axis=0)
                counts=g.iloc[:,6:150].to_numpy(float).sum(axis=0)
                # per donor species three-hour observation; weighted community flux
                return float(f@w),float(f.sum()),float(counts@w/len(g)),float(g.density.sum()),len(g)
            cur=activity(h);lag=activity(prior)
            rec.append(dict(code=c,network=z.network,site=s,month=m,y=np.log1p(z.rate),visits=z.visits,
                        log_focal=np.log(z.density),log_other=np.log(other),share=shared/kd,coverage=kd/other,
                        act=np.log1p(cur[0]),all_act=np.log1p(cur[1]),count_act=np.log1p(cur[2]),donors=cur[4],
                        lag_act=np.log1p(lag[0]),lag_all=np.log1p(lag[1]),lag_count=np.log1p(lag[2]),
                        lag_flowers=np.log1p(lag[3]),lag_donors=lag[4]))
    return pd.DataFrame(rec)

def fit(d,feature,outcome='y',extra='',network=True):
    x=d.copy();x['y']=x[outcome]
    fe='C(network)' if network else 'C(site) + C(month)'
    return coef(x,feature,f'y ~ {feature} + log_focal + log_other + C(code) + {fe}'+extra)

def desc(d):
    return dict(rows=len(d),species=d.code.nunique(),sites=d.site.nunique(),networks=d.network.nunique(),zero_visits=int(d.visits.eq(0).sum()))

def nested(n,cols):
    rows=[]
    for site in sorted(n.site.unique()):
        d=assemble(n,cols,excluded_site=site)
        d=d[d.coverage.ge(.8-1e-12)].dropna(subset=['lag_act','lag_all','lag_flowers'])
        train=d[d.site.ne(site)].copy()
        train=train[train.groupby('network').code.transform('size').ge(2)]
        species=sorted(train.code.unique())
        test=d[d.site.eq(site)&d.code.isin(species)].copy()
        test=test[test.groupby('network').code.transform('size').ge(2)]
        if len(test)<5 or len(train)<20:continue
        def design(z,features):
            x=z[features].copy()
            for c in species[1:]:x['sp_'+c]=z.code.eq(c).astype(float)
            return (x-x.groupby(z.network).transform('mean')).to_numpy()
        def target(z):return (z.y-z.groupby('network').y.transform('mean')).to_numpy()
        y=target(train);yt=target(test);pred={}
        # lagged total donor activity is focal-dependent because focal itself excluded.
        base=['log_focal','log_other','lag_flowers','lag_all']
        for name,features in [('baseline',base),('resource',base+['share']),('activity',base+['lag_act']),('both',base+['share','lag_act'])]:
            x=design(train,features);xt=design(test,features)
            b,_,rank,_=np.linalg.lstsq(x,y,rcond=None)
            if rank!=x.shape[1]:break
            pred[name]=float(np.mean((yt-xt@b)**2))
        if len(pred)==4:rows.append(dict(site=site,n=len(test),mse=pred))
    N=sum(r['n'] for r in rows)
    return dict(sites=len(rows),rows=N,rmse={k:float(np.sqrt(sum(r['n']*r['mse'][k] for r in rows)/N)) for k in ['baseline','resource','activity','both']} if N else {},sites_improved={k:sum(r['mse'][k]<r['mse']['baseline'] for r in rows) for k in ['resource','activity','both']},folds=rows)

def main(xlsx):
    raw,n,cols=load(xlsx)
    results={'source':audit(raw),'design':'Other-plant visitor activity, not independent abundance; affinity profiles exclude whole focal site and month. Lag uses preceding month at same site, excluding focal species. Community flux weighted by focal visitor affinity (p/max(p)); primary within network and plant FE; exploratory associations only.','analyses':{}}
    for method,gate in [('context',.8),('context',.95),('counts',.8)]:
        d=assemble(n,cols,method=method)
        cur=d[d.coverage.ge(gate-1e-12)].dropna(subset=['act','all_act','count_act'])
        lag=cur.dropna(subset=['lag_act','lag_all','lag_flowers'])
        o={'current':desc(cur),'lag':desc(lag),'current_models':{},'lag_models':{}}
        m=o['current_models']
        m['resource_to_focal']=fit(cur,'share')
        m['resource_to_activity']=fit(cur,'share',outcome='act',extra=' + all_act')
        m['activity_to_focal']=fit(cur,'act',extra=' + share + all_act')
        m['conditional_resource']=fit(cur,'share',extra=' + act + all_act')
        m['count_activity_to_focal']=fit(cur,'count_act',extra=' + share')
        m['conditional_resource_counts']=fit(cur,'share',extra=' + count_act')
        l=o['lag_models']
        l['resource_to_focal']=fit(lag,'share',extra=' + lag_flowers + lag_all')
        l['lag_activity_to_focal']=fit(lag,'lag_act',extra=' + share + lag_flowers + lag_all')
        l['conditional_resource']=fit(lag,'share',extra=' + lag_act + lag_flowers + lag_all')
        l['lag_count_activity_to_focal']=fit(lag,'lag_count',extra=' + share + lag_flowers')
        l['conditional_resource_counts']=fit(lag,'share',extra=' + lag_count + lag_flowers')
        results['analyses'][f'{method}_{gate}']=o
    results['nested_site_prediction']=nested(n,cols)
    return results

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('xlsx');p.add_argument('--out',default=str(D/'results.json'));a=p.parse_args()
    o=main(a.xlsx);Path(a.out).write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')
    for k,v in o['analyses'].items():
        print(k,v['current'],v['lag'])
        for typ in ['current_models','lag_models']:
            for name,m in v[typ].items():print(typ,name,None if m is None else (m['beta'],m['cluster_site_species_ci'],m['leave_site']['positive']))
    print(o['nested_site_prediction'])
