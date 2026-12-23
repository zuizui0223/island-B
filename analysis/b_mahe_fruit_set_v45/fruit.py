"""Fruit-set source data linkage audit and exploratory functional neighbourhood test.
Published source has no site/month identifier. Use mathematically implied floral
density = sqrt(freq)^2 / sqrt(rate)^2, exact unique match within species/treatment.
This is inferred linkage, not author-verified. Never infer zero-rate/zero-frequency keys.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import pandas as pd
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'b_mahe_visitor_activity_v44' if (D.parent/'b_mahe_visitor_activity_v44').exists() else D.parent/'v44'))
from analyze import load,assemble
from models import coef
HASH93='7b1f4e519fb68b4e5c517356552cf95865a1f0ed1095ed968109d046c6a5718c'
HASH94='9608d8d56aa3d6886f7debc0dec422cae3c2b642676a527c22f66b84430a99ae'
def readfruit(p93,p94):
    assert hashlib.sha256(Path(p93).read_bytes()).hexdigest()==HASH93
    assert hashlib.sha256(Path(p94).read_bytes()).hexdigest()==HASH94
    a=pd.read_excel(p93);b=pd.read_excel(p94)
    a.columns=['treatment','species','fruit'];b.columns=['treatment','species','fruit','sqrt_rate','sqrt_freq']
    assert len(a)==1035 and len(b)==810
    assert a.fruit.between(0,1).all() and b.fruit.between(0,1).all()
    assert b.sqrt_rate.isna().equals(b.sqrt_freq.isna()) and (b[['sqrt_rate','sqrt_freq']].dropna()>=0).all().all()
    # Check same plotted fruit observations for seven species, allowing repeated values.
    aa=a[a.species.isin(b.species.unique())].groupby(['treatment','species','fruit']).size()
    bb=b.groupby(['treatment','species','fruit']).size()
    assert aa.equals(bb)
    b['code']=b.species.replace({'Pyrostria':'Canthium_b','Timonius':'Timoneus'})
    return a,b

def link(b,n):
    groups=b.groupby(['treatment','code','sqrt_rate','sqrt_freq'],as_index=False,dropna=False).agg(fruit=('fruit','mean'),nfruit=('fruit','size'))
    result=[];audit=[]
    for _,z in groups.iterrows():
        x=z.to_dict()
        if pd.isna(z.sqrt_rate) or pd.isna(z.sqrt_freq):
            audit.append(dict(**x,status='missing_no_key',candidates=[]));continue
        if z.sqrt_rate<=0 or z.sqrt_freq<=0:
            audit.append(dict(**x,status='zero_no_key',candidates=[]));continue
        density=(z.sqrt_freq/z.sqrt_rate)**2
        candidates=n[(n.code==z.code)&(n.Treatment==z.treatment)&np.isclose(n.density,density,rtol=1e-8,atol=1e-9)]
        keys=candidates[['site','month','network']].to_dict('records')
        status='unique_density' if len(candidates)==1 else 'ambiguous_density' if len(candidates)>1 else 'no_density_match'
        if len(candidates)==1:
            c=candidates.iloc[0]
            # Published author-weighted rates must not exceed original summed unweighted rate.
            if z.sqrt_rate**2>c.rate+1e-7:status='inconsistent_rate'
            else:
                result.append(dict(**x,site=c.site,month=c.month,network=c.network,density_key=density,unweighted_rate=c.rate,exact_rate=bool(np.isclose(z.sqrt_rate**2,c.rate,rtol=1e-8,atol=1e-9))))
        audit.append(dict(**x,status=status,candidates=keys))
    d=pd.DataFrame(result)
    assert not d.duplicated(['code','network']).any(), 'two fruit groups map to same plant network'
    return d,pd.DataFrame(audit)
def describe(d):
    return dict(units=len(d),source_fruit_records=int(d.nfruit.sum()),species=d.code.nunique(),sites=d.site.nunique(),networks=d.network.nunique())
def fit(d,feature,extra='',month=False):
    return coef(d,feature,'y ~ '+feature+' + log_focal + log_other + C(code) + C(site)'+(' + C(month)' if month else '')+extra)
def nested(n,cols,linked):
    rows=[]
    for site in sorted(linked.site.unique()):
        d=assemble(n,cols,excluded_site=site)
        d=d[d.coverage.ge(.8-1e-12)].merge(linked,on=['code','site','month','network'],validate='1:1')
        d['log_sqrt_rate']=np.log1p(d.sqrt_rate)
        train=d[d.site.ne(site)].copy();sp=sorted(train.code.unique())
        test=d[d.site.eq(site)&d.code.isin(sp)].copy()
        if len(test)<2 or len(train)<20:continue
        # Site FE not transferable; use treatment plus month numeric-free? no month FE in main.
        def design(z,features):
            x=z[features].copy()
            x['restored']=z.treatment.eq('Restored').astype(float)
            for c in sp[1:]:x['sp_'+c]=z.code.eq(c).astype(float)
            return np.column_stack([np.ones(len(z)),x.to_numpy()])
        scores={}
        for name,features in [('baseline',['log_focal','log_other']),('share',['log_focal','log_other','share']),('visit',['log_focal','log_other','log_sqrt_rate']),('both',['log_focal','log_other','log_sqrt_rate','share'])]:
            X=design(train,features);Xt=design(test,features)
            b,_,rank,_=np.linalg.lstsq(X,train.fruit,rcond=None)
            if rank!=X.shape[1]:break
            pred=np.clip(Xt@b,0,1)
            scores[name]=float(np.mean((test.fruit-pred)**2))
        if len(scores)==4:rows.append(dict(site=site,n=len(test),mse=scores))
    N=sum(r['n'] for r in rows)
    return dict(sites=len(rows),units=N,rmse={k:float(np.sqrt(sum(r['n']*r['mse'][k] for r in rows)/N)) for k in ['baseline','share','visit','both']} if N else {},sites_improved={k:sum(r['mse'][k]<r['mse']['baseline'] for r in rows) for k in ['share','visit','both']},folds=rows)
def main(a):
    f93,b=readfruit(a.fig93,a.fig94)
    raw,n,cols=load(a.network)
    linkd,au=link(b,n)
    d=assemble(n,cols).merge(linkd,on=['code','site','month','network'],validate='1:1')
    d['y']=d.fruit
    d['log_sqrt_rate']=np.log1p(d.sqrt_rate)
    o={'published':dict(fig93_records=len(f93),fig93_species=f93.species.nunique(),fig94_records=len(b),fig94_species=b.species.nunique(),fig94_groups=len(au),explicit_site_month=False,fig94_subset_verified=True),'linkage':{'statuses':{k:{'groups':len(g),'records':int(g.nfruit.sum())} for k,g in au.groupby('status')},'unique_matches':describe(linkd),'exact_unweighted_rate_matches':int(linkd.exact_rate.sum()),'note':'Unique species/treatment/density matches inferred, not confirmed site/month IDs; rate reconstructed from publication is author-weighted and cannot be fully recovered from aggregated workbook.'},'models':{}}
    for gate in [.5,.8,.95]:
        z=d[d.coverage.ge(gate-1e-12)].copy()
        m={'sample':describe(z),'share':fit(z,'share'),'share_month':fit(z,'share',month=True),'visit':fit(z,'log_sqrt_rate'),'share_given_visit':fit(z,'share',extra=' + log_sqrt_rate'),'visit_given_share':fit(z,'log_sqrt_rate',extra=' + share')}
        o['models'][str(gate)]=m
    o['nested_site_prediction']=nested(n,cols,linkd)
    o['claim']='exploratory inferred linkage of published plotted groups, not original individual IDs or causal pollen limitation. No zero weighted-rate groups and no confirmed rare forms; no manuscript upgrade.'
    Path(a.out).write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')
    # export audit group counts and candidate IDs without fruit observations (source files remain publisher-hosted).
    au.drop(columns=['fruit']).to_json(Path(a.out).with_name('linkage_audit.json'),orient='records',indent=2)
    return o

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('network');p.add_argument('fig93');p.add_argument('fig94');p.add_argument('--out',default=str(D/'results.json'));a=p.parse_args()
    o=main(a);print(json.dumps(o,indent=2,default=lambda x:x.item()))
