"""Predefined geographic contrasts of v140 fixed continental profile components."""
import numpy as np
import pandas as pd
from scipy.stats import t

STAGES=['arrival','endemic_adjusted','stage_diff_adjusted']
METRICS=['presence','concentration','residual','presence_minus_concentration']
MODELS={
 'latitude': (['log_distance','log_area'],['abs_lat']),
 'age': (['log_distance','log_area','abs_lat'],['log_age']),
}

def metadata(d,arch,J):
    a=arch.assign(unit=arch.index.to_series().replace(J))
    # Absolute latitude is the area-weighted mean of component centroid absolute latitudes.
    lat=a.assign(wlat=a.area*a.lat.abs()).groupby('unit').agg(wlat=('wlat','sum'),area=('area','sum'))
    lat['abs_lat']=lat.wlat/lat.area
    lat['log_age']=np.log1p(d['ages'].where(d['ages'].gt(0)))
    return lat[['abs_lat','log_age']]

def standardized(train,test,features):
    x=train[features].to_numpy(float); xx=test[features].to_numpy(float)
    mu=x.mean(0);sd=x.std(0)
    if not np.isfinite(sd).all() or np.any(sd<=0):return None
    X=np.column_stack([np.ones(len(x)),(x-mu)/sd]);T=np.column_stack([np.ones(len(xx)),(xx-mu)/sd])
    if np.linalg.matrix_rank(X)<X.shape[1]:return None
    return X,T

def cv(z,base,extra):
    allcols=base+extra;out=[]
    for rg in sorted(z.region.unique()):
        train=z[z.region.ne(rg)];test=z[z.region.eq(rg)]
        preds=[]
        for features in [base,allcols]:
            design=standardized(train,test,features)
            if design is None:return None
            X,T=design
            beta=np.linalg.lstsq(X,train.value.to_numpy(),rcond=None)[0]
            preds.append(T@beta)
        y=test.value.to_numpy()
        for u,a,b in zip(test.unit,(y-preds[0])**2,(y-preds[1])**2):
            out.append(dict(unit=u,region=rg,base_error=a,full_error=b,gain=a-b))
    return pd.DataFrame(out)

def mean_ci(x,r):
    x=np.asarray(x);r=np.asarray(r);G=len(np.unique(r));n=len(x);m=x.mean()
    se=np.sqrt(G/(G-1)*sum((x[r==g]-m).sum()**2 for g in np.unique(r)))/n
    hw=t.ppf(.975,G-1)*se
    return m,m-hw,m+hw

def run(f,meta,out):
    import statsmodels.api as sm
    x=f[(f.scenario=='primary')&f.marker.isin(['genus_speciesheld_all_supported','genus_source_known_all_supported','family_speciesheld_all_supported'])].copy()
    x=x[x.metric.isin([s+'_'+m for s in STAGES for m in METRICS])]
    x=x.merge(meta.rename_axis('unit').reset_index(),on='unit',how='left',validate='many_to_one')
    x['log_distance']=np.log1p(x.km.clip(lower=0));x['log_area']=np.log1p(x.area.clip(lower=0))
    R=[];V=[];P=[];C=[]
    for (ro,marker,metric),data in x.groupby(['roster','marker','metric']):
        assert not data.unit.duplicated().any()
        for name,(base,extra) in MODELS.items():
            cols=base+extra;z=data.dropna(subset=cols+['value']).copy()
            key=dict(roster=ro,marker=marker,metric=metric,model=name)
            n=len(z);ng=z.region.nunique();ok=n>=max(20,5*len(cols)) and ng>=10
            C.append(dict(**key,n=n,regions=ng,total=len(data),pass_gate=ok,units='|'.join(sorted(z.unit))))
            if not ok:continue
            for scope,dd in [('global',z),('within_region',z[z.region.isin(z.region.value_counts().loc[lambda v:v>=2].index)].copy())]:
                Z=dd[cols].copy();y=dd.value.copy();G=dd.region.nunique()
                if scope=='within_region':
                    if G<6 or len(dd)-G<2*len(cols):continue
                    Z=Z-Z.groupby(dd.region).transform('mean');y=y-y.groupby(dd.region).transform('mean')
                sd=Z.std(ddof=0)
                if (sd<=0).any() or not np.isfinite(sd).all():continue
                Z=(Z-Z.mean())/sd
                if scope=='global':Z=sm.add_constant(Z,has_constant='add')
                if np.linalg.matrix_rank(Z)<Z.shape[1]:continue
                fit=sm.OLS(y,Z).fit(cov_type='cluster',cov_kwds={'groups':dd.region},use_t=True);ci=fit.conf_int()
                for k in cols:R.append(dict(**key,scope=scope,n=len(dd),regions=G,term=k,beta=fit.params[k],lo=ci.loc[k,0],hi=ci.loc[k,1]))
            v=cv(z,base,extra)
            if v is None:continue
            m,lo,hi=mean_ci(v.gain,v.region)
            V.append(dict(**key,n=n,regions=ng,mean_gain=m,lo=lo,hi=hi,base_rmse=np.sqrt(v.base_error.mean()),full_rmse=np.sqrt(v.full_error.mean())))
            P+=v.assign(**key).to_dict('records')
    for name,rows in [('GEO_COVERAGE',C),('GEO_COEFFICIENTS',R),('GEO_HELD_REGION',V),('GEO_PREDICTIONS',P)]:
        pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
    x.to_csv(out/'GEO_UNIT_INPUT.csv',index=False)
    for name,rows in [('COVERAGE',C),('COEFFICIENTS',R),('HELD_REGION',V)]:
        tab=pd.DataFrame(rows)
        if len(tab):
            print(name,tab[(tab.roster=='WCVP')&(tab.marker=='genus_speciesheld_all_supported')&tab.metric.isin(['arrival_presence','arrival_concentration','endemic_adjusted_presence','endemic_adjusted_concentration','endemic_adjusted_presence_minus_concentration','stage_diff_adjusted_presence','stage_diff_adjusted_concentration'])].drop(columns=['units'],errors='ignore').to_string(index=False),flush=True)
    print('Geography associations are descriptive; mapped maximum geological age is not a lineage age. No causal diversification inference.',flush=True)

def self_test():
    z=pd.DataFrame(dict(unit=['a','b','c','d','e','f'],region=['x','x','y','y','z','z'],a=[1,2,3,4,5,6],b=[2,1,3,1,4,2]))
    z['value']=2*z.a+3*z.b
    v=cv(z,['a'],['b'])
    assert v is not None and len(v)==6 and v.full_error.max()<1e-15 and v.gain.mean()>0
if __name__=='__main__':self_test()
