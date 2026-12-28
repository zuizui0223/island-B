"""Matched stage differences and exact taxonomic composition decomposition."""
import argparse, io, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_macro_wood_reassembly_v135'),str(ROOT/'b_all_unit_wood_source_matching_v134'),str(ROOT/'b_dated_wood_origin_v120')]
from macro import MIN, decompose, summary, freeze, resolve, mod121, build, pyreadr

def parts(x,y,clade):
    """Exact symmetric shift-share; exclusive taxa allocated to turnover by definition."""
    def agg(z):
        return z.groupby(clade).wood.agg(['size','mean'])
    a,b=agg(x),agg(y);ix=a.index.union(b.index)
    p=a['size'].reindex(ix,fill_value=0)/len(x);q=b['size'].reindex(ix,fill_value=0)/len(y)
    ma=a['mean'].reindex(ix);mb=b['mean'].reindex(ix)
    shared=ma.notna()&mb.notna();ma=ma.fillna(mb);mb=mb.fillna(ma)
    be=(q-p)*(ma+mb)/2;wi=(q+p)*(mb-ma)/2
    v=pd.Series({'wood':y.wood.mean()-x.wood.mean(),'between':be.sum(),'within':wi.sum(),'between_shared':be[shared].sum(),'between_exclusive':be[~shared].sum()})
    assert np.isclose(v.wood,v['between']+v['within']) and np.isclose(v['between'],v['between_shared']+v['between_exclusive'])
    return v

def lineage(d,s,roster,scenario,wood):
    rows=[]
    for u,z in s.groupby('u'):
        if scenario=='no_Hawaii' and u=='HAW':continue
        if pd.isna(d['reg'].get(u)):continue
        b=d['pool'][u];island=set(z.sp);q=d['q']
        roles={'E':set(z.sp[z.end]),'A':set(z.sp[~z.end]),'C':set(b.sp)-island,'N':set(b.sp[~b.wide])-island,'W':set(b.sp[b.wide])-island}
        F={}
        for k,ids in roles.items():
            x=pd.DataFrame({'wood':wood.reindex(sorted(ids)),'genus':q.genus.reindex(sorted(ids)),'family':q.family.reindex(sorted(ids))})
            x=x.loc[d['K'].reindex(x.index).fillna(False)]
            if scenario=='no_large_families':x=x[~x.family.isin(['Campanulaceae','Gesneriaceae'])]
            F[k]=x.dropna(subset=['wood','genus','family'])
        if any(len(F[k])<MIN[k] for k in MIN):continue
        for clade in ['genus','family']:
            a=parts(F['C'],F['A'],clade);e=parts(F['A'],F['E'],clade);r=parts(F['W'],F['N'],clade)
            for stage,v in [('arrival',a),('endemic',e),('range',r),('endemic_adjusted',e-r),('stage_diff',e-a),('stage_diff_adjusted',e-r-a)]:
                v=v.copy();v['between_minus_within']=v['between']-v['within']
                for metric,value in v.items():
                    rows.append(dict(roster=roster,scenario=scenario,marker=clade+'_composition',unit=u,region=str(d['reg'][u]),km=d['at'].km.get(u),area=d['at'].area.get(u),metric=stage+'_'+metric,value=100*value))
    return rows

def paired(f):
    keys=['roster','scenario','marker','unit','region','km','area']
    rows=[]
    for k,z in f.groupby(keys,dropna=False):
        v=z.set_index('metric').value
        for name in ['wood','listed','other','other_minus_listed']:
            for dif,stage in [('stage_diff','endemic'),('stage_diff_adjusted','endemic_adjusted')]:
                rows.append(dict(zip(keys,k),metric=dif+'_'+name,value=v[stage+'_'+name]-v['arrival_'+name]))
    return pd.DataFrame(rows)

def regional(f):
    import statsmodels.api as sm
    rr=[];geo=[]
    for (ro,sc,marker,metric),z in f.groupby(['roster','scenario','marker','metric']):
        # Geographic groups are original WGSRPD level-2 regions; descriptive all, not selected positive groups.
        for reg,q in z.groupby('region'):
            n=len(q);m=q.value.mean()
            rr.append(dict(roster=ro,scenario=sc,marker=marker,metric=metric,region=reg,n=n,mean=m,positive=int(q.value.gt(0).sum()),min=q.value.min(),max=q.value.max()))
        # Within-region association, matched outcome; center all variables using regional means.
        z=z.dropna(subset=['km','area']).copy();sizes=z.region.value_counts();z=z[z.region.isin(sizes[sizes>=2].index)].copy()
        if len(z)<15 or z.region.nunique()<6:continue
        X=np.log1p(z[['km','area']].clip(lower=0));X=X-X.groupby(z.region).transform('mean');X=X/X.std(ddof=0)
        if not np.isfinite(X).all().all() or np.linalg.matrix_rank(X)<2:continue
        y=z.value-z.groupby('region').value.transform('mean')
        fit=sm.OLS(y,X).fit(cov_type='cluster',cov_kwds={'groups':z.region},use_t=True)
        ci=fit.conf_int()
        geo.append(dict(roster=ro,scenario=sc,marker=marker,metric=metric,n=len(z),regions=z.region.nunique(),distance_beta=fit.params.km,distance_lo=ci.loc['km',0],distance_hi=ci.loc['km',1],area_beta=fit.params.area,area_lo=ci.loc['area',0],area_hi=ci.loc['area',1]))
    return pd.DataFrame(rr),pd.DataFrame(geo)

def main():
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','names','archive','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);rosters=freeze(d,out)
    aliases=mod121().make_alias(next(iter(pyreadr.read_r(a.names).values())),d['q'])
    z=zipfile.ZipFile(a.archive);tmp=out.parent/'dw.rda';tmp.write_bytes(z.read('input/dw.rda'))
    dw=pyreadr.read_r(str(tmp))['dw'];coded=pd.read_excel(io.BytesIO(z.read('input/phylowood_insular_species_GIFT_coded.xlsx')))
    assert len(dw)==6752 and len(coded)==1905
    markers={'global_derived_list':set(resolve(dw.tax_name,d['q'],aliases).dropna()),'island_derived_coded_list':set(resolve(coded.tax_name,d['q'],aliases).dropna())}
    L=d['q'].lifeform_description.fillna('').str.lower();inclusive=d['wd'].mask(L.str.contains('subshrub'),1.)
    rows=[];lin=[]
    for roster,s in rosters.items():
        for scenario,wood in [('primary',d['wd']),('no_Hawaii',d['wd']),('no_large_families',d['wd']),('include_subshrub',inclusive),('strict_growth_form',d['strict'])]:
            r,_=decompose(d,s,roster,markers,scenario,wood);rows+=r
            lin+=lineage(d,s,roster,scenario,wood)
    f=pd.DataFrame(rows);f=pd.concat([f,paired(f),pd.DataFrame(lin)],ignore_index=True)
    f.to_csv(out/'UNIT_STAGE_METRICS.csv',index=False)
    result=summary(f);result.to_csv(out/'STAGE_SUMMARY.csv',index=False)
    key=f[f.metric.str.startswith(('arrival_','endemic_adjusted_','stage_diff_adjusted_'))]
    reg,geo=regional(key);reg.to_csv(out/'REGION_SUMMARY.csv',index=False);geo.to_csv(out/'WITHIN_REGION_GEOGRAPHY.csv',index=False)
    print('PRIMARY PAIRED',result[(result.scenario=='primary')&result.metric.str.startswith(('arrival_','endemic_adjusted_','stage_diff_adjusted_'))].to_string(index=False),flush=True)
    print('REGIONAL PRIMARY WCVP',reg[(reg.roster=='WCVP')&(reg.scenario=='primary')&(reg.marker=='genus_composition')&reg.metric.isin(['arrival_between','endemic_adjusted_between','stage_diff_adjusted_between'])].to_string(index=False),flush=True)
    print('WITHIN REGION PRIMARY',geo[geo.scenario.eq('primary')].to_string(index=False) if len(geo) else 'support_stop',flush=True)
    print('No causal transition attribution: between/within taxonomic reassembly, and list membership, are separate estimands.',flush=True)
if __name__=='__main__':main()
