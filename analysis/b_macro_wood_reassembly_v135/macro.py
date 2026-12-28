"""All-flora macro decomposition, not individual historical origin review."""
import argparse, hashlib, io, json, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
import pyreadr
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_global_wood_origin_audit_v133'),str(ROOT/'b_all_unit_wood_source_matching_v134'),str(ROOT/'b_dated_wood_origin_v120')]
from audit import freeze, resolve, mod121
from prepare import build, canon
MIN={'E':10,'A':20,'C':30,'N':10,'W':10}
def summary(df):
    import statsmodels.api as sm
    rows=[]
    for (roster,scenario,marker,metric),z in df.groupby(['roster','scenario','marker','metric']):
        y=z.value.to_numpy();r=z.region.to_numpy();groups=np.unique(r);n=len(y);G=len(groups)
        o=dict(roster=roster,scenario=scenario,marker=marker,metric=metric,n=n,regions=G)
        if n>=15 and G>=6:
            m=y.mean();se=np.sqrt(sum((y[r==g]-m).sum()**2 for g in groups)*G/(G-1))/n
            hw=t.ppf(.975,G-1)*se; o.update(mean=m,lo=m-hw,hi=m+hw,loo_min=min(y[r!=g].mean() for g in groups),loo_max=max(y[r!=g].mean() for g in groups))
            # Descriptive geographic association, joint distance + area, cluster-robust.
            if z[['km','area']].notna().all().all():
                X=np.log1p(z[['km','area']].clip(lower=0));X=(X-X.mean())/X.std(ddof=0)
                if np.isfinite(X).all().all() and np.linalg.matrix_rank(sm.add_constant(X))==3:
                    f=sm.OLS(y,sm.add_constant(X)).fit(cov_type='cluster',cov_kwds={'groups':r},use_t=True)
                    o.update(distance_beta=f.params['km'],distance_lo=f.conf_int().loc['km',0],distance_hi=f.conf_int().loc['km',1],area_beta=f.params['area'])
        rows.append(o)
    return pd.DataFrame(rows)

def decompose(d,s,roster,markers,scenario,wood):
    R=[];C=[];q=d['q']
    for u,z in s.groupby('u'):
        if scenario=='no_Hawaii' and u=='HAW':continue
        if pd.isna(d['reg'].get(u)):continue
        b=d['pool'][u];island=set(z.sp)
        roles={'E':set(z.sp[z.end]),'A':set(z.sp[~z.end]),'C':set(b.sp)-island,'N':set(b.sp[~b.wide])-island,'W':set(b.sp[b.wide])-island}
        F={}
        for k,ids in roles.items():
            x=pd.DataFrame({'wood':wood.reindex(sorted(ids)),'genus':q.genus.reindex(sorted(ids)),'family':q.family.reindex(sorted(ids))})
            x=x.loc[d['K'].reindex(x.index).fillna(False)]
            if scenario=='no_large_families':x=x[~x.family.isin(['Campanulaceae','Gesneriaceae'])]
            before=len(x);x=x.dropna(subset=['wood'])
            C.append(dict(roster=roster,scenario=scenario,unit=u,role=k,known=len(x),eligible=before))
            F[k]=x
        if any(len(F[k])<MIN[k] for k in MIN):continue
        for marker,listed in markers.items():
            P={}
            for k,x0 in F.items():
                x=x0.copy();x['listed']=x.wood*x.index.isin(listed);x['other']=x.wood-x.listed
                if scenario=='equal_genus':x=x.groupby('genus')[['wood','listed','other']].mean()
                P[k]=x[['wood','listed','other']].mean()
            for contrast,v in [('arrival',P['A']-P['C']),('endemic',P['E']-P['A']),('range',P['N']-P['W']),('endemic_adjusted',P['E']-P['A']-P['N']+P['W'])]:
                assert abs(v.wood-v.listed-v.other)<1e-9
                for metric,value in list(v.items())+[('other_minus_listed',v.other-v.listed)]:
                    R.append(dict(roster=roster,scenario=scenario,marker=marker,unit=u,region=str(d['reg'][u]),km=d['at'].km.get(u),area=d['at'].area.get(u),metric=contrast+'_'+metric,value=100*value))
    return R,C

def main():
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','names','archive','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);rosters=freeze(d,out)
    aliases=mod121().make_alias(next(iter(pyreadr.read_r(a.names).values())),d['q'])
    z=zipfile.ZipFile(a.archive);raw=z.read('input/dw.rda')
    tmp=out.parent/'dw.rda';tmp.write_bytes(raw)
    dw=pyreadr.read_r(str(tmp))['dw'];assert len(dw)==6752 and {'tax_name','tax_family'}<=set(dw.columns)
    coded=pd.read_excel(io.BytesIO(z.read('input/phylowood_insular_species_GIFT_coded.xlsx')))
    assert len(coded)==1905 and {'tax_name','geo_archipelago'}<=set(coded.columns)
    dws=set(resolve(dw.tax_name,d['q'],aliases).dropna());cs=set(resolve(coded.tax_name,d['q'],aliases).dropna())
    print('SOURCE_MARKERS',dict(global_derived_rows=len(dw),global_resolved=len(dws),island_coded_rows=len(coded),island_resolved=len(cs),overlap=len(dws&cs),global_wood=int(d['wd'].reindex(sorted(dws)).eq(1).sum()),island_wood=int(d['wd'].reindex(sorted(cs)).eq(1).sum())),flush=True)
    markers={'global_derived_list':dws,'island_derived_coded_list':cs}
    L=d['q'].lifeform_description.fillna('').str.lower()
    inclusive=d['wd'].mask(L.str.contains('subshrub'),1.)
    R=[];C=[]
    for roster,s in rosters.items():
        for scenario,wood in [('primary',d['wd']),('no_Hawaii',d['wd']),('equal_genus',d['wd']),('no_large_families',d['wd']),('strict_growth_form',d['strict']),('include_subshrub',inclusive)]:
            r,c=decompose(d,s,roster,markers,scenario,wood);R+=r;C+=c
    f=pd.DataFrame(R);f.to_csv(out/'UNIT_MACRO.csv',index=False);pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False)
    if f.empty:raise RuntimeError('no eligible macro units')
    tab=summary(f);tab.to_csv(out/'MACRO_RESULTS.csv',index=False)
    print(tab[tab.metric.str.startswith('endemic_adjusted')].to_string(index=False),flush=True)
    print('INTERPRETATION: other woody = woody not on source list, not identified ancestral wood; island-coded list includes derived woody of uncertain geographic origin; no inferred local transition',flush=True)
if __name__=='__main__':main()
