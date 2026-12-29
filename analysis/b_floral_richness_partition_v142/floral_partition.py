"""v142: independently estimated floral taxon profiles, exact presence/richness partition.
Wood-associated projection is descriptive across independently estimated continental taxa."""
import argparse,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/k) for k in ['b_expanded_floral_reassembly_v123','b_stage_floral_family_v124','b_exact_floral_turnover_v125','b_lineage_stage_prediction_v126']]
ROLES=['A','E','C','N','W']
MIN={'E':10,'A':20,'C':30,'N':10,'W':10}
AXES=[['wang_strict'],['clean_color'],['clean_form'],['depth'],['clean_color','clean_sym']]
def contrasts(r):
    a=r['A']-r['C'];e=r['E']-r['A'];v=r['N']-r['W']
    return dict(arrival=a,endemic_raw=e,range=v,endemic_adjusted=e-v,stage_diff_adjusted=e-v-a)

def fit_profiles(x,columns,clade,k):
    # All joint observations used here are independently sampled continental species.
    g=x.groupby(clade)[columns+['wood']].agg(['mean','size'])
    p=g.loc[g[(columns[0],'size')].ge(k),[(c,'mean') for c in columns+['wood']]].copy()
    p.columns=columns+['wood']
    if len(p)<5:return None,None
    F=p[columns].to_numpy();w=p.wood.to_numpy()
    w0=w-w.mean();den=w0@w0
    slope=(w0@F)/den if den>1e-12 else np.zeros(len(columns))
    # Intercept cancels in every compositional contrast.
    W=pd.DataFrame(w0[:,None]*slope[None,:],index=p.index,columns=columns)
    return p,W

def role_parts(x,p,W,cols,clade):
    g=x[clade].value_counts()
    prof=p.loc[g.index,cols].to_numpy();wood=W.loc[g.index,cols].to_numpy()
    wt=g.to_numpy()/g.sum()
    actual=x[cols].mean().to_numpy()
    pres=prof.mean(0);rich=wt@prof-pres;res=actual-wt@prof
    wp=wood.mean(0);wr=wt@wood-wp
    parts=np.array([actual,pres,rich,res,wp,wr,pres-wp,rich-wr])
    assert np.allclose(actual,pres+rich+res) and np.allclose(pres,wp+parts[6]) and np.allclose(rich,wr+parts[7])
    return parts

NAMES=['total','presence','concentration','residual','wood_linked_presence','wood_linked_concentration','other_presence','other_concentration']

def panel(T,d,S,axes,clade,k,mode,label):
    from predict import roles
    elig=d['K'].reindex(T.index).fillna(False)
    x=T.loc[elig,axes+[clade,'wood']].dropna().copy()
    if x.empty:return [],[]
    # Category names are fixed observed labels, not prevalence estimates.
    cat=pd.Series(list(map(tuple,x[axes].itertuples(index=False,name=None))),index=x.index)
    cats=sorted(cat.unique());cols=['f'+str(i) for i in range(len(cats))]
    ix={v:i for i,v in enumerate(cats)}
    oh=np.eye(len(cats))[cat.map(ix).to_numpy()]
    x=pd.concat([x,pd.DataFrame(oh,index=x.index,columns=cols)],axis=1)
    rt=roles(d,S);typed=set(x.index);eligible=set(T.index[elig]);source=set(d['c'].sp)&typed
    rows=[];coverage=[]
    for region in sorted({r for r,_ in rt.values()}):
        units=[u for u,(r,_) in rt.items() if r==region]
        groups=['A','E'] if mode=='source_known' else ROLES
        purge=set().union(*(rt[u][1][g] for u in units for g in groups))
        train=source-purge;assert not train&purge
        p,W=fit_profiles(x.loc[sorted(train)],cols,clade,k)
        if p is None:continue
        for u in units:
            rs=rt[u][1];parts={};cov={}
            for g in ROLES:
                z=x.loc[sorted(rs[g]&typed)]
                y=z[z[clade].isin(p.index)]
                cov[g+'_eligible']=int(len(rs[g]&eligible))
                cov[g+'_typed']=len(z);cov[g+'_profile']=len(y)
                if len(y)>=MIN[g] and len(y)>=.5*len(z):
                    parts[g]=role_parts(y,p,W,cols,clade)
            gate=len(parts)==5
            coverage.append(dict(panel=label,unit=u,region=region,gate=gate,training_species=len(train),profile_taxa=len(p),**cov))
            if not gate:continue
            for st,v in contrasts(parts).items():
                assert np.allclose(v[0],v[1]+v[2]+v[3])
                n=np.linalg.norm(v[0])
                for name,vec in zip(NAMES,v):
                    def emit(metric,value):
                        rows.append(dict(panel=label,unit=u,region=region,stage=st,component=name,metric=metric,value=float(value)))
                    # Alignment is an exact descriptive projection, not independent prediction.
                    emit('aligned_pp',100*float(vec@v[0])/n if n>1e-12 else 0.)
                    for c,a in zip(cats,vec):emit('|'.join(c),100*a)
    print('PANEL',label,'units',len(set(a['unit'] for a in rows)),'regions',len(set(a['region'] for a in rows)),flush=True)
    return rows,coverage

def summary(f):
    out=[]
    for (p,s,c,m),z in f.groupby(['panel','stage','component','metric']):
        n=len(z);G=z.region.nunique();o=dict(panel=p,stage=s,component=c,metric=m,n=n,regions=G)
        if n>=15 and G>=6:
            v=z.value.to_numpy();mu=v.mean()
            ss=z.assign(dev=v-mu).groupby('region').dev.sum().to_numpy()
            se=np.sqrt(G/(G-1)*(ss@ss))/n;hw=t.ppf(.975,G-1)*se
            o.update(mean=mu,lo=mu-hw,hi=mu+hw)
        out.append(o)
    return pd.DataFrame(out)

def selftest():
    x=pd.DataFrame({'g':np.repeat(list('abcde'),4),'f0':[0,1,0,1]*5,'f1':[1,0,1,0]*5,'wood':np.repeat([0.,0.,.5,1.,1.],4)})
    p,w=fit_profiles(x,['f0','f1'],'g',3)
    assert np.allclose(w,0)
    x['f0']=x.wood;x['f1']=1-x.wood
    p,w=fit_profiles(x,['f0','f1'],'g',3)
    a=role_parts(x,p,w,['f0','f1'],'g')
    b=role_parts(pd.concat([x,x[x.g=='e']]),p,w,['f0','f1'],'g')
    v=b-a
    assert np.allclose(v[1],0) and np.allclose(v[0],v[2]) and np.allclose(v[2],v[5])
    print('v142 synthetic partition PASS')

def main():
    from run import build,load_traits
    from check import full_roster
    from turnover import add_clean
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','gift','flower','wang','names','nhm','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);T=add_clean(a,d,load_traits(a,d));W=full_roster(d);R=[];C=[]
    for s,ro in [(W,'WCVP'),(d['s'],'GIFT')]:
        for axes in AXES:
            for clade,k,mode in [('genus',3,'speciesheld'),('family',15,'speciesheld'),('genus',3,'source_known')]:
                label='_'.join([ro,'+'.join(axes),clade,mode])
                r,c=panel(T,d,s,axes,clade,k,mode,label);R+=r;C+=c
    pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False)
    if not R:print('SUPPORT_STOP');return
    f=pd.DataFrame(R);f.to_csv(out/'UNIT_FLORAL_PARTITION.csv',index=False)
    tab=summary(f);tab.to_csv(out/'FLORAL_PARTITION_SUMMARY.csv',index=False)
    regional=f.groupby(['panel','region','stage','component','metric']).value.agg(['size','mean']).reset_index();regional.to_csv(out/'REGIONAL_FLORAL_PARTITION.csv',index=False)
    print('PRIMARY',tab[tab.panel.str.startswith('WCVP_wang_strict')&tab.stage.isin(['arrival','endemic_adjusted','stage_diff_adjusted'])&tab.metric.eq('zygomorphic')].to_string(index=False),flush=True)
    print('OTHER AXES',tab[tab.panel.str.startswith('WCVP')&tab.panel.str.endswith('speciesheld')&tab.stage.isin(['arrival','endemic_adjusted'])&tab.metric.eq('aligned_pp')].to_string(index=False),flush=True)
    print('Wood-linked projection is associational, not causal; observed alignment is descriptive and trait coverage is explicit.',flush=True)
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()
