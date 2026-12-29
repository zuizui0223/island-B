"""v144 held-region floral projection from independent documented visitor guild profiles.
Outcome is observed symmetry; taxon composition is conditioned on, not predicted."""
import argparse,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/k) for k in ['b_expanded_floral_reassembly_v123','b_stage_floral_family_v124','b_exact_floral_turnover_v125','b_lineage_stage_prediction_v126']]
ROLES=['A','E','C','N','W']
MIN={'E':10,'A':20,'C':30,'N':10,'W':10}
def contrasts(r):
    a=r['A']-r['C'];e=r['E']-r['A'];v=r['N']-r['W']
    return dict(arrival=a,endemic_adjusted=e-v,stage_diff_adjusted=e-v-a)

def profiles(train,clade,features,k):
    # No species-level complete-case requirement. Each rate is independently supported.
    g=train.groupby(clade)[['bilateral']+features]
    mu=g.mean();n=g.count()
    minimum=pd.Series({c:(min(k,5) if c in ['bombus_share','nonbombus_share','breadth'] else k) for c in n.columns});return mu[n.ge(minimum).all(axis=1)].dropna()

def model(p,features):
    X=p[features]
    mu=X.mean();sd=X.std(ddof=0).replace(0,1.)
    Z=(X-mu)/sd
    # Fixed mild ridge, not tuned to island outcomes; intercept is unpenalized.
    y=p.bilateral.to_numpy();A=Z.to_numpy()
    beta=np.linalg.solve(A.T@A/len(A)+.025*np.eye(A.shape[1]),A.T@(y-y.mean())/len(A))
    effects=Z.mul(beta,axis=1)
    return y.mean()+effects.sum(axis=1),effects

def unit(x,p,clade,features,rs):
    R={};coverage={};typed=set(x.index)
    fs={'wood':['wood'],'poll':['poll_direct'],'base':['wood','poll_direct'],'joint':features}
    preds={};efs={}
    for name,cols in fs.items():preds[name],efs[name]=model(p,cols)
    for g in ROLES:
        z=x.loc[sorted(rs[g]&typed)]
        z=z[z.bilateral.notna()]
        a=z[z[clade].isin(p.index)]
        coverage[g+'_typed']=len(z);coverage[g+'_profile']=len(a)
        if len(a)<MIN[g] or len(a)<.5*len(z):continue
        ct=a[clade].value_counts();idx=ct.index;w=ct.to_numpy()/ct.sum()
        v={'actual':a.bilateral.mean(),'profile':w@p.loc[idx,'bilateral'].to_numpy()}
        for key,pp in preds.items():v[key]=w@pp.loc[idx].to_numpy()
        for feature in features:
            v0=efs['joint'].loc[idx,feature].to_numpy()
            v['presence_'+feature]=v0.mean()
            v['concentration_'+feature]=w@v0-v0.mean()
        v['joint_presence']=sum(v['presence_'+c] for c in features)
        v['joint_concentration']=sum(v['concentration_'+c] for c in features)
        R[g]=pd.Series(v)
    if len(R)!=5:return None,coverage
    out=contrasts(R)
    for z in out.values():
        assert np.isclose(z.joint,z.joint_presence+z.joint_concentration)
    return out,coverage

def panel(T,d,S,clade,k,features,mode,label):
    from predict import roles
    x=T.loc[d['K'].reindex(T.index).fillna(False),[clade,'bilateral']+features].dropna(subset=[clade])
    rt=roles(d,S);source=set(d['c'].sp)&set(x.index)
    R=[];C=[]
    for rg in sorted({r for r,_ in rt.values()}):
        test=[u for u,(r,_) in rt.items() if r==rg]
        purge=set().union(*(rt[u][1][g] for u in test for g in (ROLES if mode=='speciesheld' else ['A','E'])))
        train=source-purge;assert not train&purge
        p=profiles(x.loc[sorted(train)],clade,features,k)
        if len(p)<max(10,4*len(features)):continue
        for u in test:
            out,c=unit(x,p,clade,features,rt[u][1]);C.append(dict(panel=label,unit=u,region=rg,gate=out is not None,profile_taxa=len(p),**c))
            if out is None:continue
            for st,z in out.items():
                def emit(m,v):R.append(dict(panel=label,unit=u,region=rg,stage=st,metric=m,value=float(v)))
                for m,v in z.items():emit(m+'_pp',100*v)
                emit('joint_minus_base_gain_pp2',10000*((z.actual-z.base)**2-(z.actual-z.joint)**2))
                emit('joint_minus_wood_gain_pp2',10000*((z.actual-z.wood)**2-(z.actual-z.joint)**2))
                emit('joint_minus_poll_gain_pp2',10000*((z.actual-z.poll)**2-(z.actual-z.joint)**2))
                emit('joint_minus_null_gain_pp2',10000*(z.actual**2-(z.actual-z.joint)**2))
                emit('wood_minus_null_gain_pp2',10000*(z.actual**2-(z.actual-z.wood)**2))
                emit('poll_minus_null_gain_pp2',10000*(z.actual**2-(z.actual-z.poll)**2))
                emit('profile_minus_null_gain_pp2',10000*(z.actual**2-(z.actual-z.profile)**2))
    print('PANEL',label,'units',len({a['unit'] for a in R}),'regions',len({a['region'] for a in R}),flush=True)
    return R,C

def summary(f):
    rows=[]
    for (p,s,m),z in f.groupby(['panel','stage','metric']):
        n=len(z);G=z.region.nunique();o=dict(panel=p,stage=s,metric=m,n=n,regions=G)
        if n>=15 and G>=6:
            a=z.value.to_numpy();mu=a.mean();ss=z.assign(dev=a-mu).groupby('region').dev.sum().to_numpy()
            se=np.sqrt(G/(G-1)*(ss@ss))/n;hw=t.ppf(.975,G-1)*se;o.update(mean=mu,lo=mu-hw,hi=mu+hw)
        rows.append(o)
    return pd.DataFrame(rows)

def selftest():
    x=pd.DataFrame({'family':np.repeat(list('abcde'),4),'bilateral':np.tile([0.,1.,np.nan,np.nan],5),'wood':np.tile([np.nan,np.nan,0.,1.],5),'poll':np.tile([0.,np.nan,0.,1.],5)})
    p=profiles(x,'family',['wood','poll'],2)
    assert len(p)==5
    # No wood and bilateral are measured in the same species, but rates are supported.
    assert x.dropna(subset=['bilateral','wood']).empty
    a,ef=model(p,['wood','poll']);assert np.allclose(a,p.bilateral.mean()) and np.allclose(ef,0)
    print('v144 independent marginal profile test PASS')

def main():
    from run import build,load_traits,alias_table
    from guilds import collect,panels
    from check import full_roster
    from turnover import add_clean
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','gift','flower','wang','names','nhm','globi','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);T=add_clean(a,d,load_traits(a,d));T['bilateral']=T.wang_strict.eq('zygomorphic').astype(float).where(T.wang_strict.notna())
    aliases=alias_table(a.names,d['q'])
    eligible=set(d['c'].sp)&set(T.index[d['K'].reindex(T.index).fillna(False)])
    raw=collect(a.globi,aliases,eligible)
    R=[];C=[]
    for typ,g in panels(raw).items():
        print('GUILD_PANEL',typ,'species',len(g),flush=True)
        Q=T.join(g[['bombus_share','nonbombus_share','breadth']])
        for S,ro in [(full_roster(d),'WCVP'),(d['s'],'GIFT')]:
            for clade,k,mode in [('family',15,'speciesheld'),('genus',3,'speciesheld'),('genus',3,'source_known')]:
                features=['wood','poll_direct','bombus_share','nonbombus_share','breadth']
                label='_'.join([ro,clade,mode,typ]);r,c=panel(Q,d,S,clade,k,features,mode,label);R+=r;C+=c
    pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False)
    if not R:print('SUPPORT_STOP');return
    f=pd.DataFrame(R);nh=f[f.unit.ne('HAW')].copy();nh['panel']+='_no_Hawaii';f=pd.concat([f,nh],ignore_index=True)
    f.to_csv(out/'UNIT_METRICS.csv',index=False);tab=summary(f);tab.to_csv(out/'RESULTS.csv',index=False)
    print('PRIMARY',tab[tab.panel.str.startswith('WCVP_family_speciesheld')&~tab.panel.str.endswith('no_Hawaii')&tab.stage.isin(['arrival','endemic_adjusted','stage_diff_adjusted'])].to_string(index=False),flush=True)
    print('Conditional on observed taxon distributions; documented guild portfolios are not actual dependence, local service or functional substitutability.',flush=True)
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()
