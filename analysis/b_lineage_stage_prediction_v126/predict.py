"""v126: predict lineage compositions with held-region, held-species continental profiles."""
import argparse,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import t
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'b_expanded_floral_reassembly_v123'),str(base/'b_stage_floral_family_v124'),str(base/'b_exact_floral_turnover_v125')]
from run import build,load_traits,holm
from check import full_roster,MIN
from turnover import add_clean

ROLES=['A','E','C','N','W']
STAGES={'arrival':('C','A'),'endemic':('A','E'),'range':('W','N')}
MODS={'mutualism':[0,1],'wood':[2],'full':[0,1,2]}
FAC=['poll_exp','am_exp','wood']
def roles(d,S):
    frames={}
    for u,z in S.groupby('u'):
        rg=d['reg'].get(u)
        if pd.isna(rg):continue
        b=d['pool'][u]
        rs={'A':set(z.sp[~z.end]),'E':set(z.sp[z.end]),'C':set(b.sp),'N':set(b.sp[~b.wide]),'W':set(b.sp[b.wide])}
        for k in ['C','N','W']:rs[k]-=rs['A']|rs['E']
        frames[u]=(str(rg),rs)
    return frames

def linprofiles(T,continent,clade,axis,k):
    q=T.loc[sorted(continent)]
    # Partner and symmetry means estimated separately, from independent mainland species.
    z=q.dropna(subset=FAC).groupby(clade)[FAC].agg(['mean','size'])
    n=z[(FAC[0],'size')];x=z.loc[n>=k,[(v,'mean') for v in FAC]].copy();x.columns=FAC
    y=q.loc[q[axis].notna()].assign(y=lambda a:a[axis].eq('zygomorphic').astype(float)).groupby(clade).y.agg(['mean','size'])
    x=x.join(y[y['size']>=k]['mean'].rename('bilateral'),how='inner')
    if len(x):
        m=x[FAC].mean();sd=x[FAC].std(ddof=0).replace(0,1).fillna(1)
        x[FAC]=(x[FAC]-m)/sd
    return x

def unit(T,rs,profiles,clade,axis):
    # Source-defined candidate taxa, not intersection with observed island target taxa.
    typed={g:sorted(v) for g,v in rs.items()}
    if any(len(v)<MIN[g] for g,v in typed.items()):return None,{}
    C=T.loc[typed['C'],clade]
    lineage=sorted(set(C)&set(profiles.index))
    if len(lineage)<5:return None,{}
    p=profiles.loc[lineage]
    mask={g:T.loc[v,clade].isin(lineage) for g,v in typed.items()}
    cover={g:float(mask[g].mean()) for g in ROLES}
    selected={g:mask[g].index[mask[g]].tolist() for g in ROLES}
    if any(len(selected[g])<MIN[g] or cover[g]<.5 for g in ROLES):return None,cover
    ct={g:T.loc[v,clade].value_counts().reindex(lineage,fill_value=0).to_numpy(float) for g,v in selected.items()}
    prop={g:v/v.sum() for g,v in ct.items()}
    # Source support fixed; prior supplies mass for taxa absent at a later baseline.
    prior=prop['C']
    bas={'arrival':prior,'endemic':(ct['A']+5*prior)/(ct['A'].sum()+5),'range':(ct['W']+5*prior)/(ct['W'].sum()+5)}
    y={g:T.loc[v,axis].eq('zygomorphic').mean() for g,v in selected.items()}
    return dict(X=p[FAC].to_numpy(float),F=p.bilateral.to_numpy(float),prop=prop,base=bas,y=y,lineages=len(lineage)),cover

def qprob(base,X,beta):
    z=np.log(base)+X@beta
    return np.exp(z-logsumexp(z))

def fit(items,stages,cols):
    samples=[(u['base'][s],u['X'][:,cols],u['prop'][STAGES[s][1]]) for u in items for s in stages]
    if not samples:raise ValueError('no training samples')
    logs=[np.log(a) for a,x,y in samples]
    def fg(b):
        L=0.;G=np.zeros(len(cols))
        for loga,(_,X,y) in zip(logs,samples):
            z=loga+X@b;zp=z-logsumexp(z);p=np.exp(zp)
            L-=y@zp;G+=X.T@(p-y)
        n=len(samples)
        return L/n+.025*(b@b),G/n+.05*b
    fit=minimize(fg,np.zeros(len(cols)),jac=True,method='L-BFGS-B',options={'maxiter':150,'ftol':1e-10})
    if not fit.success or not np.isfinite(fit.x).all():raise RuntimeError(str(fit.message))
    return fit.x

def contrasts(z):
    return {'arrival':z['A']-z['C'],'endemic_adjusted':z['E']-z['A']-z['N']+z['W']}

def score_panel(T,d,S,axis,clade,label,donor=False):
    E=set(T.index[T[axis].notna()&d['K'].reindex(T.index).fillna(False)])
    source=set(d['c'].sp)&set(T.index[d['K'].reindex(T.index).fillna(False)])
    allroles=roles(d,S)
    rt={u:(rg,{g:rs[g]&E for g in ROLES}) for u,(rg,rs) in allroles.items()}
    rr=[];cv=[];co=[]
    for reg in sorted(set(r for r,_ in allroles.values())):
        test=[u for u,(r,_) in allroles.items() if r==reg]
        # Whole held-region groups' species, not only trait carriers. All training roles purged.
        purge=set().union(*(set().union(*allroles[u][1].values()) for u in test))
        if donor:
            ls=set().union(*(set(d['pool'][u].l2.dropna()) for u in test))
            purge |= set(d['c'].sp[d['c'].l2.isin(ls|{reg})])
        independent=source-purge
        assert not independent&purge
        profiles=linprofiles(T,independent,clade,axis,15 if clade=='family' else 5)
        if len(profiles)<5:continue
        train=[];regions=set();tests=[]
        for u,(r,rs) in rt.items():
            if r==reg:
                item,cov=unit(T,rs,profiles,clade,axis)
                cv.append(dict(panel=label,region=reg,unit=u,gate=item is not None,**{g+'_coverage':cov.get(g,np.nan) for g in ROLES}))
                if item is not None:tests.append((u,item))
            else:
                item,_=unit(T,{g:v-purge for g,v in rs.items()},profiles,clade,axis)
                if item is not None:train.append(item);regions.add(r)
        print(label,reg,'independent mainland',len(independent),'profiles',len(profiles),'train units',len(train),'train regions',len(regions),'test units',len(tests),flush=True)
        if not tests or len(train)<12 or len(regions)<6:continue
        fits={}
        for mod,cols in MODS.items():
            for st in STAGES:fits[mod,st]=fit(train,[st],cols)
        fits['shared','shared']=fit(train,list(STAGES),MODS['full'])
        for (mod,st),b in fits.items():
            cols=MODS['full' if mod=='shared' else mod]
            co.extend(dict(panel=label,region=reg,stage=st,model=mod,trait=FAC[c],coef=float(v)) for c,v in zip(cols,b))
        for u,v in tests:
            def emit(st,met,model,val):rr.append(dict(panel=label,region=reg,unit=u,stage=st,metric=met,model=model,value=float(val)))
            P={}
            for mod in ['baseline','shared',*MODS]:
                P[mod]={}
                for st,(b,g) in STAGES.items():
                    y=v['prop'][g]
                    pred=v['base'][st] if mod=='baseline' else qprob(v['base'][st],v['X'][:,MODS['full' if mod=='shared' else mod]],fits[mod,'shared' if mod=='shared' else st])
                    P[mod][st]=pred
                    emit(st,'lineage_log_gain',mod,y@np.log(pred/v['base'][st]))
                    emit(st,'lineage_brier_gain',mod,np.sum((y-v['base'][st])**2)-np.sum((y-pred)**2))
            obs=contrasts(v['y'])
            baseY={g:v['prop'][g]@v['F'] for g in ROLES}
            predC={}
            scalar={}
            for mod in [*P,'oracle']:
                z=baseY.copy()
                if mod!='oracle':
                    for st,(b,g) in STAGES.items():z[g]=P[mod][st]@v['F']
                # Stage start A is observed lineage composition for E prediction, rather than predicted A.
                predC[mod]={'arrival':z['A']-baseY['C'],'endemic_adjusted':z['E']-baseY['A']-z['N']+baseY['W']}
            for st,y in obs.items():
                emit(st,'observed_bilateral','observed',y)
                for mod,pred in predC.items():
                    err=(y-pred[st])**2
                    gain=(y-predC['baseline'][st])**2-err
                    scalar[mod,st]=gain
                    emit(st,'bilateral_delta',mod,pred[st]);emit(st,'bilateral_sq_gain',mod,gain)
                emit(st,'bilateral_sq_gain','full_minus_shared',scalar['full',st]-scalar['shared',st])
                emit(st,'bilateral_sq_gain','mutualism_minus_wood',scalar['mutualism',st]-scalar['wood',st])
            for st,(b,g) in STAGES.items():
                y=v['prop'][g]
                emit(st,'lineage_log_gain','full_minus_shared',y@np.log(P['full'][st]/P['shared'][st]))
                emit(st,'lineage_log_gain','mutualism_minus_wood',y@np.log(P['mutualism'][st]/P['wood'][st]))
            emit('interaction','bilateral_sq_gain','mutualism_arrival_wood_endemic',scalar['mutualism','arrival']-scalar['wood','arrival']-scalar['mutualism','endemic_adjusted']+scalar['wood','endemic_adjusted'])
    print(label,'scored units',len(set(r['unit'] for r in rr)),'regions',len(set(r['region'] for r in rr)),flush=True)
    return rr,cv,co

def summarize(R):
    o=[];rng=np.random.default_rng(126)
    for (panel,stage,metric,model),z in R.groupby(['panel','stage','metric','model']):
        y=z.value.to_numpy();r=z.region.to_numpy();regs=sorted(set(r));G=len(regs);N=len(y)
        rec=dict(panel=panel,stage=stage,metric=metric,model=model,units=N,regions=G,status='support_stop')
        if N>=15 and G>=6:
            mu=y.mean();sums=np.array([y[r==g].sum() for g in regs]);sizes=np.array([(r==g).sum() for g in regs])
            se=np.sqrt(((sums-mu*sizes)**2).sum()*G/(G-1))/N
            hw=t.ppf(.975,G-1)*se;loo=(sums.sum()-sums)/(N-sizes)
            rec.update(mean=mu,lo=mu-hw,hi=mu+hw,loo_min=loo.min(),loo_max=loo.max(),status='estimated')
            if metric in ['lineage_log_gain','bilateral_sq_gain'] and model in ['full','full_minus_shared','mutualism_arrival_wood_endemic','mutualism_minus_wood']:
                if G<=15:
                    sign=2*((np.arange(2**G)[:,None]>>np.arange(G))&1)-1
                    p=(np.abs(sign@sums)>=abs(sums.sum())-1e-12).mean()
                else:
                    sign=rng.choice([-1,1],size=(9999,G))
                    p=(1+(np.abs(sign@sums)>=abs(sums.sum())-1e-12).sum())/10000
                rec['p_flip']=float(p)
        o.append(rec)
    return pd.DataFrame(o)

def main():
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','gift','flower','wang','names','nhm','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);T=add_clean(a,d,load_traits(a,d));W=full_roster(d)
    R=[];C=[];B=[]
    for S,ro,axis,clade,extra in [(W,'wcvp','wang_strict','family',False),(W,'wcvp','wang_strict','genus',False),(d['s'],'gift','wang_strict','family',False),(W,'wcvp','wang','family',False),(W,'wcvp','wang_strict','family',True)]:
        label='_'.join([ro,axis,clade,'donorheld' if extra else 'speciesheld'])
        r,c,b=score_panel(T,d,S,axis,clade,label,extra);R+=r;C+=c;B+=b
    pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False);pd.DataFrame(B).to_csv(out/'FOLD_COEFFICIENTS.csv',index=False)
    if not R:return
    df=pd.DataFrame(R);df.to_csv(out/'UNIT_METRICS.csv',index=False)
    z=summarize(df);z['holm']=np.nan
    m=z.p_flip.notna() if 'p_flip' in z else pd.Series(False,index=z.index)
    if m.any():z.loc[m,'holm']=holm(z.loc[m,'p_flip'])
    z.to_csv(out/'RESULTS.csv',index=False)
    print(z[z.metric.isin(['lineage_log_gain','bilateral_sq_gain','observed_bilateral'])&z.model.isin(['full','full_minus_shared','mutualism','wood','mutualism_minus_wood','mutualism_arrival_wood_endemic','observed','oracle'])].to_string(index=False),flush=True)

def selftest():
    X=np.array([[-1.,0,1],[1.,0,-1.]])
    q=np.array([.5,.5]);tar=np.array([.1,.9])
    fixture=dict(X=X,base={s:q for s in STAGES},prop={g:tar for g in ROLES})
    b=fit([fixture]*12,['arrival'],[0])
    assert b[0]>0
    assert tar@np.log(qprob(q,X[:,[0]],b)/q)>0
    assert np.isclose(qprob(q,X[:,[0]],b).sum(),1)
    assert np.allclose(qprob(q,X[:,[0]],np.zeros(1)),q)
    # Five source-supported taxa; an unsupported target taxon is never used to define candidates.
    ix=[f's{i}' for i in range(160)]
    T=pd.DataFrame({'family':[f'f{i%5}' if i<150 else 'new' for i in range(160)],'wang_strict':['zygomorphic' if i%2 else 'actinomorphic' for i in range(160)],'poll_exp':[i%2 for i in range(160)],'am_exp':[(i//2)%2 for i in range(160)],'wood':[(i//4)%2 for i in range(160)]},index=ix)
    pf=linprofiles(T,set(ix[:100]),'family','wang_strict',5)
    rs={'C':set(ix[:60]),'N':set(ix[:30]),'W':set(ix[30:60]),'A':set(ix[60:100]),'E':set(ix[100:])}
    z,cv=unit(T,rs,pf,'family','wang_strict')
    assert z is not None and z['lineages']==5 and np.isclose(cv['E'],50/60)
    for b in z['base'].values():assert np.all(b>0) and np.isclose(b.sum(),1)
    print('v126 conditional multinomial fit, proper loss, zero-tilt baseline PASS')
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()
