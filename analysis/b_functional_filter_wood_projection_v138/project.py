"""v138: project held-region functional filters onto independent wood composition."""
import argparse,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'b_expanded_floral_reassembly_v123'),str(base/'b_stage_floral_family_v124'),str(base/'b_lineage_stage_prediction_v126')]
from run import build,load_traits,holm
from check import full_roster,MIN
from predict import roles,fit,qprob,STAGES
ROLES=['A','E','C','N','W']
ST=['arrival','endemic','range']
def profile(T,src,code,cols,k):
    # Independent marginal trait means; require support separately for every predictor.
    q=T.iloc[src][cols].copy();q['tax']=code[src]
    g=q.groupby('tax')[cols]
    mu=g.mean();n=g.count()
    p=mu.loc[n.ge(k).all(axis=1)].copy()
    if len(p):
        p=(p-p.mean())/p.std(ddof=0).replace(0,1).fillna(1)
    return p
def prep(T,d,S):
    eligible=d['K'].reindex(T.index).fillna(False).to_numpy(bool)
    out={}
    for u,(r,rs) in roles(d,S).items():
        rr={}
        for g,v in rs.items():
            ids=T.index.get_indexer(sorted(v));ids=ids[ids>=0]
            rr[g]=ids[eligible[ids]]
        out[u]=(r,rr)
    source=T.index.get_indexer(sorted(set(d['c'].sp)));source=source[source>=0];source=source[eligible[source]]
    return out,source
def unit(rs,profiles,code,L,geo):
    if any(len(rs[g])<MIN[g] for g in ROLES):return None,{}
    counts={g:np.bincount(code[v],minlength=L) for g,v in rs.items()}
    cand=profiles.index.to_numpy(int);cand=cand[counts['C'][cand]>0]
    if len(cand)<5:return None,{}
    selected={g:counts[g][cand].astype(float) for g in ROLES}
    coverage={g:float(v.sum()/len(rs[g])) for g,v in selected.items()}
    if any(v.sum()<MIN[g] or coverage[g]<.5 for g,v in selected.items()):return None,coverage
    p={g:v/v.sum() for g,v in selected.items()};prior=p['C']
    bas={'arrival':prior,'endemic':(selected['A']+5*prior)/(selected['A'].sum()+5),'range':(selected['W']+5*prior)/(selected['W'].sum()+5)}
    X=profiles.loc[cand].to_numpy(float)
    # Geography covariates interact with all traits; no main effect common to all taxa.
    return dict(X=np.concatenate([X,X*geo[0],X*geo[1]],axis=1),prop=p,base=bas,lineages=len(cand),cand=cand),coverage
def runpanel(T,d,S,clade,mode,method,label):
    rt,src=prep(T,d,S);code,names=pd.factorize(T[clade],sort=True);L=len(names)
    assert (code>=0).all()
    cols=['poll_direct','am_direct','wood'] if method=='direct' else ['poll_exp','am_exp','wood']
    if method=='dispersal':cols+=['wind','animal']
    K=len(cols);full=list(range(K));mods={'poll':[0],'mutualism':[0,1],'wood':[2],'full':full}
    if method=='dispersal':mods['mutualism_dispersal']=[0,1,3,4]
    geo=d['at'][['km','area']].copy();geo['km']=np.log1p(geo.km.clip(lower=0));geo['area']=np.log1p(geo.area.clip(lower=0))
    R=[];C=[];B=[]
    for reg in sorted({r for r,_ in rt.values()}):
        test=[u for u,(r,_) in rt.items() if r==reg]
        train_geo=geo.reindex([u for u,(r,_) in rt.items() if r!=reg])
        g=(geo-train_geo.mean())/train_geo.std(ddof=0).replace(0,1);g=g.fillna(0)
        # Held island outcomes are absent from all training roles and profiles.
        # Strict design additionally removes every held source species.
        groups=['A','E'] if mode=='source_known' else ROLES
        purge=np.zeros(len(T),bool)
        for u in test:
            for k in groups:purge[rt[u][1][k]]=True
        if mode=='donorheld':
            donor_regions=set().union(*(set(d['pool'][u].l2.dropna()) for u in test))|{reg}
            ids=T.index.get_indexer(d['c'].sp[d['c'].l2.isin(donor_regions)].unique());purge[ids[ids>=0]]=True
        independent=src[~purge[src]]
        assert not purge[independent].any()
        p=profile(T,independent,code,cols,15 if clade=='family' else 5)
        if len(p)<5:continue
        raw=T.iloc[independent][cols].copy();raw['tax']=code[independent];raw=raw.groupby('tax')[cols].mean().reindex(p.index)
        train=[];regions=set();tests=[]
        for u,(r,rs) in rt.items():
            if r==reg:
                x,c=unit(rs,p,code,L,g.reindex([u]).fillna(0).iloc[0].to_numpy())
                C.append(dict(panel=label,region=reg,unit=u,gate=x is not None,**{k+'_coverage':c.get(k,np.nan) for k in ROLES}))
                if x is not None:tests.append((u,x,rs))
            else:
                x,_=unit({k:v[~purge[v]] for k,v in rs.items()},p,code,L,g.reindex([u]).fillna(0).iloc[0].to_numpy())
                if x is not None:train.append(x);regions.add(r)
        print(label,reg,'profiles',len(p),'train',len(train),'train_regions',len(regions),'tests',len(tests),flush=True)
        if len(train)<12 or len(regions)<6 or not tests:continue
        fs={(m,s):fit(train,[s],cc) for m,cc in mods.items() for s in ST}
        fs['shared_mutualism','shared']=fit(train,ST,[0,1])
        for u,x,rs in tests:
            F=raw.loc[x['cand'],'wood'].to_numpy(float)
            obs={k:float(v@F) for k,v in x['prop'].items()}
            obs_actual={}
            for k,ids in rs.items():
                q=T.iloc[ids[np.isin(code[ids],x['cand'])]].wood
                if q.notna().sum()>=MIN[k] and q.notna().mean()>=.5:obs_actual[k]=float(q.mean())
            def delta(z):
                a=z['A']-obs['C'];e=z['E']-obs['A'];r=z['N']-obs['W']
                return dict(arrival=a,endemic=e,range=r,endemic_adjusted=e-r,stage_diff_adjusted=e-r-a)
            target=delta(obs)
            actual=None
            if len(obs_actual)==5:
                a=obs_actual['A']-obs_actual['C'];e=obs_actual['E']-obs_actual['A'];r=obs_actual['N']-obs_actual['W']
                actual=dict(arrival=a,endemic=e,range=r,endemic_adjusted=e-r,stage_diff_adjusted=e-r-a)
            preds={}
            for m in ['baseline',*mods,'shared_mutualism']:
                Z=obs.copy()
                for st,(_,dst) in STAGES.items():
                    base=x['base'][st]
                    if m=='baseline':pred=base
                    else:
                        cc=[0,1] if m=='shared_mutualism' else mods[m]
                        pred=qprob(base,x['X'][:,cc],fs[m,'shared' if m=='shared_mutualism' else st])
                    Z[dst]=float(pred@F)
                preds[m]=delta(Z)
            for st in target:
                def emit(metric,m,v):R.append(dict(panel=label,region=reg,unit=u,stage=st,metric=metric,model=m,value=float(v)))
                emit('observed_profile_pp','observed',100*target[st])
                if actual is not None:emit('observed_actual_pp','observed',100*actual[st])
                for m,P in preds.items():
                    y=target[st];pred=P[st];b=preds['baseline'][st]
                    emit('predicted_profile_pp',m,100*pred)
                    emit('profile_gain_pp2',m,10000*((y-b)**2-(y-pred)**2))
                    if actual is not None:
                        y=actual[st]
                        emit('actual_gain_pp2',m,10000*((y-b)**2-(y-pred)**2))
                for m,other in [('mutualism','shared_mutualism'),('full','mutualism'),('mutualism','wood')]:
                    y=target[st]
                    emit('profile_increment_pp2',m+'_minus_'+other,10000*((y-preds[other][st])**2-(y-preds[m][st])**2))
    print('PANEL',label,'scored',len({r['unit'] for r in R}),'regions',len({r['region'] for r in R}),flush=True)
    return R,C,B
def summary(df):
    out=[];rng=np.random.default_rng(138)
    focal=['mutualism','full','mutualism_minus_shared_mutualism','full_minus_mutualism','mutualism_minus_wood']
    for (panel,stage,metric,model),z in df.groupby(['panel','stage','metric','model']):
        y=z.value.to_numpy();r=z.region.to_numpy();regs=sorted(set(r));G=len(regs);N=len(y)
        o=dict(panel=panel,stage=stage,metric=metric,model=model,units=N,regions=G,status='support_stop')
        if N>=15 and G>=6:
            m=y.mean();ss=np.array([y[r==g].sum() for g in regs]);nn=np.array([(r==g).sum() for g in regs])
            se=np.sqrt(((ss-m*nn)**2).sum()*G/(G-1))/N;hw=t.ppf(.975,G-1)*se;loo=(ss.sum()-ss)/(N-nn)
            o.update(mean=m,lo=m-hw,hi=m+hw,loo_min=loo.min(),loo_max=loo.max(),status='estimated')
            if metric in ['profile_gain_pp2','profile_increment_pp2'] and model in focal and stage in ['arrival','endemic_adjusted','stage_diff_adjusted']:
                if G<=15:
                    sign=2*((np.arange(2**G)[:,None]>>np.arange(G))&1)-1;p=(np.abs(sign@ss)>=abs(ss.sum())-1e-12).mean()
                else:
                    sign=rng.choice([-1,1],size=(9999,G));p=(1+(np.abs(sign@ss)>=abs(ss.sum())-1e-12).sum())/10000
                o['p_flip']=float(p)
        out.append(o)
    return pd.DataFrame(out)
def main():
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','gift','flower','wang','names','nhm','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);T=load_traits(a,d);W=full_roster(d)
    mode=d['q']['mode'].reindex(T.index).astype('string').str.strip().str.lower()
    print('Jin genus dispersal codes',mode.value_counts().to_dict(),flush=True)
    known=mode.isin(['anemochory','zoochory','autochory','barochory','ballochory','hydrochory'])
    T['wind']=mode.eq('anemochory').astype(float).where(known);T['animal']=mode.eq('zoochory').astype(float).where(known)
    R=[];C=[];B=[]
    panels=[(W,'wcvp','family','speciesheld','proxy'),(W,'wcvp','family','speciesheld','direct'),(W,'wcvp','family','speciesheld','dispersal'),(d['s'],'gift','family','speciesheld','proxy'),(W,'wcvp','genus','speciesheld','proxy')]
    for S,ro,c,m,t0 in panels:
        r,cov,b=runpanel(T,d,S,c,m,t0,'_'.join([ro,c,m,t0]));R+=r;C+=cov;B+=b
    pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False);pd.DataFrame(B).to_csv(out/'FOLD_COEFFICIENTS.csv',index=False)
    if not R:return
    df=pd.DataFrame(R);df.to_csv(out/'UNIT_METRICS.csv',index=False);z=summary(df);z['holm']=np.nan
    k=z.p_flip.notna() if 'p_flip' in z else pd.Series(False,index=z.index)
    for panel in z.panel.unique():
        kk=k&z.panel.eq(panel)
        if kk.any():z.loc[kk,'holm']=holm(z.loc[kk,'p_flip'])
    z.to_csv(out/'RESULTS.csv',index=False)
    print(z[z.stage.isin(['arrival','endemic_adjusted','stage_diff_adjusted'])].to_string(index=False),flush=True)
def selftest():
    q=pd.DataFrame({'a':np.arange(180)%2,'b':np.arange(180)%3==0,'c':np.arange(180)%4==0})
    code=np.arange(180)%6;p=profile(q,np.arange(120),code,['a','b','c'],15)
    assert len(p)==6
    rs={'C':np.arange(60),'N':np.arange(30),'W':np.arange(30,60),'A':np.arange(60,110),'E':np.arange(110,180)}
    z,c=unit(rs,p,code,6,np.array([.5,1.]));assert z is not None and z['X'].shape==(6,9)
    assert all(np.isclose(b.sum(),1) for b in z['base'].values())
    b=fit([z]*12,ST,[0,1,2]);assert np.isfinite(b).all()
    print('v128 all-flora profiles, source-only candidates, offsets, geography interaction PASS')
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()

