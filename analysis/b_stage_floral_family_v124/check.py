"""v124: same-unit full native WCVP roster and within-family stage prediction.
Post-v123 diagnostic; not independent confirmation.
"""
import argparse,sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_expanded_floral_reassembly_v123'))
from run import build,load_traits,alias_table,norm,unique,dist,fit,probabilities,contrasts,compare,holm,AX

MIN={'A':20,'E':10,'C':30,'N':10,'W':10}
FOUR=['Asteraceae','Poaceae','Apiaceae','Brassicaceae']
FACTORS={'mutualism':['poll','am'],'wood':['wood'],'full':['poll','am','wood']}
STAGES=['arrival','endemic_adjusted']
def family_models(train,n):
    # Conditional family response: a predictor with no within-family variation cannot
    # improve predictions by changing a family-only mean. Never borrow across families.
    base=fit(train,['family'],n)
    means={k:dist(z.f.to_numpy(),n) for k,z in train.groupby('family')}
    def fam(k):return means.get(k[0],base(k))
    fitted={'family':(['family'],fam)}
    for lab,cols in FACTORS.items():
        keys=['family']+cols
        counts={k:(np.bincount(z.f,minlength=n)+20*fam(k[:1]))/(len(z)+20) for k,z in train.groupby(keys)}
        def pred(k,tab=counts):return tab.get(k,fam(k[:1]))
        fitted[lab]=(keys,pred)
    return fitted

def full_roster(d):
    w=d['d'];nu=w.groupby('sp').k.nunique()
    s=w[w.k.isin(d['s'].u.unique())&~w.cont][['k','sp']].drop_duplicates().rename(columns={'k':'u'})
    s['end']=s.sp.map(nu).eq(1)
    print('GIFT vs WCVP same-unit roster',len(d['s']),len(s),'units',s.u.nunique(),'endemic rows',int(d['s'].end.sum()),int(s.end.sum()),flush=True)
    return s

def analyze(T,d,S,axes,label,*,strict=False,direct=False,donor=False):
    x=T.copy();x['poll']=x.poll_exp;x['am']=x.am_exp
    if direct:x['poll']=x.poll_direct;x['am']=x.am_direct
    cols=axes+['poll','am','wood','family','genus']
    elig=d['K'].reindex(x.index).fillna(False)
    if strict:elig &= ~x.family.isin(FOUR)
    x=x.loc[elig].dropna(subset=cols)
    cats=sorted(set(map(tuple,x[axes].itertuples(index=False,name=None))))
    if not cats:return [],[]
    ix={k:i for i,k in enumerate(cats)}
    x['f']=[ix[k] for k in x[axes].itertuples(index=False,name=None)]
    n=len(cats);typed=set(x.index);E=set(elig[elig].index)
    continent=set(d['c'].sp)&typed
    groups={};coverage=[]
    for u,z in S.groupby('u'):
        rg=d['reg'].get(u)
        if pd.isna(rg):continue
        b=d['pool'][u]
        ids={'A':set(z.sp[~z.end]),'E':set(z.sp[z.end]),'C':set(b.sp),'N':set(b.sp[~b.wide]),'W':set(b.sp[b.wide])}
        for k in ('C','N','W'):ids[k]-=ids['A']|ids['E']
        ro={k:sorted(v&typed) for k,v in ids.items()}
        ok=all(len(ro[k])>=m for k,m in MIN.items())
        coverage.append(dict(panel=label,unit=u,region=str(rg),gate=ok,**{k+'_typed':len(v) for k,v in ro.items()},**{k+'_total':len(v&E) for k,v in ids.items()}))
        if ok:groups[u]=(str(rg),ro)
    rows=[]
    for rg in sorted({v[0] for v in groups.values()}):
        test={u:v for u,(r,v) in groups.items() if r==rg}
        purge=set().union(*(set(v) for ro in test.values() for v in ro.values()))
        if donor:
            # Exclude whole mainland donor regions, not only the test species.
            ls=set().union(*(set(d['pool'][u].l2.dropna()) for u in test))
            purge |= set(d['c'].sp[d['c'].l2.isin(ls|{rg})])
        train=x.loc[sorted(continent-purge)]
        if len(train)<200 or train.genus.nunique()<30:continue
        assert not set(train.index)&purge
        models=family_models(train,n)
        raw={k:(v,fit(train,v,n)) for k,v in FACTORS.items()}
        # Share of species in families having actual within-family predictor variation.
        var={k:set(train.groupby('family')[v].nunique().max(axis=1).loc[lambda s:s>1].index) for k,v in FACTORS.items()}
        for u,ro in test.items():
            obs=contrasts({k:dist(x.loc[v,'f'].to_numpy(),n) for k,v in ro.items()})
            pred={k:contrasts({g:probabilities(x.loc[v],cols,p,n) for g,v in ro.items()}) for k,(cols,p) in models.items()}
            R={k:contrasts({g:probabilities(x.loc[v],cols,p,n) for g,v in ro.items()}) for k,(cols,p) in raw.items()}
            def emit(st,met,val):rows.append(dict(panel=label,region=rg,unit=u,stage=st,metric=met,value=float(val)))
            g={};h={}
            for st in STAGES:
                y=obs[st];b=pred['family'][st]
                emit(st,'observed_tv',.5*np.abs(y).sum());emit(st,'family_gain',compare(y,b)['gain'])
                emit(st,'family_error',np.sum((y-b)**2))
                for k in FACTORS:
                    g[st,k]=np.sum((y-b)**2)-np.sum((y-pred[k][st])**2)
                    h[st,k]=compare(y,R[k][st])['gain']
                    emit(st,'family_increment_'+k,g[st,k]);emit(st,'raw_gain_'+k,h[st,k])
                    # Two-factor symmetric allocation of improvement, not causal contribution.
                emit(st,'shapley_mutualism',.5*(g[st,'mutualism']+g[st,'full']-g[st,'wood']))
                emit(st,'shapley_wood',.5*(g[st,'wood']+g[st,'full']-g[st,'mutualism']))
                emit(st,'family_mutualism_minus_wood',g[st,'mutualism']-g[st,'wood'])
                emit(st,'raw_mutualism_minus_wood',h[st,'mutualism']-h[st,'wood'])
                if n==2 and axes[0] in ('wang','wang_strict'):
                    z=ix.get(('zygomorphic',))
                    if z is not None:
                        emit(st,'observed_bilateral_delta',y[z]);emit(st,'family_bilateral_delta',b[z]);emit(st,'full_bilateral_delta',pred['full'][st][z])
            for lab,V in [('family',g),('raw',h)]:
                a=V['arrival','mutualism']-V['arrival','wood']
                b=V['endemic_adjusted','wood']-V['endemic_adjusted','mutualism']
                emit('interaction',lab+'_interaction',a+b)
                emit('interaction',lab+'_both_directions',float(a>0 and b>0))
            for g0,v in ro.items():
                for k in FACTORS:emit('coverage',g0+'_within_family_variation_'+k,x.loc[v].family.isin(var[k]).mean())
    print(label,'gate',len(groups),'scored',len({r['unit'] for r in rows}),'regions',len({r['region'] for r in rows}),flush=True)
    return rows,coverage

def report(rows):
    df=pd.DataFrame(rows)
    out=[]
    rng=np.random.default_rng(124)
    for (panel,stage,metric),z in df.groupby(['panel','stage','metric']):
        y=z.value.to_numpy();r=z.region.to_numpy();regs=sorted(set(r));G=len(regs);n=len(y)
        row=dict(panel=panel,stage=stage,metric=metric,units=n,regions=G,mean=None,lo=None,hi=None,p_flip=None,loo_min=None,loo_max=None,status='support_stop')
        if n>=15 and G>=6:
            mu=y.mean()
            sums=np.array([y[r==k].sum() for k in regs]);sizes=np.array([(r==k).sum() for k in regs])
            se=np.sqrt(((sums-mu*sizes)**2).sum()*G/(G-1))/n
            loo=(sums.sum()-sums)/(n-sizes)
            if G<=15:
                signs=2*((np.arange(2**G)[:,None]>>np.arange(G))&1)-1
                p=float((np.abs(signs@sums)>=abs(sums.sum())-1e-12).mean())
            else:
                signs=rng.choice([-1,1],size=(9999,G))
                p=float((1+(np.abs(signs@sums)>=abs(sums.sum())-1e-12).sum())/10000)
            hw=t.ppf(.975,G-1)*se
            row.update(mean=mu,lo=mu-hw,hi=mu+hw,p_flip=p,loo_min=loo.min(),loo_max=loo.max(),status='estimated')
        out.append(row)
    return pd.DataFrame(out)

def main():
    p=argparse.ArgumentParser()
    for name in ['pre','wgs','geo','isl','gift','flower','wang','names','nhm','out']:p.add_argument('--'+name,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);T=load_traits(a,d);W=full_roster(d)
    # Source annotation sensitivity; omissions cannot certify direct measurement.
    w=pd.read_csv(a.wang,dtype=str,low_memory=False)
    print('Wang snapshot columns',list(w.columns),flush=True)
    w['sp']=norm(w.accepted_species).map(alias_table(a.names,d['q']))
    w['v']=w.raw_symmetry.map({'BiSymmetry':'zygomorphic','RadSymmetry':'actinomorphic'})
    q=w.note1.fillna('').str.strip().eq('')&w.note2.fillna('').str.strip().eq('')
    # A species with any annotated assignment is excluded altogether.
    T['wang_strict']=unique(w.loc[q],'sp','v').reindex(T.index).mask(T.index.isin(w.loc[~q,'sp']))
    print('unannotated Wang species',T.wang_strict.notna().sum(),flush=True)
    rows=[];cover=[]
    for S,ro in [(d['s'],'gift'),(W,'wcvp')]:
        panels=[(['wang'],'symmetry',{}),(['wang_strict'],'symmetry_unannotated_four_excluded',dict(strict=True)),(['wang'],'symmetry_direct_partners',dict(direct=True)),(['wang'],'symmetry_donor_regions_heldout',dict(donor=True)),(['merged_color','sym2'],'color_sym',{}),(['merged_color',AX[1],'sym2'],'color_form_sym',{}),(['nhm_corolla','tube','wang'],'nhm_corolla_tube_sym',{})]
        for axes,lab,kw in panels:
            r,c=analyze(T,d,S,axes,ro+'_'+lab,**kw);rows+=r;cover+=c
    # Aggregate per-island data only; no raw species rows.
    pd.DataFrame(cover).to_csv(out/'COVERAGE.csv',index=False)
    if not rows:return
    pd.DataFrame(rows).to_csv(out/'UNIT_METRICS.csv',index=False)
    z=report(rows);z['holm_diagnostic']=np.nan
    m=z.metric.isin(['family_increment_full','family_mutualism_minus_wood','family_interaction','raw_interaction'])&z.p_flip.notna()
    if m.any():z.loc[m,'holm_diagnostic']=holm(z.loc[m,'p_flip'])
    z.to_csv(out/'RESULTS.csv',index=False)
    print(z[z.metric.isin(['family_increment_full','family_mutualism_minus_wood','family_interaction','raw_interaction','family_both_directions','observed_bilateral_delta'])].to_string(index=False),flush=True)
def selftest():
    x=pd.DataFrame({'f':[0,1,1,1,0,1],'family':['A']*4+['B']*2,'poll':[1]*4+[0]*2,'am':[1]*6,'wood':[0,0,1,1,0,1]})
    m=family_models(x,2)
    for f in ['A','B']:
        key=(f,1 if f=='A' else 0,1)
        assert np.allclose(m['family'][1]((f,)),m['mutualism'][1](key))
    assert np.isclose(m['wood'][1](('A',0)).sum(),1)
    assert not np.allclose(m['wood'][1](('A',0)),m['family'][1](('A',)))
    assert np.allclose(m['family'][1](('B',)),m['wood'][1](('B',3)))
    print('v124 family-constant proxy and within-family contrast tests PASS')
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()
