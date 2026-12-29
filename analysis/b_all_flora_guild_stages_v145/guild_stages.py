"""Independent continental documented-guild profiles projected on all-flora roles.
No floral trait availability filter; not observed visitor service on islands."""
import argparse,sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d) for d in ['b_expanded_floral_reassembly_v123','b_macro_wood_reassembly_v135','b_macro_stage_wood_lineages_v136','b_floral_guild_projection_v144']]
GUILD=['bombus_share','nonbombus_share','breadth']
MIN={'E':10,'A':20,'C':30,'N':10,'W':10}
def roles(d,S):
    out={}
    for u,z in S.groupby('u'):
        rg=d['reg'].get(u)
        if pd.isna(rg):continue
        b=d['pool'][u];isl=set(z.sp)
        out[u]=(str(rg),{'A':set(z.sp[~z.end]),'E':set(z.sp[z.end]),'C':set(b.sp)-isl,'N':set(b.sp[~b.wide])-isl,'W':set(b.sp[b.wide])-isl})
    return out

def profile(x,clade,k):
    g=x.groupby(clade)[GUILD+['wood']];n=g.count()
    wood_min=15 if clade=='family' else 3
    p=g.mean().loc[n[GUILD].ge(k).all(axis=1)&n.wood.ge(wood_min)].dropna()
    if len(p)<5:return None
    # Linear descriptive association with wood on independent continental taxa.
    w=p.wood-p.wood.mean();den=float(w@w)
    F=p[GUILD]
    slope=(F.mul(w,axis=0).sum()/den if den>1e-12 else pd.Series(0.,index=GUILD))
    linked=pd.DataFrame(w.to_numpy()[:,None]*slope.to_numpy()[None,:],index=p.index,columns=GUILD)
    out=pd.concat({'raw':F,'wood_linked':linked,'wood_independent':F-linked},axis=1)
    return out

def unit(T,p,clade,rs,typed):
    res={};cov={}
    for r in MIN:
        z=T.loc[sorted(rs[r]&typed),clade].dropna()
        a=z[z.isin(p.index)]
        cov[r+'_total']=len(z);cov[r+'_covered']=len(a)
        if len(a)<MIN[r] or len(a)<.5*len(z):continue
        counts=a.value_counts();q=p.loc[counts.index]
        mean=q.mean();weighted=q.mul(counts/counts.sum(),axis=0).sum()
        res[r]=pd.concat({'presence':mean,'concentration':weighted-mean,'total':weighted})
    if len(res)!=5:return None,cov
    a=res['A']-res['C'];e=res['E']-res['A'];v=res['N']-res['W']
    out=dict(arrival=a,endemic_raw=e,range=v,endemic_adjusted=e-v,stage_diff_adjusted=e-v-a)
    for q in out.values():
        assert np.allclose(q['presence']+q['concentration'],q['total'])
        for k in ['presence','concentration','total']:
            assert np.allclose(q[k]['raw'],q[k]['wood_linked']+q[k]['wood_independent'])
    return out,cov

def panel(T,d,S,clade,k,mode,ro,scenario):
    rt=roles(d,S);typed=set(T.index);source=typed&set(d['c'].sp)
    R=[];C=[]
    for rg in sorted({r for r,_ in rt.values()}):
        test=[u for u,(r,_) in rt.items() if r==rg]
        groups=list(MIN) if mode=='speciesheld' else ['A','E']
        purge=set().union(*(rt[u][1][g] for u in test for g in groups));train=source-purge
        assert not train&purge
        p=profile(T.loc[sorted(train)],clade,k)
        if p is None:continue
        for u in test:
            out,cov=unit(T,p,clade,rt[u][1],typed)
            key=dict(roster=ro,scenario=scenario,marker=clade+'_'+mode,unit=u,region=rg)
            C.append(dict(**key,gate=out is not None,profile_taxa=len(p),**cov))
            if out is None:continue
            for st,q in out.items():
                for (component,variant,trait),value in q.items():
                    R.append(dict(**key,km=d['at'].km.get(u),area=d['at'].area.get(u),metric='_'.join([st,trait,variant,component]),value=float(value*(1 if trait=='breadth' else 100))))
    print('PANEL',ro,scenario,clade,mode,'units',len({x['unit'] for x in R}),'regions',len({x['region'] for x in R}),flush=True)
    return R,C

def selftest():
    x=pd.DataFrame({'family':np.repeat(list('abcde'),15),'wood':np.repeat(np.linspace(0,1,5),15)})
    x['bombus_share']=x.wood;x['nonbombus_share']=1-x.wood;x['breadth']=2.
    p=profile(x,'family',5)
    assert p is not None and np.allclose(p['wood_independent'].bombus_share,.5)
    x.index=[str(i) for i in range(len(x))]
    rs={g:set(x.index) for g in MIN};out,cov=unit(x,p,'family',rs,set(x.index))
    assert out is not None and np.allclose(out['stage_diff_adjusted'],0)
    print('v145 all-flora guild and exact decomposition self-test PASS')
def main():
    from run import alias_table
    from macro import build,freeze,summary
    from stages import regional
    from guilds import collect,panels
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','names','globi','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);S=freeze(d,out)
    q=d['q'][['genus','family']].copy();q['wood']=d['wd'];q=q.loc[d['K'].reindex(q.index).fillna(False)]
    aliases=alias_table(a.names,d['q']);source=set(q.index)&set(d['c'].sp)
    raw=collect(a.globi,aliases,source)
    R=[];C=[]
    for scenario,g in panels(raw).items():
        print('GUILD_PANEL',scenario,len(g),flush=True);T=q.join(g[GUILD])
        for ro,s in S.items():
            for clade,k,mode in [('family',5,'speciesheld'),('genus',3,'speciesheld'),('genus',3,'source_known')]:
                r,c=panel(T,d,s,clade,k,mode,ro,scenario);R+=r;C+=c
    pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False)
    if not R:print('SUPPORT_STOP');return
    f=pd.DataFrame(R);nh=f[(f.scenario=='all')&f.unit.ne('HAW')].copy();nh['scenario']='no_Hawaii'
    f=pd.concat([f,nh],ignore_index=True);f.to_csv(out/'UNIT_GUILD_STAGES.csv',index=False)
    z=summary(f);z.to_csv(out/'RESULTS.csv',index=False)
    key=f[f.metric.str.endswith(('raw_total','wood_independent_total'))]
    rr,gg=regional(key);rr.to_csv(out/'REGION.csv',index=False);gg.to_csv(out/'WITHIN_REGION.csv',index=False)
    print('PRIMARY',z[(z.roster=='WCVP')&z.metric.str.endswith(('raw_total','wood_independent_total'))&z.metric.str.startswith(('arrival','endemic_adjusted','stage_diff_adjusted'))].to_string(index=False),flush=True)
    print('Projected continental documented guild profiles on all-flora taxon compositions; actual local pollination was not measured.',flush=True)
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()
