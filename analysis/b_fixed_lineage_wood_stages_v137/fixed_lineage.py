"""Fixed independent continental taxon profile vs residual wood composition."""
import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_macro_stage_wood_lineages_v136'),str(ROOT/'b_macro_wood_reassembly_v135'),str(ROOT/'b_all_unit_wood_source_matching_v134'),str(ROOT/'b_dated_wood_origin_v120')]
from stages import regional
from macro import MIN, summary, freeze, build
ST=['arrival','endemic','range','endemic_adjusted','stage_diff','stage_diff_adjusted']

def roster(d,s,wood):
    q=d['q'];out={}
    for u,z in s.groupby('u'):
        rg=d['reg'].get(u)
        if pd.isna(rg):continue
        b=d['pool'][u];isl=set(z.sp)
        roles={'E':set(z.sp[z.end]),'A':set(z.sp[~z.end]),'C':set(b.sp)-isl,
               'N':set(b.sp[~b.wide])-isl,'W':set(b.sp[b.wide])-isl}
        frame={}
        for k,ids in roles.items():
            ix=pd.Index(sorted(ids));ix=ix[d['K'].reindex(ix).fillna(False).to_numpy()]
            x=q.reindex(ix)[['genus','family']].copy();x['wood']=wood.reindex(ix)
            frame[k]=x.dropna(subset=['wood','genus','family'])
        out[u]=(str(rg),roles,frame)
    return out

def values(F,p,clade,common,threshold=.5):
    roles={}
    for k,x in F.items():
        z=x[x[clade].isin(p.index)].copy()
        if common is not None:z=z[z[clade].isin(common)]
        if len(z)<MIN[k] or len(z)<threshold*len(x):return None
        z['profile']=z[clade].map(p);z['residual']=z.wood-z.profile
        roles[k]=z[['wood','profile','residual']].mean()
    a=roles['A']-roles['C'];e=roles['E']-roles['A'];r=roles['N']-roles['W']
    out=dict(zip(ST,[a,e,r,e-r,e-a,e-r-a]))
    for x in out.values():
        assert np.isclose(x.wood,x.profile+x.residual)
        x['profile_minus_residual']=x.profile-x.residual
    return out

def panel(d,rt,roster_label,clade,mode,wood,k,scenario):
    q=d['q'];cont=pd.Index(sorted(set(d['c'].sp)))
    cont=cont[d['K'].reindex(cont).fillna(False).to_numpy()]
    src=q.reindex(cont)[[clade]].copy();src['wood']=wood.reindex(cont);src=src.dropna()
    rows=[];cover=[]
    for reg in sorted({r for r,_,_ in rt.values()}):
        test=[u for u,(r,_,_) in rt.items() if r==reg]
        groups=['A','E'] if mode=='source_known' else list(MIN)
        purge=set().union(*(rt[u][1][g] for u in test for g in groups))
        train=src.loc[~src.index.isin(purge)];assert not set(train.index)&purge
        agg=train.groupby(clade).wood.agg(['size','mean']);p=agg['mean'][agg['size']>=k]
        for u in test:
            _,_,F=rt[u]
            for kinds in ['all_supported','common_taxa']:
                common=set.intersection(*(set(x[clade]) for x in F.values())) if kinds=='common_taxa' else None
                avail={r:int((x[clade].isin(p.index)&(x[clade].isin(common) if common is not None else True)).sum()) for r,x in F.items()}
                V=values(F,p,clade,common)
                cover.append(dict(roster=roster_label,scenario=scenario,marker=clade+'_'+mode+'_'+kinds,unit=u,region=reg,profile_taxa=len(p),training_species=len(train),pass_gate=V is not None,**{g+'_known':len(x) for g,x in F.items()},**{g+'_covered':n for g,n in avail.items()}))
                if V is None:continue
                for st,y in V.items():
                    for metric,value in y.items():
                        rows.append(dict(roster=roster_label,scenario=scenario,marker=clade+'_'+mode+'_'+kinds,unit=u,region=reg,km=d['at'].km.get(u),area=d['at'].area.get(u),metric=st+'_'+metric,value=float(100*value)))
    return rows,cover

def main():
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);rs=freeze(d,out);R=[];C=[]
    for label,s in rs.items():
        rt=roster(d,s,d['wd'])
        for clade,mode,k in [('genus','speciesheld',3),('family','speciesheld',15),('genus','source_known',3),('genus','speciesheld',2)]:
            scenario='min2' if k==2 else 'primary'
            r,c=panel(d,rt,label,clade,mode,d['wd'],k,scenario);R+=r;C+=c
            print('PANEL',label,clade,mode,k,'scored',len({x['unit'] for x in r}),'regions',len({x['region'] for x in r}),flush=True)
    f=pd.DataFrame(R);c=pd.DataFrame(C);c.to_csv(out/'PROFILE_COVERAGE.csv',index=False)
    if f.empty:print('SUPPORT_STOP',flush=True);return
    # Exact matched support: all scenarios use same profile and fixed roster within panel.
    nh=f[(f.scenario=='primary')&f.unit.ne('HAW')].copy();nh['scenario']='no_Hawaii'
    f=pd.concat([f,nh],ignore_index=True);f.to_csv(out/'UNIT_FIXED_PROFILE.csv',index=False)
    tab=summary(f);tab.to_csv(out/'FIXED_PROFILE_SUMMARY.csv',index=False)
    key=f[f.metric.str.startswith(('arrival_','endemic_adjusted_','stage_diff_adjusted_'))]
    reg,geo=regional(key);reg.to_csv(out/'REGION_PROFILE_SUMMARY.csv',index=False);geo.to_csv(out/'WITHIN_REGION_PROFILE_GEOGRAPHY.csv',index=False)
    print('PRIMARY WCVP',tab[(tab.roster=='WCVP')&(tab.scenario=='primary')&tab.metric.str.startswith(('arrival_','endemic_adjusted_','stage_diff_adjusted_'))].to_string(index=False),flush=True)
    print('NO causal evolution: fixed mainland taxon profile contribution and residual departure on matched support.',flush=True)
if __name__=='__main__':main()
