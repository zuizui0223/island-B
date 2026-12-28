"""v125 exact taxonomic/functional composition accounting, no prediction or causal inference."""
import argparse,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'b_expanded_floral_reassembly_v123'),str(base/'b_stage_floral_family_v124')]
from run import build,load_traits,alias_table,norm,unique,consensus,holm
from check import full_roster,FOUR,MIN

def div(a,b):return np.divide(a,b,out=np.zeros_like(a,dtype=float),where=b!=0)
def means(a):return div(a,a.sum(axis=-1,keepdims=True))
def matched_means(a,b):
    x,y=means(a),means(b)
    return np.where(a.sum(axis=-1,keepdims=True)>0,x,y),np.where(b.sum(axis=-1,keepdims=True)>0,y,x)

def decomp(a,b,filters):
    # Arrays taxon x joint predictor profile x floral category. One weight per species.
    f0=a.sum(axis=1);f1=b.sum(axis=1)
    p0=f0.sum(axis=1)/a.sum();p1=f1.sum(axis=1)/b.sum()
    mid=(p0+p1)/2
    m0,m1=matched_means(f0,f1);common=(p0>0)&(p1>0)
    total=b.sum(axis=(0,1))/b.sum()-a.sum(axis=(0,1))/a.sum()
    tax=((p1-p0)[:,None]*(m0+m1)/2).sum(axis=0)
    within=(mid[:,None]*(m1-m0)).sum(axis=0)
    assert np.allclose(total,tax+within,atol=1e-10)
    res={'total':total,'tax_turnover':tax,'within_taxon':within}
    if filters:
        def B(a,b):
            q0=div(a.sum(axis=-1),a.sum(axis=(1,2))[:,None])
            q1=div(b.sum(axis=-1),b.sum(axis=(1,2))[:,None])
            x,y=matched_means(a,b)
            # Analytic expectation when profile and flower label are independent
            # given the observed role x taxon margins. Empty cells treated identically.
            z0=np.broadcast_to(m0[:,None,:],a.shape);z1=np.broadcast_to(m1[:,None,:],b.shape)
            nx=np.where(a.sum(axis=-1,keepdims=True)>0,z0,z1)
            ny=np.where(b.sum(axis=-1,keepdims=True)>0,z1,z0)
            w=(mid*common)[:,None,None]*(q1-q0)[:,:,None]/2
            raw=(w*(x+y)).sum(axis=(0,1))
            null=(w*(nx+ny)).sum(axis=(0,1))
            return raw-null,raw,null
        L=a.shape[0];K=a.shape[-1]
        M=B(a.reshape(L,4,2,K).sum(axis=2),b.reshape(L,4,2,K).sum(axis=2))
        W=B(a.reshape(L,4,2,K).sum(axis=1),b.reshape(L,4,2,K).sum(axis=1))
        F=B(a,b)
        sm=(M[0]+F[0]-W[0])/2
        sw=(W[0]+F[0]-M[0])/2
        res.update(mutualism=sm,wood=sw,profile_excess=F[0],profile_raw=F[1],profile_null=F[2],within_residual=within-sm-sw)
        assert np.allclose(total,tax+sm+sw+res['within_residual'],atol=1e-10)
    return res

def add_clean(a,d,T):
    aliases=alias_table(a.names,d['q'])
    resolve=lambda x:norm(x).map(aliases)
    f=pd.read_csv(a.flower,dtype=str,low_memory=False)
    allow={'flower_primary_color':['white','yellow_orange','red_pink','blue_purple','green_brown_inconspicuous'],
           'floral_form':['open_radial','brush_puff','composite_head','tubular','bell_campanulate','funnel_trumpet','urn_urceolate','bilabiate','salverform','papilionaceous','spurred','other_described'],
           'floral_symmetry':['actinomorphic','zygomorphic'],
           'tube_depth_class':['absent_or_open','shallow','intermediate','deep']}
    f=f[f.trait_name.isin(allow)&f.resolution_status.eq('resolved')&f.classification.isin(['single_independent_lineage','independent_source_agreement'])&f.selected_quality.str.lower().isin(['high','medium'])&f.multistate.str.lower().isin(['false','0'])].copy()
    f['sp']=resolve(f.accepted_species)
    f['value']=f.normalized_value.str.strip().str.lower()
    names={'flower_primary_color':'clean_color_direct','floral_form':'clean_form','floral_symmetry':'clean_sym_direct','tube_depth_class':'depth'}
    for k,vals in allow.items():T[names[k]]=unique(f[f.trait_name.eq(k)&f.value.isin(vals)],'sp','value').reindex(T.index)
    T['clean_color']=consensus(T.clean_color_direct,T.nhm_color)
    T['clean_sym']=consensus(T.clean_sym_direct,T.wang)
    w=pd.read_csv(a.wang,dtype=str,low_memory=False)
    w['sp']=resolve(w.accepted_species);w['v']=w.raw_symmetry.map({'BiSymmetry':'zygomorphic','RadSymmetry':'actinomorphic'})
    good=w.note1.fillna('').str.strip().eq('')&w.note2.fillna('').str.strip().eq('')
    T['wang_strict']=unique(w[good],'sp','v').reindex(T.index).mask(T.index.isin(w.loc[~good,'sp'])|T.family.isin(FOUR))
    print('v125 clean traits',T[[*names.values(),'clean_color','clean_sym','wang_strict']].notna().sum().to_dict(),flush=True)
    return T

def runpanel(T,d,S,axes,clade,filters,label):
    req=axes+[clade]+(['poll_exp','am_exp','wood'] if filters else [])
    x=T.loc[d['K'].reindex(T.index).fillna(False)].dropna(subset=req).copy()
    if x.empty:return [],[]
    cats=sorted(set(map(tuple,x[axes].itertuples(index=False,name=None))))
    cid={k:i for i,k in enumerate(cats)};K=len(cats)
    x['f']=[cid[k] for k in x[axes].itertuples(index=False,name=None)]
    x['t']=pd.factorize(x[clade],sort=True)[0]
    x['p']=(4*x.poll_exp+2*x.am_exp+x.wood).astype(int) if filters else 0
    # p=2*(2*poll+am)+wood; each factor state is binary.
    P=8 if filters else 1
    typed=set(x.index);eligible=set(d['K'][d['K']].index)
    rows=[];coverage=[]
    for u,z in S.groupby('u'):
        rg=d['reg'].get(u)
        if pd.isna(rg):continue
        b=d['pool'][u];ids={'A':set(z.sp[~z.end]),'E':set(z.sp[z.end]),'C':set(b.sp),'N':set(b.sp[~b.wide]),'W':set(b.sp[b.wide])}
        for k in ('C','N','W'):ids[k]-=ids['A']|ids['E']
        ro={k:sorted(v&typed) for k,v in ids.items()}
        gate=all(len(ro[k])>=m for k,m in MIN.items())
        coverage.append(dict(panel=label,unit=u,region=str(rg),gate=gate,**{k+'_typed':len(v) for k,v in ro.items()},**{k+'_total':len(v&eligible) for k,v in ids.items()}))
        if not gate:continue
        subset=x.loc[sorted(set().union(*(set(v) for v in ro.values()))),['t','p','f']].copy()
        subset['t']=pd.factorize(subset.t,sort=True)[0];L=subset.t.nunique()
        def counts(v):
            a=subset.loc[v]
            idx=(a.t.to_numpy()*P+a.p.to_numpy())*K+a.f.to_numpy()
            return np.bincount(idx,minlength=L*P*K).reshape(L,P,K)
        tab={g:counts(v) for g,v in ro.items()}
        a=decomp(tab['C'],tab['A'],filters);e=decomp(tab['A'],tab['E'],filters);c=decomp(tab['W'],tab['N'],filters)
        adj={k:e[k]-c[k] for k in e}
        def emit(st,metric,val):
            rows.append(dict(panel=label,unit=u,region=str(rg),stage=st,metric=metric,value=float(val)))
        scores={}
        for st,vs in [('arrival',a),('endemic_raw',e),('mainland_range',c),('endemic_adjusted',adj)]:
            y=vs['total'];n=np.linalg.norm(y)
            emit(st,'total_variation',.5*np.abs(y).sum())
            for k,v in vs.items():
                # Projection on observed unit contrast: signed, additive, no division by a tiny squared norm.
                scores[st,k]=float(y@v/n) if n>1e-12 else 0.
                emit(st,'aligned_'+k,scores[st,k])
                if axes in (['wang'],['wang_strict'],['clean_sym'],['clean_sym_direct']):
                    j=cid.get(('zygomorphic',))
                    if j is not None:emit(st,'bilateral_'+k,v[j])
                if axes==['depth']:
                    j=cid.get(('deep',))
                    if j is not None:emit(st,'deep_'+k,v[j])
            assert np.isclose(scores[st,'total'],n)
            if filters:emit(st,'aligned_mutualism_minus_wood',scores[st,'mutualism']-scores[st,'wood'])
        if filters:
            v=scores['arrival','mutualism']-scores['arrival','wood']-scores['endemic_adjusted','mutualism']+scores['endemic_adjusted','wood']
            emit('interaction','aligned_mutualism_arrival_wood_endemic',v)
    print(label,'gate',sum(c['gate'] for c in coverage),'scored',len(set(r['unit'] for r in rows)),'regions',len(set(r['region'] for r in rows)),flush=True)
    return rows,coverage

def summarize(R):
    o=[];rng=np.random.default_rng(125)
    for (panel,stage,metric),z in R.groupby(['panel','stage','metric']):
        y=z.value.to_numpy();r=z.region.to_numpy();regs=sorted(set(r));G=len(regs);N=len(y)
        rec=dict(panel=panel,stage=stage,metric=metric,units=N,regions=G,status='support_stop')
        if N>=15 and G>=6:
            mu=y.mean();sums=np.array([y[r==g].sum() for g in regs]);sizes=np.array([(r==g).sum() for g in regs])
            se=np.sqrt(((sums-mu*sizes)**2).sum()*G/(G-1))/N
            hw=t.ppf(.975,G-1)*se
            loo=(sums.sum()-sums)/(N-sizes)
            rec.update(mean=mu,lo=mu-hw,hi=mu+hw,loo_min=loo.min(),loo_max=loo.max(),status='estimated')
            # Only signed focal diagnostic contrasts; nonnegative norms are not hypotheses.
            focal=(metric.startswith(('bilateral_','deep_')) or metric in ['aligned_mutualism_minus_wood','aligned_mutualism_arrival_wood_endemic'])
            if focal and stage in ['arrival','endemic_adjusted','interaction']:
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
    axes_list=[['wang'],['wang_strict'],['clean_sym_direct'],['clean_color'],['clean_form'],['depth'],['tube'],['clean_color','clean_sym'],['depth','clean_sym'],['clean_color','clean_form','clean_sym'],['nhm_corolla','tube','wang']]
    R=[];C=[]
    for S,ro in [(d['s'],'gift'),(W,'wcvp')]:
        for axes in axes_list:
            for clade in ['family','genus'] if axes in [['wang'],['wang_strict'],['depth']] else ['family']:
                for filters in [False,True]:
                    label='_'.join([ro,'+'.join(axes),clade,'partners' if filters else 'traits'])
                    rows,c=runpanel(T,d,S,axes,clade,filters,label);R+=rows;C+=c
    pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False)
    if not R:return
    df=pd.DataFrame(R);df.to_csv(out/'UNIT_METRICS.csv',index=False)
    z=summarize(df)
    z['holm']=np.nan
    m=z.p_flip.notna() if 'p_flip' in z else pd.Series(False,index=z.index)
    if m.any():z.loc[m,'holm']=holm(z.loc[m,'p_flip'])
    z.to_csv(out/'RESULTS.csv',index=False)
    focal=z.status.eq('estimated')&z.stage.isin(['arrival','endemic_adjusted','interaction'])&z.metric.isin(['bilateral_total','bilateral_tax_turnover','bilateral_within_taxon','bilateral_mutualism','bilateral_wood','deep_total','deep_tax_turnover','deep_within_taxon','aligned_mutualism_arrival_wood_endemic','aligned_tax_turnover','aligned_within_taxon','aligned_profile_excess'])
    print(z.loc[focal].to_string(index=False),flush=True)

def selftest():
    rng=np.random.default_rng(125)
    a=rng.integers(0,4,(5,8,3));b=rng.integers(0,4,(5,8,3));a[0]=0;b[1]=0
    d=decomp(a,b,True);assert np.allclose(d['total'],d['tax_turnover']+d['mutualism']+d['wood']+d['within_residual'])
    assert np.allclose(d['total'],-decomp(b,a,True)['total'])
    assert np.allclose(d['profile_excess'],d['mutualism']+d['wood'])
    # Independent role x family margins: profile association excess exactly zero.
    a=np.array([[[2,4],[3,6],[4,8],[1,2],[2,4],[3,6],[4,8],[1,2]]])
    b=np.array([[[3,3],[0,0],[5,5],[1,1],[0,0],[3,3],[4,4],[1,1]]])
    assert np.allclose(decomp(a,b,True)['profile_excess'],0)
    # Same-family changes wholly within, exclusive taxa wholly turnover.
    assert np.allclose(decomp(a,b,True)['tax_turnover'],0)
    a=np.zeros((2,8,2));b=a.copy();a[0,0,0]=2;b[1,7,1]=3
    d=decomp(a,b,True);assert np.allclose(d['total'],d['tax_turnover']);assert np.allclose(d['within_taxon'],0)
    print('v125 exact identity, empty cells, symmetry, null margin, missing taxa PASS')

if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()
