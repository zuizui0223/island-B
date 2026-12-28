"""v127: audit symmetry label conservation and adversarial error sensitivity."""
import argparse,sys,zipfile,math
from pathlib import Path
import numpy as np
import pandas as pd
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'b_expanded_floral_reassembly_v123'),str(base/'b_stage_floral_family_v124'),str(base/'b_exact_floral_turnover_v125')]
from run import build,load_traits,alias_table,norm,unique
from check import full_roster,MIN
from turnover import add_clean

def independent_reference(a,d,T):
    alias=alias_table(a.names,d['q']);resolve=lambda x:norm(x).map(alias)
    f=pd.read_csv(a.flower,dtype=str,low_memory=False)
    f=f[f.trait_name.eq('floral_symmetry')&f.resolution_status.eq('resolved')&f.classification.isin(['single_independent_lineage','independent_source_agreement'])&f.selected_quality.str.lower().isin(['high','medium'])&f.multistate.str.lower().isin(['false','0'])].copy()
    # Reject all rows with any Wang evidence identity in provenance rather than assume independence.
    meta=['source_lineages','source_groups']
    assert set(meta)<=set(f)
    mark=f[meta].fillna('').agg(' '.join,axis=1).str.contains(r'wang|adg2555|ghx3ffbrh|6547106',case=False,regex=True)
    print('direct reference audit rows',len(f),'Wang-linked excluded',int(mark.sum()),flush=True)
    f=f.loc[~mark].copy();f['sp']=resolve(f.accepted_species);f['v']=f.normalized_value.str.strip().str.lower()
    f=f[f.v.isin(['actinomorphic','zygomorphic'])]
    T['direct_ref']=unique(f,'sp','v').reindex(T.index)
    # NHM source text and AusTraits perianth records are separate corroboration,
    # not certified independent observations or interchangeable endpoints.
    n=pd.read_csv(a.nhm,dtype=str,low_memory=False);n.columns=n.columns.str.strip().str.lower()
    n['sp']=resolve(n.taxon);print('NHM symmetry labels',n['flower symmetry'].value_counts().head(30).to_dict(),flush=True)
    n['v']=n['flower symmetry'].str.strip().str.lower().map({'actinomorphic':'actinomorphic','radial':'actinomorphic','radial symmetry':'actinomorphic','zygomorphic':'zygomorphic','bilateral':'zygomorphic','bilateral symmetry':'zygomorphic'})
    T['nhm_sym_ref']=unique(n,'sp','v').reindex(T.index)
    # Published AusTraits 5.0.0 pinned file. Keep floral perianth endpoint separate.
    with zipfile.ZipFile(a.aus) as z:
        names=[i for i in z.namelist() if Path(i).name.lower()=='traits.csv']
        assert len(names)==1
        rows=[]
        with z.open(names[0]) as g:
            for chunk in pd.read_csv(g,dtype=str,usecols=['taxon_name','trait_name','value','dataset_id'],chunksize=150000):
                rows.append(chunk[chunk.trait_name.eq('flower_perianth_symmetry')])
        u=pd.concat(rows,ignore_index=True)
    print('AusTraits perianth labels',u.value.value_counts().head(30).to_dict(),'datasets',u.dataset_id.nunique(),flush=True)
    u['sp']=resolve(u.taxon_name);u['v']=u.value.str.strip().str.lower().map({'actinomorphic_general':'actinomorphic','actinomorphic_rotational':'actinomorphic','actinomorphic_strictly_polysymmetric':'actinomorphic','actinomorphic_spiral':'actinomorphic','zygomorphic':'zygomorphic'})
    T['aus_perianth']=unique(u,'sp','v').reindex(T.index)
    T['wang5']=T.wang_strict.mask(T.family.eq('Cyperaceae'))
    print('reference coverage',T[['direct_ref','nhm_sym_ref','aus_perianth','wang5']].notna().sum().to_dict(),flush=True)
    return T

def audit(T,d):
    D=[];G=[];rng=np.random.default_rng(127)
    island=set(d['s'].sp)
    for ref in ['direct_ref','nhm_sym_ref','aus_perianth']:
        for pub in ['wang','wang_strict','wang5']:
            x=T.dropna(subset=[ref,pub,'genus','family']).copy()
            for scope,mask in [('all',np.ones(len(x),bool)),('gift_island',x.index.isin(island)),('other',~x.index.isin(island))]:
                z=x.loc[mask,[ref,pub,'genus','family']].copy()
                z['r']=z[ref].eq('zygomorphic').astype(int);z['w']=z[pub].eq('zygomorphic').astype(int)
                if z.empty:continue
                n=len(z);err=int(z.r.ne(z.w).sum())
                D.append(dict(reference=ref,publisher=pub,scope=scope,species=n,agree=n-err,disagree=err,ref_radial=int(z.r.eq(0).sum()),ref_bilateral=int(z.r.eq(1).sum()),wang_false_radial=int((z.r.eq(1)&z.w.eq(0)).sum()),wang_false_bilateral=int((z.r.eq(0)&z.w.eq(1)).sum())))
                print('LABEL_AUDIT',D[-1],flush=True)
                for clade in ['genus','family']:
                    v=z.groupby(clade).agg(n=('r','size'),r=('r','sum'),w=('w','sum'))
                    v=v[v.n>=2].copy();v['pairs']=v.n*(v.n-1)/2
                    v['dr']=v.r*(v.n-v.r)/v.pairs;v['dw']=v.w*(v.n-v.w)/v.pairs
                    for typ,h in [('all_multispecies',v),('reference_variable',v[v.dr>0])]:
                        if h.empty:continue
                        delta=(h.dw-h.dr).to_numpy();K=len(delta)
                        # Conditional on observed taxa and records. No generalization to unobserved species.
                        if K>=10:
                            means=delta[rng.integers(0,K,size=(1999,K))].mean(axis=1)
                            lo,hi=np.quantile(means,[.025,.975])
                        else:lo=hi=np.nan
                        r=dict(reference=ref,publisher=pub,scope=scope,clade=clade,groups=K,subset=typ,ref_mean_disagree=h.dr.mean(),wang_mean_disagree=h.dw.mean(),difference=delta.mean(),lo=lo,hi=hi,pairweighted_ref=np.average(h.dr,weights=h.pairs),pairweighted_wang=np.average(h.dw,weights=h.pairs),wang_constant_when_ref_variable=int(((h.dr>0)&(h.dw==0)).sum()))
                        G.append(r)
                        if scope=='all' and clade=='genus':print('GENUS_AUDIT',r,flush=True)
    return D,G

def coeff(a,b,t,L):
    # coefficients on each species for total vs between-/within-taxon binary share.
    na=np.bincount(t[a],minlength=L);nb=np.bincount(t[b],minlength=L)
    pa=na/len(a);pb=nb/len(b);diff=pb-pa
    M=len(t);total=np.zeros(M);between=np.zeros(M)
    total[a]-=1/len(a);total[b]+=1/len(b)
    both=(na>0)&(nb>0)
    wa=np.zeros(L);wb=np.zeros(L)
    wa[both]=diff[both]/(2*na[both]);wb[both]=diff[both]/(2*nb[both])
    wa[(na>0)&(nb==0)]=-1/len(a);wb[(nb>0)&(na==0)]=1/len(b)
    between[a]+=wa[t[a]];between[b]+=wb[t[b]]
    return np.array([total,between,total-between])

def bounds(c,y,unlocked,groups,q):
    v=float(c@y);lo=hi=v;change=c*(1-2*y)
    if q==0:return v,v,v
    for g in groups:
        ix=g[unlocked[g]]
        m=min(int(math.ceil(q*len(g))),len(ix))
        if m==0:continue
        a=change[ix]
        pos=a[a>0];neg=a[a<0]
        # Each role can use up to the budget, not required to change all labels.
        hi+=np.sort(pos)[-m:].sum();lo+=np.sort(neg)[:m].sum()
    return v,float(lo),float(hi)

def stress(T,d,S,axis,clade,ro):
    # Five role sets: C=N union W. Use mutually exclusive role budgets A/E/N/W.
    x=T.loc[d['K'].reindex(T.index).fillna(False)].dropna(subset=[axis,clade])
    typed=set(x.index);rows=[];coverage=[]
    for u,z in S.groupby('u'):
        rg=d['reg'].get(u)
        if pd.isna(rg):continue
        b=d['pool'][u];ids={'A':set(z.sp[~z.end]),'E':set(z.sp[z.end]),'C':set(b.sp),'N':set(b.sp[~b.wide]),'W':set(b.sp[b.wide])}
        for g in ['C','N','W']:ids[g]-=ids['A']|ids['E']
        rr={g:sorted(v&typed) for g,v in ids.items()}
        gate=all(len(rr[g])>=m for g,m in MIN.items());coverage.append(dict(roster=ro,axis=axis,clade=clade,unit=u,region=str(rg),gate=gate,**{g:len(v) for g,v in rr.items()}))
        if not gate:continue
        assert set(rr['C'])==set(rr['N'])|set(rr['W'])
        j=pd.Index(sorted(set().union(*(set(v) for v in rr.values()))))
        ix={g:j.get_indexer(v) for g,v in rr.items()};x0=x.loc[j]
        groups=[ix[g] for g in ['A','E','N','W']]
        assert len(np.unique(np.concatenate(groups)))==len(j)==sum(map(len,groups))
        t,L=pd.factorize(x0[clade]);L=len(L)
        raw=x0[axis].eq('zygomorphic').to_numpy(float)
        lock=x0.direct_ref.notna().to_numpy();y=np.where(lock,x0.direct_ref.eq('zygomorphic').to_numpy(float),raw)
        a=coeff(ix['C'],ix['A'],t,L)
        e=coeff(ix['A'],ix['E'],t,L)-coeff(ix['W'],ix['N'],t,L)
        for stage,c in [('arrival',a),('endemic_adjusted',e)]:
            # Use original publisher direction for comparisons across direct override and stress scenarios.
            obs=float(c[0]@raw);sg=np.sign(obs) if abs(obs)>1e-12 else 0.
            mets={'signed_total':c[0],'aligned_total':sg*c[0],'aligned_tax_turnover':sg*c[1],'aligned_within':sg*c[2],'aligned_tax_advantage':sg*(c[1]-c[2])}
            for met,v in mets.items():
                rawvalue=float(v@raw)
                for q in [0,.01,.02,.05,.10]:
                    center,lo,hi=bounds(v,y,~lock,groups,q)
                    rows.append(dict(roster=ro,axis=axis,clade=clade,unit=u,region=str(rg),stage=stage,metric=met,error_budget=q,original=rawvalue,direct_override=center,lower=lo,upper=hi,validated_fraction=lock.mean(),changed_fraction=(y!=raw).mean()))
    print('STRESS_PANEL',ro,axis,clade,'units',sum(c['gate'] for c in coverage),flush=True)
    return rows,coverage

def summarize(R):
    z=R.groupby(['roster','axis','clade','stage','metric','error_budget']).agg(units=('unit','nunique'),regions=('region','nunique'),original=('original','mean'),direct_override=('direct_override','mean'),lower=('lower','mean'),upper=('upper','mean'),validated_fraction=('validated_fraction','mean'),changed_fraction=('changed_fraction','mean')).reset_index()
    z['support']=(z.units>=15)&(z.regions>=6)
    return z

def main():
    p=argparse.ArgumentParser()
    for k in ['pre','wgs','geo','isl','gift','flower','wang','names','nhm','aus','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);T=independent_reference(a,d,add_clean(a,d,load_traits(a,d)));W=full_roster(d)
    A,G=audit(T,d);pd.DataFrame(A).to_csv(out/'LABEL_AUDIT.csv',index=False);pd.DataFrame(G).to_csv(out/'WITHIN_TAXON_AUDIT.csv',index=False)
    R=[];C=[]
    for S,ro in [(W,'wcvp'),(d['s'],'gift')]:
        for axis in ['wang','wang5']:
            for clade in ['family','genus']:
                r,c=stress(T,d,S,axis,clade,ro);R+=r;C+=c
    pd.DataFrame(C).to_csv(out/'COVERAGE.csv',index=False)
    if not R:return
    df=pd.DataFrame(R);df.to_csv(out/'UNIT_BOUNDS.csv',index=False);z=summarize(df);z.to_csv(out/'BOUNDS.csv',index=False)
    print(z[z.support&z.metric.isin(['signed_total','aligned_tax_advantage'])].to_string(index=False),flush=True)

def selftest():
    from itertools import combinations
    from turnover import decomp
    t=np.array([0,0,1,1,2,3,1,0])
    y=np.array([0,1,0,1,1,0,0,1.])
    a=np.array([0,1,2,4]);b=np.array([3,5,6,7]);c=coeff(a,b,t,4)
    def tab(ids):
        return np.bincount(t[ids]*2+y[ids].astype(int),minlength=8).reshape(4,1,2)
    d=decomp(tab(a),tab(b),False)
    assert np.allclose(c@y,[d[k][1] for k in ['total','tax_turnover','within_taxon']])
    assert np.allclose(c[0],c[1]+c[2])
    unlock=np.array([True,False,True,True,True,True,True,True])
    v,lo,hi=bounds(c[1],y,unlock,[a,b],.25)
    vals=[]
    for aa in [()]+[(i,) for i in a if unlock[i]]:
        for bb in [()]+[(i,) for i in b if unlock[i]]:
            yy=y.copy()
            for i in aa+bb:yy[i]=1-yy[i]
            vals.append(c[1]@yy)
    assert np.allclose([lo,hi],[min(vals),max(vals)])
    print('v127 exact binary decomposition and brute-force adversarial bounds PASS')
if __name__=='__main__':
    if '--self-test' in sys.argv:selftest()
    else:main()
