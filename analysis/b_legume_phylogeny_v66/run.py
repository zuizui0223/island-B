import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import t
from Bio import Phylo
import importlib.util
_spec=importlib.util.spec_from_file_location('v65',Path(__file__).resolve().parents[1]/'b_legume_specificity_v65'/'run.py')
v65=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(v65)
SUB={'PAPILIONOIDEAE','CAESALPINIOIDEAE','DETARIOIDEAE','CERCIDOIDEAE','DIALIOIDEAE','DUPARQUETIOIDEAE'}
def match_tree(tree, aliases, last=False):
    amap=v65.unanimous(aliases,'accepted_species','acc')
    accepted=set(aliases.acc); choices={}
    for tip in tree.get_terminals():
        s=tip.name.split('_')
        if len(s)<3 or s[0] not in SUB:continue
        name=' '.join(s[1:3])
        acc=name if name in accepted else amap.get(name)
        if acc is None or pd.isna(acc):continue
        choices.setdefault(acc,[]).append((name!=acc,tip.name,tip,s[0]))
    return {a:sorted([z for z in vals if z[0]==min(v[0] for v in vals)], key=lambda z:z[1])[(-1 if last else 0)] for a,vals in choices.items()}
def covariance(tree,matches,names):
    ix={matches[a][2]:i for i,a in enumerate(names)}
    n=len(ix); C=np.zeros((n,n))
    def walk(node):
        if node in ix: ids=[ix[node]]
        else: ids=[i for child in node.clades for i in walk(child)]
        if node is not tree.root and ids:
            b=node.branch_length
            assert b is not None and np.isfinite(b) and b>=0,(node.name,b)
            C[np.ix_(ids,ids)]+=b
        return ids
    assert len(walk(tree.root))==n
    assert np.all(np.diag(C)>0)
    d=np.sqrt(np.diag(C)); C=C/d[:,None]/d[None,:]
    return C
def pgls(y,X,C,lam=None):
    y=np.asarray(y,float);X=np.asarray(X,float);n,k=X.shape
    assert n>k and np.linalg.matrix_rank(X)==k
    grid=[lam] if lam is not None else [*np.arange(0,1,.05),.99]
    best=None
    for l in grid:
        L=cholesky(l*C+(1-l)*np.eye(n),lower=True,check_finite=False)
        yw=solve_triangular(L,y,lower=True); Xw=solve_triangular(L,X,lower=True)
        b=np.linalg.lstsq(Xw,yw,rcond=None)[0]; rss=float(np.sum((yw-Xw@b)**2))
        obj=n*np.log(max(rss/n,1e-20))+2*np.log(np.diag(L)).sum()
        if best is None or obj<best[0]:best=(obj,float(l),b,rss,Xw,L)
    _,l,b,rss,Xw,L=best
    V=np.linalg.inv(Xw.T@Xw)*rss/(n-k)
    se=np.sqrt(np.diag(V));q=t.ppf(.975,n-k)
    return dict(lam=l,b=b,lo=b-q*se,hi=b+q*se,V=V,L=L,df=n-k)
def design(*cols):
    return np.column_stack([np.ones(len(cols[0])),*cols])
def row(name,model,r,j,n):
    return dict(test=name,model=model,n=n,lambda_ml=r['lam'],estimate=r['b'][j],lower=r['lo'][j],upper=r['hi'][j])
def remote_scores(o,geo,l3):
    # Native status reconstruction attaches WGSRPD l3 to every occurrence
    l3=l3[['island_id','l3']].drop_duplicates()
    assert not l3.island_id.duplicated().any()
    geo=geo.join(l3.set_index('island_id'),how='inner')
    reg=geo.groupby('l3').li.agg(['size','nunique']);geo=geo[geo.l3.isin(reg[(reg['size']>=5)&(reg['nunique']>=2)].index)].copy()
    z=geo[['la','ln']+v65.PCS];z=(z-z.mean())/z.std(ddof=0);z=z.loc[:,z.notna().all()]
    X=np.column_stack([np.ones(len(z)),z,pd.get_dummies(geo.l3,drop_first=True,dtype=float)])
    y=(geo.li-geo.li.mean())/geo.li.std(ddof=0)
    geo['res']=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
    o=o[o.island_id.isin(geo.index)].copy()
    n=o.groupby('island_id').size();geo['L']=n.reindex(geo.index,fill_value=0);geo['sum']=geo.L*geo.res
    pool=geo.groupby('l3').agg(L=('L','sum'),S=('sum','sum'))
    o=o.merge(geo[['res','spatial_block']],left_on='island_id',right_index=True)
    s=o.groupby(['acc','l3']).res.agg(['sum','size']).reset_index().join(pool,on='l3')
    s=s[s.L>s['size']].copy()
    s['d']=s['sum']-s['size']*(s.S-s['sum'])/(s.L-s['size'])
    z=s.groupby('acc').agg(d=('d','sum'),records=('size','sum'),regions=('l3','nunique'))
    z['score']=z.d/z.records
    z['blocks']=o.merge(s[['acc','l3']],on=['acc','l3']).groupby('acc').spatial_block.nunique()
    return z,geo,o
def main():
    p=argparse.ArgumentParser()
    for x in ['native','geography','islands','symmetry','dispersal','tree','output']:p.add_argument('--'+x,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    alln=pd.read_pickle(a.native); alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam'])
    n=alln.drop_duplicates(['island_id','acc']).groupby('island_id').acc.nunique()
    geo=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
    geo=geo.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+v65.PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(n.rename('N'))
    geo=geo[geo.analysis_regime.eq('tropical')&geo.N.ge(50)&geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)].copy()
    geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
    aliases=alln[alln.wfam.eq('Fabaceae')&alln.island_id.isin(geo.index)].copy()
    o=aliases.drop_duplicates(['island_id','acc'])
    j=pd.read_csv(a.dispersal,low_memory=False); modes=v65.unanimous(j,'Accepted_Name','Seed_Dispersal_Category')
    w=pd.read_csv(a.symmetry,low_memory=False);w=w[w.raw_symmetry.isin(['BiSymmetry','RadSymmetry'])]
    bil=v65.trait_by_acc(aliases,v65.unanimous(w,'accepted_species','raw_symmetry')).map({'BiSymmetry':1.,'RadSymmetry':0.})
    tree=Phylo.read(a.tree,'newick')
    matches=match_tree(tree,aliases); last=match_tree(tree,aliases,True)
    z,geo,o=remote_scores(o,geo,alln[alln.island_id.isin(geo.index)])
    z=z[z.records.ge(3)&z.blocks.ge(2)].copy()
    z['mode']=z.index.map(modes);z['hydro']=z['mode'].eq('Hydrochory').astype(int);z['bil']=z.index.map(bil);z['genus']=z.index.str.split().str[0]
    z['subfamily']=[matches[x][3] if x in matches else None for x in z.index]
    support=[];rows=[];decision={}
    def audit(name,s):
        h=s[s.hydro.eq(1)&s['mode'].notna()]
        support.append(dict(set=name,species=len(s),hydro_species=len(h),known_modes=int(s['mode'].notna().sum()),hydro_genera=h.genus.nunique(),subfamilies=s.subfamily.nunique(),bilateral=int(s.bil.eq(1).sum()),radial=int(s.bil.eq(0).sum()),mean_records=s.records.mean()))
    audit('all_R_support',z);r=z[z['mode'].notna()&z.subfamily.notna()].sort_index();audit('tree_R_mode',r)
    h=r[r.hydro.eq(1)]
    rg=len(r)>=150 and len(h)>=20 and h.genus.nunique()>=10 and r.subfamily.nunique()>=3
    decision['R_support']=bool(rg)
    if rg:
        C=covariance(tree,matches,list(r.index));X=design(r.hydro)
        f=pgls(r.score,X,C);u=pgls(r.score,X,C,0)
        rows.extend([row('remote_score_hydro','OLS',u,1,len(r)),row('remote_score_hydro','PGLS',f,1,len(r))])
        fq=pgls(r.score,design(r.hydro,np.log1p(r.records)),C)
        rr=r[r.records.ge(5)];idx=r.index.get_indexer(rr.index);ff=pgls(rr.score,design(rr.hydro),C[np.ix_(idx,idx)])
        fl=pgls(r.score,X,covariance(tree,last,list(r.index)))
        rows.extend([row('remote_score_hydro','PGLS_log_records',fq,1,len(r)),row('remote_score_hydro','PGLS_5_records',ff,1,len(rr)),row('remote_score_hydro','PGLS_last_tip',fl,1,len(r))])
        decision['R_pass']=bool(f['lo'][1]>0 and all(x['b'][1]>0 for x in [fq,ff,fl]))
        signal=pgls(r.hydro,np.ones((len(r),1)),C);decision['hydro_lambda_descriptive']=signal['lam']
    paired=r.dropna(subset=['bil']);audit('tree_R_mode_flower',paired)
    h=paired[paired.hydro.eq(1)];fg=len(paired)>=100 and len(h)>=15 and h.genus.nunique()>=8 and paired.bil.eq(1).sum()>=15 and paired.bil.eq(0).sum()>=15
    decision['F_support']=bool(fg)
    if fg:
        C=covariance(tree,matches,list(paired.index));n=len(paired)
        X=design(paired.hydro);f=pgls(100*paired.bil,X,C);u=pgls(100*paired.bil,X,C,0)
        rows.extend([row('bilateral_hydro_pp','OLS',u,1,n),row('bilateral_hydro_pp','PGLS',f,1,n)])
        decision['F_hydro_flower_pass']=bool(f['lo'][1]>0)
        decision['bilateral_lambda_descriptive']=pgls(paired.bil,np.ones((n,1)),C)['lam']
        joint=pgls(paired.score,design(paired.bil,paired.hydro),C)
        base=pgls(paired.score,design(paired.bil),C,joint['lam'])
        rows.extend([row('remote_score_bilateral','PGLS_base_same_lambda',base,1,n),row('remote_score_bilateral','PGLS_joint',joint,1,n),row('remote_score_hydro_paired','PGLS_joint',joint,2,n)])
        L=joint['L'];Xw=solve_triangular(L,design(paired.bil),lower=True);hw=solve_triangular(L,paired.hydro.to_numpy(float),lower=True)
        k=np.linalg.lstsq(Xw,hw,rcond=None)[0][1];d=joint['b'][1]-base['b'][1]
        assert abs(d+k*joint['b'][2])<1e-7
        se=abs(k)*np.sqrt(joint['V'][2,2]);q=t.ppf(.975,joint['df']);dl,dh=d-q*se,d+q*se
        b=base['b'][1];reduction=1-abs(joint['b'][1])/abs(b) if abs(b)>1e-10 else np.nan
        decision.update(F_attenuation_delta=float(d),F_attenuation_lower=float(dl),F_attenuation_upper=float(dh),F_attenuation_fraction=float(reduction),F_attenuation_pass=bool((base['lo'][1]>0 or base['hi'][1]<0) and b*joint['b'][1]>=0 and reduction>=.25 and ((b>0 and dh<0) or (b<0 and dl>0))))
        p=o[o.acc.isin(paired.index)].copy();p['bil']=p.acc.map(paired.bil);p['hydro']=p.acc.map(paired.hydro)
        agg=p.groupby('island_id').agg(n=('acc','size'),bil=('bil','mean'),hydro=('hydro','mean'))
        g=geo.join(agg,how='inner');g=g[g.n.ge(5)].copy()
        decision['island_support']={'n':len(g),'blocks':int(g.spatial_block.nunique())}
        if len(g)>=100 and g.spatial_block.nunique()>=20:
            # v65 WLS equal island weights and block covariance; rows are island aggregates
            g=g.reset_index();g['g']=g.spatial_block;X=v65.design(g)
            for name in ['bil','hydro']:
                g['y']=g[name];bb,lo,hi,*_=v65.wfit(g,X)
                rows.append(dict(test='island_'+name+'_pp',model='OLS_block',n=len(g),estimate=bb,lower=lo,upper=hi))
                if name=='hydro':decision['descriptive_hydro_flower_product_pp']=float(bb/100*f['b'][1])
    import json
    ss=pd.DataFrame(support);res=pd.DataFrame(rows)
    ss.to_csv(a.output/'SUPPORT.csv',index=False);res.to_csv(a.output/'MODELS.csv',index=False)
    (a.output/'DECISION.json').write_text(json.dumps(decision,indent=2))
    print('SUPPORT',ss.to_string(index=False));print('MODELS',res.to_string(index=False));print('DECISION',json.dumps(decision))
if __name__=='__main__':main()
