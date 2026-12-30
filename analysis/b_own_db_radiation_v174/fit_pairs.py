"""Direct age-standardized BM/OU contrast rates of extant local sister tips."""
import argparse,json,pathlib
import numpy as np,pandas as pd
from scipy.stats import t
from fit import r,co
def groupdemean(z,w,g):
    s=np.zeros((g.max()+1,z.shape[1]));np.add.at(s,g,z*w[:,None])
    return z-s[g]/np.bincount(g,weights=w)[g,None]
def fit(q,y,moderated):
    base=['disjoint','log_age'];targets=['disjoint']
    if moderated:
        # Region FE absorb geographical main effects. Biotic context varies slightly
        # by excluded genus, so retain its lower-order main effects.
        for x in [r.A,r.D,r.F,'inner_gap']:
            v='disjoint_x_'+x;q[v]=q.disjoint*r.v.z(q,x);targets.append(v)
        base+=targets[1:]+[r.A,r.D]
    q=q.replace([np.inf,-np.inf],np.nan).dropna(subset=base+y).copy()
    # Drop singleton fixed-effect groups iteratively.
    while True:
        n=len(q);q=q[q.genus.isin(q.genus.value_counts().loc[lambda x:x>=2].index)&q.island_id.isin(q.island_id.value_counts().loc[lambda x:x>=2].index)]
        if len(q)==n:break
    z=q[q.disjoint.eq(1)];sup=r.v.support(q);sup.update(disjoint_rows=len(z),disjoint_unique_pairs=z.pair_key.nunique(),disjoint_regions=z.island_id.nunique(),disjoint_blocks=z.block.nunique(),unique_pairs=q.pair_key.nunique())
    if len(q)<120 or sup['islands']<15 or sup['blocks']<10 or len(z)<20 or sup['disjoint_unique_pairs']<10 or sup['disjoint_blocks']<5 or (moderated and (len(z)<40 or sup['disjoint_blocks']<8)):
        return {'status':'insufficient pair support','support':sup}
    w=r.v.weights(q);w=w*len(q)/w.sum();g=pd.factorize(q.genus)[0];b=pd.factorize(q.block)[0];h=pd.factorize(q.island_id)[0]
    x=list(dict.fromkeys(targets+base));x=[k for k in x if q[k].std()>1e-10]
    a=q[x+y].to_numpy(float);mu,sd=r.v.scale(a,w)
    if np.min(sd)<1e-10:return {'status':'constant pair contrast','support':sup}
    a=(a-mu)/sd
    # Exact weighted projection on the two fixed-effect dummy spaces, including
    # disconnected components; no arbitrary iterative stopping rule.
    ww=np.sqrt(w)[:,None];Z=np.c_[np.eye(g.max()+1)[g],np.eye(h.max()+1)[h]]*ww
    aw=a*ww;coef,_,fe_rank,_=np.linalg.lstsq(Z,aw,rcond=None);a=aw-Z@coef
    k=len(x);X=a[:,:k];ke=[]
    for j in range(k):
        c=X[:,ke+[j]]
        if np.linalg.matrix_rank(c,tol=max(1,np.linalg.norm(c,2))*1e-8)>len(ke):ke.append(j)
    xs=[x[j] for j in ke]
    if not all(v in xs for v in targets):return {'status':'pair moderation collinear','support':sup}
    ss=dict(zip(x+y,sd));a=a[:,ke+list(range(k,k+len(y)))];x=xs;k=len(x);X,Y=a[:,:k],a[:,k:];M=a.T@a;ng=g.max()+1;nb=b.max()+1;nh=h.max()+1
    dof=len(q)-k-fe_rank;df=min(ng,nb)-1;c=float(np.linalg.cond(X))
    if dof<20 or c>1e4:return {'status':'ill-conditioned','support':sup,'condition':c,'dropped':[]}
    B=np.linalg.solve(M[:k,:k],M[:k,k:]);I=np.linalg.inv(M[:k,:k]);tests=[];meats={}
    def meat(score,labels):
        u=pd.factorize(labels)[0];nc=u.max()+1;z=np.zeros((nc,k));np.add.at(z,u,score)
        return (nc/(nc-1))*((len(q)-1)/dof)*(z.T@z)
    for i,name in enumerate(y):
        v=B[:,i];score=X*(Y[:,i]-X@v)[:,None];C=meat(score,g)+meat(score,b)-meat(score,g*(nb+1)+b);V=I@C@I
        meats[name]=C.tolist()
        for tag in targets:
            j=x.index(tag);beta=float(v[j]);z={'test':tag,'response':name,'family':'pair_main' if tag=='disjoint' else 'pair_moderation','weights':{tag:1.},'beta':beta}
            if V[j,j]>0:
                se=float(np.sqrt(V[j,j]));z.update(se=se,p=float(2*t.sf(abs(beta/se),df)),lo=float(beta-t.ppf(.975,df)*se),hi=float(beta+t.ppf(.975,df)*se))
            tests.append(z)
    r.holm(tests)
    return {'status':'fit','tier':'exploratory_pair' if sup['disjoint_rows']<40 or sup['disjoint_blocks']<8 or c>1e3 else 'main','support':sup,'predictors':x,'responses':y,'pairs':[],'matrix':M.tolist(),'pooled_cov':meats,'df':int(df),'response_sd':{s:float(ss[s]) for s in y},'predictor_sd':{s:float(ss[s]) for s in x},'dropped':[],'condition':c,'tests':tests,'joint':[],'regimes':{}}
def main(p,base,out):
    res=json.loads(base.read_text());res['pair_niche_receipt']=json.loads((p/'v174/pair_niches/receipt.json').read_text())
    pairs=pd.read_csv(p/'v174/pair_niches/pairs.csv.gz')
    d=pd.read_csv(p/'v172_ranges/recon.csv.gz');d=d[d.protocol.isin(['range250','range500'])]
    d=d.merge(pairs,on=['case','protocol','island_id','genus'],validate='one_to_many');d['log_age']=np.log(d.patristic)
    out0={'panels':[]}
    for prot,q in d.groupby('protocol'):
        dist=int(prot[-3:])
        for name in ['climate','height_max','seed_mass_mean','SLA_mean','structural_all','partner_portfolio']:
            y=[name+'_BM',name+'_OU10'];a=q.dropna(subset=y)
            for mode in ['no_context','regional','FS']:
                z=a.copy()
                if mode!='no_context':
                    z,eff=r.context(p,z,dist,mode);z=z.dropna(subset=[r.A,r.D,r.F,'inner_gap'])
                f=fit(z,y,mode!='no_context')
                out0['panels'].append({'axis':prot+'_'+name,'protocol':'direct_sister_niche','source_scope':mode,'fragment':'frag250','fit':f})
                print(prot,name,mode,f['status'],f['support'],flush=True)
    res['panels']+=co.compact(out0)['panels'];out.write_text(json.dumps(res,allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--base',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);b=a.parse_args();main(b.private,b.base,b.output)
