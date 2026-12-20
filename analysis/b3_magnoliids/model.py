from sample import *
from independent import make
from counts import counts
import itertools,numpy as np
rich=counts()
def tails(draw,obs):
 return [len(draw),int(sum(draw<=obs+1e-8)),int(sum(abs(draw)>=abs(obs)-1e-8))]
def run(data,key,kind,adjust=False,disjoint=False):
 d=data.reset_index(drop=True)
 D,b=joint(d,cols,'linked')
 # D is I minus N for each island under each permitted label assignment
 r=rich.loc[b.index]
 assert not r[kind].isna().any()
 x=np.log2(1+r[kind].to_numpy())
 other=np.log2(1+r[kind.split('_')[0]+'_other'].to_numpy())
 w=1/b.map(b.value_counts()).values
 X=np.stack([np.ones(len(b)),x]+([other] if adjust else []),1)
 def fit(sel):
    xx=X[sel];ww=w[sel];yy=D[:,sel]
    mat=(xx.T*ww)@xx
    coef=np.linalg.solve(mat,xx.T*ww)@yy.T
    return coef,mat,(xx.T*ww)@yy[0]
 coef,mat,rhs=fit(np.ones(len(b),bool))
 beta=coef[1,0]
 loo=[fit((b!=j).values)[0][1,0] for j in b.unique()]
 means=np.array([[x[b==j].mean(),D[0,b==j].mean()] for j in b.unique()])
 # Equal-block regression and exact exchange of whole block contrasts with intercept retained.
 block_test=None
 if disjoint:
    xx,yy=means.T
    g=xx-xx.mean();g=g/(g@g)
    slopes=np.array(list(itertools.permutations(yy)))@g
    block_test=[slopes[0],*tails(slopes,slopes[0])]
 # Remove fitted constant origin difference before reassigning labels (sensitivity).
 centered=d.copy()
 centered['dist']=d.dist-d.status.eq('I')*np.average(D[0],weights=w)
 Dc,bc=joint(centered,cols,'linked')
 assert bc.equals(b)
 slopes0=np.linalg.solve(mat,(X.T*w)@Dc.T)[1]
 assert abs(slopes0[0]-beta)<1e-7
 out[key]=dict(offset=tails(slopes0,beta),islands=len(b),blocks=b.nunique(),cells=d.groupby(cols).ngroups,species=d.species.nunique(),
  limits=[int(r[kind].min()),int(r[kind].max())],mean=float(np.average(D[0],weights=w)),
  matrix=mat.tolist(),rhs=rhs.tolist(),beta=beta,linked=tails(coef[1],beta),null=coef[1].mean(),
  loo=[min(loo),max(loo)],block_test=block_test)
 print(key,len(b),b.nunique(),round(beta,3),round(out[key]['linked'][2]/len(D),4),np.round(out[key]['loo'],2),np.round(block_test,3) if block_test else '')
for tree in ['ALLMB','ALLOTB']:
 for label in ['','M','A','MA']:
    d=sample(tree,label).reset_index(drop=True)
    prefix=tree+'/'+(label or 'base')+'/'
    for k in (['tag','dual','range'] if not label else ['range']):
        run(d,prefix+k,k)
        if label in ('','MA'):
            run(d,prefix+k+'_adjust',k,True)
            run(d,prefix+k+'_trim',k+'_trim')
    if label in ('','MA'):
        for j,u in enumerate(make(d,True)):
            run(u,prefix+'separate'+str(j+1),'range' if label else 'tag',disjoint=True)
        k='range' if label else 'tag'
        for reg in ['HAW','JAM']:
            run(d[d.region!=reg],prefix+'no'+reg,k)
json.dump(out,open('v22/aggregate.json','w'),indent=1)
