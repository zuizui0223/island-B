import sys,re,numpy as np,pandas as pd,dendropy
from pathlib import Path
from scipy.optimize import minimize
pk,tree,out=sys.argv[1:];sys.argv=['x',pk,out];src=(Path(__file__).resolve().parents[1]/'b_legume_arrival_traits_v101/posthoc.py').read_text().split('# POST HOC')[0];exec(src)
d=table('tropical');d['far']=(d.i.map(m.distance_to_continent_km)>1000)*1.;S=fit(d,[],gslope=True);q=d.drop_duplicates('g').set_index('g');q['size']=d.groupby('g')['size'].mean();q['b']=pd.Series({k:v[0] for k,v in S.items()});q['v']=pd.Series({k:v[1] for k,v in S.items()})
t=dendropy.Tree.get(path=tree,schema='newick',preserve_underscores=True);sub={};tip={}
for l in t.leaf_node_iter():
    p=re.split('_',l.taxon.label);k=[i for i,x in enumerate(p) if re.fullmatch('[A-Z][a-z]+',x)]
    if k:tip.setdefault(p[k[0]],l);sub[p[k[0]]]=p[0]
g=[x for x in q.index if x in tip];print('genera',len(q),'in tree',len(g),'missing',sorted(set(q.index)-set(g)))
def anc(l):
    r={};n=l
    while n is not None:r[n]=n.distance_from_root();n=n.parent_node
    return r
for n in t.preorder_node_iter():n._d=(n.parent_node._d if n.parent_node else 0)+(n.edge_length or 0)
P={}
for x in g:
    s=[];n=tip[x]
    while n is not None:s.append(n);n=n.parent_node
    P[x]=s
C=np.zeros((len(g),len(g)))
for i,x in enumerate(g):
    st=set(P[x])
    for j,y in enumerate(g):C[i,j]=next(n._d for n in P[y] if n in st)
C/=C.diagonal().mean();q=q.loc[g];R=[]
def pgls(q,C,lam=None,trait='seed'):
    X=np.column_stack([np.ones(len(q)),q[trait],q['size']]);y=q.b.to_numpy();v=q.v.to_numpy()
    def ll(p,l):
        V=np.exp(p)*(l*C+(1-l)*np.diag(C.diagonal()))+np.diag(v);L=np.linalg.cholesky(V);a,b=np.linalg.solve(L,X),np.linalg.solve(L,y);c=np.linalg.lstsq(a,b,rcond=None)[0];r=b-a@c;return -.5*r@r-np.log(L.diagonal()).sum(),c,np.linalg.inv(a.T@a)
    best=max(((ll(p,l)[0],p,l) for p in np.linspace(-7,3,81) for l in (np.linspace(0,1,21) if lam is None else [lam])));_,c,V=ll(*best[1:]);s=np.sqrt(V[1,1]);return len(q),best[2],c[1],c[1]-1.99*s,c[1]+1.99*s
for tr in('seed','height','sea','nod','uniq'):
    if tr=='uniq':q['uniq']=d.groupby('g').uniq.mean()
    R.append(['all','ML',tr,*pgls(q,C,None,tr)])
R.append(['all','lambda 1','seed',*pgls(q,C,1.)]);R.append(['all','lambda 0','seed',*pgls(q,C,0.)])
k=[sub[x].upper().startswith('PAPIL') for x in g];print('papilionoid genera',sum(k),pd.Series([sub[x] for x in g]).value_counts().to_dict());R.append(['Papilionoideae','ML','seed',*pgls(q[k],C[np.ix_(k,k)])])
R=pd.DataFrame(R,columns='set lam_rule trait genera lam estimate lower upper'.split());R.round(4).to_csv(out,index=False);print(R.round(3).to_string(index=False))
