"""Binary ancestral states with focal-clade exclusion; no island trait leakage."""
import numpy as np
from scipy.optimize import minimize

def infer(parent, length, observed, ard=False):
    parent=np.asarray(parent,int); length=np.asarray(length,float); observed=np.asarray(observed,float)
    n=len(parent)
    assert parent[0]==-1 and np.all(parent[1:]>=0) and np.all(parent[1:]<np.arange(1,n))
    assert np.all(np.isfinite(length)) and np.all(length>=0)
    dep=np.zeros(n,int); depth=np.zeros(n)
    for i in range(1,n):
        dep[i]=dep[parent[i]]+1; depth[i]=depth[parent[i]]+length[i]
    levels=[np.flatnonzero(dep==d) for d in range(dep.max()+1)]
    known=np.isfinite(observed)
    cnt=known.astype(int)
    for j in levels[:0:-1]:np.add.at(cnt,parent[j],cnt[j])
    def lognorm(a):
        z=np.logaddexp(a[:,0],a[:,1])
        return a-z[:,None],z
    def inside(theta, ret=False):
        q=np.exp(theta); a,b=q if ard else (q[0],q[0]); pi=np.array([b,a])/(a+b)
        z=-np.expm1(-(a+b)*length)
        mat=np.empty((n,2,2));mat[:,0,1]=pi[1]*z;mat[:,1,0]=pi[0]*z
        mat[:,0,0]=1-mat[:,0,1];mat[:,1,1]=1-mat[:,1,0]
        logm=np.log(np.clip(mat,1e-300,1))
        acc=np.zeros((n,2));acc[known, (1-observed[known]).astype(int)]=-1e300
        msg=np.zeros((n,2));ll=0.
        for j in levels[:0:-1]:
            post,norm=lognorm(acc[j]);ll+=norm.sum()
            msg[j]=np.logaddexp(logm[j,:,0]+post[:,0,None],logm[j,:,1]+post[:,1,None])
            np.add.at(acc,parent[j],msg[j])
        ll+=np.logaddexp(*(acc[0]+np.log(pi)))
        if not ret:return -ll
        outside=np.zeros((n,2));outside[0]=np.log(pi);cavity=np.zeros((n,2))
        for j in levels[1:]:
            p=parent[j]
            # Remove descendant contribution on this branch, leave all other evidence.
            cavity[j],_=lognorm(outside[p]+acc[p]-msg[j])
            outside[j],_=lognorm(np.logaddexp(cavity[j,0,None]+logm[j,0,:],cavity[j,1,None]+logm[j,1,:]))
        return cavity,pi,float(ll)
    opt=minimize(inside,np.full(2 if ard else 1,-3.0),method='L-BFGS-B',bounds=[(-12,2)]*(2 if ard else 1))
    if not opt.success or not np.isfinite(opt.fun):raise RuntimeError(f'CTMC optimization failed: {opt.message}')
    cav,pi,ll=inside(opt.x,True)
    return dict(parent=parent,depth=depth,count=cnt,cavity=np.exp(cav),known=known,rates=np.exp(opt.x).tolist(),loglik=ll,prior=pi.tolist(),boundary=bool(np.any(np.isclose(opt.x,-12,atol=.003)|np.isclose(opt.x,2,atol=.003))))

def connection(fit, i):
    """Nearest ancestor with continental evidence in another child subtree."""
    p=fit['parent']; cnt=fit['count']; j=i
    while p[j]>=0:
        node=p[j]
        if cnt[node]>cnt[j]:
            return float(fit['cavity'][j,1]),int(node),float(fit['depth'][i]-fit['depth'][node])
        j=node
    return np.nan,-1,np.nan

def selftest():
    # root -> two clades; first has a masked target and woody sister;
    # second has two herb tips. Direct cavity must ignore target's trait.
    p=[-1,0,1,1,0,4,4];l=[0,8,1,1,8,1,1]
    y=[np.nan,np.nan,np.nan,1,np.nan,0,0]
    f=infer(p,l,y); q,node,age=connection(f,2)
    assert node==1 and age==1 and q>.5,(q,node,age)
    assert connection(f,5)[0]<.5
    assert np.isnan(connection(infer([-1,0,0],[0,1,1],[np.nan,1,np.nan]),1)[0])
    # Exact likelihood/cavity validation vs brute force enumeration at fixed fitted rate.
    import itertools
    a=f['rates'][0]; probs=[]
    for x in itertools.product(range(2),repeat=len(p)):
        if any(np.isfinite(v) and x[i]!=v for i,v in enumerate(y)):continue
        w=.5
        for i in range(1,len(p)):
            same=(1+np.exp(-2*a*l[i]))/2;w*=same if x[i]==x[p[i]] else 1-same
        probs.append((x[1],w))
    got=sum(w*k for k,w in probs)/sum(w for k,w in probs)
    assert abs(got-q)<1e-8,(got,q)
    assert np.isclose(np.exp(f['loglik']),sum(w for k,w in probs),rtol=1e-7)
    print('v120 synthetic CTMC likelihood, cavity and nearest-connection checks PASS')

if __name__=='__main__':selftest()
