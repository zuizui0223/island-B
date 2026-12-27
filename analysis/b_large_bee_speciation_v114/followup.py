"""Exploratory, written after RESULTS.csv was seen."""
import sys,io,contextlib
s0=open(sys.argv[1]).read();sys.argv=['x']+sys.argv[2:]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(s0)
R.clear();c['zB']=0.
for u in('NWC','HAW','NZ','MDG','PHI','CUB','FIJ'):go(f'P1 without {u}','B',q=c[c.v.ne(u)])
go('P2 without NWC','B',q=NOR[NOR.v.ne('NWC')])
# let every covariate change with large bees, and dispersal change with every island variable
def full(lab,q,g='bil'):
    q=q.dropna(subset=['bil','narrow']).copy();q['woody']=q.woody.fillna(q.woody.mean());s=q.groupby('u').agg(e=('e','sum'),n=('n','sum'));q=q[q.u.isin(s.index[(s.e>0)&(s.e<s.n)])];z=lambda v:(q[v]-q[v].mean())/q[v].std();E=['B']+HO
    X=[np.ones(len(q)),q.bil*(q.B-q.B.mean()),q.bil]+[q.bil*(q[k]-q[k].mean()) for k in HO]+[z(k) for k in CV]+[z(k)*z(j) for k in('zoo','sea','unk','size','narrow','woody') for j in E]
    X=np.column_stack(X+[pd.get_dummies(q.u,drop_first=True).to_numpy(float)]);md=sm.GLM(np.column_stack([q.e,q.n-q.e]),X,family=sm.families.Binomial());fs=[md.fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(q[k])[0]}) for k in('v','fam')];se=max(f.bse[1] for f in fs);nv=q.v.nunique();t=td.ppf(.975,nv-1);e=fs[0].params[1];R.append([lab,q.u.nunique(),nv]+[np.nan]*4+[e,e-t*se,e+t*se,2*td.sf(abs(e/se),nv-1),2.8*se])
full('P1, all covariates free to change with every island variable',c);full('P2, same',NOR);full('P1, same, without NWC',c[c.v.ne('NWC')])
fams=[]
for f_ in c[c.bil.eq(1)].groupby('fam').n.sum().nlargest(12).index:go('x','B',q=c[c.fam.ne(f_)]);r=R.pop();fams.append((f_,round(r[7],2),round(r[10],3)))
print(pd.DataFrame(R,columns='test units lists with_big without_big genera vif est lower upper p mde80'.split())[['test','lists','est','lower','upper','p']].round(3).to_string(index=False));print('leave one family out',fams)
