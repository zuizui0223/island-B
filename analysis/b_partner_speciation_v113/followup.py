"""Exploratory robustness of P3 and P4, written after RESULTS.csv was seen."""
import sys,io,contextlib
s=open(sys.argv[1]).read();sys.argv=['run']+sys.argv[2:]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(s)
U=A.groupby('u').agg(km=('km','min'),area=('area','sum'),lat=('lat','mean'));c['lk']=np.log10(c.u.map(U.km));c['la']=np.log10(c.u.map(U.area));c['trop']=c.u.map(U.lat).abs()<23.5
B=c.dropna(subset=['bil','narrow']).copy();B['woody']=B.woody.fillna(B.woody.mean());R=[]
def m(lab,q,terms,x='bil',show=None,by='fam'):
    q=q.copy();s=q.groupby('u').e.sum();q=q[q.u.isin(s.index[s>0])];z=lambda v:(q[v]-q[v].mean())/(q[v].std() or 1);cv=[v for v in CV if v!=x and q[v].std()>0];T={'const':np.ones(len(q)),x:q[x]}
    for t in terms:
        a,b=t.split('*');T[t]=(q[a] if a==x else z(a))*(q[b] if b=='fr' else z(b))
    X=np.column_stack(list(T.values())+[z(v) for v in cv]+[pd.get_dummies(q.u,drop_first=True).to_numpy(float)]);f=sm.GLM(np.column_stack([q.e,q.n-q.e]),X,family=sm.families.Binomial()).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(q[by])[0]})
    for t in show or terms:
        i=list(T).index(t);R.append([lab,t,q.u.nunique(),round(f.params[i],2),round(f.params[i]-1.96*f.bse[i],2),round(f.params[i]+1.96*f.bse[i],2),round(f.pvalues[i],4)])
m('P3 as run',B,['bil*fr']);m('log distance instead of the cut',B,['bil*lk']);m('distance and area together',B,['bil*lk','bil*la']);m('cut and area together',B,['bil*fr','bil*la'])
m('all covariates allowed to change with distance',B,['bil*fr']+[f'{v}*fr' for v in CV],show=['bil*fr'])
m('errors by unit',B,['bil*fr'],by='u');m('no orchids',B[B.fam.ne('Orchidaceae')],['bil*fr']);m('no HI NZ',B[~B.u.isin(['HAW','NZ'])],['bil*fr']);m('tropics only',B[B.trop],['bil*fr']);m('outside tropics',B[~B.trop],['bil*fr'])
ov=B[B.la.between(B[B.far].la.quantile(.1),B[B.far].la.max())];m('units in the shared area range',ov,['bil*fr'])
for cut in(500,750,1500,2000):
    q=B.copy();q['fr']=(q.lk>np.log10(cut))*1.;m(f'cut at {cut} km',q,['bil*fr'])
big=[]
for f_ in B.groupby('fam').n.sum().nlargest(20).index:
    k=len(R);m('x',B[B.fam.ne(f_)],['bil*fr']);r=R.pop();big.append((f_,r[3],r[6]))
S=c[c.unk.eq(0)&c.narrow.notna()].copy();S['woody']=S.woody.fillna(S.woody.mean());m('P4 change with distance',S,['sea*lk','sea*la'],x='sea',by='genus')
print(pd.DataFrame(R,columns='check term units est lo hi p'.split()).to_string(index=False));print('leave one family out, weakest three',sorted(big,key=lambda r:-r[1])[:3])
gr=B.groupby(['far','bil','fam'])[['e','n']].sum().reset_index();t=gr[gr.far&gr.bil.eq(1)].nlargest(8,'n');print(t.assign(pct=(100*t.e/t.n).round()).to_string(index=False))
