import sys,io,contextlib
s_=open(sys.argv[1]).read();OUTF=sys.argv[-1];sys.argv=['x']+sys.argv[2:-1]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(s_)
wd=pd.Series(np.where(woody,1.,np.where(herb,0.,np.nan)),index=SP);cs=set(d.taxon_name[d.cont]);C=wd[wd.index.isin(cs)].dropna();gw=C.groupby(gen.reindex(C.index)).agg(['mean','size']);MG=gw[gw['size']>=2]['mean'];MF=C.groupby(fam.reindex(C.index)).mean()
def prep(names):
    q=pd.DataFrame({'sp':names});q['y']=q.sp.map(wd);q['g']=q.sp.map(gen);q['m']=q.g.map(MG);q['f']=q.sp.map(fam).map(MF);return q.dropna(subset=['y'])
R=[]
def run(lab,keep,mode='base',vote=False,sel=None):
    P=[];ks=set(SP[keep])
    for u,z in s.groupby('u'):
        if sel is not None and not sel(u):continue
        def part(names):
            q=prep([n for n in names if n in ks])
            if mode=='base':q=q.dropna(subset=['m'])
            elif mode=='family':q['m']=q.m.fillna(q.f);q=q.dropna(subset=['m'])
            elif mode=='shift':q['m']=q.m.fillna(0.)
            elif mode=='lineage':q['m']=q.m.fillna(q.y)
            return q.groupby('g',as_index=False)[['y','m']].mean() if vote else q
        e,a=part(z.work_species[z.end]),part(z.work_species[~z.end])
        if len(e)<10 or len(a)<20:continue
        c=pool[u];n,w=part(c.taxon_name[~c.wide]),part(c.taxon_name[c.wide]);l=lambda x:x.m.mean();h=lambda x:(x.y-x.m).mean()
        P.append((u,100*(l(e)-l(a)),100*(h(e)-h(a)),100*(l(n)-l(w)),100*(h(n)-h(w)),len(e),len(a)))
    P=pd.DataFrame(P,columns='u L W Lc Wc ne na'.split()).set_index('u');P['Ln'],P['Wn']=P.L-P.Lc,P.W-P.Wc;P['D']=P.Ln-P.Wn;P['T']=P.Ln+P.Wn;g=pd.factorize(P.index.map(reg))[0];n=g.max()+1
    for k,t in(('Ln','lineage part'),('Wn','shift part'),('D','lineage minus shift'),('T','whole')):
        y=P[k].to_numpy();b=y.mean();se=np.sqrt(sum((y[g==i]-b).sum()**2 for i in range(n))*n/(n-1))/len(y);tq=td.ppf(.975,n-1);R.append([lab,t,len(P),n,b,b-tq*se,b+tq*se,2*td.sf(abs(b/se),n-1)])
    return P
X=run('primary',K);print('PRIMARY Holm',dict(zip(['L','W','L-W'],multipletests([r[7] for r in R[:3]],method='holm')[1].round(4))));print('raw means, before the continental contrast',X[['L','W','Lc','Wc']].mean().round(1).to_dict())
for m_ in('family','shift','lineage'):run(f'island genera: {m_}',K,m_)
run('one vote per genus',K,vote=True);run('no Hawaii',K,sel=lambda u:u!='HAW');run('>300 km',K,sel=lambda u:at.km[u]>300);run('all habitats',pd.Series(True,index=SP))
T_=pd.DataFrame(R,columns='run part units regions est lower upper p'.split());T_.round(4).to_csv(OUTF+'/RESULTS.csv',index=False);print(T_.round(3).to_string(index=False))
q=prep(s.work_species[s.work_species.isin(SP[K])&s.end].drop_duplicates());q['type']=np.select([q.m.isna(),q.m<=.1,q.m>=.9],['island genus','herb genus','woody genus'],'mixed genus');print('endemic species by genus type and own form');print(pd.crosstab(q.type,q.y.map({1.:'woody',0.:'herb'})).to_string())
z=q[(q.type=='herb genus')&(q.y==1)];print('woody endemics in herb genera',z.g.value_counts().head(15).to_dict());print('X by unit');print(X[['Ln','Wn','ne']].round(1).sort_values('Wn').to_string())
