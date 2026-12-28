import sys,io,contextlib,os
v119,big,OUTF=sys.argv[1],sys.argv[-2],sys.argv[-1];HERE=os.path.dirname(os.path.abspath(__file__));src=open(v119).read().split("X=run('primary',K)")[0];sys.argv=['x']+sys.argv[2:-2]+['/tmp']
with contextlib.redirect_stdout(io.StringIO()):exec(src)
sys.path.insert(0,HERE);import dendropy;from ctmc import infer,connection,selftest;selftest()
canon=lambda x:' '.join(str(x).replace('_',' ').split());cont=set(d.taxon_name[d.cont]);SPS=set(SP)
def states(path,ard=False,allgenus=False):
    tr=dendropy.Tree.get(path=path,schema='newick',preserve_underscores=True,rooting='force-rooted');N=list(tr.preorder_node_iter());ix={n:i for i,n in enumerate(N)}
    p=[-1 if n.parent_node is None else ix[n.parent_node] for n in N];l=[0. if n.parent_node is None else float(n.edge.length) for n in N];lab={i:canon(n.taxon.label) for i,n in enumerate(N) if n.is_leaf() and n.taxon is not None};T_=pd.Series(lab);T2=T_[T_.str.count(' ').eq(1)&~T_.duplicated(keep=False)]
    size=np.zeros(len(N),int);size[list(lab)]=1
    for i in range(len(N)-1,0,-1):size[p[i]]+=size[i]
    G={}
    for i,x in T_.items():G.setdefault(x.split()[0],[]).append(i)
    dummy={};pp,ll=list(p),list(l)
    for g_,t in G.items():
        if len(t)<2:dummy[g_]=t[0];continue
        a,b=min(t),max(t);path_=set();j=a
        while j>=0:path_.add(j);j=p[j]
        j=b
        while j not in path_:j=p[j]
        if len(t)/size[j]>=.5:dummy[g_]=len(pp);pp.append(j);ll.append(0.)
    obs=np.full(len(pp),np.nan)
    for i,x in T2.items():
        if x in cont and x in SPS:obs[i]=wd.get(x,np.nan)
    f=infer(pp,ll,obs,ard);own=pd.Series({x:connection(f,int(i))[0] for i,x in T2.items() if x in SPS});gs_=pd.Series({g_:connection(f,int(i))[0] for g_,i in dummy.items()})
    m=pd.Series(gen.map(gs_).to_numpy(),index=SP)
    how=pd.Series(np.where(m.notna(),'genus','none'),index=SP)
    if not allgenus:m.loc[own.index]=own.where(own.notna(),m.loc[own.index]);how.loc[own.index[own.notna()]]='own'
    print(os.path.basename(path),'ARD' if ard else 'ER','tips',len(T_),'trained on',int(np.isfinite(obs).sum()),'rates',np.round(f['rates'],5));return m,how,gs_
def prep2(names):
    q=pd.DataFrame({'sp':names});q['y']=q.sp.map(wd);q['g']=q.sp.map(gen);q['m']=q.sp.map(MM);q['f']=np.nan;return q.dropna(subset=['y'])
prep=prep2
MM,HOW,GS=states(big+'/GBOTB.tre');print('CONTROL',{g_:round(float(GS.get(g_,np.nan)),3) for g_ in 'Echium Argyranthemum Sonchus Aeonium Limonium Dubautia Argyroxiphium Bidens Cyanea Clermontia Lobelia Metrosideros Psychotria Pittosporum Cyrtandra Coprosma'.split()})
X=run('primary',K);ok=GS.get('Echium',1)<=.2;print('control passed',ok)
if np.isfinite(R[0][7]) and R[0][2]>=15:print('PRIMARY Holm',dict(zip(['L','W','L-W'],multipletests([r[7] for r in R[:3]],method='holm')[1].round(4))))
e=prep(s.work_species[s.work_species.isin(SP[K])&s.end].drop_duplicates());e['how']=e.sp.map(HOW);e['isl']=~e.g.isin(gw.index);print('endemics placed',e.how.value_counts().to_dict());b=e[e.y==1].assign(a=lambda q:np.select([q.m.isna(),q.m>=.8,q.m<=.2],['not placed','woody','herb'],'unsure'));print(pd.crosstab(b.isl.map({True:'island-only genus',False:'genus also on continents'}),b.a).to_string())
z=b[b.a.eq('herb')];print('woody endemics joining as herb',z.g.value_counts().head(30).to_dict());z=b[b.isl&b.a.eq('woody')];print('island-only genera joining as woody',z.g.value_counts().head(15).to_dict());z=b[b.isl&b.a.eq('not placed')];print('not placed',z.g.value_counts().head(10).to_dict())
run('one vote per genus',K,vote=True);run('no Hawaii',K,sel=lambda u:u!='HAW');run('unmatched all shift',K,'shift');run('unmatched all lineage',K,'lineage')
M0=MM
for lab,a in(('genus rule for all',(big+'/GBOTB.tre',False,True)),('unequal rates',(big+'/GBOTB.tre',True)),('GBMB tree',(big+'/GBMB.tre',))):MM=states(*a)[0];run(lab,K)
T_=pd.DataFrame(R,columns='run part units regions est lower upper p'.split());T_.round(4).to_csv(OUTF+'/RESULTS.csv',index=False);print(T_.round(3).to_string(index=False))
