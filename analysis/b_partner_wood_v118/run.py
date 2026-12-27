import sys,io,contextlib
s_=open(sys.argv[1]).read();OUTF=sys.argv[-1];sys.argv=['x']+sys.argv[2:-1]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(s_)
O.clear();T['wd']=np.where(woody,1.,np.where(herb,0.,np.nan));ALL=pd.Series(True,index=SP)
def strat(lab,k,parts,y):
    t=[tab(k,p) for p in parts];w=[1/x['v'+y] for x in t];r=t[0].copy();r[y]=sum(x[y]*v for x,v in zip(t,w))/sum(w);r['v'+y]=1/sum(w)
    for c_ in('ne','nk'):r[c_]=sum(x[c_] for x in t)
    est(lab,r,y)
AM1,AM0=T.am.eq(1),T.am.eq(0);PO1,PO0=T.poll.eq(1),T.poll.eq(0)
def genus(lab,k,keep,y):
    global s,pool
    s0,p0=s,pool;s=s0[s0.work_species.isin(SP[keep])].assign(g=lambda q:q.work_species.map(gen)).drop_duplicates(['u','g','end']);pool={u:P[P.taxon_name.isin(SP[keep])].assign(g=lambda q:q.taxon_name.map(gen)).drop_duplicates(['g','wide']) for u,P in p0.items()};est(lab,tab(k),y);s,pool=s0,p0
go('1 woody endemic step','wd',K,'S');strat('2 woody endemic step, AM held','wd',[K&AM1,K&AM0],'S');genus('3 woody endemic step, one vote per genus','wd',K&T.wd.notna(),'S');go('4 woody arrival step','wd',K,'A')
go('woody endemic step, all habitats','wd',ALL,'S');strat('woody endemic step, pollination held','wd',[K&PO1,K&PO0],'S');go('woody raw endemic v arrived','wd',K,'raw');q=tab('wd',K);est('woody endemic step, no HAW',q.drop(index='HAW'),'S');est('woody endemic step, >300 km',q[q.km>300],'S');go('woody arrival step, all habitats','wd',ALL,'A')
LO=[]
for F_ in s.work_species.map(fam).value_counts().index[:10]:go('x','wd',K&fam.ne(F_),'S');r=O.pop();LO.append((F_,round(r[3],2),round(r[6],4)))
FIG={}
def keepf(key,f,*a):f('x',*a);FIG[key]=O.pop()[1:7]
for y in 'AS':
    for k in('poll','am'):
        keepf((k,y,0),go,k,ALL,y);keepf((k,y,1),go,k,K,y);keepf((k,y,2),strat,k,[K&herb,K&~herb&L.ne('')],y)
    keepf(('wd',y,0),go,'wd',ALL,y);keepf(('wd',y,1),go,'wd',K,y);keepf(('wd',y,2),strat,'wd',[K&AM1,K&AM0],y)
R=pd.DataFrame(O,columns='test units regions est lower upper p shares'.split());F_=pd.DataFrame([list(k)+v for k,v in FIG.items()],columns='trait step control units regions est lower upper p'.split());R.round(4).to_csv(OUTF+'/RESULTS.csv',index=False);F_.round(4).to_csv(OUTF+'/FIGURE_VALUES.csv',index=False);pd.set_option('display.width',230);pd.set_option('display.max_colwidth',60);print(R.round(3).to_string(index=False));print('leave one family out',LO);print(F_.round(3).to_string(index=False))
