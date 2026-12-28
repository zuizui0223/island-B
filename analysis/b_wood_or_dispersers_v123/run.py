import sys,io,contextlib
s_=open(sys.argv[1]).read().split("O.clear();T['wd']")[0]+"O.clear();T['wd']=np.where(woody,1.,np.where(herb,0.,np.nan))\n";OUTF=sys.argv[-1];full=open(sys.argv[1]).read();i=full.index('def strat');j=full.index("go('1 woody");s_+=full[i:j].replace("AM1,AM0=T.am.eq(1),T.am.eq(0);PO1,PO0=T.poll.eq(1),T.poll.eq(0)","")
sys.argv=['x']+sys.argv[2:-1]+[OUTF]
with contextlib.redirect_stdout(io.StringIO()):exec(s_)
O.clear();md=u1['mode'].reindex(SP);T['zoo']=np.where(md.isna(),np.nan,md.eq('Zoochory')*1.);Z1,Z0=T.zoo.eq(1),T.zoo.eq(0);W1,W0=T.wd.eq(1),T.wd.eq(0);KN=K&T.zoo.notna()&T.wd.notna()
strat('1 woody endemic step, animal dispersal held','wd',[KN&Z1,KN&Z0],'S');strat('2 animal-dispersed endemic step, wood held','zoo',[KN&W1,KN&W0],'S');go('3 animal-dispersed arrival','zoo',KN,'A');strat('4 animal-dispersed arrival, wood held','zoo',[KN&W1,KN&W0],'A')
ok=[r for r in O if r[6]==r[6]];print('PRIMARY Holm',dict(zip([r[0][0] for r in ok],multipletests([r[6] for r in ok],method='holm')[1].round(4))))
go('woody endemic step, same species, unheld','wd',KN,'S');go('animal-dispersed endemic step, unheld','zoo',KN,'S');go('woody endemic step within animal-dispersed','wd',KN&Z1,'S');go('woody endemic step within the rest','wd',KN&Z0,'S')
genus('woody endemic, one vote per genus','wd',KN,'S');genus('animal-dispersed endemic, one vote per genus','zoo',KN,'S')
s0=s;s=s0[s0.u.ne('HAW')];strat('1 without Hawaii','wd',[KN&Z1,KN&Z0],'S');strat('2 without Hawaii','zoo',[KN&W1,KN&W0],'S');s=s0
R=pd.DataFrame(O,columns='test units regions est lower upper p shares'.split());R.round(4).to_csv(OUTF+'/RESULTS.csv',index=False);pd.set_option('display.width',230);pd.set_option('display.max_colwidth',60);print(R.round(3).to_string(index=False));q=s.drop_duplicates('work_species');q=q[q.work_species.isin(SP[K])];print('mode known: endemic',round(T.zoo.reindex(q.work_species[q.end]).notna().mean(),2),'arrived',round(T.zoo.reindex(q.work_species[~q.end]).notna().mean(),2),'zoochorous among woody',round(T.zoo[KN&W1].mean(),2),'herbs',round(T.zoo[KN&W0].mean(),2))
