"""Exploratory, written after RESULTS.csv: AM endemic step with growth form held, by combining herb and non-herb contrasts within each unit."""
import sys,io,contextlib
s_=open(sys.argv[1]).read();sys.argv=['x']+sys.argv[2:]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(s_)
O.clear()
def strat(lab,k,base,y):
    a,b=tab(k,base&herb),tab(k,base&~herb&L.ne(''));w1,w2=1/a['v'+y],1/b['v'+y];t=a.copy();t[y]=(a[y]*w1+b[y]*w2)/(w1+w2);t['v'+y]=1/(w1+w2)
    for c_ in('ne','nk'):t[c_]=a[c_]+b[c_]
    est(lab,t,y)
al_=pd.Series(True,index=SP)
for n,b in(('no shore or water',K),('all habitats',al_),('no shore, water, grasses, sedges',K&NG)):
    for y in 'AS':strat(f'AM {y} growth form held, {n}','am',b,y)
strat('nfix S growth form held, no shore or water','nfix',K,'S');strat('poll S growth form held, no shore or water','poll',K,'S')
print(pd.DataFrame(O,columns='test units regions est lower upper p shares'.split()).iloc[:,:7].round(3).to_string(index=False))
