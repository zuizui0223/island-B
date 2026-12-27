"""Exploratory, written after RESULTS.csv was seen."""
import sys,io,contextlib
s=open(sys.argv[1]).read();sys.argv=['x']+sys.argv[2:]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(s)
R.clear()
for g in('light','orchid'):
    q=c[c.grp.eq(g)&c.far];t=q.groupby('genus')[['e','n']].sum().sort_values('n',ascending=False).head(6);print(g,'far:',{k:f'{int(r.e)}/{int(r.n)}' for k,r in t.iterrows()})
go('P2 without Cyrtandra','orchid','light',c[c.genus.ne('Cyrtandra')]);go('P2 without Gesneriaceae','orchid','light',c[c.fam.ne('Gesneriaceae')]);go('P3 without Cyrtandra','light','fern',c[c.genus.ne('Cyrtandra')])
for u in('NWC','HAW','FIJ','NZ','SOL'):go(f'P1 without {u}','orchid','fern',c[c.u.ne(u)])
print(pd.DataFrame(R).iloc[:,[0,3,4,5,6,7,8,9]].round(3).to_string(index=False,header=False))
