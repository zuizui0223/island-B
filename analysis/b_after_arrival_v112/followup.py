"""Exploratory, written after RESULTS.csv was seen."""
import sys,io,contextlib
src=open(sys.argv[1]).read();sys.argv=['run',sys.argv[2],'/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(src)
O.clear()
for g in('Pritchardia','Sophora'):glm(f'P1 without {g}',I[I.genus.ne(g)],['Hydrochory'])
glm('P1 without both',I[~I.genus.isin(['Pritchardia','Sophora'])],['Hydrochory'])
# same genus, same island unit: island-born against arrivals
K=I[I.woody.notna()].groupby(['genus','u','end']).woody.agg(['mean','size']).unstack('end').dropna();Z=pd.DataFrame({'d':100*(K['mean'][1.]-K['mean'][0.]),'size':K['size'].sum(axis=1)}).reset_index()
two('P3b island-born minus arrivals, same genus and unit',Z,f"{100*K['mean'][0.].mean():.0f}% to {100*K['mean'][1.].mean():.0f}%")
# comparator limited to the source regions
S=[]
for u,q in E.groupby('u'):
    s=set(far[far.u.eq(u)].src.iloc[0].split('|'));m=d[d.cont&d.l2.isin(s)].drop_duplicates('plant_name_id').groupby('genus').woody.agg(['mean','count']);q=q.assign(m=q.genus.map(m['mean'][m['count']>=3])).dropna(subset=['m']);S.append(q.assign(d=100*(q['mean']-q.m)))
S=pd.concat(S);two('P3c against congeners in the source regions',S,f"{100*S.m.mean():.0f}% to {100*S['mean'].mean():.0f}%")
two('P3 without HI and NZ',E[~E.u.isin(['HAW','NZ'])],'')
mix=E[E.m.between(.02,.98)];two('P3 genera with both forms on continents',mix,f"{100*mix.m.mean():.0f}% to {100*mix['mean'].mean():.0f}%")
two('P3 in mostly woody genera (mirror of the herbaceous test)',E[E.m>=.5],f"{100*E[E.m>=.5].m.mean():.0f}% to {100*E[E.m>=.5]['mean'].mean():.0f}%")
print(pd.DataFrame(O,columns='test genera units species estimate lower upper p note'.split()).round(3).to_string(index=False))
