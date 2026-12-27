"""Exploratory, written after RESULTS.csv was seen."""
import sys,io,contextlib
src=open(sys.argv[1]).read();sys.argv=['x']+sys.argv[2:]+['/dev/null']
with contextlib.redirect_stdout(io.StringIO()):exec(src)
O.clear();s0=s.copy();p0=pool
# one vote per genus, status and unit, on islands and on the continent
s=s0.assign(g=s0.work_species.map(gen)).drop_duplicates(['u','g','end']);pool={u:P.assign(g=P.taxon_name.map(gen)).drop_duplicates(['g','wide']) for u,P in p0.items()}
for k in('poll','am','nfix'):z=tab(k);est(f'{k} A, one vote per genus',z,'A');est(f'{k} raw, one vote per genus',z,'raw');est(f'{k} S, one vote per genus',z,'S')
pool=p0
# endemic as flagged in GIFT instead of WCVP
f_=pd.read_csv(isl,low_memory=False);f_=f_[f_.endemic_ref.notna()|f_.endemic_list.notna()];f_=f_.merge(o[['entity_ID','l3']],on='entity_ID');f_['u']=f_.l3.replace(J);gf=f_.assign(x=f_[['endemic_ref','endemic_list']].max(axis=1)).groupby(['u','work_species']).x.max();s=s0.copy();i=pd.MultiIndex.from_frame(s[['u','work_species']]);v=gf.reindex(i).to_numpy();s=s[~np.isnan(v)].copy();s['end']=v[~np.isnan(v)]>0
for k in('poll','am','nfix'):est(f'{k} S, GIFT endemic flags',tab(k),'S')
s=s0
L=[]
for k in('poll','am','nfix'):
    for F_ in s0.assign(f=s0.work_species.map(fam)).f.value_counts().index[:25]:est('x',tab(k,fam.ne(F_)),'S');r=O.pop();L.append((k,F_,round(r[3],2),round(r[6],4)))
print(pd.DataFrame(O,columns='test units regions est lower upper p shares'.split()).round(3).to_string(index=False))
for k in('poll','am','nfix'):x=sorted([l for l in L if l[0]==k],key=lambda l:l[2]);print(k,'S leaving one family out, range',x[0],x[-1])
h=fam[T.am.eq(0)];z=s0[s0.work_species.isin(h.index)].assign(f=lambda q:q.work_species.map(fam));print('non-mycorrhizal species by family',z.groupby('f').agg(n=('end','size'),endemic=('end','mean')).sort_values('n',ascending=False).head(8).round(2).to_string())
z=s0[s0.work_species.map(T.nfix).eq(1)].assign(g=lambda q:q.work_species.map(gen));print('N-fixing genera',z.groupby('g').agg(n=('end','size'),endemic=('end','sum')).sort_values('n',ascending=False).head(10).to_string())
