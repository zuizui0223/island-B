from screen import *
assert len(valid)==147 and len(done)==117
e=pd.read_csv('v28/traits.csv')
for code,part in [('O','39d93'),('M','cd364'),('J','cf540')]:
 i=next(i for i in done if i.split('_')[-1].startswith(part))
 island=set(f.loc[f.island_id==i,'accepted_species'])&set(d.index)
 S=set().union(*(gift[k] for k in sources[i]))
 pool=S&set(d.index)
 gaps=set().union(*(hit[s] for s in pool-island))-set().union(*(hit[s] for s in pool&island))
 for j,v in e[e.island==code].iterrows():
    assert v.species not in S and v.species not in d.index
    candidate=[k for k in gaps if all(sum(u!=b for u,b in zip((c,v.form,v.ledger_symmetry),rare[k]))==1 for c in v.colour.split('|'))]
    e.at[j,'near']=bool(candidate)
print(e.groupby('island').near.sum())
e.to_csv('v29/recovered.csv',index=False)
