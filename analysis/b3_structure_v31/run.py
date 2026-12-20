"""Run from parent with v29 events and private coding sheet."""
import pandas as pd, json
from pathlib import Path
base=Path('v31')
z=pd.read_csv('v29/events.csv')
a=pd.read_csv('B3_flora_v31.csv',keep_default_na=False)
assert a.species.is_unique and len(a)==38
keys=['tree','island','target','profile']
q=z[(z['mode']=='direct') & z.label.isin(['N','I'])].copy()
q=q[q.groupby(keys).label.transform('nunique')==2]
assert set(q.species)==set(a.species)
q=q.merge(a,on='species',validate='m:1')
assert q.groupby(keys).donors.nunique().max()==1
out={};rows=[];cells=[]
for status in ['regional','explicit']:
 for tree in ['ALLMB','ALLOTB']:
  for model in ['original','petal','display','fusion','strict','individual','detail','leea_short','leea_free','brush_equal','no_Solanum','complete','color_check','individual_color']:
    x=q[q.tree.eq(tree)].copy()
    if status=='explicit':x=x[x.tag.isin(['I','N'])]
    if model=='complete':x=x[x.mapped==x.total]
    if model in ['color_check','individual_color']:x=x[x.species!='Kalanchoe fedtschenkoi']
    if model=='no_Solanum':x=x[~x.species.str.startswith('Solanum ')]
    if model.startswith('leea'):x.loc[x.species=='Leea angulata','tube']=model.split('_')[1]
    if model=='brush_equal':x.loc[x.display=='brush','tube']='assumed'
    if model not in ['original','petal','display']:x=x[x.tube!='uncertain']
    x['unit']=x.display.replace(dict(cluster='individual',solitary='individual',ordinary='individual',panicle='individual'))
    extra={'fusion':['petals','tube'],'original':[],'petal':['petals'],'display':['petals','unit'],'individual_color':['petals','unit','tube'],'individual':['petals','unit','tube'],'leea_free':['petals','unit','tube'],'detail':['petals','tube','display','detail']}.get(model,['petals','tube','display'])
    k=keys+extra
    x=x[x.groupby(k).label.transform('nunique')==2]
    s=x.groupby(k+['label']).dist.mean().unstack('label').reindex(columns=['I','N'])
    s['D']=s.I-s.N
    b=s.groupby('island').D.mean()
    out['/'.join([status,tree,model])]=[len(s),len(b),int((b<-.001).sum()),int((b>.001).sum()),round(float(b.sum()),7)]
    for i,v in b.items():
        g=x[x.island==i]
        rows.append([status,tree,model,g.reg.iloc[0],round(g.lon.iloc[0],3),len(s.xs(i,level='island')),v,'|'.join(sorted(g.species.unique()))])
    if len(s):cells.append(s.reset_index().assign(status=status,model=model))
r=pd.DataFrame(rows,columns='status tree model reg lon cells D species'.split())
r.to_csv(base/'scores.csv',index=False)
pd.concat(cells).to_csv(base/'cells.csv',index=False)
q.to_csv(base/'pairs.csv',index=False)
json.dump(out,open(base/'aggregate.json','w'),indent=1)
print(r.query("status=='regional' and model in ['strict','leea_short','brush_equal','individual','leea_free']").round(3).to_string(index=False))
print(r.query("status=='regional' and tree=='ALLMB' and model=='original'")[['reg','lon','D']])
