import pandas as pd
from run import registry,reconcile
n=pd.DataFrame([
['Species','Accepted','A x',1,1],
['Species','Accepted','B y',2,2],
['Species','Synonym','C z',3,1],
['Species','Synonym','D q',4,1],
['Species','Synonym','D q',5,2],
['Species','Unplaced','E k',6,1],
['Species','Synonym','A x',7,2]],columns=['taxon_rank','taxon_status','taxon_name','plant_name_id','accepted_plant_name_id'])
m=registry(n)
assert m['a x']=='A x' and m['c z']=='A x' and 'd q' not in m and 'e k' not in m
d=pd.DataFrame({'name':[' A  X ','C z','B y'],'trait':[1,0,1]})
out,a=reconcile(d,'name','trait',m,{0,1})
assert list(out.name)==['B y'] and a['conflicting_species']==1
print('Taxonomic ambiguity and conflict tests passed')
