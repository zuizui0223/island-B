"""Direct/source-backed v17 flower data and measured continuous flower characters.
Comparison endpoints are independently selected before reading trait outcomes.
No genus imputation; multiple documented states use Jaccard distance."""
import pathlib,zipfile,json,hashlib
import pandas as pd,numpy as np
P=pathlib.Path('private_inputs')
ZIP=pathlib.Path('restored/v216DB2/island_DB2_v17_reviewed_expansion_checkpoint_20270102.zip')
A=['flower_primary_color','floral_symmetry','floral_form','tube_depth_class','flower_size_class','inflorescence_display']
C=['flower_primary_color','floral_symmetry']
M=['floral_form','tube_depth_class','flower_size_class']
def trait_maps():
 z=zipfile.ZipFile(ZIP);d=pd.DataFrame(json.loads(z.read('integrated/owner_direct_plus_source.json')));d=d[d.resolved_for_primary.eq(True)]
 assert not d.duplicated(['accepted_species','trait_name']).any()
 m={k:x.set_index('accepted_species').canonical_signature.to_dict() for k,x in d.groupby('trait_name') if k in A}
 n=pd.read_csv(P/'restore_v200/v200_owner/extra_flower_traits.csv.gz')
 assert (n.value>0).all()
 mnum={k:np.log(x.groupby('species').value.median()).to_dict() for k,x in n.groupby('axis')}
 return m,mnum,{'digest':hashlib.sha256(ZIP.read_bytes()).hexdigest(),'file':'island_DB2_v17_reviewed_expansion_checkpoint_20270102.zip','direct_records':len(d),'by_axis':{k:len(m[k]) for k in A},'continuous_axes':{k:len(v) for k,v in mnum.items()}}
def g(a,b):
 if not isinstance(a,str) or not isinstance(b,str):return np.nan
 a=set(a.split('|'));b=set(b.split('|'));return 1-len(a&b)/len(a|b)
def attach(q,m,mnum):
 q=q.copy()
 for k,v in m.items():
  a=q.sa.map(v);b=q.sb.map(v)
  q['v17_'+k]=[g(s,t) for s,t in zip(a,b)]
 for k,v in mnum.items():q['measured_'+k]=(q.sa.map(v)-q.sb.map(v)).abs()
 for k,cols,n in [('color_symmetry',C,2),('morphology',M,2),('floral_any',A,2)]:
  w=q[['v17_'+i for i in cols]];q[k]=w.mean(axis=1).where(w.notna().sum(axis=1).ge(n));q[k+'_axes']=w.notna().sum(axis=1)
 return q
