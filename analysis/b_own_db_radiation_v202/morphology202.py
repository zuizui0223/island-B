"""Expand observed bee proboscis using direct species means from original SI.
Explicit sex-composition sensitivity; no model-estimated mouthpart values."""
import pathlib,json
import pandas as pd,numpy as np
from integrate202 import O,P,S,load,v,prev
import morphology as old
orig=old.measured
def measured():
 ts,rec=orig();c=pd.read_excel(S/'cariveau/source.xlsx');m=pd.read_excel(S/'melin/source.xlsx',header=1).rename(columns={'Genus':'genus'})
 fields=['genus','species','sample size','number of females','number of males','mean proboscis length (mm)','mean IT length (mm)','mean glossa length (mm)','mean prementum length (mm)']
 tables=[]
 for key,q in [('Cariveau2016',c),('Melin2019',m)]:
  a=q[fields].copy();a['species']=v.j.names(a.genus+' '+a.species.astype(str))
  assert a.species.notna().all() and a['sample size'].gt(0).all()
  assert (a['sample size']==a['number of females']+a['number of males']).all()
  assert (a['mean proboscis length (mm)']-(a['mean glossa length (mm)']+a['mean prementum length (mm)'])).abs().le(.03).all()
  a['source']=key;a['female_only']=a['number of males'].eq(0);tables.append(a)
  rec[key]={'species':a.species.nunique(),'individuals':int(a['sample size'].sum()),'female_only_species':int(a.female_only.sum())}
 a=pd.concat(tables,ignore_index=True)
 a.to_csv(O/'direct_new_sources.csv.gz',index=False)
 base=ts['direct_bee_tongue'][0];guilds=ts['direct_bee_tongue'][1]
 for tag,q in [('direct_bee_tongue_allsex',a),('direct_bee_tongue_female',a[a.female_only])]:
  z=q.groupby('species')['mean proboscis length (mm)'].median();out=pd.concat([base,z]).groupby(level=0).median()
  rec[tag+'_source']={'new_source_species':len(z),'new_unique_species':len(set(z.index)-set(base.index)),'union_species':len(out)}
  pd.DataFrame({'species':out.index,'value':out.values,'visitor_key':[v.j.ident('visitor',x) for x in out.index]}).to_csv(O/f'{tag}_traits.csv.gz',index=False)
  ts[tag]=(out,guilds)
 # New original SI has paired ITD and proboscis. Keep total and size jointly
 # observed, not predicted; original Zurich is also joint individual data.
 return {k:ts[k] for k in ('direct_bee_tongue_allsex','direct_bee_tongue_female','recorded_bee_itd','direct_hawkmoth_tongue','direct_hoverfly_proboscis')},rec
if __name__=='__main__':
 old.O=O;old.load=load;old.measured=measured
 old.main()
