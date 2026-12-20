import json,sys,csv
from pathlib import Path
x=json.loads(Path(__file__).with_name('aggregate.json').read_text())
assert len(x)==40
w=csv.writer(sys.stdout)
w.writerow('panel design tested comparable native_larger introduced_larger ties unavailable mean min max'.split())
for k,items in sorted(x.items()):
 for label,(n,c,neg,pos,total,lo,hi) in items.items():
    assert n>=c>=neg+pos>=0
    assert (c>0 and lo-1e-7<=total/c<=hi+1e-7) or (c==0 and lo==hi==None and total==0)
    if label=='subsets':assert n==31
    if label.endswith('_jack'):assert n=={'geo_k5_jack':5,'geo_k10_jack':10,'geo_k20_jack':20,'geo50_climate10_jack':10}[label]
    w.writerow([k,label,n,c,neg,pos,c-neg-pos,n-c,*([round(v,6) for v in (total/c,lo,hi)] if c else ['NA']*3)])
for tree,old in [('ALLMB',-25.866563),('ALLOTB',-21.881885)]:
 a=x[tree+'/direct/no_Solanum']
 assert abs(a['geo_k5'][4]-old)<1e-5
 assert a['subsets'][:3]==[31,31,31]
 assert a['geo_k5_omit_taxon'][:3]==[{'ALLMB':7,'ALLOTB':6}[tree]]*3
 assert a['geo_k10_omit_taxon'][1]==0
 for panel in ['no_both','no_Mallotus_no_Solanum']:
    b=x[tree+'/direct/'+panel]['geo_k5']
    assert b[1:4]==[1,0,0]
