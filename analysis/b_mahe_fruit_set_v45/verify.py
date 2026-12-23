import json,math,sys
from pathlib import Path
a,b=[json.loads(Path(p).read_text()) for p in sys.argv[1:]]
def compare(a,b,path=''):
    if isinstance(a,dict):
        assert isinstance(b,dict) and a.keys()==b.keys(),path
        for k,v in a.items():compare(v,b[k],path+'/'+k)
    elif isinstance(a,list):
        assert isinstance(b,list) and len(a)==len(b),path
        for i,(x,y) in enumerate(zip(a,b)):compare(x,y,path+'/'+str(i))
    elif isinstance(a,float):
        assert isinstance(b,(float,int)) and math.isclose(a,b,rel_tol=1e-6,abs_tol=1e-7),(path,a,b)
    else: assert a==b,(path,a,b)
compare(a,b)
assert b['published']['fig93_records']==1035 and b['published']['fig94_records']==810
assert b['linkage']['unique_matches']['units']==66 and b['models']['0.8']['sample']['units']==58
assert b['nested_site_prediction']['sites']==8
print('v45: independent workbook recomputation matches frozen results')
