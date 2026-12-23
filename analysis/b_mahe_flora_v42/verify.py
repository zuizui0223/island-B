import json,math,sys
from pathlib import Path
a,b=[json.loads(Path(x).read_text()) for x in sys.argv[1:]]
def check(a,b):
 if isinstance(a,dict):
  assert a.keys()==b.keys()
  for k in a:check(a[k],b[k])
 elif isinstance(a,list):
  assert len(a)==len(b)
  for x,y in zip(a,b):check(x,y)
 elif type(a) is float:
  assert math.isclose(a,b,rel_tol=1e-5,abs_tol=1e-7),(a,b)
 else:assert a==b,(a,b)
check(a,b)
assert a['analyses']['exact1']['rare_model_gate'] is False
print('Original workbook reanalysis reproduces all aggregate counts and coefficients.')
