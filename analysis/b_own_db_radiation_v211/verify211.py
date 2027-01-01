import pathlib,sys,json,gzip,hashlib,base64
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v205'))
from verify import check
r=json.loads((H/'results/receipt.json').read_text())
b=base64.b64decode(''.join(f.read_text().strip() for f in sorted((H/'results').glob('replay.part*'))));assert hashlib.sha256(b).hexdigest()==r['sha256']
v=json.loads(gzip.decompress(b));assert {k:check(w) for k,w in v.items()}==r['github_selected_fits']
assert r['integration']['novel_named']==21 and r['integration']['core_edges']==20440
assert r['direct_support']['oceanic']==87 and r['direct_support']['oceanic_strict_cross']==12
g=v['geometry'];assert g['support']['oceanic/log_strict/climate_res/frag250']['units']==388
for origin in ['oceanic','oceanic_volcanic']:
 for norm in ['climate_res','climate_relative']:
  a=[w['coefficients']['frag250']['log_strict_minus_'+norm]['beta'] for k,w in g['results'].items() if k.startswith(f'{origin}/log_strict/{norm}/leaveout/') and w['status']=='fit']
  assert len(a)==(8 if origin=='oceanic' else 7) and min(a)>0
print('B v211 independently replayed:',r['github_selected_fits'],'PASS')
