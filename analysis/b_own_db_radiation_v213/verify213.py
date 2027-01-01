import pathlib,sys,json,gzip,base64,hashlib
H=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'b_own_db_radiation_v205'))
from verify import check
r=json.loads((H/'results/receipt.json').read_text())
b=base64.b64decode(''.join(f.read_text().strip() for f in sorted((H/'results').glob('replay.part*'))));assert hashlib.sha256(b).hexdigest()==r['sha256']
v=json.loads(gzip.decompress(b));assert check(v)==r['verified_fits']
a=r['integration'];assert a['baseline']['edges']==20489 and a['curated_raw']['rows']==981982 and a['curated_raw']['coordinates']==784432 and a['whole']['new_edges_vs_v212']==0 and a['bee']['new_edges_vs_v212']==347
x=v['results']['all/distinct/m2/new_whole/geo'];assert x['support']['rows']==72
assert v['results']['oceanic/strict/m2/new_bee/adjusted']['status']=='insufficient'
print('B v213 aggregate replay PASS',r['verified_fits'])
