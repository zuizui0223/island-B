import json,gzip,pathlib,sys,hashlib,base64
P=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'b_own_db_radiation_v205'))
from verify import check
r=json.loads((P/'results/receipt.json').read_text())
b=base64.b64decode(''.join(f.read_text().strip() for f in sorted((P/'results').glob('replay.part*'))))
assert hashlib.sha256(b).hexdigest()==r['sha256']
v=json.loads(gzip.decompress(b))
assert v['climate']['archive_receipt']['exact_archives']==103
assert v['climate']['native_union']==41418
assert sum(x['anonymous_classified_edges'] for x in v['source'].values())==1516
assert v['counts']['2']['profiles']['expanded']==1793
assert v['support']['m2/all/expanded/distinct/both']['pairs']==315
assert v['support']['m2/all/expanded/distinct/matched_geo/base']['pairs']==227
assert v['support']['m2/oceanic/expanded/distinct/both']['pairs']==87
assert check(v)==r['fits']==296
print('B v209 296 aggregate fits and all paired contrasts independently replayed: PASS')
