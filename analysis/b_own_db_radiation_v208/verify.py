import json,gzip,pathlib,sys
P=pathlib.Path(__file__).parent;sys.path.insert(0,str(P.parent/'b_own_db_radiation_v205'))
from verify import check
if len(sys.argv)>1:
 o=pathlib.Path(sys.argv[1]);n=0
 for k in ['pair','complete']:
  v=json.load(gzip.open(o/(k+'_results.json.gz'),'rt'));c=check(v);print(k,c,'PASS');n+=c
 print('All owner-side numerical replay',n,'PASS')
else:
 p=P/'results';v=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('primary_replay.part*')))));r=json.loads((p/'receipt.json').read_text())
 assert r['climate']['archive_receipt']['exact_archives']==103
 assert r['climate']['native_union']==41418 and r['source']['primary_edges']==20387
 assert r['key_support']['oceanic/congeners/m2']['both']['pairs']==64
 assert r['key_support']['oceanic/strict/m2']['both']['pairs']==12
 assert check(v)==r['github_fits']
 for d in r['replacement'].values():assert abs(d['guild_cross']+d['replacement']+d['identity_equal']-1)<1e-9
 print('B v208 selected aggregate models',r['github_fits'],'PASS')
