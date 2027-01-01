import json,gzip,pathlib,sys
P=pathlib.Path(__file__).parent;sys.path.insert(0,str(P.parent/'b_own_db_radiation_v205'))
from verify import check
if len(sys.argv)>1:
 d=pathlib.Path(sys.argv[1]);n=0
 for name in ['origin','extension']:
  v=json.load(gzip.open(d/(name+'_results.json.gz'),'rt'));c=check(v);print(name,c,'PASS');n+=c
 print('All',n,'PASS')
else:
 p=P/'results';v=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('primary_replay.part*')))));r=json.loads((p/'receipt.json').read_text())
 assert r['crosswalk']['coverage']['full']['total']==425
 assert sum(r['crosswalk']['coverage']['full']['origin_manual'].values())==311
 assert r['crosswalk']['source_overlap']['binary_disagreement']==78
 assert check(v)==r['github_fits'];print('Selected',r['github_fits'],'PASS')
