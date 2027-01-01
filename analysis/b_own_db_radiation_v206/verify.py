import json,gzip,pathlib,sys
P=pathlib.Path(__file__).parent;sys.path.insert(0,str(P.parent/'b_own_db_radiation_v205'))
from verify import check
if len(sys.argv)>1:
 d=pathlib.Path(sys.argv[1]);n=0
 for name in ['history','source']:
  v=json.load(gzip.open(d/(name+'_results.json.gz'),'rt'));c=check(v);print(name,c,'PASS');n+=c
 print('All',n,'PASS')
else:
 p=P/'results';v=json.loads(gzip.decompress(b''.join(f.read_bytes() for f in sorted(p.glob('primary_replay.part*')))));r=json.loads((p/'receipt.json').read_text())
 assert r['prior_v205']['observed_links']==20353 and r['prior_v205']['native_species']==51881
 assert r['geology_source']['geological_origin_fits']==0
 assert check(v)==r['github_fits'];print('Selected',r['github_fits'],'PASS')
