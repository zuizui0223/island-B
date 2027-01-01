import pathlib,json,gzip,base64,hashlib,sys
P=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent/'b_own_db_radiation_v205'))
from verify import check
r=json.loads((P/'results/receipt.json').read_text());b=base64.b64decode(''.join(f.read_text().strip() for f in sorted((P/'results').glob('replay.part*'))));assert hashlib.sha256(b).hexdigest()==r['sha256']
v=json.loads(gzip.decompress(b));m,d=v['macro'],v['direct'];assert r['full_local_fits']=={'macro':709,'direct':282}
assert r['integration']['source_rows']==1049 and r['integration']['new_named_links']==32
assert m['climate']['archive_receipt']['exact_archives']==103 and m['climate']['native_union']==41418
assert m['counts']['standard/all/within']['pairs']+m['counts']['standard/all/between']['pairs']==65648
assert d['expansion_support']['m2/all/distinct/both']['new']['pairs']==316
assert d['expansion_support']['m2/oceanic/strict/between']['new']['pairs']==12
assert m['common_axes']
assert m['leaveout']['db12_flower_primary_color/db12_floral_symmetry']['db12_flower_primary_color_minus_db12_floral_symmetry']['negative']==15
assert m['leaveout']['db12_tube_depth_class/db12_flower_size_class']['db12_tube_depth_class_minus_climate_res']['positive']==16
assert check(m)==r['github_selected_fits']['macro']==128 and check(d)==r['github_selected_fits']['direct']==24
print('B v210 152 selected macro and direct paired aggregate fits independently replayed: PASS')
