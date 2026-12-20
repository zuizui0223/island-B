"""Editorial integrity and aggregate accounting check; no biological refit."""
from pathlib import Path
import csv, re, math, hashlib, xml.etree.ElementTree as ET
base=Path(__file__).resolve().parent
root=base.parents[1]
read=lambda n:list(csv.DictReader(open(base/n)))
d=read('THINNING_AGGREGATES_V37.csv')
o=read('ORIGIN_AGGREGATES_V37.csv')
delete=read('ORIGIN_DELETION_V37.csv')
def get(r,m):
 x=[i for i in d if i['model']=='main' and i['region']==r and i['metric']==m and i['term']=='mean']
 assert len(x)==1, (r,m)
 return float(x[0]['estimate'])
for r,n in [('northern_midlatitude',742),('tropical',106)]:
 assert all(int(x['islands'])==n for x in d if x['model']=='main' and x['region']==r and x['term']=='mean' and x['metric'] in ('observed_diff','random_diff','extra_diff','whole_diff','rescue_diff'))
 assert math.isclose(get(r,'observed_diff')-get(r,'random_diff'),get(r,'extra_diff'),abs_tol=1e-10)
 assert math.isclose(get(r,'observed_diff')-get(r,'whole_diff'),get(r,'rescue_diff'),abs_tol=1e-10)
 assert math.isclose(get(r,'rescue_rare')-get(r,'rescue_common'),get(r,'rescue_diff'),abs_tol=1e-10)
for x in d:
 assert float(x['lower'])<=float(x['estimate'])<=float(x['upper'])
selected={x['subset']:x for x in o if x['set']=='all' and x['match']=='strict'}
v=lambda key:float(selected[key]['total_pt'])
assert math.isclose(v('all'),v('introduced')+v('native')+v('unknown'),abs_tol=1e-8)
assert math.isclose(v('all'),get('tropical','rescue_rare'),abs_tol=1e-6)
q=next(x for x in delete if x['set']=='all' and x['rule']=='strict')
assert 0<float(q['tagged_loss'])<float(q['expanded_loss'])<v('all')
for name in ['figure_3_v37.svg','figure_4_v37.svg']:ET.parse(base/name)
# Original five-figure candidate remains byte-identical by Git blob hash.
for rel,sha in [
 ('manuscript/MANUSCRIPT_JOINT_REPERTOIRE_20261207.md','96d9dd620cfe10f9bf9c50ff3ffe2d732dd59e90'),
 ('manuscript/SUPPLEMENTARY_INFORMATION_JOINT_REPERTOIRE_20261207.md','c86b615246693ecde1565e2fb23f16e6ba4be5e1'),
 ('manuscript/FIGURE_CAPTIONS_JOINT_REPERTOIRE_20261207.md','eb15fd908f2a2625b764feb2b4fd400e5e14e701')]:
 b=(root/rel).read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha,rel
for name in ['MANUSCRIPT_B_V37.md','SUPPLEMENT_B_V37.md','FIGURE_CAPTIONS_B_V37.md']:
 p=root/'manuscript'/name
 s=p.read_text()
 for link in re.findall(r'\]\(([^ )]+)\)',s):
  if link.startswith(('http:','https:','#')):continue
  assert (p.parent/link.split('#')[0]).exists(),(name,link)
abstract=(root/'manuscript/MANUSCRIPT_B_V37.md').read_text().split('## Abstract\n')[1].split('**Keywords:')[0].split()
assert len(abstract)<=250
print('Verified cohort counts, thinning and completion accounting, origin allocation/deletion, interval bounds, 2 SVGs, original 3 Git blobs, manuscript links, abstract:',len(abstract),'words. No biological refit.')
