"""Editorial checks; compare numeric evidence to v37 and frozen supplement."""
from pathlib import Path
import re, hashlib
root=Path(__file__).resolve().parents[1]
m=root/'manuscript'
r=lambda n:(m/n).read_text()
old=r('MANUSCRIPT_B_V37.md');new=r('MANUSCRIPT_B_V38.md')
# No result edits. All 5 result subsections byte-identical.
assert old.split('## Results\n',1)[1].split('## Discussion',1)[0]==new.split('## Results\n',1)[1].split('## Discussion',1)[0]
oldsi=r('SUPPLEMENTARY_INFORMATION_JOINT_REPERTOIRE_20261207.md')
add=r('SUPPLEMENT_B_V37.md');newsi=r('SUPPLEMENT_B_V38.md')
# Every numerical table row preserved, including unsupported cases.
def rows(s):return [x for x in s.splitlines() if x.startswith('|') and re.search(r'\d',x) and not re.match(r'^\| (?:[1-5] |S1[67] )\| Note',x)]
from collections import Counter
need=Counter(rows(oldsi)+rows(add));have=Counter(rows(newsi))
assert not (need-have),list((need-have).items())[:5]
for i in range(1,20):assert re.search(fr'^## Note S{i}\. ',newsi,re.M),i
for i in range(1,27):assert re.search(fr'(?:\*\*|### )Table S{i}\.',newsi),i
for i in range(1,6):assert f'### Figure {i}.' in new
for i in (16,17):assert f'### Figure S{i}.' in newsi
assert '10.1371/journal.pbio.1001569' in new
a=new.split('## Abstract\n')[1].split('**Keywords:')[0].split()
assert len(a)<=250
assert len(new.split('**Keywords:**')[1].split('\n')[0].split(';'))<=5
for f in ('MANUSCRIPT_B_V38.md','SUPPLEMENT_B_V38.md','FIGURE_CAPTIONS_B_V38.md'):
 for link in re.findall(r'\]\(([^ )]+)\)',r(f)):
  if link.startswith(('http:','https:','#')):continue
  assert (m/link.split('#')[0]).exists(),(f,link)
print('All v37 Results text unchanged; supporting table rows retained; 19 notes, 26 tables, 5+2 figure legends; abstract',len(a),'words; local links verified.')
