from pathlib import Path
import re,xml.etree.ElementTree as ET
root=Path(__file__).resolve().parents[1]; m=root/'manuscript'
old=(m/'SUPPLEMENT_B_V38.md').read_text(); new=(m/'SUPPLEMENT_B_V46.md').read_text(); main=(m/'MANUSCRIPT_B_V46.md').read_text()
def table(s,n):
    match=re.search(r'^(?:\*\*|### )Table S'+str(n)+r'\.[^\n]*$',s,re.M)
    # Last two new captions are plain paragraph headings
    if match is None:match=re.search(r'^Table S'+str(n)+r'\.[^\n]*$',s,re.M)
    assert match,n
    lines=s[match.end():].splitlines();i=next(i for i,x in enumerate(lines) if x.startswith('|'));j=i
    while j<len(lines) and lines[j].startswith('|'):j+=1
    return lines[i:j]
def nums(rows):return [re.findall(r'[−+\-]?\d+(?:\.\d+)?',x) for x in rows]
for i,n in enumerate([1,2,3,4,5,6,7,23,24,25,26,21,22],1):
    assert nums(table(old,n))==nums(table(new,i)),(n,i)
assert len(re.findall(r'^### [123]\. ',main,re.M))==3
assert len(re.findall(r'^### Figure [1-4]\. ',main,re.M))==4
assert len(re.findall(r'^## Figure S[1-4]\. ',new,re.M))==4
for a in ['−0.01','4.42','−0.14','4.11','3.62','13.17','3.76']:
    assert a in main,a
assert 'github.com' not in new
assert len(new.split())<.5*len(old.split())
assert len(main.split('## Abstract')[1].split('**Keywords:')[0].split())<=250
ET.parse(root/'figures/repertoire_v46/concept.svg')
print('13 selected numerical tables preserve all numerical tokens; 3 Results sections, 4 main and 4 supplemental legends; abstract <=250; SI <50% of original; concept SVG valid.')
