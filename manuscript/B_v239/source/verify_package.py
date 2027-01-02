from pathlib import Path
import csv, hashlib, json, re, zipfile
from collections import Counter
P = Path(__file__).resolve().parents[1]
BASE = P.parent/'B_v238'
def rows(name):
    with ((BASE if name.startswith('audit/') else P)/name).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))
coverage = rows('audit/version_coverage_v149_v237.csv')
assert [int(r['version']) for r in coverage] == list(range(149, 238))
assert all(r['source_summaries'] and r['allocation'] and r['reviewed_scientific_point'] for r in coverage)
sources = rows('audit/v238_source_index.csv')
with zipfile.ZipFile(BASE/'audit/source_readmes.zip') as z:
    assert z.testzip() is None
    for r in sources:
        assert hashlib.sha256(z.read('audit/'+r['file'])).hexdigest() == r['sha256'], r['file']
tests=rows('audit/v171_v172_corrected_tests.csv')
assert Counter(r['version'] for r in tests)=={'171':32,'172':304}
assert all(float(r['lo'])<=float(r['beta'])<=float(r['hi']) and float(r['p_holm_panel'])<=.05 for r in tests)
figure=rows('figure_data.csv')
assert set(r['figure'] for r in figure)==set('123456')
assert len(figure)==68
with (BASE/'figure_data.csv').open(newline='') as f:
    prior=list(csv.DictReader(f))
for r in prior: r['figure']={'3':'4','4':'3'}.get(r['figure'],r['figure'])
assert Counter(tuple(r.items()) for r in prior)==Counter(tuple(r.items()) for r in figure)
assert next(r['figure'] for r in figure if r['version']=='v202')=='3'
assert next(r['figure'] for r in figure if r['version']=='v184')=='4'
for n in ['1','2','3','4','5','S1']:
    orig={'3':'4','4':'3'}.get(n,n)
    for ext in ['png','pdf','svg']:
        assert (P/f'figures/Fig{n}.{ext}').read_bytes()==(BASE/f'figures/Fig{orig}.{ext}').read_bytes()

for r in figure:
    for a,b in [('lower','upper'),('genus_lower','genus_upper')]:
        if r[a] and r[b]: assert float(r[a]) <= float(r['estimate']) <= float(r[b]), r
def value(v,label):
    return next(float(r['estimate']) for r in figure if r['version']==v and r['label']==label)
assert value('v184','Direct α − β')==.514
assert value('v202','Between-guild turnover')==-.0822
assert value('v202','Within-guild replacement')==.0716
assert value('v237','Climate − guild')==1.502
for ver, stage, fitted in [(236,112,176),(237,192,45)]:
    receipt=json.loads((BASE/f'audit/b_v{ver}_verified.json').read_text())
    assert receipt['verified_stage_panels']==stage and receipt['verified_fitted_models']==fitted
    assert receipt['native']['islands']==440
man=(P/'manuscript.md').read_text()
abstract=man.split('## Abstract\n',1)[1].split('\n## Introduction',1)[0]
assert len(abstract.split())<=150
assert len(re.findall(r'^\*\*Fig\. [1-5] ',man,re.M))==5
for n in ['1','2','3','4','5','S1']:
    for ext in ['png','pdf','svg']:
        f=P/f'figures/Fig{n}.{ext}'
        assert f.stat().st_size>500
for f in (P/'documents').glob('*.docx'):
    with zipfile.ZipFile(f) as z:
        assert z.testzip() is None and 'word/document.xml' in z.namelist()
assert len(list((P/'documents').glob('*.docx')))==3
assert len(list((P/'documents').glob('*.pdf')))==4
for f in (P/'documents').glob('*.pdf'):
    assert f.read_bytes().startswith(b'%PDF-')
print(f'PASS: {len(coverage)} version allocations; {len(sources)} source hashes; {len(tests)} corrected aggregate rows; {len(figure)} figure-data rows; five main figures and one supporting figure; three DOCX and four PDF documents. Abstract: {len(abstract.split())} words.')
