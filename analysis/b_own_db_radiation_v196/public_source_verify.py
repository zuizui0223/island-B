"""Download exact public sources and independently reproduce raw counts."""
import hashlib,json,pathlib,re,subprocess,tempfile
import pandas as pd,requests
p=pathlib.Path(__file__).parent/'results'
j=json.loads((p/'source_join_summary.json').read_text())
def get(url,sha):
    r=requests.get(url,timeout=(15,90),headers={'User-Agent':'IslandB research data verification'});r.raise_for_status();assert hashlib.sha256(r.content).hexdigest()==sha;return r.content
def name(s):
    s=str(s).replace('_',' ').strip()
    return s if re.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+',s) and s.split()[1] not in ['sp','spp','cf','aff','indet','unknown'] else None
with tempfile.TemporaryDirectory() as td:
    td=pathlib.Path(td)
    f=td/'data.xlsx';f.write_bytes(get('https://zenodo.org/api/records/19221853/files/Data_Quitianetal2026_B.xlsx/content','4e0c4a293e2a522e67bc1f87f567249d45b42000b78eaef9d355e8658b1987a6'))
    d=pd.read_excel(f);assert len(d)==j['raw_rows'];d['visits']=pd.to_numeric(d['N.Int'],errors='coerce');d=d[d.visits.gt(0)].copy()
    assert len(d)==j['positive_raw_records'] and d.visits.sum()==j['raw_observed_visits']
    d['plant']=d.Plant_sp.map(name);d['visitor']=d.Poll_sp.map(name)
    assert d.plant.nunique()==j['source_named_plant_species'] and d.visitor.nunique()==j['source_named_visitor_species']
    assert len(d.dropna(subset=['plant','visitor'])[['Island','plant','visitor']].drop_duplicates())==j['named_source_pairs']
    assert d.groupby('Island').visits.agg(['size','sum']).to_dict('index')==j['raw_by_island']
    f=td/'paper.pdf';f.write_bytes(get('https://research.fs.usda.gov/download/treesearch/65277.pdf','88af82a2df7aaab03fdca69f9557e9fdb75f8269de1d24472281e0f08964ac59'))
    txt=subprocess.check_output(['pdftotext','-layout',str(f),'-'],text=True).split('Effective pollinators based on specimen collection',1)[1].split('Abbreviation: NA',1)[0]
    vals=[]
    for genus in ['Bidens','Dubautia','Haplostachys','Sida','Silene','Tetramolopium']:
        row=next(x for x in txt.splitlines() if re.search(r'^\s*'+genus+r'\s',x))
        cells=re.findall(r'\b\d+/\d+\b|\bNA\b',row);assert len(cells)==6
        vals.extend(tuple(map(int,v.split('/'))) for v in cells if v!='NA')
    assert len(vals)==j['hawaii_pollen']['observed_plant_guild_cells']
    assert sum(x[0] for x in vals)==j['hawaii_pollen']['pollen_positive'] and sum(x[1] for x in vals)==j['hawaii_pollen']['captured']
print('PASS exact public source hashes, Ogasawara raw counts, Hawaii pollen carriage totals; private roster joins are owner-side')
