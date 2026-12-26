"""Direct head-width validation from the original interaction study; never substitute head width for ITD."""
exec(compile((Path:=__import__('pathlib').Path)(__file__).with_name('date_match.py').read_text(),str(Path(__file__).with_name('date_match.py')),'exec'))
import concurrent.futures as cf, tarfile
expected='a04c607fda4532a531691de4f81f3833c355f506f20acf09fa7d98dc25431762'
filename='ECE3-10-2182-s004.xlsx'
def download(url):
    req=urllib.request.Request(url,headers={'User-Agent':'island-B research reproducibility audit/1.0'})
    with urllib.request.urlopen(req,timeout=45) as resp:return resp.read(40_000_000)
def extract(raw):
    if hashlib.sha256(raw).hexdigest()==expected:return raw
    if zipfile.is_zipfile(io.BytesIO(raw)):
        z=zipfile.ZipFile(io.BytesIO(raw))
        for n in z.namelist():
            if Path(n).name==filename:
                b=z.read(n)
                if hashlib.sha256(b).hexdigest()==expected:return b
    try:
        with tarfile.open(fileobj=io.BytesIO(raw),mode='r:*') as z:
            for n in z.getmembers():
                if Path(n.name).name==filename:
                    b=z.extractfile(n).read()
                    if hashlib.sha256(b).hexdigest()==expected:return b
    except tarfile.TarError:pass
    raise ValueError('no checksum-matched supplement')
def attempt(url):
    try:
        b=extract(download(url));print('RECOVERED',url,flush=True);return b
    except Exception as e:print('SOURCE_ATTEMPT',url,repr(e),flush=True);return None
def oa_archive():
    from xml.etree import ElementTree as ET
    try:
        root=ET.fromstring(download('https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC7042760'))
        for item in root.iter('link'):
            if item.get('format')=='tgz':
                url=item.get('href').replace('ftp://','https://',1)
                b=attempt(url)
                if b:return b
    except Exception as e:print('OA_ERROR',repr(e),flush=True)
    return None
urls=['https://pmc.ncbi.nlm.nih.gov/articles/PMC7042760/bin/'+filename,'https://pmc.ncbi.nlm.nih.gov/articles/instance/7042760/bin/'+filename,'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7042760/supplementaryFiles']
with cf.ThreadPoolExecutor(max_workers=4) as exe:
    fut=[exe.submit(attempt,u) for u in urls]+[exe.submit(oa_archive)]
    results=[x.result() for x in cf.as_completed(fut)]
x=next((y for y in results if y is not None),None)
assert x is not None,'public routes did not return checksum-pinned S4'
q=pd.read_excel(io.BytesIO(x),header=1,dtype=str)
assert {'pollinator','head width [mm]','proboscis length [mm]'}<=set(q)
q['head']=pd.to_numeric(q['head width [mm]'],errors='coerce')
q['glossa']=pd.to_numeric(q['proboscis length [mm]'],errors='coerce')
q['label']=q.pollinator.map(label)
q=q[q['head'].gt(0)&q['head'].lt(30)].copy()
print('ORIGINAL_TRAIT_TABLE',dict(rows=len(q),labels=q.label.nunique()),flush=True)
dups=q.groupby('label')['head'].nunique();q=q[q.label.isin(dups[dups.eq(1)].index)].drop_duplicates('label')
# Exact raw name with punctuation/whitespace normalization from same study, then exact species binomial only.
a['orig_key']=a.raw_bee.map(label)
hm=q.set_index('label')['head']
a['head_original']=a.orig_key.map(hm)
# compare independent dataset species within exact matched network traits; no extrapolation.
hmed=med.copy()
sp=s.set_index('SpeciesID')
hmed['exact_key']=[exact_name(sp.loc[i,'SpeciesName']) if i in sp.index else None for i in hmed.index]
hmed['morph_key']=[morph(sp.loc[i,'MorphoSpecies']) if i in sp.index else None for i in hmed.index]
hmed['family']=[str(sp.loc[i,'Family']).lower() if i in sp.index else '' for i in hmed.index]
def mp(key):
    v=hmed[hmed[key].notna()];n=v.groupby(['family',key]).size()
    v=v.set_index(['family',key]);return v.loc[v.index.isin(n[n.eq(1)].index),'bee_headwidth'].to_dict()
em=mp('exact_key');mm=mp('morph_key')
a['head_zenodo']=[em.get((f,k),mm.get((f,m),np.nan)) for f,k,m in zip(a.family,a.exact_key,a.morph_key)]
j=a[['bee','head_original','head_zenodo','exact','morph_key']].drop_duplicates().dropna(subset=['head_original','head_zenodo'])
for mode,v in [('named',j[j.exact]),('morph',j[j.morph_key.notna()])]:
    x=v.drop_duplicates('bee');print('HEAD_AGREEMENT',mode,dict(n=len(x),rho=float(x[['head_original','head_zenodo']].corr(method='spearman').iloc[0,1]) if len(x)>2 else None,median_abs_log2_ratio=float(np.median(abs(np.log2(x.head_original/x.head_zenodo)))) if len(x) else None),flush=True)
print('HEAD_MATCH',dict(edges=int(a.head_original.notna().sum()),taxa=a.loc[a.head_original.notna(),'bee'].nunique()),flush=True)
rows=[]
for mode,tab in [('all_observations',a),('caught_only_sensitivity',a[a.caught])]:
    for site,h in tab.groupby('Plot'):
        if not h.target.any():continue
        v=set(h.bee);k=set(h.loc[h.head_original.notna(),'bee']);cov=len(k)/len(v)
        rows.append(dict(mode=mode,site=site,taxa=len(v),matched=len(k),coverage=cov,site_gate=len(k)>=5 and cov>=.7 and h.plant.nunique()>=5))
r=pd.DataFrame(rows);r.to_csv(o/'ORIGINAL_HEADWIDTH_COVERAGE.csv',index=False);j.to_csv(o/'HEADWIDTH_AGREEMENT.csv',index=False)
print('HEAD_SITE_SUPPORT\n'+r.to_string(index=False),flush=True)
print('HEAD_SITE_COUNTS',r.groupby('mode').site_gate.sum().to_dict(),flush=True)
print('STOP: head width is independent metric, not ITD; no formal island effect.',flush=True)
