"""Direct head-width validation from the original interaction study; never substitute head width for ITD."""
exec(compile((Path:=__import__('pathlib').Path)(__file__).with_name('date_match.py').read_text(),str(Path(__file__).with_name('date_match.py')),'exec'))
with urllib.request.urlopen('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7042760/supplementaryFiles',timeout=70) as resp: b=resp.read()
z=zipfile.ZipFile(io.BytesIO(b))
member=next(n for n in z.namelist() if Path(n).name=='ECE3-10-2182-s004.xlsx')
x=z.read(member);assert hashlib.sha256(x).hexdigest()=='a04c607fda4532a531691de4f81f3833c355f506f20acf09fa7d98dc25431762'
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
