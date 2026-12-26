"""Audit Brazilian individual ITD sex/caste; no species-level raw export."""
import hashlib,json,re,tempfile
from pathlib import Path
import numpy as np,pandas as pd,requests
MD5='3bc94ba361974fbb085ac9f8bba031c6'
TRAIT_MD5='41330dd3eb540de886b5df3666a08ec5'
def norm(s):return s.astype('string').str.strip().str.replace(r'\s+',' ',regex=True).str.casefold()
def scalar(s):
    s=s.astype('string').str.strip().str.replace(',','.',regex=False)
    return pd.to_numeric(s.where(s.str.fullmatch(r'[0-9]+(?:\.[0-9]+)?',na=False)),errors='coerce')
def female_table(p,trait_path):
    t=pd.read_csv(trait_path,encoding='utf-8-sig',encoding_errors='replace',dtype=str,keep_default_na=False);t.columns=t.columns.str.strip()
    needed={'Family','Genus','Specific epithet'}
    if not needed.issubset(t.columns):raise ValueError('Trait taxonomy header missing: '+repr(sorted(needed-set(t.columns))))
    names=t.Genus.str.strip()+' '+t['Specific epithet'].str.strip()
    z=pd.DataFrame({'name':norm(names),'family':norm(t.Family)})
    z=z[names.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+',na=False)&z.family.ne('')&~z.family.str.contains('\ufffd',regex=False)].drop_duplicates()
    ambiguous=z.name.duplicated(keep=False);registry=z[~ambiguous].set_index('name').family
    
    d=pd.read_csv(p,encoding='utf-8-sig',encoding_errors='replace',dtype=str,keep_default_na=False);d.columns=d.columns.str.strip()
    required=['Id','Genus','Specific epithet','ITD','Sex'];missing=set(required)-set(d.columns)
    if missing:raise ValueError('Specimen header missing: '+repr(sorted(missing))+'; columns: '+repr(list(d.columns)))
    x=pd.DataFrame({'id':d.Id.str.strip(),'name':d.Genus.str.strip()+' '+d['Specific epithet'].str.strip(),'family':norm(d.Genus.str.strip()+' '+d['Specific epithet'].str.strip()).map(registry).fillna(''),'sex':norm(d.Sex),'mm':scalar(d.ITD)})
    audit={'rows':len(d),'family_registry_species':len(registry),'ambiguous_registry_species':int(z.loc[ambiguous,'name'].nunique()),'specimen_rows_without_unique_family':int(x.family.eq('').sum()),'columns':list(d.columns),'raw_sex_counts':x.sex.value_counts().to_dict(),'caste_column_available':any(c.casefold()=='caste' for c in d.columns)}
    q=x[x.name.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+',na=False)&x.family.ne('')&~x.family.str.contains('\ufffd',regex=False)&x.id.ne('')&~x.id.str.contains('\ufffd',regex=False)&x.mm.between(.1,30)].drop_duplicates()
    dup=q.id.duplicated(keep=False);audit['conflicting_sample_ids']=int(q.loc[dup,'id'].nunique());q=q[~dup].copy();q['name']=norm(q.name);q['sex']=q.sex.map({'female':'female','f':'female','male':'male','m':'male'})
    bad=q.groupby('name').family.nunique();q=q[q.name.isin(bad[bad.eq(1)].index)]
    audit['valid_samples']=len(q);audit['valid_species']=int(q.name.nunique());audit['unknown_sex_samples']=int(q.sex.isna().sum())
    g=q.dropna(subset=['sex']).groupby(['name','family','sex']).mm.agg(['median','size']).reset_index()
    panels={}
    for sex in ['female','male']:
        a=g[g.sex.eq(sex)].copy();panels[sex]=a.rename(columns={'median':'mm','size':'n'}).set_index('name')[['family','mm','n']]
        audit[sex]={'species':len(a),'samples':int(a['size'].sum()),'species_2_samples':int(a['size'].ge(2).sum()),'median_itd_mm':float(a['median'].median()) if len(a) else None}
    return panels,audit
def download(f,p,digest,size):
    assert f['computed_md5']==digest and f['size']==size
    r=requests.get(f.get('downloadUrl') or f['download_url'],timeout=90);r.raise_for_status();b=r.content
    assert len(b)==size and hashlib.md5(b).hexdigest()==digest
    p.write_bytes(b)
def main():
    m=requests.get('https://api.figshare.com/v2/articles/7100525/versions/4',timeout=60);m.raise_for_status();data=m.json()
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'specimens.csv';q=Path(tmp)/'traits.csv'
        fs={f['name']:f for f in data['files']}
        download(fs['Brazilian_bees_specimens_data.csv'],p,MD5,202003)
        download(fs['Brazilian_bees_traits.csv'],q,TRAIT_MD5,230011)
        try:panels,audit=female_table(p,q)
        except ValueError as e:
            result={'status':'schema_blocker','detail':str(e),'specimen_md5':MD5,'trait_md5':TRAIT_MD5}
        else:
            x=pd.read_csv(q,dtype=str,encoding='utf-8-sig',keep_default_na=False);x.columns=x.columns.str.strip()
            name=x.Genus.str.strip()+' '+x['Specific epithet'].str.strip()
            z=pd.DataFrame({'name':norm(name),'family':norm(x.Family),'published_mm':scalar(x.ITDmeasured)})
            z=z[name.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+',na=False)&z.published_mm.between(.1,30)].drop_duplicates();z=z[~z.name.duplicated(keep=False)].set_index('name')
            f=panels['female'].join(z.rename(columns={'family':'published_family'}),how='inner');f=f[f.family.eq(f.published_family)]
            both=panels['female'].join(panels['male'].rename(columns={'family':'male_family','mm':'male_mm','n':'male_n'}),how='inner');both=both[both.family.eq(both.male_family)]
            def summary(a,b):
                d=np.log2(a/b);return {'n':len(d),'median_log2_ratio':float(d.median()) if len(d) else None,'median_abs_log2_difference':float(d.abs().median()) if len(d) else None,'fraction_abs_difference_ge_25pct':float(d.abs().ge(np.log2(1.25)).mean()) if len(d) else None}
            result={'status':'verified','specimen_md5':MD5,'trait_md5':TRAIT_MD5,'audit':audit,'female_vs_published_species_mean':summary(f.mm,f.published_mm),'female_vs_male_median':summary(both.mm,both.male_mm),'scope':'Female measured ITD; caste not resolved, not a worker measurement. Same specimens underlying published mean; not independent replication. No raw species-level values exported.'}
    Path('V74.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('V74_RESULT',json.dumps(result,allow_nan=False),flush=True)
def fixture():
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)/'a.csv';q=Path(t)/'trait.csv';q.write_text('Family,Genus,Specific epithet\nApidae,Bombus,terrestris\n');p.write_text('Id,Family,Genus,Specific epithet,ITD,Sex\n1,Apidae,Bombus,terrestris,3.2,Female\n2,Apidae,Bombus,terrestris,2.8,Female\n3,Apidae,Bombus,terrestris,2.5,Male\n4,Apidae,Bombus,terrestris,4,Female\n4,Apidae,Bombus,terrestris,5,Female\n5,Apidae,Bombus,unknown,3,Female\n')
        s,a=female_table(p,q);assert a['specimen_rows_without_unique_family']==1;assert np.isclose(s['female'].mm.iloc[0],3) and a['conflicting_sample_ids']==1 and s['female'].n.iloc[0]==2
    print('V74 specimen QC fixture passed')
if __name__=='__main__':
    import sys
    fixture()
    if '--self-test' not in sys.argv:main()
