"""v100.2: source-verified exclusion assays; wild and crop strata never pooled.
AF = original autofertility index, not inferred from SC or open reproduction.
Other exclusion outcomes can include abiotic pollen and apomixis; label accordingly.
"""
import argparse, hashlib, io, json, tarfile, zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd
import requests

RAZ_HASH='cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0'
RAZ_MEMBER='ncomms13313-s2.xlsx'
CURATED=Path(__file__).with_name('exclusion_literature.csv')
TARGETED=Path(__file__).with_name('exclusion_fabaceae_targeted.csv')
U='https://api.figshare.com/v2'
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url):
    r=requests.get(url,timeout=(15,60),headers={'User-Agent':'island-B reproducible public research source retrieval'})
    r.raise_for_status();return r.content

def archive_member(raw,member):
    if raw.startswith(b'PK'):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            names=[n for n in z.namelist() if Path(n).name.casefold()==member.casefold()]
            if len(names)==1:return z.read(names[0])
    else:
        with tarfile.open(fileobj=io.BytesIO(raw),mode='r:*') as z:
            names=[n for n in z.getmembers() if n.isfile() and Path(n.name).name.casefold()==member.casefold()]
            if len(names)==1:return z.extractfile(names[0]).read()
    raise ValueError('exact supplementary member unavailable: '+member)

def oa_package(pmc):
    api='https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id='+pmc
    root=ET.fromstring(get(api))
    links=[x.attrib['href'] for x in root.iter('link') if x.attrib.get('format')=='tgz']
    if len(links)!=1:raise ValueError('no unique OA package')
    return get(links[0].replace('ftp://','https://',1))

def recover_raz(path):
    if path.exists() and sha(path.read_bytes())==RAZ_HASH:return {'status':'verified_existing','sha256':RAZ_HASH}
    if path.exists():path.unlink()
    urls=[
        ('PMC direct',lambda:get('https://pmc.ncbi.nlm.nih.gov/articles/instance/5095580/bin/'+RAZ_MEMBER)),
        ('PMC OA package',lambda:archive_member(oa_package('PMC5095580'),RAZ_MEMBER)),
        ('Europe PMC archive',lambda:archive_member(get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5095580/supplementaryFiles'),RAZ_MEMBER)),
        ('Springer supplementary',lambda:get('https://static-content.springer.com/esm/art%3A10.1038%2Fncomms13313/MediaObjects/41467_2016_BFncomms13313_MOESM2_ESM.xlsx'))]
    failures={}
    for label,fn in urls:
        try:
            b=fn()
            if sha(b)!=RAZ_HASH:raise ValueError('sha256 mismatch')
            path.write_bytes(b);return {'status':'verified_recovered','source':label,'sha256':RAZ_HASH,'failed_previous':failures}
        except Exception as e:failures[label]=str(e)[:240]
    return {'status':'unavailable','failures':failures}

def validate_crop(b):
    # Version 1 is a 1,169-row fixed collection. Schema separates treatment
    # means; no extrapolation from a cultivar to its wild conspecific.
    df=pd.read_csv(io.BytesIO(b),encoding='utf-8-sig',low_memory=False)
    df.columns=df.columns.str.strip()
    if len(df)!=1169 or not {'species','article_code','FS_BAG_m','FS_SUP_m','FS_NAT_m'}<=set(df):
        raise ValueError('unexpected PolLimCrop version/schema: '+str((len(df),list(df.columns))))
    return df

def recover_crop(path):
    if path.exists():path.unlink()
    failures={}
    try:
        articles=json.loads(get(U+'/collections/6640595/articles?page_size=100'))
        ids=[j['id'] for j in articles if 'pollimcrop' in j['title'].casefold() and 'dataset' in j['title'].casefold()]
        if len(ids)!=1:raise ValueError('no unique PolLimCrop dataset article')
        meta=json.loads(get(U+'/articles/'+str(ids[0])+'/versions/1'))
        files=[f for f in meta['files'] if Path(f['name']).name.casefold()=='pollimcrop_dataset.csv']
        if len(files)!=1:raise ValueError('no unique dataset CSV')
        file=files[0];b=get(file['downloadUrl'] if 'downloadUrl' in file else file['download_url'])
        if hashlib.md5(b).hexdigest()!=file['computed_md5']:raise ValueError('Figshare MD5 mismatch')
        validate_crop(b);path.write_bytes(b)
        return {'status':'verified','version':1,'article_id':ids[0],'doi':meta.get('doi'),'sha256':sha(b),'figshare_md5':file['computed_md5']}
    except Exception as e:failures['Figshare']=str(e)[:350]
    for label,fn in [
        ('PMC OA package',lambda:oa_package('PMC10724254')),
        ('Europe PMC archive',lambda:get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10724254/supplementaryFiles'))]:
        try:
            raw=fn()
            try:b=archive_member(raw,'PolLimCrop_dataset.csv')
            except Exception:b=archive_member(archive_member(raw,'41597_2023_2797_MOESM1_ESM.zip'),'PolLimCrop_dataset.csv')
            validate_crop(b);path.write_bytes(b)
            return {'status':'publisher_supplement_schema_verified','source':label,'sha256':sha(b),'failed_previous':failures}
        except Exception as e:failures[label]=str(e)[:350]
    return {'status':'unavailable','failures':failures}

def load_curated(norm,mapping):
    q=pd.read_csv(CURATED)
    assert len(q)==17 and q.doi.nunique()==2 and q.species.is_unique
    assert q[['bagged','open','supplemented']].ge(0).all().all()
    assert q[['n_bagged','n_open','n_supplemented']].gt(0).all().all()
    q['acc']=norm(q.species).map(mapping)
    q=q[q.acc.notna()].copy()
    return q

def by_study(q,col,study):
    return q.groupby(['acc',study])[col].median().groupby('acc').median()

def binary_consensus(items):
    z=pd.concat(items,axis=0).dropna()
    v=z.groupby(level=0).agg(['min','max'])
    return v.loc[v['min'].eq(v['max']),'min'],int(v['min'].ne(v['max']).sum())

def add_traits(traits,audit,norm,mapping,crop):
    q=load_curated(norm,mapping)
    audit['wild_exclusion']={'source_rows':17,'accepted_rows':len(q),'studies':2,'sha256':sha(CURATED.read_bytes()),'scope':'wild bagged vs open/supplemented; not pure selfing'}
    vals=[]
    for endpoint,df in q.groupby('endpoint'):
        for denom in ['open','supplemented']:
            z=df.loc[df[denom].gt(0)].copy();z['ratio']=z.bagged/z[denom]
            k='wild_'+endpoint+'_'+denom
            traits[k]=by_study(z,'ratio','doi');audit[k]={'species':len(traits[k]),'endpoint':endpoint,'denominator':denom}
        # Per-fruit yield is conditional on fruit formation; cannot use it
        # to establish whether pollinator-free reproduction occurs.
        if endpoint!='seed_per_fruit':
            vals.append((df.set_index('acc').bagged>0).astype(float))
    # AF from the original global workbook plus new nonmanipulated bagged
    # outcomes; separate quantitative AF and indirect open-control endpoints
    # are preserved. Conflicts are missing, not majority votes.
    af=[(traits[k]>0).astype(float) for k in ['af_fs','af_sfl'] if k in traits]
    if af:
        traits['experimental_af_any'],n=binary_consensus(af)
        audit['experimental_af_any']={'species':len(traits['experimental_af_any']),'conflicting_species':n,'scope':'positive measured AF across endpoint panels'}
    if af or vals:
        traits['experimental_exclusion_any'],n=binary_consensus(af+vals)
        audit['experimental_exclusion_any']={'species':len(traits['experimental_exclusion_any']),'conflicting_species':n,'scope':'AF or wild bagged reproduction, not genetically established selfing'}
        if 'auto' in traits:
            traits['auto_plus_experimental'],n=binary_consensus([traits['auto'],traits['experimental_exclusion_any']])
            audit['auto_plus_experimental']={'species':len(traits['auto_plus_experimental']),'conflicting_species':n,'scope':'resolved direct ledger + experimental exclusion; broader proxy'}
    # Fabaceae-focused hand pollination evidence, kept apart by treatment
    # and region. The Pohnpei measurements may be post-establishment, and
    # the montane taxa have very low absolute success even under hand-self.
    g=pd.read_csv(TARGETED)
    assert len(g)==17 and g.doi.nunique()==2 and g.family.eq('Fabaceae').sum()==13
    assert g.bagged.ge(0).all() and g.hand_self.gt(0).all()
    g['acc']=norm(g.species).map(mapping)
    g=g[g.acc.notna()].copy()
    audit['targeted_breeding']={'source_rows':17,'source_fabaceae':13,'accepted_rows':len(g),'accepted_fabaceae':int(g.family.eq('Fabaceae').sum()),'sha256':sha(TARGETED.read_bytes())}
    gp=g[g.context.str.startswith('island_')].copy()
    gm=g[g.context.eq('wild_montane')].copy()
    for key,df,den in [('pohnpei_af_handself',gp,'hand_self'),('pohnpei_bag_outcross',gp,'hand_outcross'),('montane_bag_handself',gm,'hand_self')]:
        v=df[df[den].gt(0)].copy();v['ratio']=v.bagged/v[den]
        traits[key]=by_study(v,'ratio','doi');audit[key]={'species':len(traits[key]),'denominator':den,'endpoint':str(df.endpoint.unique().tolist()),'scope':'independent protocol-specific sensitivity'}
    traits['montane_bag_absolute']=by_study(gm,'bagged','doi')
    # Absolute seed/ovule fractions near zero are not coded as capable.
    # Pohnpei is a separate sensitivity due to possible geographic trait variation.
    if len(gp):
        plus=[(gp.set_index('acc').bagged>0).astype(float)]
        if 'experimental_exclusion_any' in traits:plus.append(traits['experimental_exclusion_any'])
        traits['experimental_exclusion_plus_island'],n=binary_consensus(plus)
        audit['experimental_exclusion_plus_island']={'species':len(traits['experimental_exclusion_plus_island']),'conflicting_species':n,'scope':'wild AF/exclusion plus tropical island breeding evidence; sensitivity'}
    if 'pc' in traits:
        traits['rodger_exclusion_open']=1-traits['pc']
        audit['rodger_exclusion_open']={'species':len(traits['pc']),'scope':'1 minus reported pollinator contribution; zero natural output or negative PC truncated in source; distinct from AF'}
    if crop.exists():
        d=validate_crop(crop.read_bytes())
        d['acc']=norm(d.species).map(mapping)
        for prefix,endpoint in [('FS','fruitset'),('SS','seedset'),('SN','seednumber')]:
            for treatment,lab in [('SUP','supplemented'),('NAT','open')]:
                bag=prefix+'_BAG_m';den=prefix+'_'+treatment+'_m'
                if not {bag,den}<=set(d):continue
                d['bag']=pd.to_numeric(d[bag],errors='coerce');d['den']=pd.to_numeric(d[den],errors='coerce')
                t=d[d.acc.notna()&d.article_code.notna()&d.bag.ge(0)&d.den.gt(0)&np.isfinite(d.bag)&np.isfinite(d.den)].copy()
                t['ratio']=t.bag/t.den
                k='crop_'+endpoint+'_'+lab
                traits[k]=by_study(t,'ratio','article_code')
                audit[k]={'species':len(traits[k]),'paired_entries':len(t),'articles':int(t.article_code.nunique()),'scope':'crop-only sensitivity; no filling of wild species traits'}
    return traits,audit

def self_test():
    q=pd.read_csv(CURATED);mapping=dict(zip(q.species,q.species))
    t,a=add_traits({'af_fs':pd.Series({'Campanula serrata':1.,'Test taxon':.5}),'auto':pd.Series({'Test taxon':1.})},{},lambda x:x,mapping,Path('/nonexistent'))
    assert a['targeted_breeding']['source_fabaceae']==13
    assert 'Campanula serrata' not in t['experimental_exclusion_any'] # conflicting evidence
    assert 'Lotus corniculatus' not in t['experimental_exclusion_any'] # fruit-conditional only
    assert t['wild_seed_per_flower_open']['Cirsium erisithales']>0
    assert t['experimental_exclusion_any']['Test taxon']==1.
    print('MEASURED_EXCLUSION_TEST_PASS')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--raz',type=Path);p.add_argument('--crop',type=Path);p.add_argument('--audit',type=Path)
    a=p.parse_args()
    if a.self_test:self_test()
    else:
        out={'raz':recover_raz(a.raz),'crop':recover_crop(a.crop)}
        a.audit.write_text(json.dumps(out,indent=2));print('B1002_ACQUISITION',json.dumps(out),flush=True)
