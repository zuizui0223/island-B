"""v100.2: source-verified exclusion assays; wild and crop strata never pooled.
AF = original autofertility index, not inferred from SC or open reproduction.
Other exclusion outcomes can include abiotic pollen and apomixis; label accordingly.
"""
import argparse, csv, hashlib, io, json, tarfile, zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd
import requests

RAZ_HASH='cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0'
RAZ_MEMBER='ncomms13313-s2.xlsx'
CROP_V91_HASH='399db7d20e8f0dae16c7985795ae820bf7e46879162b1ab4b243c90ab7a2ed7e'
CROP_PUBLISHER_HASH='7b94f16dc550f194988a8046590eea3130622e89938503559032b6c4c802d6d0'
CURATED=Path(__file__).with_name('exclusion_literature.csv')
TARGETED=Path(__file__).with_name('exclusion_fabaceae_targeted.csv')
PRIOR=Path(__file__).with_name('v90_cross_assays.csv')
TUR=Path(__file__).with_name('v90_tur_ipd.csv')
QUEUE_EVIDENCE=Path(__file__).with_name('targeted_v1006.csv')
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
        ('PMC S3 exact v90.1 verified object',lambda:get('https://pmc-oa-opendata.s3.amazonaws.com/PMC5095580.1/ncomms13313-s2.xlsx')),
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
    # Precisely one audited exception: the v91 publisher-export recovery
    # retained 1,168 records, missing ID 256. Accept only the exact verified
    # blob(s) and exact ID set; do not open a general incomplete-file gate.
    known_missing={256} if sha(b) in {CROP_V91_HASH,CROP_PUBLISHER_HASH} else set()
    expected=set(range(1,1170))-known_missing
    candidates=[]
    for enc in ['utf-8-sig','cp1252','latin1']:
        for sep in [',',';','\t','|']:
            try:
                stream=b.decode(enc)
                candidates.append(pd.read_csv(io.StringIO(stream),sep=sep,dtype=str))
                # Publisher export may wrap an entire delimited record in a
                # single quoted cell. Only admit deterministic full-table parse.
                outer=list(csv.reader(io.StringIO(stream),delimiter=sep))
                if outer and all(len(r)==1 for r in outer):
                    for inner in [',',';','\t','|']:
                        rows=[next(csv.reader([r[0]],delimiter=inner)) for r in outer]
                        if len(rows[0])>1 and all(len(r)==len(rows[0]) for r in rows):
                            candidates.append(pd.DataFrame(rows[1:],columns=rows[0]))
            except (UnicodeError,ValueError,StopIteration,csv.Error,pd.errors.ParserError):pass
    for df in candidates:
        df.columns=df.columns.str.strip().str.lower()
        required={'line','species','article_code','fs_bag_m','fs_sup_m','fs_nat_m','scale','supplement_type'}
        if not required<=set(df) or df.columns.duplicated().any():continue
        lines=pd.to_numeric(df.line,errors='coerce')
        good=lines.between(1,1169)
        if good.sum()!=len(expected) or set(lines[good])!=expected:continue
        df=df[good].copy()
        df.rename(columns={c:c.upper()[:-2]+'_m' for c in df if c.endswith('_m')},inplace=True)
        return df
    raise ValueError('PolLimCrop version/schema or complete line ID validation failed')

def recover_crop(path):
    if path.exists():
        try:
            b=path.read_bytes()
            df=validate_crop(b)
            return {'status':'verified_existing','sha256':sha(b),'rows':len(df),
                'missing_line_ids':sorted(set(range(1,1170))-set(pd.to_numeric(df.line).astype(int))),
                'source':'v91 pinned public PolLimCrop recovery artifact' if sha(b)==CROP_V91_HASH else 'validated existing source'}
        except Exception:path.unlink()
    failures={}
    try:
        articles=json.loads(get(U+'/collections/6640595/articles?page_size=100'))
        ids=[j['id'] for j in articles if 'pollimcrop' in j['title'].casefold() and 'dataset' in j['title'].casefold()]
        if len(ids)!=1:raise ValueError('no unique PolLimCrop dataset article')
        meta=json.loads(get(U+'/articles/'+str(ids[0])+'/versions/1'))
        files=[f for f in meta['files'] if Path(f['name']).name.casefold() in {'pollimcrop_dataset.csv','1pub_pollimcrop_dataset.csv'}]
        if len(files)!=1:raise ValueError('no unique dataset CSV')
        file=files[0];b=get(file['downloadUrl'] if 'downloadUrl' in file else file['download_url'])
        if hashlib.md5(b).hexdigest()!=file['computed_md5']:raise ValueError('Figshare MD5 mismatch')
        validate_crop(b);path.write_bytes(b)
        return {'status':'verified','version':1,'article_id':ids[0],'doi':meta.get('doi'),'sha256':sha(b),'figshare_md5':file['computed_md5']}
    except Exception as e:failures['Figshare']=str(e)[:350]
    for label,fn in [
        ('PMC S3 exact object',lambda:get('https://pmc-oa-opendata.s3.amazonaws.com/PMC10724254.1/41597_2023_2797_MOESM1_ESM.zip')),
        ('PMC OA package',lambda:oa_package('PMC10724254')),
        ('Europe PMC archive',lambda:get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10724254/supplementaryFiles'))]:
        try:
            raw=fn()
            b=None
            for member in ['1PUB_PolLimCrop_dataset.csv','PolLimCrop_dataset.csv']:
                try:b=archive_member(raw,member);break
                except Exception:pass
            if b is None:
                nested=archive_member(raw,'41597_2023_2797_MOESM1_ESM.zip')
                for member in ['1PUB_PolLimCrop_dataset.csv','PolLimCrop_dataset.csv']:
                    try:b=archive_member(nested,member);break
                    except Exception:pass
            if b is None:raise ValueError('publication archive has no exact known dataset member')
            df=validate_crop(b);path.write_bytes(b)
            return {'status':'publisher_supplement_schema_verified','source':label,'sha256':sha(b),'rows':len(df),
                'missing_line_ids':sorted(set(range(1,1170))-set(pd.to_numeric(df.line).astype(int))),
                'failed_previous':failures}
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
    # Reuse v90.1's source-audited wild rows, not another claim of newly
    # collected studies. Exact source endpoint and denominator preserved.
    prev=pd.read_csv(PRIOR);assert len(prev)==21
    prev['acc']=norm(prev.species).map(mapping)
    prev=prev[prev.acc.notna()&prev.apomixis_flag.eq(0)].copy()
    prev['ratio']=prev.bagged/prev.reference
    for end in ['seed_per_flower','fruitset','seedset','reported_ratio']:
        z=prev[prev.endpoint.eq(end)]
        traits['prior_cross_'+end]=by_study(z,'ratio','doi')
    avoid={mapping.get(k) for k in ['ranunculus acris','rosa canina','hypericum perforatum']}
    for endpoint,old in [('seed_per_flower','af_sfl'),('fruitset','af_fs')]:
        t=traits.get(old,pd.Series(dtype=float)).combine_first(traits['prior_cross_'+endpoint])
        traits[old+'_extended']=t[~t.index.isin(avoid)]
    # Strict cross-reference quantitative endpoints: preserve the priority
    # from the registered extended sources and track endpoint explicitly.
    sv=traits['af_sfl_extended'];fv=traits['af_fs_extended']
    both=pd.concat([pd.DataFrame({'ratio':sv,'assay':'seed_per_flower'}),
                    pd.DataFrame({'ratio':fv[~fv.index.isin(sv.index)],'assay':'fruitset'})])
    traits['af_cross_mixed']=both.ratio
    traits['af_cross_assay']=both.assay
    audit['af_cross_mixed']={'species':len(both),'assays':both.assay.value_counts().to_dict(),
        'scope':'hand-cross referenced AF; endpoint-adjusted sensitivity, not common assay'}
    # Positive strict cross AF across fruit and seed endpoints; contradictory
    # outcomes stay missing. No PC complement or open-control values here.
    traits['af_cross_positive'],n=binary_consensus([(sv>0).astype(float),(fv>0).astype(float)])
    audit['af_cross_positive']={'species':len(traits['af_cross_positive']),'conflicting_species':n,
        'scope':'positive paired cross-referenced AF, not genetic mating-system estimate'}
    tu=pd.read_csv(TUR);assert len(tu)==38 and tu.IPD_percent.between(0,100).all()
    tu['acc']=norm(tu.species).map(mapping);tu['ratio']=1-tu.IPD_percent/100
    traits['tur_exclusion_open']=tu.dropna(subset=['acc']).groupby('acc').ratio.median()
    traits['rodger_tur_exclusion_open']=traits.get('rodger_exclusion_open',pd.Series(dtype=float)).combine_first(traits['tur_exclusion_open'])
    audit['prior_v90']={'commit':'e300f591d669d34ecf07293fb531e08610cd6313','cross_rows':21,'tur_rows':38,'cross_hash':sha(PRIOR.read_bytes()),'tur_hash':sha(TUR.read_bytes()),
        'prior_cross_matched':len(prev),'tur_matched':len(traits['tur_exclusion_open']),'scope':'same original studies as v90, no duplicate counting','known_or_uncertain_apomixis_excluded_from_extended_AF':['Ranunculus acris','Rosa canina','Hypericum perforatum']}
    # Mixed-assay wild reproductive assurance, source priority, one value
    # per species and separate protocol intercepts in a sensitivity model.
    src=[('seed_flower_cross',traits['af_sfl_extended']),('fruitset_cross',traits['af_fs_extended']),
         ('seedset_cross',traits['prior_cross_seedset']),('seed_flower_open_supp',traits.get('wild_seed_per_flower_supplemented',pd.Series(dtype=float))),
         ('PC_open_mixed',traits['rodger_tur_exclusion_open']),('relative_hand_self',traits['prior_cross_reported_ratio'])]
    parts=[];used=set()
    for label,ss in src:
        ss=ss[~ss.index.isin(used|avoid)&ss.ge(0)&np.isfinite(ss)]
        used.update(ss.index);parts.append(pd.DataFrame({'ratio':ss,'assay':label}))
    mix=pd.concat(parts)
    traits['wild_mixed_ratio']=mix.ratio;traits['wild_mixed_assay']=mix.assay
    audit['wild_mixed_ratio']={'species':len(mix),'assays':mix.assay.value_counts().to_dict(),'scope':'wild protocol-adjusted sensitivity not pure AF'}
    # v100.6 exact missing-roster literature. Keep v100.5 panels immutable.
    # Never infer a ratio from "very little", mismatched units, or conditional
    # pod weight. Directly established zero/positive ratios need no invented
    # numerical denominator.
    tq=pd.read_csv(QUEUE_EVIDENCE)
    assert tq.species.is_unique and tq.scope.isin(['strict','low_rep','binary','crop','audit','reuse']).all()
    assert tq.loc[tq.ratio_exact.notna(),'ratio_exact'].eq(0).all()
    assert tq.loc[tq.ratio_exact.notna(),'bagged'].eq(0).all()
    assert tq.loc[tq.scope.eq('crop'),'reference'].gt(0).all()
    tq['acc']=norm(tq.species).map(mapping)
    tq['ratio']=tq.ratio_exact.combine_first(tq.bagged/tq.reference.where(tq.reference.gt(0)))
    tq=tq[tq.acc.notna()].copy()
    assert not tq.acc.duplicated().any()
    def sr(scope,col='ratio'):
        z=tq[tq.scope.isin(scope)&~tq.acc.isin(avoid)]
        return z.set_index('acc')[col].dropna()
    newstrict=sr(['strict'])
    assert newstrict.ge(0).all()
    new_sfl=sv.combine_first(newstrict)
    traits['targeted_sfl']=new_sfl
    paired=pd.concat([pd.DataFrame({'ratio':new_sfl,'assay':'seed_per_flower'}),
        pd.DataFrame({'ratio':fv[~fv.index.isin(new_sfl.index)],'assay':'fruitset'})])
    traits['targeted_cross_mixed']=paired.ratio
    traits['targeted_cross_assay']=paired.assay
    traits['targeted_cross_positive'],conf=binary_consensus([(new_sfl>0).astype(float),(fv>0).astype(float)])
    # Direct-observation binary panel, including geographically restricted and
    # historical observations; never classify the conflicting C. rotundifolia.
    traits['targeted_binary'],bconf=binary_consensus([
        traits['targeted_cross_positive'],sr(['binary','low_rep'],'positive'),
        (traits['prior_cross_seedset']>0).astype(float)])
    # Broader wild total-output sensitivity (plant vs flower separately labeled).
    # Existing source protocol priority maintained; potted low-rep and crop
    # assays enter progressively, not the primary wild AF panel.
    def join_mix(sources):
        parts=[];used=set()
        for label,ss in sources:
            ss=ss[~ss.index.isin(used|avoid)&ss.ge(0)&np.isfinite(ss)]
            used.update(ss.index)
            parts.append(pd.DataFrame({'ratio':ss,'assay':label}))
        return pd.concat(parts)
    wilds=[('seed_flower_cross',new_sfl),('fruitset_cross',fv),
        ('seedset_cross',traits['prior_cross_seedset']),
        ('seed_flower_open_supp',traits.get('wild_seed_per_flower_supplemented',pd.Series(dtype=float))),
        ('seed_plant_open_supp',traits.get('wild_seed_per_plant_supplemented',pd.Series(dtype=float))),
        ('PC_open_mixed',traits['rodger_tur_exclusion_open']),('relative_hand_self',traits['prior_cross_reported_ratio'])]
    for key,sources in [('targeted_wild_total',wilds),('targeted_lowrep',wilds+[('potted_capsule_open',sr(['low_rep']))]),
        ('targeted_crop_sensitivity',wilds+[('potted_capsule_open',sr(['low_rep']))]+[
         ('crop_'+assay, q.set_index('acc').ratio) for assay,q in tq[tq.scope.eq('crop')].groupby('assay')])]:
        tmp=join_mix(sources)
        traits[key]=tmp.ratio;traits[key+'_assay']=tmp.assay
        audit[key]={'species':len(tmp),'assays':tmp.assay.value_counts().to_dict()}
    audit['v1006_targeted']={'source_rows':int(len(pd.read_csv(QUEUE_EVIDENCE))),'mapped_rows':len(tq),
        'scope_counts':tq.scope.value_counts().to_dict(),'strict_new_species':int(len(newstrict[~newstrict.index.isin(both.index)])),
        'cross_conflicts':conf,'binary_conflicts':bconf,'sha256':sha(QUEUE_EVIDENCE.read_bytes()),
        'records':tq.drop(columns=['acc']).astype(object).where(tq.drop(columns=['acc']).notna(),None).to_dict('records')}
    if crop.exists():
        d=validate_crop(crop.read_bytes())
        d['acc']=norm(d.species).map(mapping)
        for prefix,endpoint in [('FS','fruitset'),('SS','seedset'),('SN','seednumber')]:
            for treatment,lab in [('SUP','supplemented'),('NAT','open')]:
                bag=prefix+'_BAG_m';den=prefix+'_'+treatment+'_m'
                if not {bag,den}<=set(d):continue
                d['bag']=pd.to_numeric(d[bag].astype(str).str.replace(',','.',regex=False),errors='coerce');d['den']=pd.to_numeric(d[den].astype(str).str.replace(',','.',regex=False),errors='coerce')
                ok=d.acc.notna()&d.article_code.notna()&d.bag.ge(0)&d.den.gt(0)&np.isfinite(d.bag)&np.isfinite(d.den)&d.scale.str.strip().str.lower().eq('flower')
                if treatment=='SUP':ok &= d.supplement_type.str.strip().str.upper().isin(['BH','BEH'])
                t=d[ok].copy()
                t['ratio']=t.bag/t.den
                k='crop_'+endpoint+'_'+lab
                traits[k]=by_study(t,'ratio','article_code')
                audit[k]={'species':len(traits[k]),'paired_entries':len(t),'articles':int(t.article_code.nunique()),'scope':'crop-only sensitivity; no filling of wild species traits'}
    return traits,audit

def self_test():
    q=pd.read_csv(CURATED);mapping=dict(zip(q.species,q.species))
    mapping.update({k:k for k in pd.read_csv(QUEUE_EVIDENCE).species})
    t,a=add_traits({'af_fs':pd.Series({'Campanula serrata':1.,'Test taxon':.5}),'auto':pd.Series({'Test taxon':1.})},{},lambda x:x,mapping,Path('/nonexistent'))
    assert a['targeted_breeding']['source_fabaceae']==13
    assert 'Campanula serrata' not in t['experimental_exclusion_any'] # conflicting evidence
    assert 'Lotus corniculatus' not in t['experimental_exclusion_any'] # fruit-conditional only
    assert t['wild_seed_per_flower_open']['Cirsium erisithales']>0
    assert t['experimental_exclusion_any']['Test taxon']==1.
    assert t['targeted_cross_mixed']['Convolvulus arvensis']==0.
    assert 'Melilotus albus' not in t['targeted_cross_mixed']
    assert 'Campanula rotundifolia' not in t['targeted_lowrep']
    assert t['targeted_binary']['Lathyrus latifolius']==1.
    assert 'Medicago lupulina' not in t['targeted_binary']
    assert np.isclose(t['targeted_crop_sensitivity']['Melilotus albus'],2.9/70.10)
    header='line,species,article_code,FS_BAG_m,FS_SUP_m,FS_NAT_m,scale,supplement_type'
    rows=[header]+[f'{i},Test taxon,A,0,1,1,flower,BH' for i in range(1,1170)]
    # malformed export where a whole CSV row is wrapped in outer quotes
    b=('\n'.join('"'+r+'"' for r in rows)+'\n').encode()
    assert len(validate_crop(b))==1169
    bad=('\n'.join('"'+r+'"' for i,r in enumerate(rows) if i!=256)+'\n').encode()
    try:validate_crop(bad)
    except ValueError:pass
    else:raise AssertionError('unverified incomplete dataset accepted')
    print('MEASURED_EXCLUSION_TEST_PASS')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--raz',type=Path);p.add_argument('--crop',type=Path);p.add_argument('--audit',type=Path)
    a=p.parse_args()
    if a.self_test:self_test()
    else:
        out={'raz':recover_raz(a.raz),'crop':recover_crop(a.crop)}
        a.audit.write_text(json.dumps(out,indent=2));print('B1002_ACQUISITION',json.dumps(out),flush=True)
