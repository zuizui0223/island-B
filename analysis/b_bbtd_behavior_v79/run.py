"""v77: behavior-stratified partner size, with other-flower observed site pool as comparator."""
import argparse, importlib.util, io, json, zipfile
from pathlib import Path
import numpy as np,pandas as pd,requests
root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('v76',root/'b_atlantic_coverage_v76'/'run.py')
v76=importlib.util.module_from_spec(spec);spec.loader.exec_module(v76)
v73=v76.v73;v74=v76.v74
MISSING={'','na','n/a','nan','none','unknown','not available','not informed','no information','-'}
def clean(s):return v76.normalize(s).replace(list(MISSING),'')
def make(d,mapping):
    p=d.plant_species_complete_name.str.strip();b=d.invertebrate_species_complete_name.str.strip()
    lat=pd.to_numeric(d.latitude_y,errors='coerce');lon=pd.to_numeric(d.longitude_x,errors='coerce')
    exact=v73.binomial(p)&v73.binomial(b)
    geo=lat.between(-23.5,23.5)&lon.between(-180,180)&~(lat.eq(0)&lon.eq(0))
    bee=clean(d.invertebrate_family).isin(v76.FAMILIES)
    x=pd.DataFrame({'plant':clean(p).map(mapping),'rawplant':clean(p),'bee':clean(b),'bee_family':clean(d.invertebrate_family),'family':clean(d.plant_family),'reference':clean(d.reference_citation),'site':clean(d.site_name_id),'behavior':clean(d.invertebrate_behavior),'shape':clean(d.plant_flower_shape)})
    x=x[exact&geo&bee].copy()
    x['plant_id']=x.plant.map(lambda a:str(a).casefold() if pd.notna(a) else '').replace('',np.nan).fillna(x.rawplant)
    # Site strings may recur in different references; never pool across citations.
    x=x[x.reference.ne('')&x.site.ne('')].copy()
    return x
def panels(x):
    return {'all':x,'reported_pollinator':x[x.behavior.isin(['effective pollinator','pollinator','occasional pollinator'])],'effective_only':x[x.behavior.eq('effective pollinator')],'reproductive_contact':x[x.behavior.isin(['effective pollinator','pollinator','occasional pollinator','touched reproductive structures'])]}
def count(x):
    return {'plants':int(x.plant.nunique()),'genera':int(x.plant.str.split().str[0].nunique()),'bees':int(x.bee.nunique()),'pairs':int(x[['plant','bee']].drop_duplicates().shape[0]),'reference_labels':int(x.reference.nunique()),'reference_site_labels':int(x[['reference','site']].drop_duplicates().shape[0])}
def metrics(focal,background,trait,exclude_bombus=False):
    if exclude_bombus:
        focal=focal[~focal.bee.str.startswith('bombus ')];background=background[~background.bee.str.startswith('bombus ')]
    # Exact family agreement and species-level positive size only.
    fq=v73.measured(focal,trait);bq=v73.measured(background,trait)
    sites={k:g for k,g in background.groupby(['reference','site'])};msites={k:g for k,g in bq.groupby(['reference','site'])}
    fgroups={k:g for k,g in fq.groupby(['reference','site','plant_id'])}
    rows=[];eligible_sites=set();stages={'focal_plant_site_units':0,'eligible':0,'no_other_flower_background':0,'insufficient_focal_measured':0,'insufficient_background_measured':0,'insufficient_trait_coverage':0}
    for key,g in focal.groupby(['reference','site','plant_id']):
        stages['focal_plant_site_units']+=1
        sb=sites.get(key[:2]);mb=msites.get(key[:2]);fg=fgroups.get(key)
        if sb is None or not len(sb[sb.plant_id.ne(key[2])]):stages['no_other_flower_background']+=1;continue
        if fg is None or fg.bee.nunique()<3:stages['insufficient_focal_measured']+=1;continue
        if mb is None:stages['insufficient_background_measured']+=1;continue
        bg=mb[mb.plant_id.ne(key[2])].drop_duplicates('bee');fg=fg.drop_duplicates('bee')
        if len(bg)<5:stages['insufficient_background_measured']+=1;continue
        cf=len(fg)/g.bee.nunique();cb=len(bg)/sb[sb.plant_id.ne(key[2])].bee.nunique()
        if min(cf,cb)<.5:stages['insufficient_trait_coverage']+=1;continue
        t=float(bg.mm.quantile(.75));upper=fg.mm.gt(t)
        # Ties are excluded from "above"; compare with actual baseline proportion.
        shape=sorted(set(g['shape'])-{''})
        rows.append({'plant':str(g.plant.iloc[0]),'shape':shape[0] if len(shape)==1 else 'unresolved','n_focal':len(fg),'n_background':len(bg),'coverage_focal':cf,'coverage_background':cb,'log2_size_shift':float(np.log2(fg.mm).mean()-np.log2(bg.mm).mean()),'upper_share':float(upper.mean()),'background_upper_share':float(bg.mm.gt(t).mean()),'upper_excess':float(upper.mean()-bg.mm.gt(t).mean()),'all_partners_above':bool(upper.all()),'log2_size_span':float(np.log2(fg.mm.max()/fg.mm.min()))})
        stages['eligible']+=1;eligible_sites.add(key[:2])
    # Aggregate plant-site units to species before summaries; not independent-site significance tests.
    q=pd.DataFrame(rows)
    out={'flow':stages,'eligible_species':int(q.plant.nunique()) if len(q) else 0,'eligible_reference_sites':len(eligible_sites),'metric_summary':{},'shape_counts':{}}
    if len(q):
        p=q.groupby('plant')[['log2_size_shift','upper_excess','upper_share','all_partners_above','log2_size_span']].mean()
        out['metric_summary']={k:{'species_median':float(p[k].median()),'species_mean':float(p[k].mean())} for k in p.columns}
        out['shape_counts']=q.groupby('shape').plant.nunique().to_dict()
    return out
def bbtd():
    import hashlib
    url='https://raw.githubusercontent.com/lgcarvalheiro/BBTD/918c35487e39eef337be5f227f2ce840a5aac94f/BBTD_20251113.csv'
    r=requests.get(url,timeout=90);r.raise_for_status();b=r.content
    digest=hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
    assert digest=='2feb165d4214520f5369e3a9f7b545c6bf1ea033',digest
    d=pd.read_csv(io.BytesIO(b),encoding='cp1252',dtype=str,keep_default_na=False)
    d.columns=d.columns.str.strip()
    names=d.Genus.str.strip()+' '+d['Specific Epithet'].str.strip()
    family=clean(d.Family)
    refs=clean(d['Intertegular Distance References'])
    infra=clean(d['Infraspecific Epithet'])
    keep=v73.binomial(names)&family.isin(v76.FAMILIES)&refs.ne('')&infra.eq('')
    q=pd.DataFrame({'name':clean(names),'family':family,'ref':refs,'sociality':clean(d.Sociality)})
    def scalar(s):
        raw=clean(s).str.replace(',','.',regex=False)
        v=pd.to_numeric(raw.where(raw.str.fullmatch(r'[0-9]+(?:\.[0-9]+)?',na=False)),errors='coerce')
        return v.where(v.between(.1,30))
    cols={'female':'Females','male':'Males','worker':'Workers','average':'Average'}
    for k,c in cols.items():q[k]=scalar(d['Intertegular Distance '+c])
    q=q[keep].copy()
    duplicates=q.name.duplicated(keep=False);n_dups=int(q.loc[duplicates,'name'].nunique());q=q[~duplicates].set_index('name')
    # Prefer explicitly marked workers; females are not relabelled as workers.
    q['female_or_worker']=q.worker.combine_first(q.female)
    panels={k:q.loc[q[k].notna(),['family',k]].rename(columns={k:'mm'}) for k in ['female','worker','male','average','female_or_worker']}
    audit={'git_blob_sha1':digest,'bytes':len(b),'raw_rows':len(d),'eligible_taxon_reference_rows':int(keep.sum()),'excluded_duplicate_binomials':n_dups,'valid_species_by_panel':{k:len(t) for k,t in panels.items()},'worker_precedence_species':int(q.worker.notna().sum()),'female_without_worker_species':int((q.female.notna()&q.worker.isna()).sum()),'scope':'Only referenced positive scalar ITD; no ranges, inferred genus values, or infraspecific extrapolation. Data as recorded by authors, female not relabelled worker. Source may overlap Borges; independent panels.'}
    return panels,audit

def main():
    p=argparse.ArgumentParser()
    for k in ['native','geography','islands','tree','wcvp','fd','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);tmp=a.out.parent
    mapping,pools=v73.load_rosters(a);assert list(map(len,pools.values()))==[2882,637,223]
    r=requests.get('https://zenodo.org/api/records/6968180',timeout=60);r.raise_for_status();f=next(f for f in r.json()['files'] if f['checksum']=='md5:'+v76.ZIP_MD5);assert f['size']==1164627
    zp=tmp/'atlantic.zip';v73.retrieve(f['links']['self'],zp,f['size'],v76.ZIP_MD5)
    with zipfile.ZipFile(zp) as z:d=pd.read_csv(io.BytesIO(z.read(v76.MEMBER)),encoding='cp1252',dtype=str,keep_default_na=False)
    assert len(d)==18447
    x=make(d,mapping);leg=x[x.family.isin(['fabaceae','leguminosae'])]
    r=requests.get('https://api.figshare.com/v2/articles/7100525/versions/4',timeout=60);r.raise_for_status();f={i['name']:i for i in r.json()['files']}
    bp=tmp/'brazil.csv';sp=tmp/'specimens.csv';v74.download(f['Brazilian_bees_traits.csv'],bp,v74.TRAIT_MD5,230011);v74.download(f['Brazilian_bees_specimens_data.csv'],sp,v74.MD5,202003)
    br,_=v73.brazil(bp);pan,_=v74.female_table(sp,bp);assert len(pan['female'])==257
    new,audit=bbtd();old=pan['female'][['family','mm']];paired=old.join(new['female_or_worker'].rename(columns={'family':'new_family','mm':'new_mm'}),how='inner');paired=paired[paired.family.eq(paired.new_family)];audit['Borges_female_overlap']={'species':len(paired),'median_abs_log2_difference':float(np.abs(np.log2(paired.mm/paired.new_mm)).median()) if len(paired) else None};traits={'brazil_unsexed':br,'brazil_female_caste_unknown':old,'BBTD_worker_or_female_as_recorded':new['female_or_worker'],'BBTD_female_only':new['female'],'BBTD_worker_only':new['worker'],'BBTD_average_sex_unspecified':new['average']}
    out={'scope':'Observed other-flower site/citation partner pool, not independent bee census. No actual extinction, pollination performance, mechanism, or island effect inference. Equal species weights; no pooled visits. Full and Bombus-excluded panels recompute local threshold. Cutoffs exploratory: >=3 focal, >=5 background measured species and >=50% coverage. Shape kept as original label; no imputed papilionoid classification.','site_rows_all_plants':len(x),'bbtd_audit':audit,'coverage':{}}
    for label,names in pools.items():
        q=leg[leg.plant.isin(names)]
        r={'shape_labels':q['shape'].value_counts().to_dict(),'behavior_panels':{}}
        for name,focal in panels(q).items():
            t={'counts':count(focal),'plant_site_units_with_at_least_3_observed_bee_species':int(sum(g.bee.nunique()>=3 for _,g in focal.groupby(['reference','site','plant_id']))),'traits':{}}
            for tn,tr in traits.items():
                m=v73.measured(focal,tr)
                gen=m.assign(genus=m.plant.str.split().str[0]).groupby('genus')
                eligible=[g for g,s in gen if s.plant.nunique()>=2 and s.bee.nunique()>=5 and s.reference.nunique()>=3]
                t['traits'][tn]={'counts':count(m),'nominal_reference_screen_genera':eligible,'local_all':metrics(focal,x,tr),'local_noBombus':metrics(focal,x,tr,True)}
            r['behavior_panels'][name]=t
        out['coverage'][label]=r
    (a.out/'V79.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('V79_RESULT',json.dumps(out,allow_nan=False),flush=True)
def fixture():
    x=pd.DataFrame({'plant':['P a']*3+['Other b']*5,'plant_id':['p a']*3+['other b']*5,'bee':['b'+str(i) for i in range(8)],'bee_family':['apidae']*8,'reference':['ref']*8,'site':['s']*8,'shape':['flag']*8})
    tr=pd.DataFrame({'family':['apidae']*8,'mm':[6,7,8,1,2,3,4,5]},index=x.bee)
    q=metrics(x.iloc[:3],x,tr);assert q['flow']['eligible']==1 and q['metric_summary']['upper_share']['species_mean']==1
    assert metrics(x.iloc[:2],x,tr)['flow']['eligible']==0
if __name__=='__main__':
    fixture()
    import sys
    if '--self-test' not in sys.argv:main()
