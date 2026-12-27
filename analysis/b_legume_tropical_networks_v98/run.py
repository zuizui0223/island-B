"""v98: tropical field visitor demand; morphology-only candidate replacement, not measured pollen service."""
import argparse, importlib.util, io, json, hashlib, zipfile, re, sys, time
from pathlib import Path
import numpy as np,pandas as pd,requests,pyreadr
from scipy.stats import hypergeom
from scipy.spatial import cKDTree
ROOT=Path(__file__).resolve().parents[1]
def load(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
v=load('v97',ROOT/'b_legume_tropical_traits_v97'/'run.py')
tax=load('v67',ROOT/'b_legume_taxonomy_v67'/'run.py')
WOL='0159fdd0e827d272aa51ce6a1ffa159feed262e63bb888731183f8a9d62eb3e6'
ATL='8006a3d10d867916527a59c638851b56'
MEM='LEAP-USPRP-ATLANTIC-FLOWER-INVERTEBRATES-INTERACTIONS-3ed857b/AtlanticForestInvertFloInteractionData_2022-07.csv'
MISSING={'','na','n/a','nan','none','unknown','not available','not informed','no information','-'}
def norm(s):return s.astype('string').fillna('').str.strip().str.replace(r'\s+',' ',regex=True).str.casefold().replace(list(MISSING),'')
def binomial(s):
    s=s.str.strip();return s.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+',na=False)&~s.str.split().str[-1].str.lower().isin({'sp','spp','cf','aff','nr','indet','unknown'})
def geo(lat,lon):return lat.between(-23.5,23.5)&lon.between(-180,180)&~(lat.eq(0)&lon.eq(0))
def req(url):
    for i in range(5):
        try:
            r=requests.get(url,timeout=(30,150));r.raise_for_status();return r
        except (requests.ConnectionError,requests.Timeout,requests.HTTPError) as e:
            if isinstance(e,requests.HTTPError) and e.response.status_code not in {429,500,502,503,504}:raise
            if i==4:raise
            time.sleep(3*2**i)
def table(b,enc='utf-8-sig'):return pd.read_csv(io.BytesIO(b),encoding=enc,dtype=str,keep_default_na=False)
def wol(mapping):
    b=req('https://www.web-of-life.es/download/everything/').content;assert hashlib.sha256(b).hexdigest()==WOL,'unverified WOL archive'
    with zipfile.ZipFile(io.BytesIO(b)) as z:n,e,t=[table(z.read(f)) for f in ['networks.csv','interactions.csv','species.csv']]
    assert (len(n),len(e),len(t))==(330,71291,15673)
    n['network']=norm(n.network);n['lat']=pd.to_numeric(n.latitude,errors='coerce');n['lon']=pd.to_numeric(n.longitude,errors='coerce')
    n['ref']=norm(n.doi).replace('',np.nan).fillna(norm(n.reference))
    sel=n[norm(n.interaction_type).eq('pollination')&geo(n.lat,n.lon)&n.ref.ne('')].set_index('network');assert sel.index.is_unique
    tt=pd.DataFrame({'bee':norm(t.species),'family':norm(t.family)})[binomial(t.species)&norm(t.family).ne('')].drop_duplicates()
    fam=tt[~tt.bee.duplicated(keep=False)].set_index('bee').family
    e['network']=norm(e.network);e=e[e.network.isin(sel.index)&pd.to_numeric(e.strength,errors='coerce').gt(0)]
    parts=[]
    for p,b,pr,br in [('row_species','column_species','row_role','column_role'),('column_species','row_species','column_role','row_role')]:
        pl=e[p];be=e[b];pa=norm(pl).map(mapping);bf=norm(be).map(fam)
        ok=binomial(pl)&binomial(be)&pa.notna()&bf.isin(v.BEE_FAMILIES)
        q=pd.DataFrame(dict(plant=pa,bee=norm(be),reference=e.network.map(sel.ref),site=e.network,lat=e.network.map(sel.lat),lon=e.network.map(sel.lon),behavior='network_visit',plant_role=norm(e[pr]),bee_role=norm(e[br])))
        parts.append(q[ok])
    q=pd.concat(parts).drop_duplicates();roles=q.groupby(['plant_role','bee_role']).size().reset_index(name='n').to_dict('records')
    # Explicit orientation or unambiguous botanical/bee family identification, not role labels alone.
    q=q.drop(columns=['plant_role','bee_role']);return q,{'tropical_referenced_networks':len(sel),'positive_edges':len(e),'identity_verified_edges':len(q),'role_pairs':roles,'sha256':WOL}
def atlantic(mapping):
    # Same release as Zenodo 6968180, publicly published by its authors.
    b=v.pinned('LEAP-USPRP','ATLANTIC-FLOWER-INVERTEBRATES-INTERACTIONS','3ed857b880ece1f60c272e052c948ba398fe6664','AtlanticForestInvertFloInteractionData_2022-07.csv','937043a705f3ea022faf220f7efc06697f355240')
    assert len(b)==20399067
    d=table(b,'cp1252')
    receipt={'author_commit':'3ed857b880ece1f60c272e052c948ba398fe6664','git_blob':'937043a705f3ea022faf220f7efc06697f355240','sha256':hashlib.sha256(b).hexdigest()}
    assert len(d)==18447
    p=d.plant_species_complete_name;bb=d.invertebrate_species_complete_name;lat=pd.to_numeric(d.latitude_y,errors='coerce');lon=pd.to_numeric(d.longitude_x,errors='coerce')
    q=pd.DataFrame(dict(plant=norm(p).map(mapping),bee=norm(bb),reference=norm(d.reference_citation),site=norm(d.site_name_id),lat=lat,lon=lon,behavior=norm(d.invertebrate_behavior)))
    ok=binomial(p)&binomial(bb)&geo(lat,lon)&norm(d.invertebrate_family).isin(v.BEE_FAMILIES)&q.plant.notna()&q.reference.ne('')&q.site.ne('')
    q=q[ok].drop_duplicates()
    return q,{'raw_rows':len(d),'identity_verified_edges':len(q),'behavior_counts':q.behavior.value_counts().to_dict(),**receipt}

def kili_network(mapping):
    # Published KiLi network, exact source previously verified in v75.
    b=req('https://doi.pangaea.de/10.1594/PANGAEA.911390?format=textfile').content
    assert hashlib.sha256(b).hexdigest()=='cc2770140b6480f25761e5bf8fe1720cda2b1783398243d46f28bb39e8bbac5b'
    lines=b.decode('utf-8-sig').splitlines()
    idx=next(i for i,l in enumerate(lines) if l.startswith('Event\tPlot\tNetwork\t'))
    d=pd.read_csv(io.StringIO('\n'.join(lines[idx:])),sep='\t',dtype=str,keep_default_na=False)
    d['visits']=pd.to_numeric(d.No,errors='coerce')
    assert d.Network.nunique()==67 and d.visits.sum()==4380 and d.visits.gt(0).all()
    d=d[norm(d.Family).isin(v.BEE_FAMILIES)|norm(d.Group).eq('apoidea:bee')].copy()
    def candidate(col):
        return norm(col).str.extract(r'^([a-z]+ [a-z-]+)(?:$| \(| [a-z-]+(?:,|\s+\d))',expand=False).where(lambda x:~x.str.contains(r'\b(?:sp|cf|aff|indet|unknown)\b',na=False))
    p=candidate(d.Plant).where(norm(d['Taxo reso plant']).eq('species')).map(mapping)
    bee=candidate(d.Pollinator).where(norm(d['Taxo resol pollinator']).eq('species'))
    # Unresolved bee taxa count in denominators but are NEVER assigned measured traits.
    bee=bee.fillna('unresolved:'+norm(d.Pollinator))
    q=pd.DataFrame(dict(plant=p,bee=bee,reference='10.1594/PANGAEA.911390',site=norm(d.Plot),lat=np.nan,lon=np.nan,behavior='network_visit'))
    q=q[q.plant.notna()&q.site.ne('')&q.bee.ne('unresolved:')].drop_duplicates()
    return q,{'raw_bee_rows':len(d),'source_networks':67,'all_source_visits':4380,'unresolved_edges':int(q.bee.str.startswith('unresolved:').sum()),'source_sha256':'cc2770140b6480f25761e5bf8fe1720cda2b1783398243d46f28bb39e8bbac5b','scope':'local plot comparisons only; one reference; no centroid exclusion without site coordinates'}

def melin_rows(d):
    required={'Family','mean_tongue_length_mm','IT','genus','species','source'}
    assert required<=set(d)
    d=d[norm(d.source).str.contains('melin',regex=False)&norm(d.Family).eq('melittidae')].copy()
    # Species-level direct measurement means, sex not retained in this compilation.
    def name(g,sp):
        g=str(g).strip().capitalize();sp=str(sp).strip().replace('_',' ')
        if re.fullmatch(r'[a-zA-Z-]+ [a-zA-Z-]+',sp):sp=sp.split()[0].capitalize()+' '+sp.split()[1].lower()
        else:sp=sp.lower()
        return v.exact_name(g,sp)
    d['name']=[name(g,sp) for g,sp in zip(d.genus,d.species)]
    d['size']=pd.to_numeric(d.IT,errors='coerce');d['mouth']=pd.to_numeric(d.mean_tongue_length_mm,errors='coerce')
    d=d[d.name.notna()&d['size'].between(.1,30)&d.mouth.between(.05,50)]
    d=d[['name','size','mouth']].drop_duplicates();d=d[~d.name.duplicated(keep=False)]
    assert 0<len(d)<=11
    return {r.name:np.log2(np.array([r.size,r.mouth])) for r in d.itertuples()},{'species':len(d),'source':'Melin et al. 2019 DOI 10.1371/journal.pone.0217839; compiled direct species means; sex unspecified; southern African source, tropical coverage not assumed'}

def melin_measured():
    b=v.pinned('liamkendall','pollimetry','5234bba4373342c907d393e78768e929d98617b8','data/tongue_dataset.rdata','55d1f0fd72217cb99884c7afd44ba187654e1a1b')
    with __import__('tempfile').TemporaryDirectory() as td:
        p=Path(td)/'d.rdata';p.write_bytes(b);r=pyreadr.read_r(str(p))
    d=[x for x in r.values() if {'Family','mean_tongue_length_mm','IT','genus','species','source'}<=set(x.columns)]
    assert len(d)==1
    out,au=melin_rows(d[0]);return out,{**au,'git_blob':'55d1f0fd72217cb99884c7afd44ba187654e1a1b'}

def xyz(lat,lon):
    a=np.deg2rad(np.asarray(lat));b=np.deg2rad(np.asarray(lon));return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])
def far(q,centers):
    if not len(centers):raise ValueError('no target island coordinates')
    dist,_=cKDTree(xyz(centers.island_latitude,centers.island_longitude)).query(xyz(q.lat,q.lon))
    # Exclude source visits within 100 km of ANY tropical target checklist centroid.
    return q[dist>2*np.sin(100/(2*6371.))].copy()
def family_class(plant,fam,sym):
    f=fam.get(plant);s=sym.get(plant)
    if pd.isna(f) or pd.isna(s):return None
    if f=='Fabaceae':return 'Fabaceae' if s==1 else 'Fabaceae_radial'
    return 'other_bilateral' if s==1 else 'other_radial'
def count(q):
    return dict(rows=len(q),plants=int(q.plant.nunique()),bees=int(q.bee.nunique()),references=int(q.reference.nunique()),sites=int(q[['reference','site']].drop_duplicates().shape[0]))
def demand(q,carrier,sym,minsites=3,minrefs=2):
    p={};stats={'site_plant_units':0,'eligible_site_plant_units':0,'species_with_symmetry':0}
    for plant,g in q.groupby('plant'):
        if plant not in sym:continue
        by={}
        for (ref,site),s in g.groupby(['reference','site']):
            stats['site_plant_units']+=1
            allb=set(s.bee);bb=sorted(allb&set(carrier))
            if not bb or len(bb)<.5*len(allb):continue
            stats['eligible_site_plant_units']+=1;by.setdefault(ref,[]).append(bb)
        if len(by)<minrefs or sum(map(len,by.values()))<minsites:continue
        weight={}
        for ss in by.values():
            for bb in ss:
                for b in bb:weight[b]=weight.get(b,0)+1/len(by)/len(ss)/len(bb)
        ww=np.array(list(weight.values()));assert np.isclose(ww.sum(),1)
        p[plant]=(np.array([carrier[k] for k in weight]),ww,int(sym[plant]))
    stats['species_with_symmetry']=len(p)
    return p,stats
def local(q,carrier,fam,sym,tol=.25):
    rows=[];keys=set(carrier);flow={'units':0,'eligible':0}
    for (ref,site),s in q.groupby(['reference','site']):
        for plant,g in s.groupby('plant'):
            cls=family_class(plant,fam,sym)
            if cls not in ['Fabaceae','other_bilateral','other_radial']:continue
            flow['units']+=1
            fo=set(g.bee);bg=set(s[s.plant.ne(plant)].bee)-fo
            ff=sorted(fo&keys);bb=sorted(bg&keys)
            if len(ff)<3 or len(bb)<5 or len(ff)<.5*len(fo) or len(bb)<.5*len(bg):continue
            a=np.array([carrier[k] for k in ff]);b=np.array([carrier[k] for k in bb]);w=np.ones(len(a))/len(a)
            gap,near=v.metrics(a,w,b,tol)
            # Fixed candidate effort: expected gap drawing exactly 5 distinct measured alternative species.
            close=(np.max(np.abs(a[:,None,:]-b[None,:,:]),axis=2)<=tol).sum(axis=1)
            gap5=float(w@hypergeom.pmf(0,len(b),close,5))
            rows.append(dict(plant=plant,genus=plant.split()[0],reference=ref,site=site,cls=cls,gap=gap,gap5=gap5,nearest=near));flow['eligible']+=1
    if not rows:return {'flow':flow,'status':'insufficient_support'}
    d=pd.DataFrame(rows);counts={}
    for k,g in d.groupby('cls'):
        counts[k]=dict(species=int(g.plant.nunique()),genera=int(g.genus.nunique()),references=int(g.reference.nunique()),site_units=len(g),species_mean_gap=float(g.groupby('plant').gap.mean().mean()),species_mean_gap5=float(g.groupby('plant').gap5.mean().mean()))
    # Paired class differences within same reference/site; equal reference weighting. 
    out={'flow':flow,'groups':counts,'contrasts':{}}
    for other in ['other_bilateral','other_radial']:
        for endpoint in ['gap','gap5']:
            x=d.groupby(['reference','site','cls'])[endpoint].mean().unstack()
            if not {'Fabaceae',other}<=set(x):continue
            both=x[['Fabaceae',other]].dropna();r=(both.Fabaceae-both[other]).groupby(level=0).mean()
            paired_keys=both.index
            paired=d[d.set_index(['reference','site']).index.isin(paired_keys)]
            n={k:{'species':int(g.plant.nunique()),'genera':int(g.genus.nunique())} for k,g in paired[paired.cls.isin(['Fabaceae',other])].groupby('cls')}
            a={'references':len(r),'paired_sites':len(both),'groups':n,'mean_difference':float(r.mean()) if len(r) else None,'status':'descriptive'}
            if len(r)>=10 and len(n)==2 and all(z['species']>=10 and z['genera']>=6 for z in n.values()):
                rng=np.random.default_rng(98);boot=rng.choice(r.to_numpy(),size=(4999,len(r)),replace=True).mean(axis=1)
                a.update(status='reference_bootstrap_exploratory',ci95=np.quantile(boot,[.025,.975]).tolist())
            out['contrasts'][other+'_'+endpoint]=a
    return out
def save(output,name,obj):
    (output/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def kendall_rows(d):
    # Separate parser permits regression testing without external downloads.
    d=d.copy()
    d['name']=[v.exact_name(str(g).strip(),str(s).strip().replace('_',' ')) for g,s in zip(d.Genus,d.Species)]
    d['sex']=d.Sex.astype(str).str.strip().str.casefold()
    d['itd']=pd.to_numeric(d.IT,errors='coerce')
    raw_labels=d.sex.value_counts().to_dict()
    d=d[d.Family.astype(str).str.strip().str.casefold().isin(v.BEE_FAMILIES)&d.itd.between(.1,30)].dropna(subset=['name'])
    panels={};a={}
    for label,allowed in [('worker',{'worker','w','female worker'}),('female_unknown_caste',{'female','f'}),('male',{'male','m'})]:
        z=d[d.sex.isin(allowed)];medians=z.groupby('name').itd.median()
        panels[label]={k:np.array([np.log2(x)]) for k,x in medians.items()}
        a[label]={'specimens':len(z),'species':len(medians)}
    return panels,{'raw_sex_labels':raw_labels,'observed_sex_labels':d.sex.value_counts().to_dict(),'panels':a}

def kendall_fixed():
    b=v.pinned('liamkendall','pollimetry','5234bba4373342c907d393e78768e929d98617b8','data/pollimetry_dataset.rdata','51ae9e1467ab033043588166fcfc8d42d49b5462')
    with __import__('tempfile').TemporaryDirectory() as td:
        p=Path(td)/'d.rdata';p.write_bytes(b);r=pyreadr.read_r(str(p))
    candidates=[x for x in r.values() if {'Genus','Species','Family','IT','Sex'}<=set(x.columns)]
    assert len(candidates)==1,[(k,list(x.columns)) for k,x in r.items()]
    panels,a=kendall_rows(candidates[0])
    assert sum(len(x) for x in panels.values())>0,'no eligible Kendall measured species'
    return panels,{'source':'Kendall et al. 2019 DOI 10.1002/ece3.4835; author repository; measured IT mm only','raw_rows':len(candidates[0]),'identity_fix':'underscore delimiter normalized only','blob':'51ae9e1467ab033043588166fcfc8d42d49b5462',**a}

def kili_rows(t,s):
    assert {'SpeciesID','TraitID','PlotID','ObsValue','Unit'}<=set(t)
    assert {'SpeciesID','SpeciesName','Family','Genus'}<=set(s)
    assert not s.SpeciesID.duplicated().any()
    t=t.copy();t['itd']=pd.to_numeric(t.ObsValue,errors='coerce')
    t=t[norm(t.TraitID).eq('bee_itd')&norm(t.Unit).eq('mm')&t.itd.between(.1,30)].drop_duplicates()
    raw_good=len(t)
    t=t.merge(s,on='SpeciesID',how='inner',validate='many_to_one')
    def nm(row):
        # Only exact binomial, or an explicit author/year suffix. No local morphotype transfer.
        name=str(row.SpeciesName).strip().replace('_',' ')
        m=re.fullmatch(r'([A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+)(?: \(?[A-Z][^0-9]*[12][0-9]{3}\)?)?',name)
        if not m:return None
        return v.exact_name(str(row.Genus).strip(),m[1])
    t=t[norm(t.Family).isin(v.BEE_FAMILIES)].copy()
    t['name']=[nm(r) for r in t.itertuples()]
    t=t.dropna(subset=['name'])
    n=t.groupby('name').SpeciesID.nunique();t=t[t.name.isin(n[n.eq(1)].index)]
    med=t.groupby('name').itd.median()
    return {k:np.array([np.log2(x)]) for k,x in med.items()},{'valid_itd_rows_before_species_join':raw_good,'exact_unambiguous_specimens':len(t),'exact_species':len(med),'plots':int(t.PlotID.nunique()),'sex':'not available; sensitivity only'}

def kili_measured():
    # Claßen & Steffan-Dewenter, same KiLi project as v75; not independent of KiLi network.
    files=[('Trait.zip','1dd5488025ced6e6a799592de806aa7ee0f949d6607fcd04bd380033cee4fd1b','Trait.txt'),
           ('Species.zip','31ad3475f247d265b17e142298d36e3e54750ea0ee908543b12e114db8b5e741','SpeciesData.txt')]
    tables=[]
    for name,sha,member in files:
        b=req('https://zenodo.org/api/records/12804769/files/'+name+'/content').content
        assert hashlib.sha256(b).hexdigest()==sha,'KiLi archive changed'
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            tables.append(pd.read_csv(io.BytesIO(z.read(member)),sep='\t',dtype=str,encoding='utf-8-sig'))
    out,a=kili_rows(*tables)
    assert out,'no exact KiLi species'
    return out,{'source':'10.5281/zenodo.12804769; individual ITD mm; no proboscis or sex inferred','archive_sha256':{n:h for n,h,_ in files},**a}

def ostwald_direct():
    b=req('https://zenodo.org/records/13366989/files/Sup%20Table%204%20Morphological%20Dataset%20Revised.csv?download=1').content
    assert hashlib.md5(b).hexdigest()=='269dd1691695068817b218e395807c9d'
    try:d=pd.read_csv(io.BytesIO(b),encoding='utf-8-sig',low_memory=False)
    except UnicodeDecodeError:d=pd.read_csv(io.BytesIO(b),encoding='latin-1',low_memory=False)
    name=d.verbatimAcceptedNameUsage.astype(str).str.strip()
    # Author/year suffix only; morphospecies and infraspecific names excluded.
    def nm(s):
        m=re.fullmatch(r'([A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+)(?: \(?[A-Z][^0-9]*[12][0-9]{3}\)?)?',s)
        return v.exact_name(m[1].split()[0],m[1]) if m else None
    d['name']=name.map(nm);d['ref']=norm(d.associatedReferences)
    t=norm(d.measurementType);m=norm(d.measurementMethod);sex=norm(d.sex);unit=norm(d.measurementUnit)
    d['value']=pd.to_numeric(d.measurementValue,errors='coerce')
    direct=~m.str.contains('predict|imput|allometr|estimated from|calculated from',regex=True)&m.ne('')
    female=sex.isin(['f','female'])
    level=norm(d.recordLevel);summary=norm(d.valueSummary)
    ok=d.name.notna()&d.ref.ne('')&direct&female&level.isin(['individual','single observation','species','mean'])&~summary.str.contains('community',regex=False)&unit.isin(['mm','millimeter','millimetre','millimeters','millimetres'])
    it=ok&t.eq('itd')&m.str.contains('tegul|wing bas|wing insertion|insertion points|cane',regex=True)&d.value.between(.1,30)
    mouth=ok&(t.str.contains('proboscis')|(t.str.contains('tongue')&m.str.contains('prementum')&m.str.contains('glossa')))&d.value.between(.05,50)
    # Require a non-empty explicit method for each axis, exact female sex, no assumed sex.
    size=d[it].groupby(['name','ref']).value.median();tongue=d[mouth].groupby(['name','ref']).value.median()
    paired=pd.concat([size.rename('itd'),tongue.rename('tongue')],axis=1,join='inner').dropna()
    q=paired.groupby(level=0).median()
    out1={k:np.array([np.log2(x)]) for k,x in size.groupby(level=0).median().items()}
    out2={k:np.log2(x.to_numpy(float)) for k,x in q.iterrows()}
    return {'size':out1,'joint':out2},{'source':'Ostwald DOI 10.5281/zenodo.13366989; direct female recorded only; caste unknown sensitivity; equal source medians; matched study for joint','raw_rows':len(d),'itd_rows':int(it.sum()),'mouth_rows':int(mouth.sum()),'size_species':len(out1),'joint_species':len(out2),'paired_study_species':len(paired),'md5':'269dd1691695068817b218e395807c9d'}

metric=v.metrics;fit_model=v.fit
def analyze_interaction(z,pp,carrier,prof,alln,disp,region,tol,mincov,remove,controls,uncertain,kind='morph',endpoint='gap'):
    z=z[z.analysis_regime.eq(region)].copy()
    support={'checklist_islands':len(z)}
    # WCVP regional species pools built from all recorded native flora, not target island outcomes alone.
    flora=alln[alln.acc.isin(prof)]
    fam=flora[['acc','wfam']].drop_duplicates()
    fam=fam[~fam.acc.duplicated(keep=False)].set_index('acc').wfam
    pool=flora.groupby('l3').acc.agg(lambda x:set(x));obs=flora.groupby('island_id').acc.agg(lambda x:set(x))
    loc=alln[['island_id','l3']].drop_duplicates();loc=loc[~loc.island_id.duplicated(keep=False)].set_index('island_id').l3
    rec=[];cov=[]
    if kind=='genus':
        # Unknown genera get distinct identifiers; no inferred morphology.
        gg=dict(carrier);x={b for v in pp.values() for b in v}
        for g in sorted({b.split()[0] for b in x}-set(gg)):gg[g]=len(gg)
        carrier={b:np.array([0.,gg[b.split()[0]]]) for b in x}
    from scipy.stats import hypergeom
    blockpool={b:set(k for sid in v.sid for k in pp.get(sid,[]) if k in carrier) for b,v in z.groupby('spatial_block')}
    for r in z.itertuples():
        bb=pp.get(r.sid,[]);aa=[b for b in bb if b in carrier]
        if len(aa)<5 or len(aa)/r.FinalRichNat<mincov:continue
        use=[b for b in aa if not remove or not b.startswith('bombus ')]
        if not use:continue
        sup=np.array([carrier[b] for b in use])
        l3=loc.get(r.island_id,None)
        if l3 not in pool.index:continue
        cov.append(len(aa)/r.FinalRichNat)
        for p in pool[l3]:
            if p not in fam:continue
            v,w,sym=prof[p];gap,nearest=metric(v,w,sup,tol,kind)
            if endpoint=='excess':
                donor=set().union(*(x for k,x in blockpool.items() if k!=r.spatial_block))
                if remove:donor={b for b in donor if not b.startswith('bombus ')}
                donor=sorted(donor)
                if len(donor)<len(use):continue
                ds=np.array([carrier[b] for b in donor])
                good=(v[:,None,1]==ds[None,:,1]) if kind=='genus' else np.max(np.abs(v[:,None,:]-ds[None,:,:]),axis=2)<=tol
                exp=float(w@hypergeom.pmf(0,len(ds),good.sum(axis=1),len(use)))
                gap=gap-exp
            f=int(fam[p]=='Fabaceae')
            if f and sym!=1:continue # keel-like Fabaceae is evaluated against separately coded other symmetry groups
            rec.append(dict(island_id=r.island_id,acc=p,genus=p.split()[0],fab=f,sym=sym,
                            record=int(p in obs.get(r.island_id,set())),gap=gap,nearest=nearest,
                            demand=float(w@v[:,0]),li=float(r.log_distance_to_continent_km),
                            lr=float(np.log10(1+r.FinalRichNat)),bee_fraction=float(len(aa)/r.FinalRichNat),spatial_block=r.spatial_block))
    support['trait_coverage_islands']=len(cov)
    support['median_bee_fraction']=float(np.median(cov)) if cov else None
    if not rec:return support|{'status':'insufficient_support'}
    d=pd.DataFrame(rec).dropna()
    if controls=='dispersal':d['disp']=d.acc.map(disp);d=d.dropna(subset=['disp'])
    # Same island support: Fabaceae + both comparison symmetry classes.
    d['class']=np.where(d.fab.eq(1),'Fabaceae',np.where(d.sym.eq(1),'other_bilateral','other_radial'))
    for _ in range(10):
        n0=len(d)
        q=d.groupby('acc').record.agg(['size','sum'])
        eligible=q[(q['sum']>=2)&(q['size']-q['sum']>=2)].index
        d=d[d.acc.isin(eligible)]
        k=d.groupby('island_id')['class'].nunique()
        d=d[d.island_id.isin(k[k==3].index)]
        if len(d)==n0:break
    counts={k:{'species':int(v.acc.nunique()),'genera':int(v.genus.nunique()),'records':int(v.record.sum())} for k,v in d.groupby('class')}
    support.update(rows=len(d),islands=int(d.island_id.nunique()),blocks=int(d.spatial_block.nunique()),groups=counts)
    if support['islands']<50 or support['blocks']<10 or len(counts)!=3 or any(v['species']<10 or v['genera']<6 for v in counts.values()):return support|{'status':'insufficient_support'}
    d['bil']=((d.sym==1)&(d.fab==0)).astype(float)
    cols=['gap']
    for k in ('fab','bil'):
        for c in ('gap','li','lr','bee_fraction'):
            col=k+'_'+c;d[col]=d[k]*d[c];cols.append(col)
    for c in ('li','lr','bee_fraction'):
        col='demand_'+c;d[col]=d.demand*d[c];cols.append(col)
    if controls=='dispersal':
        for idx,k in enumerate(sorted(d.disp.unique())[1:]):
            col='disp_'+str(idx)+'_li';d[col]=d.disp.eq(k)*d.li;cols.append(col)
    # Common reference = other radial. Difference to other bilateral via exact reparameterization.
    # Constant coverage interaction (e.g. fully covered lists) is a redundant nuisance, not a biological zero.
    cols=[c for c in cols if not c.endswith('_bee_fraction') or d.bee_fraction.std()>1e-9]
    d['gap_li']=d.gap*(d.li-d.li.mean()); d['fab_gap_li']=d.fab*d.gap_li; d['bil_gap_li']=d.bil*d.gap_li
    cols+=['gap_li','fab_gap_li','bil_gap_li']
    r=fit_model(d,cols)
    d['fab_gap_minus_bilateral']=d.fab*d.gap
    d['rad_gap']=(d.sym==0)*d.gap
    alt=[x for x in cols if x not in ('fab_gap','bil_gap')]+['fab_gap_minus_bilateral','rad_gap']
    d['fab_gap_li_minus_bilateral']=d.fab*d.gap_li;d['rad_gap_li']=(d.sym==0)*d.gap_li
    alt=[x for x in alt if x not in ('fab_gap_li','bil_gap_li')]+['fab_gap_li_minus_bilateral','rad_gap_li']
    other=fit_model(d,alt)
    return support|{'fit':r,'bilateral_reference_fit':other,'status':r['status']}


def main():
    p=argparse.ArgumentParser()
    for k in ['fd','island','native','geo','islands','wcvp','symmetry','dispersal','work','output']:p.add_argument('--'+k,type=Path)
    p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test:
        q=pd.DataFrame([dict(plant='Plant one',bee='bee '+str(i),reference='r'+str(j),site='s'+str(j)) for i in range(3) for j in range(3)])
        pr,st=demand(q,{'bee '+str(i):np.array([float(i)]) for i in range(3)},{'Plant one':1})
        assert len(pr)==1 and np.isclose(pr['Plant one'][1].sum(),1)
        assert not demand(q,{'bee 0':np.array([0.])},{'Plant one':1})[0]
        assert np.allclose(xyz([0],[0]),[[1,0,0]])
        kd=pd.DataFrame({'Genus':['Apis','Apis','Apis'],'Species':['Apis_mellifera','Apis_mellifera','Apis_sp'],'Family':['Apidae']*3,'IT':[4.,8.,9.],'Sex':['worker','female','worker']})
        kp,ka=kendall_rows(kd);assert len(kp['worker'])==1 and kp['worker']['apis mellifera'][0]==2. and kp['female_unknown_caste']['apis mellifera'][0]==3.
        kt=pd.DataFrame({'SpeciesID':['1','2','3'],'TraitID':['bee_itd']*3,'PlotID':['a']*3,'ObsValue':[4.,8.,2.],'Unit':['mm']*3})
        ks=pd.DataFrame({'SpeciesID':['1','2','3'],'SpeciesName':['Apis mellifera','Apis mellifera','Apis cerana'],'Genus':['Apis']*3,'Family':['Apidae']*3})
        ki,ka=kili_rows(kt,ks);assert set(ki)=={'apis cerana'} and ki['apis cerana'][0]==1.
        md=pd.DataFrame({'Family':['Melittidae','Melittidae'],'mean_tongue_length_mm':[4.,9.],'IT':[2.,3.],'genus':['Rediviva','Rediviva'],'species':['Rediviva longimanus','Rediviva longimanus'],'source':['Melin 2019','Cariveau 2016']})
        mp,ma=melin_rows(md);assert set(mp)=={'rediviva longimanus'} and np.allclose(mp['rediviva longimanus'],[1,2])
        print('V98_SELF_TEST_PASS');return
    a.output.mkdir(parents=True,exist_ok=True);v.retry_urlopen()
    n=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));wn=n[next(iter(n))];mapping=tax.registry(wn)
    local_family=tax.unique_map(wn[wn.taxon_rank.eq('Species')&wn.taxon_status.eq('Accepted')],'taxon_name','family').to_dict()
    del n,wn
    ss,sa=tax.reconcile(pd.read_csv(a.symmetry,low_memory=False),'accepted_species','raw_symmetry',mapping,{'BiSymmetry','RadSymmetry'})
    sym=ss.set_index('accepted_species').raw_symmetry.map({'BiSymmetry':1,'RadSymmetry':0}).to_dict()
    dd,_=tax.reconcile(pd.read_csv(a.dispersal,low_memory=False),'Accepted_Name','Seed_Dispersal_Category',mapping,{'Hydrochory','Zoochory','Autochory','Anemochory'})
    disp=dd.set_index('Accepted_Name').Seed_Dispersal_Category
    alln=pd.read_pickle(a.native);alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam','l3']).drop_duplicates(['island_id','acc'])
    alln['island_id']=alln.island_id.astype(str);fam=tax.unique_map(alln,'acc','wfam').to_dict()
    v.kendall=kendall_fixed
    ec,ke,ea,ka,oa=v.new_sources(a.output)
    ost,osau=v.safe_source(ostwald_direct);v.log('V98_OSTWALD_DIRECT',osau)
    kili,kiau=v.safe_source(kili_measured);v.log('V98_KILI_DIRECT',kiau)
    melin,mau=v.safe_source(melin_measured);v.log('V98_MELIN_DIRECT',mau)
    bb,ba=v.safe_source(v.bbtd);br,bra=v.safe_source(v.borges)
    ew={**ec.get('female',{}),**ec.get('worker',{})};em=ec.get('male',{});kw=ke.get('worker',{});kf=ke.get('female_unknown_caste',{})
    primary={**kw,**{k:x[:1] for k,x in ew.items()},**bb}
    traits={'size_measured':primary,'size_female_caste_unknown_sensitivity':{**kf,**br,**primary},'joint_measured':ew,'joint_male_sensitivity':{**em,**ew},'size_Ostwald_Kendall_female_sensitivity':{**ost.get('size',{}),**kf,**br,**primary},'joint_Ostwald_female_sensitivity':{**ost.get('joint',{}),**ew}}
    traits['size_KiLi_exact_unknown_sex_sensitivity']={**kili,**traits['size_Ostwald_Kendall_female_sensitivity']}
    traits['joint_Melin_unknown_sex_sensitivity']={**melin,**traits['joint_Ostwald_female_sensitivity']}
    traits['size_KiLi_Melin_unknown_sex_sensitivity']={**{k:x[:1] for k,x in melin.items()},**traits['size_KiLi_exact_unknown_sex_sensitivity']}
    source_audit={'melin':mau,'kili':kiau,'symmetry':sa,'bbtd':ba,'borges':bra,'ecuador':ea,'kendall':ka,'ostwald_direct':osau,'networks':{}}
    raw={}
    for name,fn in [('WOL',wol),('Atlantic',atlantic),('KiLi_local',kili_network)]:
        try:
            q,au=fn(mapping);raw[name]=q;source_audit['networks'][name]={'status':'verified',**au,**count(q)}
        except Exception as e:source_audit['networks'][name]={'status':'blocked','error':repr(e)[:500]}
        v.log('V98_NETWORK',source_audit['networks'][name])
    save(a.output,'V98_SOURCE',source_audit)
    panels=[];loc=[];profile_audit=[]
    def run_local(traits):
        for name,q in raw.items():
            sources={name:q}
            if name=='Atlantic':sources['Atlantic_reproductive_contact']=q[q.behavior.isin(['effective pollinator','pollinator','occasional pollinator','touched reproductive structures'])]
            for label,d in sources.items():
                for mode,carrier in traits.items():
                    for noB in [False,True]:
                        x=d if not noB else d[~d.bee.str.startswith('bombus ')]
                        r=dict(source=label,mode=mode,remove_Bombus=noB,**local(x,carrier,local_family,sym))
                        loc.append(r);v.log('V98_LOCAL',r)
        save(a.output,'V98_LOCAL',loc)
    run_local(traits)
    # Make local FD comparison independent of the externally hosted island checklist.
    extra={}
    try:
        f=v.profile(a.fd);s0=f['size'][0];j0=f['joint'][0]
        extra={'size_measured_plus_FD':{**primary,**s0},'size_extended_female_plus_FD':{**ost.get('size',{}),**kf,**br,**primary,**s0},'joint_measured_plus_FD':{**ew,**j0},'joint_extended_female_plus_FD':{**ost.get('joint',{}),**ew,**j0},'joint_plus_FD_male_sensitivity':{**em,**ew,**j0}}
        extra['size_KiLi_exact_unknown_sex_plus_FD']={**kili,**extra['size_extended_female_plus_FD']}
        extra['joint_Melin_unknown_sex_plus_FD']={**melin,**extra['joint_extended_female_plus_FD']}
        run_local(extra)
        source_audit['FD']={'status':'verified','size_species':len(s0),'joint_species':len(j0)}
    except Exception as e:source_audit['FD']={'status':'blocked','error':repr(e)[:500]}
    save(a.output,'V98_SOURCE',source_audit)
    try:
        supply=v.match_supply(a.island,a.geo,a.work.resolve()/'marshall')
    except Exception as e:
        source_audit['island_checklist']={'status':'blocked','error':repr(e)[:500]}
        save(a.output,'V98_RESULT',{'source_audit':source_audit,'local':loc,'island_panels':[],'status':'island_checklist_unavailable'})
        save(a.output,'V98_SOURCE',source_audit)
        v.log('V98_ISLAND_BLOCKED',source_audit['island_checklist'])
        raise
    source_audit['island_checklist']={'status':'verified'}
    ids=set(supply[(.8,True)][0].query("analysis_regime == 'tropical'").island_id.astype(str))
    # Use exactly the geography that supplied the matched checklist IDs, not an older flora roster.
    centers=supply[(.8,True)][0].copy();centers=centers[centers.island_id.astype(str).isin(ids)].dropna(subset=['island_latitude','island_longitude']).copy();centers['island_id']=centers.island_id.astype(str)
    assert ids<=set(centers.island_id),'missing target centroid'
    def run_island(traits):
        for name,q in raw.items():
            if name=='KiLi_local':continue
            sources={name:q}
            if name=='Atlantic':sources['Atlantic_reproductive_contact']=q[q.behavior.isin(['effective pollinator','pollinator','occasional pollinator','touched reproductive structures'])]
            for label,d in sources.items():
                for external in [True,False]:
                    src=far(d,centers) if external else d
                    for mode,carrier in traits.items():
                        pr,st=demand(src,carrier,sym)
                        groups=pd.Series([family_class(k,fam,sym) for k in pr],dtype='object').value_counts().to_dict()
                        r=dict(source=label,external_100km=external,mode=mode,**count(src),**st,classes=groups)
                        profile_audit.append(r);v.log('V98_PROFILE',r)
                        for overlap,uncertain,cov,tol,remove,ctrl,ep in [(.9,False,.5,.25,False,'base','gap'),(.9,False,.5,.25,False,'dispersal','gap'),(.9,False,.5,.25,False,'base','excess'),(.9,True,.5,.25,False,'base','gap'),(.8,False,.5,.25,False,'base','gap'),(.9,False,.8,.25,False,'base','gap'),(.9,False,.5,.5,False,'base','gap'),(.9,False,.5,.25,True,'base','gap')]:
                            z,pp=supply[(overlap,uncertain)]
                            rr=v.analyze(z,pp,carrier,pr,alln,disp,'tropical',tol,cov,remove,ctrl,uncertain,'morph',ep) if carrier and pr else {'status':'insufficient_support','reason':'empty_measured_demand_or_supply'}
                            if rr.get('status')=='fit' and overlap==.9 and not uncertain and cov==.5 and tol==.25 and not remove and ep=='gap':
                                rr['isolation_interaction']=analyze_interaction(z,pp,carrier,pr,alln,disp,'tropical',tol,cov,remove,ctrl,uncertain,'morph',ep)
                            row=dict(source=label,external_100km=external,mode=mode,overlap=overlap,uncertain=uncertain,mincov=cov,tolerance=tol,remove_Bombus=remove,controls=ctrl,endpoint=ep,**rr)
                            panels.append(row);v.log('V98_PANEL',row)
                        save(a.output,'V98_PROFILE',profile_audit);save(a.output,'V98_PANELS',panels)
    coverage=v.coverage(supply,traits)
    for row in coverage:
        if row.get('region')=='tropical':v.log('V98_TROPICAL_COVERAGE',row)
    save(a.output,'V98_SUPPLY_COVERAGE',coverage)
    run_island(traits)
    if extra:
        for row in v.coverage(supply,extra):
            if row.get('region')=='tropical':v.log('V98_TROPICAL_COVERAGE_FD',row)
        run_island(extra)
    save(a.output,'V98_SOURCE',source_audit)
    save(a.output,'V98_RESULT',{'source_audit':source_audit,'profiles':profile_audit,'local':loc,'island_panels':panels,'scope':'Tropical field visitor morphology, not observed pollen delivery. Sources analyzed separately to avoid duplicate study inflation. Native flora records are not true absences. 100km centroid exclusion is approximate. v97 gates unchanged; no allometry.'})
if __name__=='__main__':main()
