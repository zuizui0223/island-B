"""v95: external visitor morphology vs published island bee checklist.
Aggregate-only outputs. Recorded flora, not biological absences or observed pollen service.
"""
import argparse, json, os, sys, importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

def log(s,x): print(s,json.dumps(x,allow_nan=False),flush=True)
def profile(fd):
    fd=fd.resolve(); cwd=Path.cwd(); os.chdir(fd);sys.path.insert(0,str(fd/'scripts'))
    try:
        source=Path('scripts/fabaceae_force_targeted_bridge.py').read_text()
        marker='# Whole keel/wing estimates from PROTA'
        assert source.count(marker)==1
        a={'__name__':'__main__','__file__':'scripts/fabaceae_force_targeted_bridge.py'}
        exec(compile(source.split(marker)[0],str(fd/'scripts/fabaceae_force_targeted_bridge.py'),'exec'),a)
        ns=a['n']['ns'];names=ns['names'];sites=ns['sites'];mp=ns['mp'];sy=ns['sy']
        traits={k:float(v) for k,v in ns['traits'].items() if np.isfinite(v)}
        mouth={k:float(np.log2(v)) for k,v in a['newmouth'].items() if np.isfinite(v) and v>0}
        fixed=[];ex={'bombus','lasioglossum','apis','megachile'};bs=set(ns['bs'])
        for w,pl in sites.items():
            if len(pl)<5 or len(set().union(*pl.values()))<5:continue
            q={p:set(a)&bs for p,a in pl.items() if any(names[i].split()[0] not in ex for i in set(a)&bs)}
            for p,aa in q.items():
                if p in sy:fixed.append((p,mp[w[0]],w,sorted(names[i] for i in aa)))
        assert len(fixed)>100
        # Source-balanced site-level weights, not raw visit abundance or independent study counts.
        out={};genus_ids={g:i for i,g in enumerate(sorted({k.split()[0] for k in traits}))}
        taxprof={}
        for mode in ('size','joint'):
            carrier={k:np.array([v] if mode=='size' else [v,mouth[k]]) for k,v in traits.items() if mode=='size' or k in mouth}
            by={}
            for p,s,w,bb in fixed:
                q=[b for b in bb if b in carrier]
                if not q or len(q)<.5*len(bb):continue
                by.setdefault(p,{}).setdefault(s,[]).append(q)
            prof={}
            for p,src in by.items():
                if len(src)<2 or sum(map(len,src.values()))<3:continue
                weight={}
                for ss in src.values():
                    for bb in ss:
                        for b in bb:weight[b]=weight.get(b,0)+1/len(src)/len(ss)/len(bb)
                vv=np.array([carrier[k] for k in weight]);ww=np.array(list(weight.values()))
                assert np.isclose(ww.sum(),1)
                prof[p]=(vv,ww,int(sy[p]))
                if mode=='size':
                    tv=np.array([[carrier[k][0],genus_ids[k.split()[0]]] for k in weight]);taxprof[p]=(tv,ww,int(sy[p]))
            out[mode]=(carrier,prof)
        out['genus']=(genus_ids,taxprof)
        return out
    finally:
        os.chdir(cwd);sys.path.remove(str(fd/'scripts'))

def match_supply(island,geo,work):
    sys.path.insert(0,str(island.resolve()/'scripts'))
    import marshall_bee_flora_overlap as m
    import marshall_bee_functional_intake as intake
    import geopandas as gpd,requests
    assert m.digest(geo)=='08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7'
    work.mkdir(parents=True,exist_ok=True)
    r=requests.get(m.URL,timeout=(30,60));r.raise_for_status();j=r.json()
    assert str(j['id'])=='23222636' and j['doi']==m.DOI
    f=next(x for x in j['files'] if x['key']=='Data.zip')
    z=work/'Data.zip';m.get(f['links']['self'],z,300_000_000);assert m.digest(z)==m.DATA_SHA
    m.extract(z,work/'data');root=work/'data'/'Data'
    g=gpd.read_file(root/'islands.shp');c,_=m.read_public_csv(root/'islandspecieslist.csv');tab,_=m.read_public_csv(root/'model_table.csv')
    assert (len(g),len(c),len(tab))==(309,11424,305)
    tab,au=m.audit_tables(g,c,tab);assert au['model_eligible']==289
    ge=pd.read_csv(geo,dtype={'island_id':str,'spatial_block':str})
    gd=work/'gshhg';gd.mkdir(exist_ok=True);target,ta=m.polygons(ge,gd)
    assert ta['exact_polygon_ids']==8264
    q=m.pairs(g,target);assert len(q)==468
    ans={}
    pp0,cc0=intake.named_pairs(c,False)
    pp1,cc1=intake.named_pairs(c,True)
    # The published total includes some uncertain source annotations. Reconstruct
    # the inclusive list, then retain a >=80% certain subset without inventing names.
    strictmap=pp0.groupby('sid').taxon.agg(list).to_dict()
    allmap=pp1.groupby('sid').taxon.agg(list).to_dict()
    for overlap in (.9,.8):
        z=m.strict_unique(q,overlap,g).merge(tab[tab.model_eligible][['sid','FinalRichNat','n_records','Cov','coverage_adj']],on='sid',validate='one_to_one')
        assert len(z)=={.9:225,.8:258}[overlap]
        z=z.merge(ge,on='island_id',validate='one_to_one')
        z=z.merge(cc1[['sid','listed_total']],on='sid',validate='one_to_one')
        z=z[z.FinalRichNat.gt(0)&z.listed_total.eq(z.FinalRichNat)&z.Cov.ge(.5)&z.n_records.ge(10)].copy()
        z['certain_fraction']=z.sid.map({k:len(v) for k,v in strictmap.items()}).fillna(0)/z.FinalRichNat
        for uncertain in (False,True):
            d=z if uncertain else z[z.certain_fraction.ge(.8)]
            ans[(overlap,uncertain)]=(d,allmap if uncertain else strictmap)
    return ans

def metrics(v,w,supply,tol,kind='morph'):
    # Fraction of external visitor trait weight lacking a measured close candidate.
    # No implication that an unmatched bee is actually absent.
    gap=(v[:,None,1]!=supply[None,:,1]).all(axis=1).astype(float) if kind=='genus' else np.max(np.abs(v[:,None,:]-supply[None,:,:]),axis=2).min(axis=1)
    return float(w@(gap>tol)),float(w@gap)

def demean(A,groups):
    A=A.copy().astype(float)
    for step in range(1000):
        old=A.copy()
        for g in groups:
            _,i=np.unique(g,return_inverse=True);n=np.bincount(i)
            for k in range(A.shape[1]): A[:,k]-=(np.bincount(i,weights=A[:,k])/n)[i]
        if np.max(np.abs(A-old))<1e-9:return A
    raise RuntimeError('FE demeaning did not converge')
def fit(d,cols):
    y=d.record.to_numpy(float);X=d[cols].to_numpy(float)
    z=demean(np.column_stack([y,X]),[d.acc.to_numpy(),d.island_id.to_numpy()])
    y=z[:,0];X=z[:,1:]
    sd=X.std(0)
    if np.any(sd<1e-9):return {'status':'constant_after_FE'}
    X=X/sd
    if np.linalg.matrix_rank(X)<X.shape[1] or np.linalg.cond(X)>100:return {'status':'rank_or_condition'}
    inv=np.linalg.inv(X.T@X);b=inv@X.T@y;e=y-X@b
    def cov(g):
        _,i=np.unique(g,return_inverse=True);ng=int(i.max()+1)
        z=np.column_stack([np.bincount(i,weights=e*X[:,k]) for k in range(X.shape[1])])
        return inv@(z.T@z)@inv*ng/(ng-1),ng
    s,g=cov(d.spatial_block);p,h=cov(d.genus);both,_=cov(d.spatial_block.astype(str)+'|'+d.genus.astype(str))
    V=s+p-both;out={}
    for k,name in enumerate(cols):
        o={'beta':float(b[k]/sd[k])}
        for lab,v,df in [('spatial',s,g-1),('genus',p,h-1),('two_way',V,min(g,h)-1)]:
            if v[k,k]<=0:o[lab]=None;continue
            se=float(np.sqrt(v[k,k])/sd[k]);crit=float(t.ppf(.975,df))
            o[lab]={'ci95':[o['beta']-crit*se,o['beta']+crit*se],'p':float(2*t.sf(abs(o['beta']/se),df))}
        out[name]=o
    return {'status':'fit','coefficients':out,'r2_within':float(1-(e@e)/(y@y)),'clusters':[g,h]}

def analyze(z,pp,carrier,prof,alln,disp,region,tol,mincov,remove,controls,uncertain,kind='morph',endpoint='gap'):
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
            v,w,sym=prof[p];gap,nearest=metrics(v,w,sup,tol,kind)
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
    r=fit(d,cols)
    d['fab_gap_minus_bilateral']=d.fab*d.gap
    d['rad_gap']=(d.sym==0)*d.gap
    alt=[x for x in cols if x not in ('fab_gap','bil_gap')]+['fab_gap_minus_bilateral','rad_gap']
    other=fit(d,alt)
    return support|{'fit':r,'bilateral_reference_fit':other,'status':r['status']}

def bbtd():
    # Exact version and previously verified bidirectionally measured female/worker scalar fields.
    import requests,hashlib,io,re
    url='https://raw.githubusercontent.com/lgcarvalheiro/BBTD/918c35487e39eef337be5f227f2ce840a5aac94f/BBTD_20251113.csv'
    r=requests.get(url,timeout=90);r.raise_for_status();b=r.content
    h=hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest();assert h=='2feb165d4214520f5369e3a9f7b545c6bf1ea033'
    d=pd.read_csv(io.BytesIO(b),encoding='cp1252',dtype=str,keep_default_na=False);d.columns=d.columns.str.strip()
    def clean(x):return x.astype('string').str.strip().str.casefold().str.replace(r'\s+',' ',regex=True).replace(['na','n/a','nan','none','unknown','not available','not informed','no information','-'],'')
    names=d.Genus.str.strip()+' '+d['Specific Epithet'].str.strip()
    fam=clean(d.Family)
    keep=names.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+',na=False)&fam.isin(['andrenidae','apidae','colletidae','halictidae','megachilidae','melittidae','stenotritidae'])&clean(d['Intertegular Distance References']).ne('')&clean(d['Infraspecific Epithet']).eq('')
    def num(c):
        x=clean(d['Intertegular Distance '+c]).str.replace(',','.',regex=False)
        return pd.to_numeric(x.where(x.str.fullmatch(r'[0-9]+(?:\.[0-9]+)?',na=False)),errors='coerce').where(lambda x:x.between(.1,30))
    q=pd.DataFrame({'name':clean(names),'worker':num('Workers'),'female':num('Females')})[keep]
    q=q[~q.name.duplicated(keep=False)].set_index('name')
    v=q.worker.combine_first(q.female).dropna()
    return {k:np.array([np.log2(vv)]) for k,vv in v.items()},{'source':'BBTD pinned 2025-11-13','species':len(v),'worker':int(q.worker.notna().sum()),'female_without_worker':int((q.female.notna()&q.worker.isna()).sum()),'blob_sha1':h}
def borges():
    import tempfile,requests
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_legume_supply_mismatch_v96'))
    from borges_v74 import download,female_table,MD5,TRAIT_MD5
    r=requests.get('https://api.figshare.com/v2/articles/7100525/versions/4',timeout=60);r.raise_for_status()
    f={x['name']:x for x in r.json()['files']}
    with tempfile.TemporaryDirectory() as root:
        p=Path(root)/'specimens.csv';q=Path(root)/'traits.csv'
        download(f['Brazilian_bees_specimens_data.csv'],p,MD5,202003)
        download(f['Brazilian_bees_traits.csv'],q,TRAIT_MD5,230011)
        panels,au=female_table(p,q);z=panels['female']
        assert len(z)==257
        return {k:np.array([np.log2(x)]) for k,x in z.mm.items()},{'source':'Borges female individual measurements; caste unknown','species':len(z),'samples':au['female']['samples'],'specimen_md5':MD5}
def ostwald_audit():
    # Source schema/sex/method audit only; no unreviewed fields used for inference.
    import requests,hashlib,io
    u='https://zenodo.org/records/13366989/files/Sup%20Table%204%20Morphological%20Dataset%20Revised.csv?download=1'
    r=requests.get(u,timeout=(30,180));r.raise_for_status();b=r.content
    assert hashlib.md5(b).hexdigest()=='269dd1691695068817b218e395807c9d'
    try:q=pd.read_csv(io.BytesIO(b),encoding='utf-8-sig',low_memory=False)
    except UnicodeDecodeError:q=pd.read_csv(io.BytesIO(b),encoding='latin-1',low_memory=False)
    typ=q.measurementType.astype(str).str.strip().str.casefold()
    d=q[typ.str.contains(r'intertegular|inter-tegular|inter tegular|\bitd\b',regex=True)].copy()
    cols=[k for k in q if any(s in k.casefold() for s in ('sex','caste','method','unit','level','summary','type'))]
    values={k:{str(x):int(n) for x,n in d[k].fillna('<missing>').astype(str).value_counts().head(15).items()} for k in cols}
    return {'rows':len(q),'itd_candidate_rows':len(d),'columns':list(q),'field_values':values,'source_md5':hashlib.md5(b).hexdigest(),'status':'schema_only_not_promoted'}

# Independently pinned individual-level morphology; no allometric predictions.
import hashlib,io,re,time,tempfile,urllib.request,urllib.error
BEE_FAMILIES={'andrenidae','apidae','colletidae','halictidae','megachilidae','melittidae','stenotritidae'}
def pinned(owner,repo,ref,path,blob):
    url=f'https://raw.githubusercontent.com/{owner}/{repo}/{ref}/{path}'
    cache=Path('/tmp/b97-pinned')/blob
    if cache.exists():b=cache.read_bytes()
    else:
        with urllib.request.urlopen(url,timeout=120) as r:b=r.read()
    assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==blob
    cache.parent.mkdir(parents=True,exist_ok=True);cache.write_bytes(b)
    return b
def exact_name(g,s):
    g=str(g).strip();s=str(s).strip()
    if re.fullmatch(r'[A-Z][a-zA-Z-]+',g) is None:return None
    if re.fullmatch(r'[a-z][a-zA-Z-]+',s):s=g+' '+s
    if re.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+',s) is None:return None
    if s.split()[0]!=g or s.split()[1].lower() in {'sp','spp','cf','aff','nr','unknown','indet'}:return None
    return s.lower()
def retry_urlopen():
    orig=urllib.request.urlopen
    def wrapped(*args,**kwargs):
        for i in range(6):
            try:return orig(*args,**kwargs)
            except (urllib.error.URLError,TimeoutError) as e:
                if isinstance(e,urllib.error.HTTPError) and e.code not in {429,500,502,503,504}:raise
                if i==5:raise
                print('V97_TRANSIENT_RETRY',i+1,str(e)[:160],flush=True);time.sleep(min(60,3*2**i))
    urllib.request.urlopen=wrapped
def ecu():
    b=pinned('kilian-fru','tropTongue-analysis','c256af02996c477ce37cdc7db021775115cd4851','02_processed_data/traits.csv','dce916beae88203ca9bf225b46e5d1e326fa8f4d')
    d=pd.read_csv(io.BytesIO(b),sep=';',decimal=',')
    d['name']=[exact_name(g,s) for g,s in zip(d.genus,d.species)]
    d['value']=pd.to_numeric(d.value,errors='coerce')
    d=d[d.value.gt(0)&d.trait.isin(['intertegularDistance','proboscisLength'])]
    # Do not merge distinct specimens or impute missing dimensions.
    q=d.dropna(subset=['name']).pivot_table(index=['individual','name','tribe'],columns='trait',values='value',aggfunc='median').dropna()
    q=q.reset_index()
    panels={};audit={}
    for tribe,lab in [('meliponini','worker'),('euglossini','male'),('augochlorini','female')]:
        z=q[q.tribe.str.casefold().eq(tribe)]
        v=z.groupby('name')[['intertegularDistance','proboscisLength']].median()
        panels[lab]={k:np.log2(x.to_numpy(float)) for k,x in v.iterrows()}
        audit[lab]={'paired_specimens':len(z),'exact_species':len(v),'tribe':tribe}
    return panels,{'source':'Frühholz et al. 2025 DOI 10.1093/biolinnean/blaf093; exact author repository blob; CC BY 4.0','raw_rows':len(pd.read_csv(io.BytesIO(b),sep=';')),'panels':audit,'blob':'dce916beae88203ca9bf225b46e5d1e326fa8f4d'}
def kendall():
    import pyreadr
    b=pinned('liamkendall','pollimetry','5234bba4373342c907d393e78768e929d98617b8','data/pollimetry_dataset.rdata','51ae9e1467ab033043588166fcfc8d42d49b5462')
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'d.rdata';p.write_bytes(b);r=pyreadr.read_r(str(p))
    candidates=[x for x in r.values() if {'Genus','Species','Family','IT','Sex'}<=set(x.columns)]
    assert len(candidates)==1,[(k,list(v.columns)) for k,v in r.items()]
    d=candidates[0].copy()
    d['name']=[exact_name(g,s) for g,s in zip(d.Genus,d.Species)]
    d['sex']=d.Sex.astype(str).str.strip().str.casefold()
    d['itd']=pd.to_numeric(d.IT,errors='coerce')
    d=d[d.Family.astype(str).str.casefold().isin(BEE_FAMILIES)&d.itd.between(.1,30)].dropna(subset=['name'])
    panels={};a={}
    for label,allowed in [('worker',{'worker','w','female worker'}),('female_unknown_caste',{'female','f'}),('male',{'male','m'})]:
        z=d[d.sex.isin(allowed)];v=z.groupby('name').itd.median()
        panels[label]={k:np.array([np.log2(x)]) for k,x in v.items()}
        a[label]={'specimens':len(z),'species':len(v)}
    return panels,{'source':'Kendall et al. 2019 DOI 10.1002/ece3.4835; author repository; measured IT mm only','raw_rows':len(candidates[0]),'observed_sex_labels':d.sex.value_counts().to_dict(),'panels':a,'blob':'51ae9e1467ab033043588166fcfc8d42d49b5462'}
def safe_source(fn):
    try:return fn()
    except Exception as e:return {},{'status':'blocked','error':repr(e)[:700]}
def coverage(supply,panels):
    out=[]
    for mode,carrier in panels.items():
        for (overlap,uncertain),(z,pp) in supply.items():
            for region,q in z.groupby('analysis_regime'):
                n=[sum(b in carrier for b in pp.get(r.sid,[])) for r in q.itertuples()]
                f=np.array(n)/q.FinalRichNat.to_numpy()
                out.append(dict(mode=mode,region=region,overlap=overlap,uncertain=uncertain,islands=len(q),median_fraction=float(np.median(f)),eligible_50=int(((np.array(n)>=5)&(f>=.5)).sum()),eligible_80=int(((np.array(n)>=5)&(f>=.8)).sum()),distinct_matched_species=len({b for sid in q.sid for b in pp.get(sid,[]) if b in carrier})))
    return out
def new_sources(output):
    output.mkdir(parents=True,exist_ok=True)
    ec,ea=safe_source(ecu);ke,ka=safe_source(kendall)
    try:oa=ostwald_audit()
    except Exception as e:oa={'status':'blocked','error':repr(e)[:400]}
    for k,v in [('ECU',ea),('KENDALL',ka),('OSTWALD',oa)]:log('V97_'+k,v)
    (output/'V97_SOURCE.json').write_text(json.dumps({'ecuador':ea,'kendall':ka,'ostwald':oa},indent=2,allow_nan=False)+'\n')
    return ec,ke,ea,ka,oa

def main():
    p=argparse.ArgumentParser()
    for k in ('fd','island','native','geo','wcvp','dispersal','work','output'):p.add_argument('--'+k,type=Path)
    p.add_argument('--self-test',action='store_true');p.add_argument('--source-only',action='store_true');a=p.parse_args()
    if a.self_test:
        v=np.array([[0.],[1.]]);w=np.array([.25,.75]);s=np.array([[0.]])
        assert metrics(v,w,s,.25)==(.75,.75)
        g0=np.array([[8.,1.],[2.,5.]]);g1=np.array([[0.,1.]])
        assert metrics(g0,w,g1,.25,'genus')==(.75,.75)
        rng=np.random.default_rng(95);d=pd.DataFrame([(i,j) for i in range(30) for j in range(50)],columns=['acc','island_id'])
        d['genus']=d.acc//2;d['spatial_block']=d.island_id//4;d['x']=rng.normal(size=len(d));d['record']=.3*d.x+d.acc*.2+d.island_id*.4+rng.normal(0,.05,len(d))
        assert abs(fit(d,['x'])['coefficients']['x']['beta']-.3)<.02
        assert exact_name('Euglossa','Euglossa imperialis')=='euglossa imperialis'
        assert exact_name('Euglossa','Euglossa sp') is None
        assert exact_name('Euglossa','cf imperialis') is None
        print('V97_SELF_TEST_PASS');return
    a.output.mkdir(parents=True,exist_ok=True)
    retry_urlopen()
    ec,ke,ea,ka,oa=new_sources(a.output)
    if a.source_only:return
    a.work=a.work.resolve()
    # Retrieve exact island polygons and local named native bees.
    supply=match_supply(a.island,a.geo,a.work/'marshall')
    # Separate source scope remains European-derived FD demand; no global extrapolation of interaction.
    # Supply-only audit survives any subsequent external-demand failure.
    ew=ec.get('worker',{});ef=ec.get('female',{});em=ec.get('male',{})
    kw=ke.get('worker',{});kf=ke.get('female_unknown_caste',{});km=ke.get('male',{})
    ej={**ef,**ew};es={k:v[:1] for k,v in ej.items()}
    early=coverage(supply,{'ecuador_worker_joint':ew,'ecuador_all_sex_sensitivity_joint':{**em,**ej},'kendall_worker_size':kw,'kendall_female_size_sensitivity':{**kf,**kw}})
    for r in early:log('V97_NEW_SOURCE_COVERAGE',r)
    (a.output/'V97_NEW_SOURCE_COVERAGE.json').write_text(json.dumps(early,indent=2)+'\n')
    prof=profile(a.fd)
    import pyreadr
    spec=importlib.util.spec_from_file_location('v67',Path(__file__).resolve().parents[1]/'b_legume_taxonomy_v67'/'run.py')
    v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
    n=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));mapping=v67.registry(n[next(iter(n))]);del n
    d,_=v67.reconcile(pd.read_csv(a.dispersal,low_memory=False),'Accepted_Name','Seed_Dispersal_Category',mapping,{'Hydrochory','Zoochory','Autochory','Anemochory'})
    disp=d.set_index('Accepted_Name').Seed_Dispersal_Category
    alln=pd.read_pickle(a.native);alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam','l3']).drop_duplicates(['island_id','acc'])
    alln['island_id']=alln.island_id.astype(str)
    rows=[]
    try:
        new,ba=bbtd();log('V96_BBTD',ba)
    except Exception as e:
        new={};ba={'status':'blocked','error':str(e)[:400]};log('V96_BBTD',ba)
    try:br,bra=borges()
    except Exception as e:br={};bra={'status':'blocked','error':str(e)[:400]}
    log('V96_BORGES',bra)
    orig,p0=prof['size']
    both=set(new)&set(orig)
    delta=[abs(float(new[k][0]-orig[k][0])) for k in both]
    log('V96_SOURCE_OVERLAP',{'overlap':len(both),'new_to_FD':len(set(new)-set(orig)),'median_abs_log2_difference':float(np.median(delta)) if delta else None,'fraction_gt_25percent':float(np.mean(np.array(delta)>np.log2(1.25))) if delta else None})
    # FD female/worker values take precedence, BBTD supplies new exact species.
    panels={'FD_size':(orig,p0),'FD_plus_BBTD_size':({**new,**orig},p0),'FD_BBTD_Borges_female_sensitivity':({**br,**new,**orig},p0),'joint':prof['joint'],'genus':prof['genus']}
    j0,jp=prof['joint']
    base={**new,**orig}
    measured={**kw,**es,**base}
    joint={**ej,**j0}
    panels.update({
        'V97_size_worker_female_measured':(measured,p0),
        'V97_size_female_caste_unknown_sensitivity':({**kf,**br,**measured},p0),
        'V97_size_all_sex_sensitivity':({**km,**{k:v[:1] for k,v in em.items()},**kf,**br,**measured},p0),
        'V97_joint_worker_female_measured':(joint,jp),
        'V97_joint_male_sensitivity':({**em,**joint},jp)})
    coverage_rows=coverage(supply,{k:v[0] for k,v in panels.items() if k!='genus'})
    (a.output/'V97_COVERAGE.json').write_text(json.dumps(coverage_rows,indent=2)+'\n')
    for r in coverage_rows:log('V97_COVERAGE',r)
    log('V97_INCREMENT',{'size_new_species':len(set(measured)-set(base)),'joint_new_species':len(set(joint)-set(j0)),'ecuador_male_joint_new_sensitivity':len(set(em)-set(joint))})
    for mode,(carrier,p0) in panels.items():
        keys=pd.Series(list(p0));acc=keys.map(mapping)
        df=pd.DataFrame({'raw':keys,'acc':acc}).dropna();df=df[~df.acc.duplicated(keep=False)]
        pp0={r.acc:p0[r.raw] for r in df.itertuples()}
        log('V97_PROFILE',dict(mode=mode,bee_traits=len(carrier),demand_species=len(p0),mapped_species=len(pp0)))
        for region in ('northern_midlatitude','tropical'):
            for overlap,uncertain,cov,tol,remove,ctrl,endpoint in [
                (.9,False,.5,.25,False,'base','gap'),(.9,False,.5,.25,False,'dispersal','gap'),
                (.9,False,.5,.25,False,'base','excess'),(.9,True,.5,.25,False,'base','gap'),
                (.8,False,.5,.25,False,'base','gap'),(.8,True,.5,.25,False,'base','gap'),
                (.9,False,.8,.25,False,'base','gap'),(.9,False,.5,.5,False,'base','gap'),
                (.9,False,.5,.25,True,'base','gap')]:
                z,pp=supply[(overlap,uncertain)]
                r=analyze(z,pp,carrier,pp0,alln,disp,region,tol,cov,remove,ctrl,uncertain,'genus' if mode=='genus' else 'morph',endpoint)
                row=dict(mode=mode,region=region,overlap=overlap,uncertain=uncertain,mincov=cov,tolerance=tol,remove_Bombus=remove,controls=ctrl,endpoint=endpoint,**r)
                rows.append(row);log('V97_PANEL',row)
    out={'panels':rows,'bbtd':ba,'borges':bra,'ostwald':oa,'ecuador':ea,'kendall':ka,'source':'Marshall DOI 10.5281/zenodo.23222636; FD pinned European visitor profiles; BBTD exact female/worker supplement. Taxonomic genus match is not functional equivalence. Uncertain names excluded by default with inclusive richness reconciliation and >=80% certain subset.',
         'caveat':'European demand transfer is exploratory, especially tropical. No morphological absence, true establishment, or causal dependence. All v95 n/blocks/species/genera gates unchanged. Null excess conditions on measured supply richness and leave-block-out regional pool, not a causal null.'}
    (a.output/'V97.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
