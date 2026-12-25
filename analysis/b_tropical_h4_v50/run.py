"""Exploratory H4b/c with fixed v49 population and conditional randomization."""
import argparse,hashlib,importlib.util,os,pickle,re,zipfile
from pathlib import Path
from collections import Counter
import numpy as np,pandas as pd
from scipy.special import expit
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.metrics import log_loss,brier_score_loss
path=Path(__file__).resolve().parents[1]/'b_tropical_h4_v49'/'run.py'
if not path.exists():path=Path(__file__).resolve().parents[2]/'v49/code/run.py'
spec=importlib.util.spec_from_file_location('v49',path);v49=importlib.util.module_from_spec(spec);spec.loader.exec_module(v49)
v47=v49.v47
TRAITS={'dispersal':('3.3.1',['anemochorous','zoochorous','autochorous','hydrochorous','unspecialized']),
        'growth':('1.2.1',['herb','shrub','tree','other']),
        'wood':('1.1.1',['woody','non-woody','variable'])}

def encode(v,labels):
    if not isinstance(v,str):return None
    x=set(re.split(r'\s*[/;|,]\s*',v.strip().lower()))
    if not x or not x<=set(labels):return None
    return np.array([float(y in x)/len(x) for y in labels])

def trait_maps(cache,jin_file=None):
    names=pd.read_csv(cache/'SPECIES.csv');assert names.work_ID.is_unique
    maps={};meta=[]
    for kind,(tid,labels) in TRAITS.items():
        d=pd.read_csv(cache/f'{tid}.csv').merge(names,on='work_ID',how='left',validate='one_to_one')
        known=d[d.agreement.ge(.66)&d.work_species.notna()].copy()
        vectors={}
        conflicts=set()
        for name,val in zip(known.work_species,known.trait_value):
            x=encode(val,labels)
            if x is None:continue
            if name in vectors and not np.array_equal(x,vectors[name]):conflicts.add(name)
            else:vectors[name]=x
        for name in conflicts:vectors.pop(name,None)
        maps[kind]=vectors
        meta.append(dict(trait=kind,source_trait_ID=tid,source_rows=len(d),crosswalk_match=int(d.work_species.notna().sum()),agreement_eligible=len(known),accepted_names=len(vectors),conflicting_names=len(conflicts),sha256=hashlib.sha256((cache/f'{tid}.csv').read_bytes()).hexdigest(),crosswalk_sha256=hashlib.sha256((cache/'SPECIES.csv').read_bytes()).hexdigest()))
    if jin_file:
        d=pd.read_csv(jin_file,encoding='utf-8-sig')
        jmap={};bad=set()
        translate={'Zoochory':'zoochorous','Anemochory':'anemochorous','Hydrochory':'hydrochorous','Autochory':'autochorous'}
        for name,cat in zip(d.Accepted_Name,d.Seed_Dispersal_Category):
            v=encode(translate.get(cat),TRAITS['dispersal'][1])
            if not isinstance(name,str) or v is None:continue
            if name in jmap and not np.array_equal(v,jmap[name]):bad.add(name)
            else:jmap[name]=v
        for name in bad:jmap.pop(name,None)
        g=maps['dispersal'];shared=set(g)&set(jmap)
        conflict={k for k in shared if not np.array_equal(g[k],jmap[k])}
        merged={**g,**jmap}
        for name in conflict:merged.pop(name)
        maps['dispersal']=merged
        meta.append(dict(trait='expanded_dispersal',source_trait_ID='Jin2026+GIFT',source_rows=len(d),crosswalk_match=np.nan,agreement_eligible=len(jmap),accepted_names=len(merged),conflicting_names=len(conflict)+len(bad),sha256=hashlib.sha256(jin_file.read_bytes()).hexdigest(),crosswalk_sha256=np.nan,overlap=len(shared)))
    return maps,pd.DataFrame(meta)

def prepare_strata(N,K,n):
    """Precompute exact hypergeometric miss terms by allowed count value."""
    strata=[];mov=np.zeros(len(N),bool)
    for c in np.unique(N):
        ix=np.flatnonzero(N==c);a=n[ix];b=K[ix]
        if len(set(a))==1:
            strata.append((ix,a,None,v47.miss(c,b,a[:,None]).prod(0)));continue
        mov[ix]=True
        values=np.unique(a);lookup=np.stack([v47.miss(c,b,x) for x in values],axis=1)
        strata.append((ix,a,values,lookup))
    return strata,((n>0)&mov).sum()/(n>0).sum(),n[mov].sum()/n.sum()

def weighted(strata,logw,R,keep,seed,draws=512):
    rng=np.random.default_rng(seed);total=np.ones((draws,len(R)))
    for ix,a,vals,lookup in strata:
        if vals is None:total*=lookup;continue
        pos=a[a>0];z=v49.subset(logw[ix],len(pos),draws,rng)
        p=np.zeros(z.shape,int)
        if len(pos):p[z]=pos[np.argsort(rng.random((draws,len(pos))),axis=1)].ravel()
        assert np.all(p.sum(1)==a.sum()) and np.all((p>0).sum(1)==len(pos))
        indices=np.searchsorted(vals,p)
        for j in range(len(ix)):total*=lookup[j,indices[:,j],:]
    gaps=100*(total[:,keep&R].mean(1)-total[:,keep&~R].mean(1))
    return gaps.mean(),gaps.std(ddof=1)/np.sqrt(draws)

def fixture():
    v49.fixture()
    assert np.array_equal(encode('tree/shrub',['herb','shrub','tree','other']),[0,.5,.5,0])
    assert encode('unknown',['herb','tree']) is None
    N=np.array([2,2,1,1]); n=np.array([2,0,1,0]);K=np.array([[2,1],[0,1],[1,0],[0,1]])
    R=np.array([True,False]);keep=np.ones(2,bool);logw=np.log([1,2,4,8])
    s,m1,m2=prepare_strata(N,K,n)
    a=weighted(s,logw,R,keep,42,5000);b=v49.weighted(N,K,n,logw,R,keep,42,5000)
    np.testing.assert_allclose(a,b[:2],atol=1e-12);assert (m1,m2)==b[2:]
    print('Cached hypergeometric terms reproduce v49 sampler exactly.')

def run(p,archive,cache,out,jin_file=None):
    assert os.environ.get('GITHUB_ACTIONS','').lower()!='true'
    with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==v49.ARCHIVE
    ids,adj,rare,common,flor,focus,donors,gift,env,alt=pickle.load(open(p,'rb'))
    assert len(focus)==848 and len(ids)==2234
    maps,meta=trait_maps(cache,jin_file);meta.to_csv(out/'TRAIT_SOURCE.csv',index=False)
    with zipfile.ZipFile(archive) as z:
        def read(f,cols):return pd.read_csv(z.open(f),compression='gzip',usecols=cols)
        cr=read('fixed/canonical/input/chapter1_status_flora.csv.gz',['island_id','accepted_species','status_resolved'])
        mr=read('fixed/source/source/gift_native_mainland_flora.csv.gz',['entity_ID','work_species'])
    raw=mr.groupby('entity_ID').work_species.agg(set).to_dict()
    reg_gen={k:{s.split()[0] for s in v} for k,v in raw.items()}
    prevalence=Counter(g for gs in reg_gen.values() for g in gs)
    sizes=cr.groupby('island_id').accepted_species.nunique();res=cr.groupby('island_id').status_resolved.mean()
    cols=np.where(rare|common)[0];R=rare[cols];A=(adj-np.eye(100))[:,cols].astype(int)
    rows=[];items={};donor_cache={}
    for i in focus:
        S=sorted(set().union(*(gift.get(j,set()) for j in donors[i])));T=flor[i]
        y=np.array([s in T for s in S]);g,gn=pd.factorize(np.array([s.split()[0] for s in S]))
        Ng=np.bincount(g);ng=np.bincount(g[y],minlength=len(Ng))
        x=A[[ids[s] for s in S]];K=x.sum(0);keep=K>0
        Kg=np.zeros((len(Ng),x.shape[1]),int);np.add.at(Kg,g,x)
        obs=(x[y].sum(0)==0).astype(float);assert keep[R].any() and keep[~R].any()
        def gap(q):return 100*(q[keep&R].mean()-q[keep&~R].mean())
        key=tuple(sorted(donors[i]))
        if key not in donor_cache:
            all_cand=set().union(*(raw[j] for j in key));raw_n=Counter(s.split()[0] for s in all_cand)
            counts={kind:Counter() for kind in TRAITS};sums={kind:{} for kind in TRAITS}
            for name in all_cand:
                h=name.split()[0]
                for kind in TRAITS:
                    val=maps[kind].get(name)
                    if val is not None:
                        counts[kind][h]+=1
                        if h not in sums[kind]:sums[kind][h]=val.copy()
                        else:sums[kind][h]+=val
            donor_cache[key]=(len(all_cand),raw_n,counts,sums)
        raw_total,raw_n,counts,sums=donor_cache[key]
        base=dict(island=i,region=env.at[i,'analysis_regime'],block=env.at[i,'spatial_block'],source=donors[i][0],
                  trait_cover=len(T)/sizes[i],origin_cover=res[i],donor_cover=len(S)/raw_total,roster=np.log(sizes[i]))
        for k in ['log_island_area_km2','log_distance_to_continent_km','climate_pc1','climate_pc2','climate_pc3','climate_pc4']:base[k]=env.at[i,k]
        for j,h in enumerate(gn):
            prev=prevalence[h]-sum(h in reg_gen[k] for k in key);assert 0<=prev<=len(raw)-5
            row=dict(**base,genus_index=j,y=int(ng[j]>0),candidate=np.log(Ng[j]),raw_candidate=np.log(raw_n[h]),raw_n=raw_n[h],prevalence=np.log1p(prev))
            for kind,(_,labels) in TRAITS.items():
                cn=counts[kind][h]
                row[kind+'_count']=cn;row[kind+'_logcount']=np.log1p(cn);row[kind+'_coverage']=cn/raw_n[h]
                vals=sums[kind][h]/cn if cn else np.zeros(len(labels))
                for lab,v in zip(labels,vals):row[kind+'_'+lab]=v
            rows.append(row)
        seed=lambda x:int.from_bytes(hashlib.sha256(f'{x}:{i}'.encode()).digest()[:8],'big')
        # v49 uniform identity null, same seeds, 512 draws twice
        z=[v47.perm_null(Ng,Kg,ng,seed(s))[0] for s in [202612251,202612252]]
        strata,m1,m2=prepare_strata(Ng,Kg,ng)
        items[i]=(strata,R,keep,gap(obs),gap(np.mean(z,axis=0)),seed(202612254),m1,m2)
    df=pd.DataFrame(rows);assert df.groupby('region').island.nunique().to_dict()=={'northern_midlatitude':742,'tropical':106}
    features=['candidate','raw_candidate','trait_cover','origin_cover','donor_cover','roster','log_island_area_km2','log_distance_to_continent_km','climate_pc1','climate_pc2','climate_pc3','climate_pc4','prevalence']
    cov=[kind+'_'+v for kind in TRAITS for v in ['coverage','logcount']]
    dis=[f'dispersal_{lab}' for lab in TRAITS['dispersal'][1]]
    grow=[f'{kind}_{lab}' for kind in ['growth','wood'] for lab in TRAITS[kind][1]]
    models={'coverage_only':features+cov,'dispersal':features+cov+dis,'growth_wood':features+cov+grow,'combined':features+cov+dis+grow}
    coverage=[];scores=[];results=[];coefs=[]
    for reg,d in df.groupby('region'):
        d=d.reset_index(drop=True)
        for kind in TRAITS:
            island=d.groupby('island')[[kind+'_count','raw_n']].sum()
            coverage.append(dict(region=reg,trait=kind,islands=d.island.nunique(),genus_rows=len(d),genus_any_coverage=(d[kind+'_count']>0).mean(),raw_species_coverage=d[kind+'_count'].sum()/d.raw_n.sum(),median_island_coverage=(island[kind+'_count']/island.raw_n).median(),median_genus_coverage=d[kind+'_coverage'].median(),islands_any_coverage=(island[kind+'_count']>0).sum()))
        for group in ['block','source']:
            pred=np.zeros((len(d),len(models)))
            for fold,(tr,te) in enumerate(GroupKFold(n_splits=5).split(d,groups=d[group])):
                assert not set(d[group].iloc[tr])&set(d[group].iloc[te])
                for j,(name,fs) in enumerate(models.items()):
                    model=make_pipeline(SimpleImputer(strategy='median',add_indicator=True),StandardScaler(),LogisticRegression(C=1,max_iter=500))
                    model.fit(d[fs].iloc[tr],d.y.iloc[tr]);pred[te,j]=model.decision_function(d[fs].iloc[te])
                    for k,f in enumerate(fs):
                        if f in dis+grow:coefs.append(dict(region=reg,holdout=group,fold=fold,model=name,term=f,coef=model[-1].coef_[0,k]))
            prob=expit(pred)
            for j,name in enumerate(models):
                cal=LogisticRegression(C=1e6).fit(pred[:,j,None],d.y)
                scores.append(dict(region=reg,holdout=group,model=name,n=len(d),islands=d.island.nunique(),log_loss=log_loss(d.y,prob[:,j]),brier=brier_score_loss(d.y,prob[:,j]),observed=d.y.mean(),predicted=prob[:,j].mean(),cal_intercept=cal.intercept_[0],cal_slope=cal.coef_[0,0]))
            for i,ix in d.groupby('island').indices.items():
                strata,R,keep,obs,uni,seed,m1,m2=items[i];ii=np.asarray(ix);assert np.array_equal(d.genus_index.iloc[ii],np.arange(len(ii)))
                vals=[weighted(strata,pred[ii,j],R,keep,seed) for j in range(len(models))]
                row=dict(island=i,region=reg,holdout=group,block=d.block.iloc[ii[0]],source=d.source.iloc[ii[0]],observed=obs,uniform=uni,uniform_residual=obs-uni,movable_genus=m1,movable_species=m2)
                for (name,(v,mc)) in zip(models,vals):row.update({name+'_expected':v,name+'_residual':obs-v,name+'_increment':v-vals[0][0],name+'_mcse':mc})
                results.append(row)
            print(reg,group,'done',flush=True)
    pd.DataFrame(coverage).to_csv(out/'COVERAGE.csv',index=False)
    pd.DataFrame(scores).to_csv(out/'PREDICTION.csv',index=False)
    pd.DataFrame(coefs).groupby(['region','holdout','model','term']).coef.agg(['mean','min','max']).reset_index().to_csv(out/'COEFFICIENTS.csv',index=False)
    r=pd.DataFrame(results);agg=[]
    for (reg,group),d in r.groupby(['region','holdout']):
        for m in [c for c in r.columns if c not in ['island','region','holdout','block','source']]:
            v=v47.fit(d[m],np.ones((len(d),1)),[d.block,d.source],0)
            if v:agg.append([reg,group,m,*v])
    a=pd.DataFrame(agg,columns='region holdout metric islands blocks sources estimate lower upper'.split());a.to_csv(out/'RESULTS.csv',index=False)
    print(pd.DataFrame(coverage).to_string(index=False));print(pd.DataFrame(scores).to_string(index=False));print(a[a.metric.str.endswith(('residual','increment'))].to_string(index=False))
if __name__=='__main__':
    fixture()
    a=argparse.ArgumentParser();a.add_argument('--private-pickle',type=Path);a.add_argument('--archive',type=Path);a.add_argument('--cache',type=Path);a.add_argument('--output',type=Path);a.add_argument('--jin-file',type=Path);v=a.parse_args()
    if v.private_pickle:run(v.private_pickle,v.archive,v.cache,v.output,v.jin_file)
