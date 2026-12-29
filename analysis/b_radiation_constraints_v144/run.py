import json, pathlib, re, sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

BIO=[f'mean_CHELSA_bio{i}_1981-2010_V.2.1' for i in (1,12,4,15)]
N=199
def read_sheet(path, cols):
    with pd.ExcelFile(path) as wb:
        matches=[]
        for sheet in wb.sheet_names:
            d=pd.read_excel(wb,sheet_name=sheet,nrows=0)
            if set(cols)<=set(d.columns):matches.append(sheet)
        if len(matches)!=1:raise ValueError(f'{path.name}: expected unique sheet containing {cols}; {matches}')
        return pd.read_excel(wb,sheet_name=matches[0])

def haversine(ll):
    lat,lon=np.radians(ll).T
    a=np.sin((lat[:,None]-lat)/2)**2+np.cos(lat[:,None])*np.cos(lat)*np.sin((lon[:,None]-lon)/2)**2
    return 12742*np.arcsin(np.sqrt(np.clip(a,0,1)))

def adjusted(D,G):
    i,j=np.triu_indices(len(G),1)
    X=np.column_stack([np.ones(len(i)),np.log1p(G[i,j])])
    if np.linalg.matrix_rank(X)<2: return None
    err=D[i,j]-X@np.linalg.lstsq(X,D[i,j],rcond=None)[0]
    R=np.zeros_like(D);R[i,j]=R[j,i]=err
    return R

def statistic(A,D):
    w=A/A.sum(axis=1,keepdims=True)
    q=w@D@w.T
    m=q-(np.diag(q)[:,None]+np.diag(q))/2
    i,j=np.triu_indices(len(A),1)
    return float(m[i,j].mean())

def swap(A,rng,steps):
    # Select an occupied incidence pair; an accepted swap preserves all margins.
    rr,cc=np.where(A)
    n=len(rr); done=0
    for _ in range(steps):
        a,b=rng.integers(n,size=2)
        i,j=rr[a],rr[b];k,l=cc[a],cc[b]
        if i==j or k==l or A[i,l] or A[j,k]:continue
        A[i,k]=A[j,l]=False;A[i,l]=A[j,k]=True;cc[a],cc[b]=l,k
        done+=1
    return done

def panel(A,Ds,rng,draws=N):
    orig=A.copy();s=orig.sum(axis=1);t=orig.sum(axis=0)
    observed=np.array([statistic(A,D) for D in Ds])
    nstep=max(30,3*int(A.sum()))
    accepted=swap(A,rng,10*nstep);sim=[]
    for _ in range(draws):
        accepted+=swap(A,rng,nstep)
        sim.append([statistic(A,D) for D in Ds])
    assert np.array_equal(A.sum(axis=1),s) and np.array_equal(A.sum(axis=0),t)
    return observed,np.array(sim),accepted

def run(check,isle,out):
    req=['entity_ID','archipelago','entity_type','island_type','area','dist','latitude','longitude']+BIO
    q=read_sheet(isle,req)
    q=q[q.island_type.astype(str).str.strip().str.lower().eq('oceanic') & q.entity_type.astype(str).str.strip().str.lower().eq('island')].copy()
    for c in ['area','dist','latitude','longitude']+BIO:q[c]=pd.to_numeric(q[c],errors='coerce')
    q=q.dropna(subset=req);q=q[q.area.gt(0)&q.dist.ge(0)&q.latitude.abs().le(90)&q.longitude.abs().le(180)&q[BIO[1:]].gt(0).all(axis=1)]
    if q.entity_ID.duplicated().any():raise ValueError('Duplicate environmental island ids')
    if len(q)<10:raise ValueError('Insufficient valid oceanic single islands')
    q=q.set_index('entity_ID')
    clim=q[BIO].copy();clim[BIO[1:]]=np.log10(clim[BIO[1:]])
    if (clim.std(ddof=0)==0).any():raise ValueError('Zero climate axis variance')
    clim=(clim-clim.mean())/clim.std(ddof=0)
    x=read_sheet(check,['entity_ID','work_species','native'])
    x=x[pd.to_numeric(x.native,errors='coerce').eq(1)&x.entity_ID.isin(q.index)&x.work_species.notna()].copy()
    x['species']=x.work_species.astype(str).str.strip()
    # Use strictly binomial names, excluding identified hybrids and placeholder names.
    x=x[x.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+') & ~x.species.str.contains(r' (?:sp|spp|aff|cf|indet)$',regex=True)]
    x['genus']=x.species.str.split().str[0];x['arch']=x.entity_ID.map(q.archipelago)
    x['endemic_flag']=pd.to_numeric(x['endemic_ref'],errors='coerce') if 'endemic_ref' in x else np.nan
    # Keep positive endemic flags across duplicate floristic references, unknown remains unknown.
    x=x.groupby(['entity_ID','arch','genus','species'],as_index=False).endemic_flag.max()
    rng=np.random.default_rng(1442026);rows=[];nulls=[]
    for a, z in q.groupby('archipelago',sort=True):
        ids=z.index.to_list()
        if len(ids)<5:continue
        d=cdist(clim.loc[ids],clim.loc[ids],metric='sqeuclidean');g=haversine(z[['latitude','longitude']].to_numpy());r=adjusted(d,g)
        if r is None:continue
        for ge,u in x[x.arch.eq(a)].groupby('genus',sort=True):
            species=sorted(u.species.unique())
            if len(species)<3 or u.entity_ID.nunique()<2:continue
            mat=pd.crosstab(u.species,u.entity_ID).reindex(index=species,columns=ids,fill_value=0).to_numpy()>0
            obs,sim,accept=panel(mat.copy(),[d,r,g*g],rng)
            sd=sim.std(axis=0,ddof=1);mu=sim.mean(axis=0)
            good=(accept>=50)&(sd>1e-10)
            occ=mat.sum(axis=1); pair=mat.astype(int)@mat.astype(int).T;ii,jj=np.triu_indices(len(species),1)
            overlap=(pair[ii,jj]>0).mean()
            w=z.area.to_numpy();avail=d[np.triu_indices(len(d),1)].mean()
            row={'archipelago':str(a),'genus':str(ge),'n_species':len(species),'available_islands':len(ids),'occupied_islands':int(mat.any(axis=0).sum()),'mean_range_islands':float(occ.mean()),'pair_overlap_fraction':float(overlap),'flagged_endemic_species':int(u.loc[u.endemic_flag.eq(1),'species'].nunique()),'endemic_flag_known_records':int(u.endemic_flag.notna().sum()),'available_climate_disparity':float(avail),'area_sum_km2':float(w.sum()),'min_mainland_km':float(z.dist.min()),'accepted_swaps':accept}
            for k,n in enumerate(['climate','adjusted_climate','geography_km2']):
                row.update({n:obs[k],n+'_null_mean':mu[k],n+'_null_sd':sd[k],n+'_delta':obs[k]-mu[k],n+'_p_upper':float((1+(sim[:,k]>=obs[k]-1e-12).sum())/(1+len(sim))) if good[k] else np.nan,n+'_informative':bool(good[k])})
            rows.append(row);nulls.append(sim-mu)
    R=pd.DataFrame(rows);R.to_csv(out/'genus_archipelago.csv',index=False)
    summary={'oceanic_single_islands':len(q),'native_occurrence_rows':len(x),'native_species':x.species.nunique(),'archipelagos':q.archipelago.nunique(),'eligible_groups':len(R),'notes':'Genus × archipelago proxy; no monophyletic clades or gene flow estimates. Island means, not within-island climate niches.'}
    if len(R):
        ns=np.stack(nulls);Z={}
        for scenario,keep in [('all',np.ones(len(R),bool)),('no_hawaii_macaronesia',~R.archipelago.str.contains('hawai|canar|madeir|azore|cape verde|cabo verde|macarones',case=False,regex=True).to_numpy())]:
            for k,n in enumerate(['climate','adjusted_climate','geography_km2']):
                ids=np.flatnonzero(keep & R[n+'_informative'].to_numpy());groups=R.iloc[ids].groupby('archipelago').indices
                rec={'groups':len(ids),'archipelagos':len(groups)}
                if len(ids)>=10 and len(groups)>=5:
                    observed=np.mean([R.iloc[ids[v]][n+'_delta'].mean() for v in groups.values()])
                    sim=np.mean([ns[ids[v],:,k].mean(axis=0) for v in groups.values()],axis=0)
                    rec.update({'observed_delta':float(observed),'p_upper':float((1+(sim>=observed-1e-12).sum())/(1+len(sim))),'null_95_interval':np.quantile(sim,[.025,.975]).tolist()})
                else:rec['status']='insufficient nondegenerate support'
                Z[scenario+'_'+n]=rec
        summary['tests']=Z
    (out/'summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False))
    print(json.dumps(summary,indent=2,ensure_ascii=False))

def selftest():
    g=haversine(np.array([[0,0],[0,1],[1,0],[1,2],[2,2]]))
    C=np.array([[0.,0],[1,0],[0,1],[2,2],[4,3]])
    d=cdist(C,C,'sqeuclidean');r=adjusted(d,g)
    A=np.array([[1,1,0,0,0],[0,0,1,1,0],[0,1,0,0,1]],bool)
    a=A/A.sum(axis=1,keepdims=True);expected=cdist(a@C,a@C,'sqeuclidean')[np.triu_indices(3,1)].mean()
    assert np.isclose(statistic(A,d),expected)
    obs,sim,acc=panel(A.copy(),[d,r,g*g],np.random.default_rng(3),20)
    assert acc>0 and sim.shape==(20,3) and np.isfinite(sim).all()
    # Geographic distance adjustment is symmetric and excludes diagonal.
    assert np.allclose(r,r.T) and np.allclose(np.diag(r),0)
    # Identical occupancy has zero disparity and zero null variation.
    B=np.ones((3,5),bool);o,s,acc=panel(B,[d,r,g*g],np.random.default_rng(4),5)
    assert acc==0 and np.allclose(o,0,atol=1e-10) and np.allclose(s,0,atol=1e-10)
    print('selftest passed: squared centroid identity, fixed-margin swaps, geometry, degenerate null')

if __name__=='__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else:
        p=pathlib.Path(sys.argv[1]);o=pathlib.Path(sys.argv[2]);o.mkdir(parents=True,exist_ok=True)
        run(p/'checklists.xlsx',p/'islands.xlsx',o)
