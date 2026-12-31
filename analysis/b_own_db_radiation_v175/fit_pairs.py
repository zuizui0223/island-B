"""Macro-level fixed-pair models. Publish ONLY pooled moments, never pair rows."""
import argparse,json,pathlib
import numpy as np,pandas as pd
from scipy.stats import t
GEO=['area','outer_gap','inner_gap','within_relief','within_fragment','within_climate']
ADJ=['abs_lat','effort','status_coverage','log_native_other','tree_coverage','survey_coverage','island_coverage','climate_pc1','climate_pc2','climate_pc3','climate_pc4']
NUM=['climate500','climate1000','climate_union','elevation_union','height_max','seed_mass_mean','SLA_mean','structural_all','partner_portfolio1','partner_portfolio2','availability_actual','availability_island_mean','availability_residual']
CAT=['woodiness','growth_form','dispersal','floral_symmetry','floral_form','flower_primary_color','pollen_vector_mode','sex_system']
def holm(ps):
    ordered=sorted(ps,key=ps.get);out={};last=0
    for i,k in enumerate(ordered):last=max(last,min(1,(len(ordered)-i)*ps[k]));out[k]=last
    return out
def details(m):
    xx=np.array(m['xx']);xy=np.array(m['xy']);beta=np.linalg.solve(xx,xy);bread=np.linalg.inv(xx)
    vv=[]
    for name in ['block','genus','intersection']:
        v=bread@np.array(m['meat'][name])@bread
        g=m['clusters'][name];v*=g/(g-1)*(m['n']-1)/(m['n']-len(beta));vv.append(v)
    two=vv[0]+vv[1]-vv[2]
    # Avoid unstable multiway variance when sparse: use the largest of one-way
    # and two-way estimates for each coefficient; this is a conservative diagnostic,
    # not a guarantee of nominal coverage.
    se=np.sqrt(np.maximum.reduce([np.diag(x) for x in [vv[0],vv[1],two]]))
    df=min(m['clusters']['block'],m['clusters']['genus'])-1
    return {x:dict(beta=float(b),se=float(s),lower=float(b-t.ppf(.975,df)*s),upper=float(b+t.ppf(.975,df)*s),p=float(2*t.sf(abs(b/s),df)) if s>0 else 1.) for x,b,s in zip(m['columns'],beta,se)}
def fit(q,y,x,interactions=(),standardize_y=True):
    d=q.dropna(subset=[y]+x).copy()
    if len(d)<max(100,5*(len(x)+len(interactions))) or d.disjoint.sum()<15 or (1-d.disjoint).sum()<15 or min(d.block.nunique(),d.genus.nunique())<12:return None
    sd=d[x].std(ddof=0);x=[a for a in x if sd[a]>1e-12];X=(d[x]-d[x].mean())/sd[x]
    # Binary disjointness is retained as 0/1 for direct disparity comparison;
    # other covariates are standardized on exact fitted support.
    if 'disjoint' in x:X['disjoint']=d.disjoint
    for a,b in interactions:
        if a in X and b in X:X[a+':'+b]=X[a]*X[b]
    X.insert(0,'intercept',1.);ar=X.to_numpy(float);yy=d[y].to_numpy(float)
    if np.std(yy)<1e-12 or np.linalg.matrix_rank(ar)<ar.shape[1] or np.linalg.cond(ar)>1e6:return None
    if standardize_y:yy=(yy-yy.mean())/yy.std()
    xx=ar.T@ar;xy=ar.T@yy;beta=np.linalg.solve(xx,xy);res=yy-ar@beta;score=ar*res[:,None]
    meat={};clusters={}
    for name,group in [('block',d.block),('genus',d.genus),('intersection',d.block.astype(str)+'|'+d.genus.astype(str))]:
        z=pd.DataFrame(score).groupby(group.to_numpy()).sum().to_numpy();clusters[name]=len(z);meat[name]=(z.T@z).tolist()
    m=dict(columns=X.columns.tolist(),n=len(d),disjoint=int(d.disjoint.sum()),regions=d.region.nunique(),pairs=d.pair_key.nunique(),clusters=clusters,xx=xx.tolist(),xy=xy.tolist(),yy=float(yy@yy),meat=meat)
    return m
def run(p,out):
    q=pd.read_csv(p/'v175_pairs.csv.gz');receipt=json.loads((p/'v175_receipt.json').read_text());models={};r={}
    def add(k,d,y,x,inter=(),z=True):
        m=fit(d,y,x,inter,z)
        if m is not None:models[k]=m;r[k]=dict(n=m['n'],disjoint=m['disjoint'],regions=m['regions'],pairs=m['pairs'],coefficients=details(m))
    for prot,d0 in q.groupby('protocol'):
        base=GEO+ADJ+['logage']
        add(prot+'/geography',d0,'disjoint',base,z=False)
        for af in ['FS','SFL']:
            if af in d0:
                x=base+[af,af+'_n'];add(prot+'/geography_'+af,d0,'disjoint',x,[('within_fragment',af)],False)
        if 'FD' in d0:
            fdx=['FD','FD_links','FD_plants','FD_classified','FD_studies']
            add(prot+'/geography_FD',d0,'disjoint',base+fdx,[('within_fragment','FD')],False)
            if 'FS' in d0:add(prot+'/geography_FS_FD',d0,'disjoint',base+fdx+['FS','FS_n'],[('within_fragment','FD'),('within_fragment','FS')],False)
        if 'availability_actual' in d0:
            w=d0.dropna(subset=['availability_actual','availability_residual']+base).copy()
            w['availability_attenuation']=np.log1p(w.availability_actual/.01)-np.log1p(w.availability_residual/.01)
            add(prot+'/availability_attenuation',w,'availability_attenuation',base+['disjoint'],[('disjoint','logage')],False)
        # Same observed pair roster for geographic and niche contrasts.
        for axis in NUM+CAT:
            if axis not in d0:continue
            d=d0.dropna(subset=[axis]+base).copy()
            if d.empty:continue
            age=d.patristic.to_numpy();raw=d[axis].to_numpy()
            d['disparity']=np.log1p(raw/.01) if axis in NUM else raw
            x=base+['disjoint'];add(prot+'/'+axis+'/raw_age',d,'disparity',x,[('disjoint','logage')])
            if axis in NUM:
                # Fixed OU half-life sensitivity, NOT fitted OU alpha or a
                # reconstructed lineage-specific speciation rate.
                for mode,den in [('BM',age),('OU10',-np.expm1(-np.log(2)/10*age)/(np.log(2)/10))]:
                    d['rate']=np.log1p(raw/den/.01)
                    add(prot+'/'+axis+'/'+mode,d,'rate',x,[('disjoint','logage')])
                    if mode=='BM' and d.rate.std(ddof=0)>0 and d.disjoint.std(ddof=0)>0:
                        d['contrast']=(d.disjoint-d.disjoint.mean())/d.disjoint.std(ddof=0)-(d.rate-d.rate.mean())/d.rate.std(ddof=0)
                        add(prot+'/'+axis+'/geog_minus_BM',d,'contrast',base,z=False)
                        if axis in ['climate_union','height_max','seed_mass_mean']:
                            for af in ['FS','SFL']:
                                if af not in d:continue
                                w=d.dropna(subset=[af,af+'_n']).copy()
                                if w.empty or w.rate.std(ddof=0)==0 or w.disjoint.std(ddof=0)==0:continue
                                w['contrast']=(w.disjoint-w.disjoint.mean())/w.disjoint.std(ddof=0)-(w.rate-w.rate.mean())/w.rate.std(ddof=0)
                                add(prot+'/'+axis+'/contrast_'+af,w,'contrast',base+[af,af+'_n'],[('within_fragment',af)],False)
                                add(prot+'/'+axis+'/BM_'+af,w,'rate',x+[af,af+'_n'],[('disjoint',af),('disjoint','logage')])
                            if 'FD' in d:
                                fdx=['FD','FD_links','FD_plants','FD_classified','FD_studies']
                                w=d.dropna(subset=fdx).copy()
                                if len(w) and w.rate.std(ddof=0)>0 and w.disjoint.std(ddof=0)>0:
                                    w['contrast']=(w.disjoint-w.disjoint.mean())/w.disjoint.std(ddof=0)-(w.rate-w.rate.mean())/w.rate.std(ddof=0)
                                    add(prot+'/'+axis+'/BM_FD',w,'rate',x+fdx,[('disjoint','FD'),('disjoint','logage')])
                                    add(prot+'/'+axis+'/contrast_FD',w,'contrast',base+fdx,[('within_fragment','FD')],False)
            # Descriptive age support, including sparse bins without model fit.
        receipt['panels'][prot]['age_support']={}
        for ax in ['climate500','climate_union','elevation_union','height_max','seed_mass_mean','SLA_mean']:
            z=d0.dropna(subset=[ax]).copy();z['age_bin']=pd.cut(z.patristic/2,[0,2,5,10,np.inf],labels=['0–2','2–5','5–10','10+'],include_lowest=True)
            receipt['panels'][prot]['age_support'][ax]={str(k):{'rows':len(v),'disjoint':int(v.disjoint.sum())} for k,v in z.groupby('age_bin',observed=True)}
    receipt['influence']={}
    for prot,d0 in q.groupby('protocol'):
        for axis in ['climate_union','availability_actual','availability_island_mean','availability_residual']:
            if axis not in d0:continue
            x=GEO+ADJ+['logage','disjoint'];d=d0.dropna(subset=[axis]+x).copy()
            for mode in ['raw_age','BM']:
                d['y']=np.log1p(d[axis]/.01/(d.patristic if mode=='BM' else 1))
                for cluster in ['block','genus']:
                    vals=[]
                    for g in d.loc[d.disjoint.eq(1),cluster].unique():
                        z=d[d[cluster].ne(g)].copy()
                        # Influence is a descriptive refit; retain at least 10
                        # disjoint rows, allowing removal of a dominant cluster.
                        if len(z)<100 or z.disjoint.sum()<10:continue
                        sd=z[x].std(ddof=0);xx=[a for a in x if sd[a]>1e-12];X=(z[xx]-z[xx].mean())/sd[xx];X['disjoint']=z.disjoint
                        X['disjoint:logage']=X.disjoint*X.logage;X.insert(0,'intercept',1.);A=X.to_numpy();y=(z.y-z.y.mean())/z.y.std(ddof=0)
                        if np.linalg.matrix_rank(A)<A.shape[1]:continue
                        b=np.linalg.lstsq(A,y,rcond=None)[0];vals.append([b[X.columns.get_loc('disjoint')],b[X.columns.get_loc('disjoint:logage')]])
                    if vals:
                        ar=np.array(vals);receipt['influence'][f'{prot}/{axis}/{mode}/{cluster}']={t:{'n':len(ar),'min':float(ar[:,i].min()),'max':float(ar[:,i].max()),'fraction_positive':float((ar[:,i]>0).mean())} for i,t in enumerate(['disjoint','disjoint:logage'])}
    # Correct the six primary comparisons per protocol and endpoint, never use
    # sensitivity variants as independent replications.
    main_axes=['climate_union','elevation_union','height_max','seed_mass_mean','SLA_mean','structural_all']
    for prot in ['range250','range500']:
        for mode in ['BM','OU10','raw_age']:
            for term in ['disjoint','disjoint:logage']:
                ps={k:r[k]['coefficients'][term]['p'] for a in main_axes if (k:=prot+'/'+a+'/'+mode) in r and term in r[k]['coefficients']}
                for k,v in holm(ps).items():r[k]['coefficients'][term]['holm']=v
    out.mkdir(exist_ok=True,parents=True)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
    (out/'results.json').write_text(json.dumps(r,separators=(',',':'),allow_nan=False))
    # Split moments by protocol to keep individual Git blobs small.
    for prot in ['range250','range500']:
        (out/f'moments_{prot}.json').write_text(json.dumps({k:v for k,v in models.items() if k.startswith(prot+'/')},separators=(',',':'),allow_nan=False))
    print('models',len(models))
    for k,v in r.items():
        if ('climate' in k or 'height_max' in k or 'seed_mass_mean' in k or 'geography' in k) and ('/BM' in k or 'geography' in k):
            print(k,v['n'],v['disjoint'],{x:{a:round(b,3) for a,b in z.items()} for x,z in v['coefficients'].items() if x in ['disjoint','disjoint:logage','disjoint:FS','within_fragment:FS','FS','inner_gap','within_fragment','within_climate']})
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);p.add_argument('--output',type=pathlib.Path,required=True);a=p.parse_args();run(a.private,a.output)
