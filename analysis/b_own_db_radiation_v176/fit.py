"""Test geographic–floral–partner coupling; pooled model moments only."""
import argparse,json,gzip,pathlib
import numpy as np,pandas as pd
from scipy.stats import t
BASE=['area','outer_gap','inner_gap','within_relief','within_fragment','within_climate','logage','abs_lat','effort','status_coverage','tree_coverage','survey_coverage']
ASS='assurance_rank'
MAIN=['flower_color','flower_symmetry','flower_form','flower_display','flower_color_symmetry','global_guild','global_identity','global_strict_guild','pollination_guild','local_guild','local_identity','global_bee_trait','local_bee_trait','flower_color_augmented','flower_form_augmented','flower_symmetry_augmented','flower_corolla_length_nhm','flower_petal_width_nhm','flower_orientation_nhm']
def holm(p):
    a=sorted(p,key=p.get);out={};last=0
    for i,k in enumerate(a):last=max(last,min(1,(len(a)-i)*p[k]));out[k]=last
    return out
def stats(m):
    X=np.array(m['xx']);xy=np.array(m['xy']);b=np.linalg.solve(X,xy);I=np.linalg.inv(X);v=[]
    for k in ['block','genus','intersection']:
        g=m['clusters'][k];v.append(I@np.array(m['meat'][k])@I*g/(g-1)*(m['n']-1)/(m['n']-len(b)))
    vv=[v[0],v[1],v[0]+v[1]-v[2]];df=min(m['clusters']['block'],m['clusters']['genus'])-1
    def calc(a):
        est=float(a@b);se=float(np.sqrt(max(0,*[a@c@a for c in vv])));ci=t.ppf(.975,df)*se
        return dict(beta=est,se=se,lower=est-ci,upper=est+ci,p=float(2*t.sf(abs(est/se),df)) if se>0 else 1.)
    names=m['columns'];out={k:calc(np.eye(len(b))[i]) for i,k in enumerate(names)}
    for k in names:
        if ':' in k:
            a,z=k.split(':')
            if a in names:
                for code,x in [('low',-1),('high',1)]:
                    c=np.zeros(len(b));c[names.index(a)]=1;c[names.index(k)]=x
                    out[a+'_slope_at_'+z+'_'+code]=calc(c)
            if z in names and a in ['geo_jaccard','disjoint']:
                # FD/assurance slope at +/- 1 SD geographic separation; binary overlap is 0/1.
                for code,x in ([('overlap',0),('nonoverlap',1)] if a=='disjoint' else [('low',-1),('high',1),('overlap',m['geo_z0']),('nonoverlap',m['geo_z1'])]):
                    c=np.zeros(len(b));c[names.index(z)]=1;c[names.index(k)]=x
                    out[z+'_slope_at_'+a+'_'+code]=calc(c)
    return out
def fit(d,y,x,inter,z=True):
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[y]+x).copy()
    if len(d)<max(70,4*(len(x)+len(inter))) or d.pair_key.nunique()<30 or min(d.block.nunique(),d.genus.nunique())<8:return None,dict(n=len(d),unique_pairs=d.pair_key.nunique(),disjoint=int(d.disjoint.sum()),regions=d.region.nunique(),status='insufficient support')
    if 'disjoint' in x and min(d.groupby('disjoint').pair_key.nunique().reindex([0,1],fill_value=0))<10:return None,dict(n=len(d),unique_pairs=d.pair_key.nunique(),disjoint=int(d.disjoint.sum()),regions=d.region.nunique(),status='sparse nonoverlap binary groups')
    if 'geo_jaccard' in x and d.geo_jaccard.nunique()<4:return None,dict(n=len(d),unique_pairs=d.pair_key.nunique(),disjoint=int(d.disjoint.sum()),regions=d.region.nunique(),status='no geographical gradient')
    sd=d[x].std(ddof=0);keep=[a for a in x if sd[a]>1e-10]
    if any(a not in keep or b not in keep for a,b in inter):return None,dict(n=len(d),status='constant interaction')
    X=(d[keep]-d[keep].mean())/sd[keep]
    if 'disjoint' in keep:X['disjoint']=d.disjoint
    for a,b in inter:X[a+':'+b]=X[a]*X[b]
    X.insert(0,'intercept',1.);ar=X.to_numpy(float);yy=d[y].to_numpy(float)
    if np.std(yy)<1e-10 or np.linalg.matrix_rank(ar)<ar.shape[1] or np.linalg.cond(ar)>1e6:return None,dict(n=len(d),status='singular or invariant')
    if z:yy=(yy-yy.mean())/yy.std()
    xx=ar.T@ar;xy=ar.T@yy;beta=np.linalg.solve(xx,xy);res=yy-ar@beta;score=ar*res[:,None]
    meat={};clusters={}
    for name,group in [('block',d.block),('genus',d.genus),('intersection',d.block.astype(str)+'|'+d.genus.astype(str))]:
        g=pd.DataFrame(score).groupby(group.to_numpy()).sum().to_numpy();clusters[name]=len(g);meat[name]=(g.T@g).tolist()
    # Independent influence checks (not per-cluster sufficient stats). Keep fixed
    # support/scaling and summarize sign stability of focal coefficients.
    influence={}
    foc=[i for i,k in enumerate(X.columns) if ':' in k or k in ['FD_projected','FD_local',ASS,'geo_jaccard','disjoint'] or k.startswith('flower_')]
    for cl in ['block','genus']:
        vv=[]
        for g in d[cl].unique():
            ix=d[cl].ne(g).to_numpy();aa=ar[ix]
            if len(aa)<max(60,4*ar.shape[1]) or np.linalg.matrix_rank(aa)<ar.shape[1]:continue
            vv.append(np.linalg.lstsq(aa,yy[ix],rcond=None)[0])
        if vv:
            v=np.array(vv)
            influence[cl]={X.columns[i]:dict(n=len(v),min=float(v[:,i].min()),max=float(v[:,i].max()),fraction_positive=float((v[:,i]>0).mean())) for i in foc}
    m=dict(columns=X.columns.tolist(),n=len(d),disjoint=int(d.disjoint.sum()),regions=d.region.nunique(),pairs=d.pair_key.nunique(),clusters=clusters,xx=xx.tolist(),xy=xy.tolist(),yy=float(yy@yy),meat=meat,geo_z0=float(-d.geo_jaccard.mean()/d.geo_jaccard.std(ddof=0)) if d.geo_jaccard.std(ddof=0)>0 else 0.,geo_z1=float((1-d.geo_jaccard.mean())/d.geo_jaccard.std(ddof=0)) if d.geo_jaccard.std(ddof=0)>0 else 0.)
    return m,dict(n=len(d),disjoint=m['disjoint'],unique_pairs=m['pairs'],regions=m['regions'],clusters=clusters,status='fit',coefficients=stats(m),influence=influence)
def eff(axis):
    if axis.startswith('flower_'):return []
    for a in ['global_strict','global','local','pollination']:
        if axis.startswith(a+'_'):
            pre=a;break
    else:return []
    x=[pre+'_log_min_partners',pre+'_log_max_partners',pre+'_log_studies']
    if axis.endswith(('_guild','_guild_set')):x+=[pre+'_classified']
    if axis.endswith('_bee_trait'):x+=[pre+'_bee_n']
    return x
def run(p,out):
    q=pd.read_csv(p/'v176_pairs.csv.gz');r={};models={}
    def add(k,d,y,x,inter=(),z=True):
        x=list(dict.fromkeys(x));m,v=fit(d,y,x,inter,z);r[k]=v
        if m is not None:models[k]=m
    for prot,d in q.groupby('protocol'):
        for ax in MAIN:
            if ax not in d:continue
            # Same row support for direct contrast and disparity models.
            for fd in ['FD_projected','FD_local']:
                if fd not in d:continue
                x=BASE+[fd,fd+'_log_visitors',fd+'_log_plants',fd+'_classified',fd+'_log_studies',ASS,ASS+'_n']+eff(ax)
                # primary continuous geographical overlap; binary unchanged is sensitivity.
                req=list(dict.fromkeys([ax,'geo_jaccard']+x));w=d.dropna(subset=req).copy()
                if not len(w):continue
                add(f'{prot}/{ax}/{fd}/disparity',w,ax,x+['geo_jaccard'],[('geo_jaccard',fd),('geo_jaccard',ASS)])
                if w[ax].std(ddof=0)>0 and w.geo_jaccard.std(ddof=0)>0:
                    w['contrast']=(w.geo_jaccard-w.geo_jaccard.mean())/w.geo_jaccard.std(ddof=0)-(w[ax]-w[ax].mean())/w[ax].std(ddof=0)
                    add(f'{prot}/{ax}/{fd}/geo_minus_niche',w,'contrast',x,z=False)
                if ax in ['flower_color','flower_symmetry','global_guild','global_identity','local_guild']:
                    add(f'{prot}/{ax}/{fd}/binary',w,ax,x+['disjoint'],[('disjoint',fd),('disjoint',ASS)])
        # Explicit flower–partner coupling with independent nonfocal context.
        for floral in ['flower_color','flower_symmetry','flower_form','flower_color_symmetry','flower_color_strict','flower_color_augmented','flower_form_augmented','flower_corolla_length_nhm']:
            for niche in ['global_guild','global_identity','local_guild','same_network_guild','global_bee_trait']:
                if floral not in d or niche not in d:continue
                for fd in ['FD_projected','FD_local']:
                    if fd not in d:continue
                    x=BASE+[fd,fd+'_log_visitors',fd+'_log_plants',fd+'_classified',ASS,ASS+'_n','geo_jaccard',floral]+eff(niche)
                    add(f'{prot}/{floral}/{niche}/{fd}/coupling',d,niche,x,[(floral,fd),(floral,ASS)])
        # Whole-roster geographic association with both context drivers.
        for fd in ['FD_projected','FD_local']:
            x=BASE+[fd,fd+'_log_visitors',fd+'_log_plants',fd+'_classified',ASS,ASS+'_n']
            add(f'{prot}/{fd}/geography',d,'geo_jaccard',x,[('within_fragment',fd),('within_fragment',ASS)])
    # Predeclared primary family by scale, response form and term; distinguish
    # local from projected as separate evidence scopes, not replications.
    for prot in ['range250','range500']:
        for fd in ['FD_projected','FD_local']:
            for mode,terms in [('disparity',['geo_jaccard:'+fd,'geo_jaccard:'+ASS]),('geo_minus_niche',[fd,ASS])]:
                for term in terms:
                    keys=[f'{prot}/{ax}/{fd}/{mode}' for ax in ['flower_color','flower_symmetry','global_guild','global_identity','local_guild','local_identity']]
                    ps={k:r[k]['coefficients'][term]['p'] for k in keys if k in models and term in r[k]['coefficients']}
                    for k,v in holm(ps).items():r[k]['coefficients'][term]['holm']=v
            for term in [fd,ASS]:
                keys=[(f'{prot}/{fl}/{ni}/{fd}/coupling',fl+':'+term) for fl in ['flower_color','flower_symmetry'] for ni in ['global_guild','global_identity','local_guild']]
                ps={k:r[k]['coefficients'][t0]['p'] for k,t0 in keys if k in models and t0 in r[k]['coefficients']}
                for k,v in holm(ps).items():
                    t0=next(x for kk,x in keys if kk==k);r[k]['coefficients'][t0]['holm']=v
    out.mkdir(parents=True,exist_ok=True)
    receipt=json.loads((p/'v176_receipt.json').read_text());receipt['models']={'fitted':len(models),'attempted':len(r)}
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
    (out/'results.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':'),allow_nan=False).encode(),mtime=0))
    for prot in ['range250','range500']:
        i=0;batch={}
        for k,v in models.items():
            if not k.startswith(prot+'/'):continue
            a={**batch,k:v};b=gzip.compress(json.dumps(a,separators=(',',':')).encode(),mtime=0)
            if len(b)>85000 and batch:
                (out/f'moments_{prot}_{i:02}.json.gz').write_bytes(gzip.compress(json.dumps(batch,separators=(',',':')).encode(),mtime=0));i+=1;batch={k:v}
            else:batch=a
        if batch:(out/f'moments_{prot}_{i:02}.json.gz').write_bytes(gzip.compress(json.dumps(batch,separators=(',',':')).encode(),mtime=0))
    print('models',len(models),'attempted',len(r),flush=True)
    for k,v in r.items():
        if v.get('status')=='fit' and ('/geo_minus_niche' in k or '/coupling' in k) and ('flower_color/' in k or '/global_guild/' in k or '/local_guild/' in k):print(k,v['n'],v['unique_pairs'],{x:tuple(round(y[z],3) for z in ['beta','lower','upper','p']) for x,y in v['coefficients'].items() if x in ['FD_projected','FD_local',ASS,'flower_color','flower_color:FD_projected','flower_color:FD_local','flower_color:assurance_rank']},flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);v=a.parse_args();run(v.private,v.output)
