import argparse, importlib.util, json, sys, re, hashlib
from collections import Counter
from pathlib import Path
import numpy as np, pandas as pd, openpyxl, pyreadr
from Bio import Phylo
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'b_legume_fd_transfer_v69'))
import coast
spec=importlib.util.spec_from_file_location('v67',root/'b_legume_taxonomy_v67'/'run.py')
v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
v66=v67.v66;v65=v66.v65
SHA='3a047fe77465c50d86f3b484add9e8ebb6d3523c2ba5521e1040780e5c112be3'
N=199
AXES=[3,5,8,9]
CODES=[{'keeled':1,'non-keeled':0},{'bilateral':1,'radial':0},{'yes':1,'no':0},{'yes':1,'no':0}]
MET=['keel','rao','disconnected','profiles']
def parse(p):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
    rows=openpyxl.load_workbook(p,read_only=True,data_only=True).active.values
    head=next(rows)
    assert [str(head[i]).strip().lower() for i in AXES]==['flower type','corolla symmetry','enclosed reproductive organs','3 distinct petal/sepal (i.e., petaloid sepals) types']
    data={}; sub=None; audit=[Counter() for _ in AXES]; conflict=set()
    for r in rows:
        g=str(r[0] or '').strip()
        if g.startswith('Sources used'):break
        h=re.fullmatch(r'4[a-f]-\s*Subfamily\s+(\w+)',g,re.I)
        if h:sub=h.group(1);continue
        if not sub or not re.fullmatch('[A-Z][a-zA-Z-]+',g) or r[1] is None:continue
        vals=[str(r[i] or '').strip().casefold() for i in AXES]
        for a,v in zip(audit,vals):a[v]+=1
        v=tuple(c.get(x,-1) for c,x in zip(CODES,vals))
        key=g.casefold(); entry=(sub,v)
        if key in data and data[key]!=entry:conflict.add(key)
        data[key]=entry
    for g in conflict:data.pop(g,None)
    assert len(data)>500 and len({v[0] for v in data.values()})==6
    return data,[dict(a) for a in audit],len(conflict)

def fit(d, C, extra):
    # One row per genus. Compare the same sample, same covariance, same standardization.
    p=['keel']+extra
    sub=d.dropna(subset=p+['score'])
    out={'n':len(sub),'keeled':int(sub.keel.eq(1).sum()),'nonkeeled':int(sub.keel.eq(0).sum())}
    if 'hydro' in extra:out['hydro_positive_genera']=int(sub.hydro.gt(0).sum())
    if 'marine' in extra:
        out.update(marine_positive_genera=int(sub.float_positive.gt(0).sum()),marine_negative_genera=int(sub.float_negative.gt(0).sum()))
        if min(out['marine_positive_genera'],out['marine_negative_genera'])<5:out['status']='marine_comparators_insufficient';return out
    if len(sub)<30 or min(out['keeled'],out['nonkeeled'])<10 or ('hydro' in extra and out['hydro_positive_genera']<5):
        out['status']='insufficient_support';return out
    q=sub[p].copy()
    if any(q.std(ddof=0)<1e-10):out['status']='constant_predictor';return out
    for c in extra:q[c]=(q[c]-q[c].mean())/q[c].std(ddof=0)
    X=v66.design(*q.to_numpy().T)
    if np.linalg.matrix_rank(X)<X.shape[1] or np.linalg.cond(X)>30:out['status']='collinearity';return out
    ix=d.index.get_indexer(sub.index);C=C[np.ix_(ix,ix)];y=sub.score.to_numpy()
    out['status']='ok';out['models']={}
    for lam in [0,.5,.9]:
        a=v66.pgls(y,X,C,lam);b=v66.pgls(y,X[:,:2],C,lam)
        se=np.sqrt(a['V'][1,1]);pv=2*t.sf(abs(a['b'][1]/se),a['df'])
        out['models'][str(lam)]={'beta':float(a['b'][1]),'ci95':[float(a['lo'][1]),float(a['hi'][1])],'p':float(pv),'same_sample_base':float(b['b'][1]),'base_ci95':[float(b['lo'][1]),float(b['hi'][1])]}
    leave=[]
    for i in range(len(y)):
        k=np.arange(len(y))!=i
        if np.linalg.matrix_rank(X[k])==X.shape[1]:leave.append(float(v66.pgls(y[k],X[k],C[np.ix_(k,k)],.5)['b'][1]))
    out['loo_range']=[min(leave),max(leave)] if leave else None
    return out
def main():
    p=argparse.ArgumentParser()
    for n in ['workbook','native','geography','islands','tree','dispersal','wcvp','wgs','land','evidence','out']:p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    source,_,_=parse(a.workbook)
    names=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));mapping=v67.registry(names[next(iter(names))]);del names
    j,jlog=v67.reconcile(pd.read_csv(a.dispersal,low_memory=False),'Accepted_Name','Seed_Dispersal_Category',mapping,{'Hydrochory','Zoochory','Autochory','Anemochory'})
    jm=j.set_index('Accepted_Name').Seed_Dispersal_Category
    ev=pd.read_csv(a.evidence);ev=ev[ev.endpoint.eq('float30')]
    m,mlog=v67.reconcile(ev,'reported_name','flag',mapping,{0,1});fm=m.set_index('reported_name').flag
    alln=pd.read_pickle(a.native);alln=alln[alln.origin_status.eq('native')].dropna(subset=['acc','wfam'])
    n=alln.drop_duplicates(['island_id','acc']).groupby('island_id').acc.nunique()
    geo=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
    geo=geo.join(pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+v65.PCS).drop_duplicates('island_id').set_index('island_id'),how='inner').dropna().join(n.rename('N'))
    geo=geo[geo.analysis_regime.eq('tropical')&geo.N.ge(50)&geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)].copy()
    geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
    aliases=alln[alln.wfam.eq('Fabaceae')&alln.island_id.isin(geo.index)].copy()
    o=aliases.drop_duplicates(['island_id','acc'])
    tree=Phylo.read(a.tree,'newick');matches=v67.enhanced_match(mapping)(tree,aliases)
    z,geo,o=v66.remote_scores(o,geo,alln[alln.island_id.isin(geo.index)])
    z=z[z.records.ge(3)&z.blocks.ge(2)].copy()
    assert len(z)==637,len(z)
    z['genus']=z.index.str.split().str[0]
    z['hydro']=z.index.map(jm).map({'Hydrochory':1.,'Zoochory':0.,'Autochory':0.,'Anemochory':0.})
    z['float']=z.index.map(fm)
    z['subfamily']=[matches[x][3] if x in matches else None for x in z.index]
    z['source_sub']=[source.get(g.casefold(),(None,()))[0] for g in z.genus]
    z['keel']=[source.get(g.casefold(),(None,(-1,)))[1][0] for g in z.genus]
    z['complete']=[min(source.get(g.casefold(),(None,(-1,)))[1])>=0 for g in z.genus]
    q=z[z.subfamily.notna()&z.keel.ge(0)].copy()
    q=q[q.source_sub.str.upper().eq(q.subfamily)]
    # Primary genus score includes one or more observed eligible species; separate >=2-species sensitivity.
    print('V71_SOURCE_ROSTER',json.dumps({'eligible_species':len(z),'tree_species':int(z.subfamily.notna().sum()),'matched_keel_species':len(q),'matched_genera':int(q.genus.nunique()),'keel_genera':int(q[q.keel.eq(1)].genus.nunique()),'nonkeel_genera':int(q[q.keel.eq(0)].genus.nunique())}),flush=True)
    # No coastal queries if the main binary comparison cannot be supported.
    # Perform base morphology before independent habitat queries and print even if query later stalls.
    def aggregate(q,cs):
        q=q.join(cs.set_index('species')[['coast25','coast50','coast100']],how='left')
        rows=[]
        for g,d in q.groupby('genus'):
            assert d.keel.nunique()==1 and d.subfamily.nunique()==1
            k=len(d);h=d.hydro.dropna();f=d['float'].dropna();c=d.coast50.dropna()
            r=dict(genus=g,species=k,score=d.score.mean(),keel=int(d.keel.iloc[0]),complete=bool(d.complete.iloc[0]),subfamily=d.subfamily.iloc[0],hydro_known=len(h),float_positive=int(f.eq(1).sum()),float_negative=int(f.eq(0).sum()),coast_known=len(c),hydro=h.mean() if len(h)>=2 and len(h)>=k*.5 else np.nan,marine=f.mean() if len(f)>=2 and len(f)>=k*.5 else np.nan)
            for th in [25,50,100]:r['coast'+str(th)]=d['coast'+str(th)].mean() if len(c)>=2 and len(c)>=k*.5 else np.nan
            rows.append(r)
        cols=['genus','species','score','keel','complete','subfamily','hydro_known','float_positive','float_negative','coast_known','hydro','marine','coast25','coast50','coast100']
        ag=pd.DataFrame(rows,columns=cols).set_index('genus').sort_index()
        if len(q):
            C=v66.covariance(tree,matches,list(q.index))
            A=np.column_stack([q.genus.eq(g).to_numpy(float)/int(q.genus.eq(g).sum()) for g in ag.index])
            C=A.T@C@A;sd=np.sqrt(np.diag(C));C=C/sd[:,None]/sd[None,:]
        else:C=np.zeros((0,0))
        return ag,C
    def analyze(ag,C):
        ans={}
        for label,subset in [('all',ag),('repeated_species',ag[ag.species.ge(2)]),('complete_profile',ag[ag.complete.astype(bool)]),('papilionoideae',ag[ag.subfamily.eq('PAPILIONOIDEAE')])]:
            ix=ag.index.get_indexer(subset.index);cc=C[np.ix_(ix,ix)]
            for model,extra in [('base',[]),('jin',['hydro']),('coast',['coast50']),('jin_coast',['hydro','coast50']),('marine_coast',['marine','coast50']),('coast25',['coast25']),('coast100',['coast100'])]:
                ans[label+'/'+model]=fit(subset,cc,extra)
        fits=[r['models']['0.5'] for r in ans.values() if r['status']=='ok']
        if fits:
            for r,v in zip(fits,multipletests([r['p'] for r in fits],method='fdr_bh')[1]):r['q_exploratory']=float(v)
        return ans
    blank=pd.DataFrame(columns=['species','status','coast25','coast50','coast100'])
    ag,C=aggregate(q,blank);base=analyze(ag,C)
    print('V71_PRECOAST',json.dumps(base,allow_nan=False),flush=True)
    if base['all/base']['status']=='ok':
        try:cs=coast.run(q.index,a.land,a.wgs,a.wcvp)
        except Exception as e:print('COAST_ERROR',repr(e)[:400],flush=True);cs=blank
    else:cs=blank
    if cs.empty:cs=blank
    cs.to_csv(a.out/'COAST_SPECIES_PROXY.csv',index=False)
    ag,C=aggregate(q,cs);ans=analyze(ag,C)
    ag.to_csv(a.out/'GENUS_AGGREGATES.csv')
    out={'source':{'workbook':SHA,'jin_audit':jlog,'float_audit':mlog},'coverage':{'eligible_species':len(z),'genera':len(ag),'species':len(q),'coast_status':cs.status.value_counts().to_dict()},'models':ans}
    (a.out/'V71.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('V71_RESULT',json.dumps(out,allow_nan=False),flush=True)
def selftest():
    d=pd.DataFrame({'score':np.arange(40)/40,'keel':np.arange(40)%2,'hydro':np.arange(40)%3==0,'float_positive':0,'float_negative':0})
    assert fit(d,np.eye(40),[])['status']=='ok'
    assert fit(d.iloc[:12],np.eye(12),[])['status']=='insufficient_support'
    assert fit(d.assign(marine=0),np.eye(40),['marine'])['status']=='marine_comparators_insufficient'
    print('V71 gate and PGLS fixtures passed',flush=True)
if __name__=='__main__':
    selftest()
    if '--self-test' not in sys.argv:main()
