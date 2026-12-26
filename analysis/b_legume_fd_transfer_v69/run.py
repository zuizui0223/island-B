import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr
from Bio import Phylo
import coast
p67=Path(__file__).resolve().parents[1]/'b_legume_taxonomy_v67'/'run.py'
spec=importlib.util.spec_from_file_location('v67',p67);v67=importlib.util.module_from_spec(spec);spec.loader.exec_module(v67)
v66=v67.v66;v65=v66.v65

def gate(d,cols):
    n=len(d);minimum=10 if len(cols)==1 else 12
    if n<minimum or n-len(cols)-1<8:return False,'sample_size'
    x=d[cols];sd=x.std(ddof=0)
    if sd.le(1e-10).any():return False,'zero_variation'
    X=v66.design(*((x-x.mean())/sd).to_numpy().T)
    if np.linalg.matrix_rank(X)<X.shape[1] or np.linalg.cond(X)>30:return False,'collinearity'
    return True,'ok'

def fit(d,cols,C):
    ok,why=gate(d,cols)
    if not ok:return dict(status=why,n=len(d))
    x=d[cols];X=v66.design(*((x-x.mean())/x.std(ddof=0)).to_numpy().T)
    out=dict(n=len(d),status='ok',models={},loo={})
    for l in [0,.5,.9]:
        a=v66.pgls(d.score,X,C,lam=l)
        b=v66.pgls(d.score,X[:,:2],C,lam=l)
        out['models'][str(l)]=dict(adjusted=float(a['b'][1]),lower=float(a['lo'][1]),upper=float(a['hi'][1]),same_sample_base=float(b['b'][1]),base_lower=float(b['lo'][1]),base_upper=float(b['hi'][1]))
    for i,g in enumerate(d.index):
        m=np.arange(len(d))!=i
        if np.linalg.matrix_rank(X[m])==X.shape[1]:
            a=v66.pgls(d.score.to_numpy()[m],X[m],C[np.ix_(m,m)],lam=.5)
            out['loo'][g]=float(a['b'][1])
    out['negative_robust']=bool(out['models']['0.5']['upper']<0 and all(x['adjusted']<0 for x in out['models'].values()) and len(out['loo'])==len(d) and all(x<0 for x in out['loo'].values()))
    return out

def main():
    p=argparse.ArgumentParser()
    for x in ['native','geography','islands','symmetry','dispersal','tree','wcvp','wgs','land','fd','evidence','output']:p.add_argument('--'+x,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    names=pyreadr.read_r(str(a.wcvp/'wcvp_names.rda'));mapping=v67.registry(names[next(iter(names))]);del names
    j,_=v67.reconcile(pd.read_csv(a.dispersal,low_memory=False),'Accepted_Name','Seed_Dispersal_Category',mapping,{'Hydrochory','Zoochory','Autochory','Anemochory'})
    jm=j.set_index('Accepted_Name').Seed_Dispersal_Category
    ev=pd.read_csv(a.evidence);ev=ev[ev.endpoint.eq('float30')]
    m,_=v67.reconcile(ev,'reported_name','flag',mapping,{0,1});fm=m.set_index('reported_name').flag
    fd=pd.read_csv(a.fd/'FD_GENUS.csv');tax=pd.read_csv(a.fd/'FD_TAXON.csv');tax['acc']=v67.norm(tax.reported_name).map(mapping);tax['accepted_genus']=tax.acc.str.split().str[0]
    # require all FD source names mapped and same accepted genus; avoid pretending within-genus source transfer after taxonomic splits.
    cr=tax.groupby('genus').agg(n=('reported_name','size'),mapped=('acc','count'),g=('accepted_genus','nunique'),accepted_genus=('accepted_genus','first'))
    cr=cr[(cr.n==cr.mapped)&cr.g.eq(1)]
    cr=cr[~cr.accepted_genus.duplicated(keep=False)]
    fd=fd.join(cr[['accepted_genus']],on='genus')
    fd['admitted']=fd.webs.ge(5)&fd.sources.ge(3)&fd.species.ge(2)&fd.accepted_genus.notna()
    fd.to_csv(a.output/'FD_GENUS_ADMISSION.csv',index=False)
    tax.to_csv(a.output/'FD_PUBLIC_TAXON_CROSSWALK.csv',index=False)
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
    # Post-run diagnostic only: count every gate before dropping anything, not outcome values.
    is_tree=z.index.isin(matches)
    diag=z.assign(tree_matched=is_tree,hydro_known=z.hydro.notna(),float_known=z['float'].notna()).groupby('genus').agg(eligible_species=('score','size'),tree_species=('tree_matched','sum'),hydro_known=('hydro_known','sum'),float_known=('float_known','sum'))
    diag.to_csv(a.output/'TROPICAL_GENUS_COVERAGE.csv')
    fda=fd[fd['mode'].eq('all')].copy()
    fda=fda.join(diag,on='accepted_genus')
    print('FD_OVERLAP_STAGES\n'+fda[['genus','accepted_genus','admitted','eligible_species','tree_species','hydro_known','float_known']].to_string(index=False),flush=True)
    fda[['genus','accepted_genus','admitted','eligible_species','tree_species','hydro_known','float_known']].to_csv(a.output/'FD_OVERLAP_STAGES.csv',index=False)
    print('TROPICAL_TARGET_COVERAGE\n'+diag.sort_values(['tree_species','eligible_species'],ascending=False).head(25).to_string(),flush=True)
    z=z[z.index.isin(matches)]
    primary=fd[fd['mode'].eq('all')&fd.admitted].set_index('accepted_genus')
    z=z[z.genus.isin(primary.index)]
    counts=z.groupby('genus').size(); z=z[z.genus.isin(counts[counts>=2].index)]
    print('GENUS_ROSTER',len(primary),'overlap',z.genus.nunique(),'species',len(z),flush=True)
    # Geography proxy queried for source-matched genera only, without seeing outcomes.
    try:
        cs=coast.run(z.index,a.land,a.wgs,a.wcvp) if len(z) else pd.DataFrame(columns=['species','status','coast25','coast50','coast100'])
    except Exception as e:
        print('COAST_SOURCE_BLOCKER',type(e).__name__,str(e)[:500],flush=True)
        cs=pd.DataFrame({'species':z.index,'status':'source_error','coast25':np.nan,'coast50':np.nan,'coast100':np.nan})
    if cs.empty:cs=pd.DataFrame(columns=['species','status','coast25','coast50','coast100'])
    cs.to_csv(a.output/'COAST_SPECIES_PROXY.csv',index=False)
    z=z.join(cs.set_index('species')[['coast25','coast50','coast100']],how='left')
    rows=[]
    for g,q in z.groupby('genus'):
        n=len(q);h=q.hydro.dropna();f=q['float'].dropna();c=q.coast50.dropna()
        d=dict(genus=g,species=n,score=q.score.mean(),hydro_known=len(h),float_known=len(f),float_positive=int(f.eq(1).sum()),float_negative=int(f.eq(0).sum()),coast_known=len(c),hydro=h.mean() if len(h)>=3 and len(h)>=n*.5 else np.nan,marine=f.mean() if len(f)>=2 else np.nan)
        for th in [25,50,100]:d['coast'+str(th)]=q['coast'+str(th)].mean() if len(c)>=2 and len(c)>=n*.5 else np.nan
        rows.append(d)
    cols=['genus','species','score','hydro_known','float_known','float_positive','float_negative','coast_known','hydro','marine','coast25','coast50','coast100']
    ag=pd.DataFrame(rows,columns=cols).set_index('genus').sort_index()
    for mode in ['all','noBombus','no4']:
        x=fd[fd['mode'].eq(mode)&fd.admitted].set_index('accepted_genus')
        ag['exposure_'+mode]=ag.index.map(x.exposure)
    ag.to_csv(a.output/'GENUS_AGGREGATES.csv')
    print('COAST_STATUS',cs.status.value_counts().to_dict(),flush=True)
    print('GENUS_AGGREGATES\n'+ag.to_string(),flush=True)
    # Average phylogenetic covariance over exactly the same eligible tree-matched species per genus.
    ns=list(z.index)
    if ns:
        C=v66.covariance(tree,matches,ns)
        A=np.column_stack([z.genus.eq(g).to_numpy(float)/int(z.genus.eq(g).sum()) for g in ag.index])
        C=A.T@C@A;sd=np.sqrt(np.diag(C));C=C/sd[:,None]/sd[None,:]
        assert np.allclose(C,C.T)
    else:C=np.zeros((0,0))
    res={}
    for mode in ['all','noBombus','no4']:
        v='exposure_'+mode
        for label,extra in [('base',[]),('coastal',['coast50']),('jin_coastal',['hydro','coast50']),('marine_coastal',['marine','coast50']),('coastal25',['coast25']),('coastal100',['coast100'])]:
            d=ag.dropna(subset=[v]+extra+['score'])
            if label=='marine_coastal' and (d.float_positive.gt(0).sum()<2 or d.float_negative.gt(0).sum()<2):
                res[mode+'/'+label]=dict(status='direct_marine_comparators_insufficient',n=len(d));continue
            ix=ag.index.get_indexer(d.index)
            res[mode+'/'+label]=fit(d,[v]+extra,C[np.ix_(ix,ix)])
    (a.output/'DECISION.json').write_text(json.dumps(res,indent=2,allow_nan=False))
    print('DECISIONS '+json.dumps(res,allow_nan=False),flush=True)
if __name__=='__main__':main()
