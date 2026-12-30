"""Predeclared within-island/genus endemic-associated pair contrast.
EN (endemic/nonendemic native) vs NN; EE vs NN sensitivity. Pair corrections
use the observed island environmental cell pool, not full habitat availability.
No assumption that a genus represents one colonization or that endemicity is
speciation. Pair distances do not constitute independent observations.
"""
import argparse,hashlib,io,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from scipy.stats import t
from scipy.spatial.distance import pdist,squareform
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v158'))
import trait_ontology as o
from trait_ontology import f,j,v,KEYS,load_centroids,model
OUTCOMES=['delta_raw','delta_excess']
def pair_values(d,env,field=None):
    e=d.is_endemic.to_numpy(bool);n=e.sum();m=len(e)-n
    if n<1 or m<2:return None
    i,k=np.triu_indices(len(d),1)
    en=e[i]^e[k];nn=(~e[i])&(~e[k]);ee=e[i]&e[k]
    raw=pdist(d[env].to_numpy(float),metric='sqeuclidean')
    V=float(d.V.iloc[0]);M=float(d.M.iloc[0]);assert d.V.nunique()==d.M.nunique()==1 and V>0
    iv=1/d.n_cells.to_numpy(float)
    excess=raw/(2*V)-.5*(iv[i]+iv[k])+1/M
    a=[raw,excess]
    if field:a.append(np.array([j.jd(d[field].iloc[x],d[field].iloc[y]) for x,y in zip(i,k)]))
    vals=np.column_stack(a)
    z={'n_en_pairs':int(en.sum()),'n_nn_pairs':int(nn.sum()),'n_ee_pairs':int(ee.sum())}
    for label,mask in [('en',en),('nn',nn),('ee',ee)]:
        if mask.any():
            for name,val in zip(['raw','excess']+(['functional'] if field else []),vals[mask].mean(axis=0)):z[label+'_'+name]=float(val)
    for name in ['raw','excess']+(['functional'] if field else []):
        z['delta_'+name]=z['en_'+name]-z['nn_'+name]
        if ee.any():z['ee_delta_'+name]=z['ee_'+name]-z['nn_'+name]
    return z
def mean_test(q,y):
    # Equal total island weight. Two-way cluster on genus and 10-degree block,
    # intersection correction. No pair treated as an independent replicate.
    d=q.dropna(subset=[y]).copy();n=len(d);ng=d.genus.nunique();nb=d.block.nunique()
    if not n:return {'rows':0,'islands':0,'genera':0,'blocks':0,'mean':None}
    w=1/d.groupby('island_id').island_id.transform('size');w=w/w.sum()
    a=d[y];mu=float(np.dot(w,a));score=w*(a-mu)
    r={'rows':n,'islands':int(d.island_id.nunique()),'genera':int(ng),'blocks':int(nb),'mean':mu}
    if min(ng,nb)<15 or n<30:return r
    def meat(k):
        g=score.groupby(k).sum();N=len(g)
        return float(N/(N-1)*np.square(g).sum())
    ve=meat(d.genus)+meat(d.block)-meat([d.genus,d.block])
    if ve>0:
        se=np.sqrt(ve);df=min(ng,nb)-1;c=t.ppf(.975,df)
        r.update(se=float(se),lo=float(mu-c*se),hi=float(mu+c*se),p=float(2*t.sf(abs(mu/se),df)))
    return r
def holm(a):
    b=sorted(a,key=lambda z:z.get('p',1));h=0
    for i,z in enumerate(b):
        h=max(h,min(1,(len(b)-i)*z.get('p',1)));z['holm_planned']=float(h)
def run(a):
    s,known,c,T,g=f.load_public_own(a);panels,rr,meta=load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=j.build(cent,m['env'],c,(),3);q=f.attach(q,g,s,T['reported'])
    xs=[k for z in v.GROUPS.values() for k in z]+v.BASE
    q=v.clean(q,['endemic','raw','excess'],xs)
    assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    roster=cent.merge(q[KEYS],on=KEYS,validate='many_to_one')
    ctx=q[KEYS+['block','group']+[x for x in xs if x not in ['mean_log_cells','coordinate_coverage','status_coverage','log_pool']]].copy()
    N,_=o.source_traits(a.traits)
    P,r=o.globi_portfolios(a,known,'any_flower')
    P=P[P.observed_partner_n.ge(2)&P.observed_study_n.ge(2)].copy()
    E={'coordinate_only':(None,None),'legacy_guild':(T['reported'],'pollination_guild'),'legacy_color':(T['reported'],'flower_color'),'source_sex_system':(N,'sex_system'),'source_pollen_vector':(N,'pollen_vector_mode'),'source_guild':(N,'pollination_functional_guild'),'positive_partner_portfolio_min2':(P,'guild_portfolio')}
    out={'scope':'EN minus NN pair mean distances within identical genus and island, EE minus NN secondary. Each genus-island row has >=1 endemic and >=2 other-native species, 500m and >=3 distinct observed cells. Equal island-weight mean and two-way genus/spatial block covariance; >=15 genera and blocks for mean intervals. No pair-level p tests. Raw climate and sampling-corrected climate on observed island cells; this is not full raster availability. Functional distances are trait or globally documented partner-guild sets, not realized island-local use. Drivers use prior minimum 200 rows, 20 genera, 15 blocks, 30 islands, not relaxed. Observational distinctiveness not in-situ speciation or adaptive process.','reference':{'rows':1858,'species_island_rows':10132,'endemic_rows':622},'source':r,'panels':[]}
    for axis,(T0,field) in E.items():
        base=roster if field is None else roster.merge(T0[[field]],left_on='species',right_index=True,how='left',validate='many_to_one')
        a0=base if field is None else base.dropna(subset=[field])
        records=[]
        for (i,g0),d in a0.groupby(KEYS,sort=False):
            p=pair_values(d,m['env'],field)
            if p is not None:records.append(dict(island_id=i,genus=g0,**p))
        if not records:
            out['panels'].append({'axis':axis,'support':{'rows':0},'means':{},'drivers':None});continue
        p=pd.DataFrame(records)
        z,_=j.build(base,m['env'],c,() if field is None else (field,),3)
        z=z.merge(p,on=KEYS,validate='one_to_one').merge(ctx,on=KEYS,validate='one_to_one')
        ys=OUTCOMES+(['delta_functional'] if field else [])
        xx=xs+(['trait_coverage'] if field else [])
        means={y:mean_test(z,y) for y in ys}
        ee={y:mean_test(z,'ee_'+y) if 'ee_'+y in z else {'rows':0,'mean':None} for y in ys}
        support={'rows':len(z),'islands':int(z.island_id.nunique()),'genera':int(z.genus.nunique()),'blocks':int(z.block.nunique()),'species_island_rows':int(z.n_species.sum()),'endemic_species_island_rows':int(z.endemic_n_matched.sum()),'en_pairs':int(z.n_en_pairs.sum()),'nn_pairs':int(z.n_nn_pairs.sum()),'ee_pairs':int(z.n_ee_pairs.sum())}
        drivers=model(z,ys,xx,v.GROUPS,True)
        out['panels'].append({'axis':axis,'support':support,'means':means,'ee_sensitivity':ee,'drivers':drivers})
        print(axis,support,means,drivers['result']['status'],flush=True)
    # one planned family across all primary EN mean tests (coordinate 2 + six trait axes * 3)
    fam=[]
    for z in out['panels']:
        for y in OUTCOMES+([] if z['axis']=='coordinate_only' else ['delta_functional']):fam.append(z['means'].get(y,{}))
    assert len(fam)==20;holm(fam)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
def selftest():
    d=pd.DataFrame({'is_endemic':[1,0,0],'clim':[4.,0.,2.],'n_cells':[3,3,3],'V':[2.]*3,'M':[9]*3,'trait':[('a',),('b',),('b',)]})
    r=pair_values(d,['clim'],'trait');assert r['n_en_pairs']==2 and r['n_nn_pairs']==1 and r['delta_raw']==6 and np.isclose(r['delta_excess'],1.5) and r['delta_functional']==1
    assert pair_values(d.iloc[:2],['clim']) is None
    assert pair_values(d.assign(is_endemic=0),['clim']) is None
    print('PASS pair geometry, matched distance correction and status gates')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','effort','key','sealed-zip','recovery-zip','flower-archive','output']:p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:run(a)
