"""Matched-support sampling and island-balance sensitivity to v153.
Only whole-panel aggregate matrices, diagnostics, slopes and intervals leave private workspace.
"""
import argparse,functools,hashlib,io,itertools,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from scipy.stats import hypergeom,t,spearmanr
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v153'))
import integrate as u
v=u.v;j=u.j
KEY='documented_guild_diversity'
METHODS=['edge_entropy','rarefied20_entropy','plant_balanced_entropy','simpson_unbiased']
GROUPS={**v.GROUPS,'observed_interaction_union':[KEY]}
@functools.lru_cache(maxsize=65536)
def rare(n,cs,r=20):
    if n<r:return np.nan
    z=np.arange(1,r+1);terms=-(z/r)*np.log(z/r)
    return float(sum(np.sum(hypergeom.pmf(z,n,c,r)*terms) for c in cs))
def diversity(y):
    c=y.guild.value_counts().to_numpy();n=int(c.sum());p=c/n
    per=y.groupby(['plant_key','guild']).size();per=(per/per.groupby(level=0).transform('sum')).groupby(level=1).sum().to_numpy()/y.plant_key.nunique()
    return [-float(np.sum(p*np.log(p))),rare(n,tuple(sorted(map(int,c)))), -float(np.sum(per*np.log(per))),1-float(np.sum(c*(c-1)))/(n*(n-1))]
def context(edges,q):
    rows=[]
    for island,d in edges.groupby('island_id',sort=False):
        for gen in q.loc[q.island_id.eq(island),'genus'].unique():
            z=d[d.plant_genus.ne(gen)];y=z[z.guild.isin(u.GUILDS)]
            if len(y)<10 or len(y)/len(z)<.5 or y.plant_genus.nunique()<2 or y.visitor_key.nunique()<5:continue
            rows.append((island,gen,*diversity(y),np.log1p(len(z)),np.log1p(z.plant_key.nunique()),len(y)/len(z),len(y)))
    return pd.DataFrame(rows,columns=['island_id','genus']+METHODS+u.EFF+['classified_edges'])
def prepare(d,ys,xs,weighted):
    d=v.clean(d,ys,xs);n=len(d);ng=d.genus.nunique();nb=d.block.nunique();ni=d.island_id.nunique()
    r=dict(n=n,genera=int(ng),blocks=int(nb),islands=int(ni),endemic_species_rows=int(d.endemic_n_matched.sum()))
    if n<200 or ng<20 or nb<15 or ni<30 or n<=ng+len(xs):return r,None
    w=(1/d.groupby('island_id').island_id.transform('size')).to_numpy() if weighted else np.ones(n)
    w=w*(n/w.sum());f=d[xs+ys].to_numpy(float);mean=np.average(f,axis=0,weights=w)
    sd=np.sqrt(np.average((f-mean)**2,axis=0,weights=w))
    if (sd<=1e-10).any():return {**r,'issue':'constant'},None
    z=(f-mean)/sd;gg=pd.factorize(d.genus)[0];bb=pd.factorize(d.block)[0]
    sums=np.zeros((ng,z.shape[1]));np.add.at(sums,gg,z*w[:,None]);ws=np.bincount(gg,weights=w)
    a=(z-sums[gg]/ws[gg,None])*np.sqrt(w)[:,None]
    X,Y=a[:,:len(xs)],a[:,len(xs):]
    if np.linalg.matrix_rank(X)<len(xs):return {**r,'issue':'rank'},None
    return r,(X,Y,gg,bb,w,d)
def fit(d,ys,xs,weighted,groups=GROUPS,moment=False,interval=True):
    r,x=prepare(d,ys,xs,weighted)
    if x is None:return {**r,'status':'insufficient support or estimability'}
    X,Y,gg,bb,w,d=x; n,ng,nb=r['n'],r['genera'],r['blocks'];k=len(xs)
    Z=np.column_stack([X,Y]);m={'predictors':xs,'responses':ys,'matrix':(Z.T@Z).tolist()}
    result={**r,'status':'fit','driver_blocks':v.solve(m,groups)}
    result['island_weighting']='inverse rows per island' if weighted else 'equal row'
    if moment:result['anonymous_moments']=m
    if not interval:return result
    coef=np.linalg.lstsq(X,Y,rcond=None)[0];bread=np.linalg.inv(X.T@X);models=[]
    def one(y,b,label,kind):
        e=y-X@b;score=X*e[:,None]
        def meat(labels):
            ix=pd.factorize(labels)[0];G=ix.max()+1;s=np.zeros((G,k));np.add.at(s,ix,score)
            return G/(G-1)*(n-1)/(n-k-ng)*(s.T@s)
        cov=bread@(meat(gg)+meat(bb)-meat(gg*(nb+1)+bb))@bread
        for i,p in enumerate(xs):
            if p not in {x for a in groups.values() for x in a}:continue
            q={'predictor':p,'response':label,'type':kind,'beta':float(b[i])}
            if cov[i,i]>0:
                se=np.sqrt(cov[i,i]);df=min(ng,nb)-1;crit=t.ppf(.975,df);q.update(se=float(se),lo=float(b[i]-crit*se),hi=float(b[i]+crit*se),p=float(2*t.sf(abs(b[i]/se),df)))
            models.append(q)
    for i,y in enumerate(ys):one(Y[:,i],coef[:,i],y,'slope')
    for i,k0 in itertools.combinations(range(len(ys)),2):one(Y[:,i]-Y[:,k0],coef[:,i]-coef[:,k0],ys[i]+' minus '+ys[k0],'paired_difference')
    for kind in ('slope','paired_difference'):
        arr=sorted([m for m in models if m['type']==kind],key=lambda q:q.get('p',1));h=0
        for i,q in enumerate(arr):h=max(h,min(1,(len(arr)-i)*q.get('p',1)));q['p_holm_within_panel']=h
    result['models']=models;return result
def contrasts(r,ys):
    s=r['driver_blocks']['slopes']
    ans={'outer_gap_count_minus_raw':s['endemic']['outer_gap']-s['raw']['outer_gap'],
         'climate_heterogeneity_raw_minus_excess':s['raw']['within_climate']-s['excess']['within_climate'],
         'relief_excess_minus_count':s['excess']['within_relief']-s['endemic']['within_relief'],
         'fragment_excess_minus_count':s['excess']['within_fragment']-s['endemic']['within_fragment']}
    if 'functional' in ys:
        ans['outer_gap_count_minus_functional']=s['endemic']['outer_gap']-s['functional']['outer_gap']
        ans['climate_heterogeneity_raw_minus_functional']=s['raw']['within_climate']-s['functional']['within_climate']
    for y in ys:
        if KEY in s[y]:ans['documented_interaction_'+y]=s[y][KEY]
    return ans
def deletions(d,ys,xs,weighted,full,drop):
    if full['status']!='fit':return None
    base=contrasts(full,ys);allv=[]
    for k in d[drop].unique():
        x=fit(d[d[drop].ne(k)],ys,xs,weighted,groups=GROUPS if KEY in xs else v.GROUPS,interval=False)
        if x['status']=='fit':allv.append(contrasts(x,ys))
    return {'planned_deletions':int(d[drop].nunique()),'supported_deletions':len(allv),'contrasts':{k:{'full':float(b),'min':float(min(z[k] for z in allv)),'max':float(max(z[k] for z in allv)),'same_sign':int(sum(np.sign(z[k])==np.sign(b) for z in allv))} for k,b in base.items()} if allv else {}}
def main(a):
    for k,h in v.PINS.items():assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==h,k
    source,receipts=u.load_sources(a);edges=u.union(list(source.values()));gset,omission=u.subsets(source['globi'])
    omitted=u.union([gset['omit_largest_provider_and_its_studies'],source['eu'],source['wol']])
    s,known,c,T,g,data=j.load(a);g=v.geo_extend(g,a.raster)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        m=next(x for x in json.loads(z.read('receipt.json'))['panels'] if x['name']=='climate' and x['unc']==500)
        cent=pd.read_csv(z.open(m['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    cent=cent[cent.n_cells.ge(3)].copy();cent['island_id']=cent.island_id.astype(str);c['island_id']=c.island_id.astype(str)
    out={'source_pins':v.PINS,'source_receipts':receipts,'provider_omission':omission,'edge_union':u.coverage(edges),'scope':'Common species carrier and same complete genus-island rows; documentary positive edges, not individual visitation counts. Fixed 20-edge expected rarefied Shannon entropy uses exact hypergeometric marginal expectation. Plant-balanced entropy gives equal weight to each nonfocal plant. Equal-island WLS gives each island equal total row weight before weighted genus demeaning and scaling. Deletion estimates reweight and re-scale, no claim of independent validation. No unobserved links imputed. Provider-omission comparisons both restricted to exact same rows and original gates.','panels':[]}
    for mode,axis,ncon in [('reported','coordinate_only',3),('reported','coordinate_only',2),('reported','pollination',3),('strict','pollination',3)]:
        fields=() if axis=='coordinate_only' else j.AXES[axis]
        base=cent.merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        q,_=j.build(base,m['env'],c,fields,ncon);q=q.merge(g,on='island_id',validate='many_to_one');q=v.bio.background(s,T[mode],q,threshold=10)
        ys=['endemic','raw','excess']+(['functional'] if fields else [])
        xs=[x for z in v.GROUPS.values() for x in z]+v.BASE+(['trait_coverage'] if fields else [])+u.EFF+[KEY]
        a0=q.merge(context(edges,q),on=['island_id','genus'],validate='one_to_one')
        panel={'trait_mode':mode,'axis':axis,'min_congeners':ncon,'models':[]}
        for support,methods in [('original_10',['edge_entropy']),('common_20',METHODS)]:
            d=a0.dropna(subset=methods).copy();d[KEY]=d.edge_entropy;d=v.clean(d,ys,xs)
            panel[support+'_coverage']={'rows':len(d),'islands':int(d.island_id.nunique()),'max_island_row_share':float(d.island_id.value_counts(normalize=True).max()) if len(d) else None,'median_classified_edges':float(d.classified_edges.median()) if len(d) else None}
            if support=='common_20' and len(d):
                panel['same_support_metric_correlations']={x:float(spearmanr(d.edge_entropy,d[x]).statistic) for x in METHODS}
            for method in methods:
                dd=d.copy();dd[KEY]=dd[method]
                for weight in (False,True):
                    r=fit(dd,ys,xs,weight,moment=(mode=='reported' and ncon==3))
                    rec={'support':support,'metric':method,'weighted':weight,'result':r}
                    if weight and (support=='original_10' or (support=='common_20' and method=='rarefied20_entropy')) and r['status']=='fit':
                        rec['leave_one_island']=deletions(dd,ys,xs,weight,r,'island_id')
                        rec['leave_one_block']=deletions(dd,ys,xs,weight,r,'block')
                    panel['models'].append(rec)
                    print('V154',mode,axis,ncon,support,method,weight,r['status'],r['n'],r['islands'],flush=True)
        # Complete common support with both contextual measurements; compare with
        # separate ascertainment-specific effort controls in each model.
        d=a0.merge(context(omitted,q),on=['island_id','genus'],suffixes=('','_omit'),validate='one_to_one')
        d[KEY]=d.edge_entropy;d=v.clean(d,ys,xs+[x+'_omit' for x in u.EFF]+['edge_entropy_omit'])
        panel['provider_common_support']={'rows':len(d),'islands':int(d.island_id.nunique()),'all_sources':fit(d,ys,xs,False)}
        z=d.copy();z[KEY]=z.edge_entropy_omit
        for x in u.EFF:z[x]=z[x+'_omit']
        panel['provider_common_support']['omitted']=fit(z,ys,xs,False)
        out['panels'].append(panel)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else x))
def selftest():
    assert abs(rare(20,(10,10))-np.log(2))<1e-12
    assert abs(rare(100,(100,)))<1e-12
    d=pd.DataFrame({'plant_key':['a']*18+['b']*2,'guild':['bombus']*18+['diptera']*2})
    H,R,P,S=diversity(d);assert abs(P-np.log(2))<1e-12 and abs(H-R)<1e-12 and P>H and S>0
    rng=np.random.default_rng(154);N=720
    x=pd.DataFrame({'genus':np.tile(np.arange(30),24),'group':np.repeat(np.arange(60),12),'block':np.repeat(np.arange(24),30),'endemic_n_matched':1})
    x['island_id']=x.group;x['a']=rng.normal(size=N);x['b']=rng.normal(size=N);x['y']=x.a+rng.normal(size=N);x['z']=x.b+rng.normal(size=N)
    f=fit(x,['y','z'],['a','b'],False,{'a':['a'],'b':['b']},True);g=fit(x,['y','z'],['a','b'],True,{'a':['a'],'b':['b']},True)
    assert np.allclose(f['anonymous_moments']['matrix'],g['anonymous_moments']['matrix'])
    print('PASS exact rarefaction, plant balancing and weighted/equal-row equivalence with balanced islands')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ('status','traits','geo','raster','effort','key','sealed','output','eu','eu-receipt','wol','wol-receipt','globi','globi-receipt'):p.add_argument('--'+k)
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
