"""B v150: common-carrier drivers, confidential fitting plus anonymous global moments.

No coordinates, taxa, island membership, private inputs or individual rows are exported.
Only whole-panel cross-products for the two primary panels, coefficients and aggregate
held-sector scores. The CI independently refits the anonymous moment matrices.
"""
import argparse, hashlib, io, json, pathlib, sys, zipfile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v149'))
import joint_traits as j
import biotic_extension as bio
b=j.b
PINS={'status':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a','traits':'4bbb7eeae8ef2c6e7dc2109d7702e674ca226a09e39c2ed398ef7035a7b6d0a0','sealed':'c3c98038d88b77fb0a652880624da0ab4bdee13732d37aacf7c47ea38c7ec1ec','geo':'08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7','raster':'fafeadbfd06147b801482e7acae6c61afc35b835c5a6b4d956a2d79571fbb1cc','effort':'db044b73faab466b6f5f37e00471844b6cb55dc536ff378909ae214fb968e8d8'}
GROUPS={'area':['area'],'mainland_isolation':['outer_gap'],'interisland_isolation':['inner_gap','neighbor_area_250'],
        'terrain':['within_relief','within_fragment'],'environmental_heterogeneity':['within_climate'],
        'biotic_proxies':['bombus','guild_entropy_other']}
INTERACTIONS={'fragment_x_heterogeneity':('within_fragment','within_climate'),
              'fragment_x_mainland':('within_fragment','outer_gap'),
              'guild_entropy_x_heterogeneity':('guild_entropy_other','within_climate')}
AXES=['coordinate_only','pollination','color','shape','floral','compatibility','floral_pollination','pollination_nonmixed','mating']
BASE=b.PC+['abs_lat','effort','status_coverage','coordinate_coverage','log_pool','mean_log_cells','guild_coverage_other','log_native_other']
def clean(p,ys,xs):
    d=p.replace([np.inf,-np.inf],np.nan).dropna(subset=ys+xs+['group','genus','block']).copy()
    return d[d.genus.isin(d.genus.value_counts()[lambda x:x>=2].index)].copy()
def neighbors(g):
    # Other named-island land area weighted by centroid great-circle distance;
    # no land polygon or species range interpreted as migration. Truncated at 250km.
    u=b.xyz(g.island_latitude,g.island_longitude);tree=cKDTree(u)
    rad=2*np.sin(250/12742);area=g.area_km2.to_numpy(float)
    out=[]
    for i,z in enumerate(tree.query_ball_point(u,rad)):
        k=np.array([a for a in z if a!=i],int)
        d=b.km(np.linalg.norm(u[k]-u[i],axis=1))
        out.append(np.log1p(np.sum(area[k]*np.exp(-d/100))))
    return np.array(out)
def geo_extend(g,raster):
    g=g.copy();g['neighbor_area_250']=neighbors(g)
    r=pd.read_csv(raster,usecols=['island_id','frag500','frag250_4','max_native_stride','n_dem_cells','n_climate_cells'])
    return g.merge(r,on='island_id',validate='one_to_one')
def moments(d,ys,xs):
    f=d[xs+ys].astype(float);sd=f.std(ddof=0)
    if (sd<=1e-10).any():raise ValueError('constant predictor or response')
    z=(f-f.mean())/sd;w=z-z.groupby(d.genus).transform('mean')
    M=w.to_numpy().T@w.to_numpy()
    return {'predictors':xs,'responses':ys,'matrix':M.tolist()}
def solve(M,groups):
    # Refit full and reduced standardized within-genus OLS from aggregate cross-products.
    xs=M['predictors'];ys=M['responses'];s=np.array(M['matrix']);k=len(xs)
    xx=s[:k,:k];xy=s[:k,k:];yy=np.diag(s[k:,k:])
    if np.linalg.matrix_rank(xx)!=k or np.min(yy)<=0:raise ValueError('rank/variance failure')
    def res(idx):
        beta=np.linalg.solve(xx[np.ix_(idx,idx)],xy[idx])
        ss=yy-np.sum(beta*xy[idx],axis=0)
        return beta,ss
    full,ss=res(list(range(k)));r2=1-ss/yy
    drop={}
    for name,cols in groups.items():
        keep=[i for i,x in enumerate(xs) if x not in cols]
        _,err=res(keep)
        gain=(err-ss)/yy
        assert np.all(gain>=-1e-9),name
        drop[name]={y:float(v) for y,v in zip(ys,gain)}
    return {'full_r2':dict(zip(ys,r2.tolist())),
            'slopes':{y:dict(zip(xs,full[:,i].tolist())) for i,y in enumerate(ys)},
            'unique_delta_r2':drop}
def cv(d,ys,xs,groups,spatial_blocks=False):
    # Leave each of the six fixed longitude sectors out. No centering or genus
    # intercepts estimated from holdout outcomes; only genera represented >=2
    # times in training. Full and drop-block predictions use identical test rows.
    if spatial_blocks:
        # Outcome-blind balancing by row counts across whole 10-degree blocks.
        # Blocks, not individual records, are exclusively assigned to five folds.
        assign={};load=[0]*5
        count=d.block.value_counts()
        for key in sorted(count.index,key=lambda k:(-count[k],str(k))):
            i=int(np.argmin(load));assign[key]=i;load[i]+=int(count[key])
        sector=d.block.map(assign);nfold=5
    else:
        sector=np.floor(((d.island_longitude+180)%360)/60).astype(int);nfold=6
    scores=[];held=0;held_islands=0
    for i in range(nfold):
        tr=d.loc[sector.ne(i)].copy();te=d.loc[sector.eq(i)].copy()
        counts=tr.genus.value_counts();repeat=counts[counts.ge(2)].index
        tr=tr[tr.genus.isin(repeat)];te=te[te.genus.isin(repeat)]
        if len(tr)<200 or tr.genus.nunique()<20 or len(te)<30 or te.island_id.nunique()<5:continue
        cols=xs+ys;s=tr[cols].std(ddof=0)
        if (s<=1e-10).any():continue
        a=(tr[cols]-tr[cols].mean())/s;z=(te[cols]-tr[cols].mean())/s
        mg=a.groupby(tr.genus).mean()
        aw=a-mg.reindex(tr.genus).set_axis(a.index)
        zw=z-mg.reindex(te.genus).set_axis(z.index)
        X=aw[xs].to_numpy();Y=aw[ys].to_numpy();Xt=zw[xs].to_numpy();Yt=zw[ys].to_numpy()
        if np.linalg.matrix_rank(X)<len(xs):continue
        # island-equal mean of squared errors (all responses same rows).
        def loss(keys):
            idx=[xs.index(k) for k in keys]
            est=np.linalg.lstsq(X[:,idx],Y,rcond=None)[0]
            e=(Yt-Xt[:,idx]@est)**2
            return pd.DataFrame(e,index=te.index,columns=ys).groupby(te.island_id).mean().mean().to_numpy()
        full=loss(xs)
        gains={name:loss([x for x in xs if x not in f])-full for name,f in groups.items()}
        scores.append((full,gains));held+=len(te);held_islands+=te.island_id.nunique()
    if not scores:return {'status':'no_supported_fold','valid_sectors':0,'held_rows':0,'planned_folds':nfold}
    G={name:np.stack([t[1][name] for t in scores]) for name in groups}
    return {'status':'complete' if len(scores)==nfold else 'partial','valid_sectors':len(scores),'planned_folds':nfold,'held_rows':held,'held_islands':held_islands,
            'full_mse':dict(zip(ys,np.mean([t[0] for t in scores],axis=0).tolist())),
            'unique_mse_gain':{name:{y:{'mean':float(v[:,i].mean()),'min':float(v[:,i].min()),'max':float(v[:,i].max()),'positive_sectors':int((v[:,i]>0).sum())} for i,y in enumerate(ys)} for name,v in G.items()},
            'paired_gain_difference':{name:{y+' minus '+z:{'mean':float((v[:,i]-v[:,k]).mean()),'positive_sectors':int(((v[:,i]-v[:,k])>0).sum())} for i,y in enumerate(ys) for k,z in enumerate(ys) if i<k} for name,v in G.items()}}
def fit_panel(d,ys,xs,groups,store_moment=False,with_cv=True,with_interactions=False):
    q=clean(d,ys,xs);b.FOCAL=[x for f in groups.values() for x in f]
    fit=b.fit(q,ys,xs);fit['matched_species_rows']=int(q.n_species.sum());fit['matched_endemic_rows']=int(q.endemic_n_matched.sum())
    if fit['status']!='fit':return {'fit':fit}
    MM=moments(q,ys,xs);score=solve(MM,groups)
    for a in fit['models']:
        if a['type']=='slope':assert abs(a['beta']-score['slopes'][a['response']][a['predictor']])<1e-8
    fit['models']=[a for a in fit['models'] if a['predictor'] in b.FOCAL]
    out={'fit':fit,'driver_blocks':score}
    # Only whole global primary panels have cross-products. No slices or row-level quantities.
    if store_moment:out['anonymous_moments']=MM
    if with_cv:
        out['held_sector']=cv(q,ys,xs,groups)
        out['held_spatial_blocks']=cv(q,ys,xs,groups,spatial_blocks=True)
    if with_interactions:
        z=q.copy()
        for name,(a,c) in INTERACTIONS.items():
            z[name]=((z[a]-z[a].mean())/z[a].std(ddof=0))*((z[c]-z[c].mean())/z[c].std(ddof=0))
        b.FOCAL=list(INTERACTIONS)
        v=b.fit(z,ys,xs+list(INTERACTIONS))
        v['models']=[a for a in v.get('models',[]) if a['predictor'] in INTERACTIONS]
        out['interactions']=v
    return out
def main(a):
    for k,v in PINS.items():
        assert hashlib.sha256(pathlib.Path(getattr(a,k)).read_bytes()).hexdigest()==v,k
    s,known,c,T,g,data=j.load(a);g=geo_extend(g,a.raster)
    result={'source_pins':PINS,'source_run':52517767112,'source_migration_commit':'c84fdc00d7970835c8f19938ae86b59d5a4c5b7d','groups':GROUPS,'interactions':INTERACTIONS,'panels':[],
        'scope':'Matched documented native status, centroid and trait species, genus-island. Count not colonization/speciation rate. Animal climate suitability and nonfocal plant guild entropy are proxies, not observed interactions. Region holdout, train-only genus intercepts/scaling. Absolute and availability-adjusted climate are separate estimands.'}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        metas=json.loads(z.read('receipt.json'))['panels']
        for meta in [p for p in metas if p['name']=='climate']:
            cent=pd.read_csv(z.open(meta['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
            for mode,k,ns in ([('reported',3,3),('strict',3,3),('reported',5,3),('reported',3,2)] if meta['unc']==500 else [('reported',3,3)]):
                base=cent[cent.n_cells.ge(k)].merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one')
                for axis in AXES:
                    if mode=='strict' and axis not in ['pollination','color','shape','compatibility']:continue
                    if (k==5 or ns==2 or meta['unc']==1000) and axis not in ['coordinate_only','pollination','color']:continue
                    fields=() if axis=='coordinate_only' else j.AXES['pollination'] if axis=='pollination_nonmixed' else j.AXES[axis]
                    d=base if axis!='pollination_nonmixed' else base[base.pollination_guild.map(lambda x:x!=('mixed',))]
                    q,support=j.build(d,meta['env'],c,fields,ns)
                    if q.empty:continue
                    if axis=='pollination_nonmixed':
                        n=base.groupby(['island_id','genus']).size().rename('n_original')
                        q=q.merge(n,on=['island_id','genus'],validate='one_to_one')
                        q['n_coord']=q.n_original;q['coordinate_coverage']=q.n_coord/q.known_n;q['trait_coverage']=q.n_species/q.n_coord
                    q=q.merge(g,on='island_id',validate='many_to_one')
                    q=bio.background(s,T[mode],q,threshold=10)
                    xs=[x for vs in GROUPS.values() for x in vs]+BASE+(['trait_coverage'] if fields else [])
                    ys=['endemic','raw','excess']+(['functional'] if fields else [])
                    primary=(meta['unc']==500 and mode=='reported' and k==3 and ns==3)
                    p={'axis':axis,'mode':mode,'uncertainty_m':meta['unc'],'min_cells':k,'min_congeners':ns,'primary':primary,'pre_biotic_support':support}
                    p['global']=fit_panel(q,ys,xs,GROUPS,store_moment=primary and axis in ['coordinate_only','pollination'],with_cv=True,with_interactions=primary and axis in ['coordinate_only','pollination'])
                    if primary and axis in ['coordinate_only','pollination','color']:
                        p['remote']=fit_panel(q[q.distance_to_continent_km.ge(300)],ys,xs,GROUPS,with_cv=False)
                        p['endemic_fraction']=fit_panel(q,['endemic_fraction']+ys[1:],xs+['log_n_species'],GROUPS,with_cv=False)
                        # alternate fragmentation definition on common complete support;
                        # all predictors and outcomes otherwise unchanged.
                        r=q.dropna(subset=['frag500','frag250_4'])
                        p['fragment_common_support']=fit_panel(r,ys,xs,GROUPS,with_cv=False)
                        for name in ['frag500','frag250_4']:
                            t=r.copy();t['within_fragment']=t[name]
                            p[name]=fit_panel(t,ys,xs,GROUPS,with_cv=False)
                        p['native_grid']=fit_panel(q[q.max_native_stride.eq(1)&q.n_dem_cells.ge(20)&q.n_climate_cells.ge(20)],ys,xs,GROUPS,with_cv=False)
                    result['panels'].append(p)
                    print('V150',meta['unc'],mode,k,ns,axis,p['global']['fit']['n'],p['global']['fit']['status'],flush=True)
                    pathlib.Path(a.output).write_text(json.dumps(result,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x,separators=(',',':')))
    # Separate planned families across global primary endpoints: all distinct response
    # contrasts and the three planned interactions (not selecting by observed p).
    for key,where,planned in [('main_contrasts','fit',459),('interaction_contrasts','interactions',27)]:
        allrows=[]
        for p in result['panels']:
            if not p['primary']:continue
            allrows+= [m for m in p['global'].get(where,{}).get('models',[]) if m['type']=='paired_difference']
        order=sorted(allrows,key=lambda m:m.get('p',1));prev=0
        for i,m in enumerate(order):
            prev=max(prev,min(1,(planned-i)*m.get('p',1)));m['p_holm_primary_family']=prev
        result[key+'_tested']=len(order);result[key+'_tests']=planned
    pathlib.Path(a.output).write_text(json.dumps(result,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x,separators=(',',':')))
def selftest():
    rng=np.random.default_rng(150);n=720
    d=pd.DataFrame({'genus':np.tile(np.arange(30),24),'group':np.repeat(np.arange(60),12),'block':np.repeat(np.arange(24),30)})
    d['island_id']=d.group;d['island_longitude']=np.repeat(np.arange(-175,180,6)[:60],12)
    d['x']=rng.normal(size=n);d['z']=rng.normal(size=n);d['y']=2*d.x+rng.normal(size=n);d['w']=d.z+rng.normal(size=n)
    m=moments(d,['y','w'],['x','z']);r=solve(m,{'one':['x'],'two':['z']})
    assert r['unique_delta_r2']['one']['y']>.6 and r['unique_delta_r2']['one']['w']<.02
    c=cv(d,['y','w'],['x','z'],{'one':['x'],'two':['z']});assert c['valid_sectors']==6 and c['unique_mse_gain']['one']['y']['positive_sectors']==6
    g=pd.DataFrame({'island_latitude':[0,0,0],'island_longitude':[0,1,170],'area_km2':[10,20,30]})
    assert neighbors(g)[0]>0 and neighbors(g)[2]==0
    assert cv(d,['y','w'],['x','z'],{'one':['x'],'two':['z']},spatial_blocks=True)['valid_sectors']==5
    print('PASS aggregate OLS, block omission, training-only regional holdout, spherical neighbor access')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','effort','key','sealed','output']:p.add_argument('--'+k)
    a=p.parse_args()
    if a.selftest:selftest()
    else:main(a)
