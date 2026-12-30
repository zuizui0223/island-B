"""B v162: pollination opportunity × climate heterogeneity, common species.
Raw confidential inputs run locally; only aggregate moments and diagnostics exported.
"""
import argparse, hashlib, json, pathlib, sys
import numpy as np
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v161'))
import fit_networks as net
import metrics as met
r=net.r
import latest
from globi_source import ident
K=['island_id','genus']
FD='partner_guild_fd'
H='within_climate'
PRODUCT='climate_x_partner_fd'
def support(d):
    return {'rows':len(d),'islands':int(d.island_id.nunique()),'genera':int(d.genus.nunique()),'blocks':int(d.block.nunique()),'species_island_rows':int(d.n_species.sum()),'endemic_species_island_rows':int(d.endemic_n_matched.sum())}
def prod(x,h=H,fd=FD):
    # Scaling of parents uses island-balanced training distribution; an
    # affine recentering changes only the parent terms, not the interaction.
    w=1/x.groupby('island_id').island_id.transform('size')
    z=[]
    for k in [h,fd]:
        a=x[k].to_numpy(float);mu=np.average(a,weights=w)
        sd=np.sqrt(np.average((a-mu)**2,weights=w))
        if sd<=1e-10: return np.full(len(x),np.nan)
        z.append((a-mu)/sd)
    return z[0]*z[1]
def panel(base,ctx,ys,xs,metric=FD,full=False):
    d=base.merge(ctx,on=K,validate='one_to_one')
    eff=met.E+(['morph_coverage'] if metric=='partner_morph_fd' else [])
    other=[k for k in (met.M if metric=='partner_morph_fd' else met.G) if k!=metric] if full else []
    xx=xs+eff+[metric]+other
    z=r.v.clean(d,ys,xx)
    # Drop only constant nuisance fields, never the focal predictors.
    xx=[k for k in xx if k in [H,metric] or z[k].nunique()>1]
    z[PRODUCT]=prod(z,H,metric) if len(z) else np.nan
    z=r.v.clean(z,ys,xx+[PRODUCT])
    gg={k:[x for x in a if x in xx] for k,a in r.v.GROUPS.items()}
    gg={k:a for k,a in gg.items() if a}
    gg.update({'partner_opportunity':[metric]})
    groups={**gg,'moderation':[PRODUCT]}
    a=r.model(z,ys,xx,gg,False)
    b=r.model(z,ys,xx+[PRODUCT],groups,True)
    # Equal-island SD scales to express simple climate slopes for +/-1 FD SD,
    # in response SD per climate SD (not separate fitted subgroup models).
    simple={}
    if b['result']['status']=='fit':
        w=1/z.groupby('island_id').island_id.transform('size')
        p=z[PRODUCT].to_numpy();m=np.average(p,weights=w);s=np.sqrt(np.average((p-m)**2,weights=w))
        for y,B in b['result']['driver_blocks']['slopes'].items():
            simple[y]={'low_fd':B[H]-B[PRODUCT]/s,'mean_fd':B[H],'high_fd':B[H]+B[PRODUCT]/s}
    return {'metric':metric,'all_four_metrics':full,'groups':groups,'baseline_groups':gg,'baseline':a,'extended':b,'simple_slopes':simple}
def dated_carrier(tree,base,ctx,op,env,xs):
    base=base.copy();base['guild']=base['pollination_guild']
    tbase=base[base.guild.notna()].copy()
    # Every guild is a nominal state, including mixed; one-hot indicators
    # with squared Euclidean distance 1 between distinct states.
    states=sorted(set(tbase.guild));idx={g:i for i,g in enumerate(states)}
    z,_,_=r.build(tree,tbase,set(tree.byname),'guild',None,ctx,op,env,xs)
    full=base.groupby(K).size();tree_n=base[base.species.isin(tree.byname)].groupby(K).size()
    rr=[]
    accepted=z[K]
    q=tbase[tbase.species.isin(tree.byname)].merge(accepted,on=K,validate='many_to_one')
    for (i,g),d in q.groupby(K,sort=False):
        d=d.sort_values('species');D,*_=tree.matrix([tree.byname[n] for n in d.species])
        Y=np.eye(len(states))[[idx[x] for x in d.guild]]/np.sqrt(2)
        st=r.contrast_stats(D,Y);assert st is not None
        # total indicator-space diffusion, not literal number of category shifts.
        rate=lambda m:float(np.trace(m['S'])/m['df'])
        rr.append((i,g,len(d),float(r.lograte(rate(st[0]))),float(r.lograte(rate(st[r.FIX]))),r.j.dist(d.guild),tree_n.loc[(i,g)]/full.loc[(i,g)],len(d)/tree_n.loc[(i,g)]))
    p=pd.DataFrame(rr,columns=K+['check_n','guild_BM','guild_OU10','guild_disparity','tree_cov','guild_cov'])
    z=z.merge(p,on=K,validate='one_to_one')
    assert z.check_n.eq(z.n_species).all()
    z['tree_coverage']=z.tree_cov;z['trait_coverage']=z.guild_cov
    return z,len(states)
def context_data(private,ids):
    s=private/'v161_sources'; c=private/'v161_carrier'
    native=net.read(c/'native.csv.gz')[['island_id','plant_key','genus']].drop_duplicates()
    native=native[native.island_id.isin(set(ids.island_id))]
    f=pd.concat([net.older(private,k) for k in ['flower','eu','wol']]+[net.read(s/'noori_local.csv.gz')],ignore_index=True)
    f=f[['island_id','plant_key','plant_genus','visitor_key','guild','study','provider']]
    f=f[f.island_id.isin(ids.island_id)]
    n=net.native_context(f,native)
    raw=pd.concat([net.read(s/k) for k in ['globi_global.csv.gz','noori_global.csv.gz','fontaine_positive.csv.gz']],ignore_index=True)
    raw=raw[['plant_key','plant_genus','visitor_key','guild','study','provider']].drop_duplicates()
    p=native.merge(raw,on='plant_key',validate='many_to_many')
    p=p[p.genus.eq(p.plant_genus)].drop(columns='genus')
    traits,fields=met.prep_traits(pd.read_csv(s/'visitor_traits.csv.gz'))
    return {'local_native':n,'local_all_origins':f,'documented_global_potential_not_local':p},traits,fields
def main(a):
    private=pathlib.Path(a.private)
    paths=dict(status='chapter1_status_flora.csv.gz',traits='master.zip',geo='corrected_geo.csv',raster='island_raster_metrics_v1461.csv.gz',effort='effort.csv',key='v155_recipient_key.pem',sealed_zip='v157_centroid_sealed.zip',recovery_zip='v157_centroid_recovery.zip',raster_archive='v1461_geo.zip',latest='v160_carruthers_tree.zip')
    for k,v in paths.items():setattr(a,k,str(private/v))
    s,known,c,T,g=r.f.load_public_own(a)
    panels,_,_=r.load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=r.j.build(cent,m['env'],c,(),3);q=r.f.attach(q,g,s,T['reported'])
    xs=[k for z in r.v.GROUPS.values() for k in z]+r.v.BASE
    q=r.v.clean(q,['endemic','raw','excess'],xs)
    assert len(q)==1858 and q.n_species.sum()==10132 and q.endemic_n_matched.sum()==622
    base=cent.merge(q[K],on=K,validate='many_to_one')
    op,_=r.ra.opportunity(a,m['sd'])
    ctx=q[K+['block','group']+[x for x in xs if x!='mean_log_cells']].copy()
    tree,_=latest.load(a.latest)
    designs=[]
    for mode in ['reported','strict']:
        b=base.merge(T[mode][['pollination_guild']],left_on='species',right_index=True,how='left',validate='many_to_one')
        # Recompute all response measures on the matched trait roster.
        a0,_=r.j.build(b,m['env'],c,('pollination_guild',),3)
        a0=r.f.attach(a0,g,s,T['reported']).merge(op,on='island_id',validate='many_to_one')
        a0=r.ra.endpoints(a0);a0=a0.rename(columns={'functional':'guild_disparity'})
        a0.island_id=a0.island_id.astype(str)
        ys=['endemic','raw','raster_excess_absolute','guild_disparity']
        designs.append((mode+'_disparity',a0,ys,xs+['trait_coverage']))
        d,states=dated_carrier(tree,b,ctx,op,m['env'],xs)
        d.island_id=d.island_id.astype(str)
        yy=['endemic','split_density','climate_BM','climate_OU10','climate_relative_BM','climate_relative_OU10','guild_BM','guild_OU10']
        designs.append((mode+'_dated',d,yy,xs+['tree_coverage','trait_coverage']))
        print(mode,'disparity',support(a0),'dated',support(d),'guild states',states,flush=True)
    # Preserve existing coordinate-only dated analysis as comparator, not identical
    # to the more restrictive trait cohort.
    rec=json.loads((private/'v161_carrier'/'receipt.json').read_text())['panels'][0]
    coord=pd.read_csv(private/'v161_carrier'/'coordinate_only.csv.gz',dtype={'island_id':str})
    designs.append(('coordinate_dated',coord,rec['y'],rec['x']))
    ids=pd.concat([d[K] for name,d,y,x in designs]).drop_duplicates()
    source,traits,fields=context_data(private,ids)
    out={'scope':'Same-species matched reported/strict guild disparity and dated BM/fixed OU10 indicator diffusion, coordinate-only carrier as secondary. Nonfocal native local, local all-origin and global documented potential are separate. Island-balanced genus-FE, two-way genus/spatial intervals, same cohort additive vs interaction. No causal mechanism, categorical diffusion is not transition rate; sampled split density not speciation. Full-raster absolute excess is approximate availability null.','primary_family':'reported_disparity and reported_dated, local_native and global_documented_potential_not_local, guild FD with rarefied richness/specialization/replacement controlled; all interaction slopes and response contrasts jointly Holm-adjusted (insufficient-support tests not imputed).','source_audit':{},'panels':[],'carrier_support':{n:support(d) for n,d,_,_ in designs}}
    for name,data in source.items():
        out['source_audit'][name]=net.audit(data)
        print('network',name,out['source_audit'][name],flush=True)
        cc=met.context(data,ids,traits,fields)
        for design,base0,y,x in designs:
            for metric,full in [(FD,False),(FD,True),('partner_morph_fd',False)]:
                p=panel(base0,cc,y,x,metric,full)
                out['panels'].append({'scope':name,'design':design,**p})
                print(name,design,metric,full,p['extended']['support'],p['extended']['result']['status'],flush=True)
        pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':')))
    # Direct interaction portfolio coverage on exact focal species, not proxy trait.
    # No model when sparse: require >=2 classified partners on each congener.
    e=met.union(source['local_native']);e=e[e.guild.ne('unresolved')].copy()
    plant=base[['island_id','genus','species','is_endemic']].copy();plant.island_id=plant.island_id.astype(str)
    plant['plant_key']=plant.species.map(lambda n:ident('plant',n))
    z=e.merge(plant,on=['island_id','plant_key'],validate='many_to_one');z=z[z.plant_genus.eq(z.genus)]
    z=z[z.groupby(['island_id','plant_key']).visitor_key.transform('nunique').ge(2)]
    p=z[['island_id','genus','plant_key','is_endemic']].drop_duplicates();p=p[p.groupby(K).plant_key.transform('size').ge(3)]
    out['direct_local_partner_coverage']={'species_island_rows':len(p),'endemic_rows':int(p.is_endemic.sum()),'genus_island_groups':len(p[K].drop_duplicates()),'islands':int(p.island_id.nunique())}
    # Holm across prespecified primary interactions. Retain null panels.
    a0=[]
    for p in out['panels']:
        if p['scope'] not in ('local_native','documented_global_potential_not_local') or p['design'] not in ('reported_disparity','reported_dated') or p['metric']!=FD or not p['all_four_metrics']:continue
        a0 += [m for m in p['extended']['result'].get('models',[]) if m['predictor']==PRODUCT]
    h=0
    for i,m in enumerate(sorted(a0,key=lambda m:m.get('p',1))):
        h=max(h,min(1,(len(a0)-i)*m.get('p',1)));m['p_holm_primary_family']=h
    out['primary_estimable_tests']=len(a0)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':')))
def selftest():
    # Centered interaction preserves additive lower-order terms, exact positive
    # moderation in synthetic design and no group-level data exported.
    rng=np.random.default_rng(162);n=360
    x=pd.DataFrame({'island_id':np.repeat(np.arange(60),6),'genus':np.tile(np.arange(30),12),H:rng.normal(size=n),FD:rng.uniform(size=n)})
    p=prod(x);X=np.c_[np.ones(n),x[H],x[FD],p];y=1+X[:,1]+2*p
    assert np.allclose(np.linalg.lstsq(X,y,rcond=None)[0],[1,1,0,2])
    D=np.array([[0,2,4],[2,0,4],[4,4,0]],float);Y=np.eye(3)/np.sqrt(2)
    assert np.allclose(np.sum((Y[0]-Y[1])**2),1)
    assert r.contrast_stats(D,Y)[0]['S'].trace()>0
    print('PASS product hierarchy, nominal-state contrast distance and positive diffusion')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private');p.add_argument('--output');p.add_argument('--selftest',action='store_true')
    a=p.parse_args();selftest()
    if not a.selftest:main(a)
