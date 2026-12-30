"""Age and external-relative climate reference, retaining v166 same-species panels.
All owner inputs local; no direct timing of colonization from mixed-origin genus crown ages.
"""
import argparse, pathlib, sys, json, collections
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v166'))
import carrier as c
r=c.r;K=c.K
def summary(values):
    a=np.asarray(values,float)
    return dict(n=len(a),median=float(np.median(a)),q10=float(np.quantile(a,.1)),q90=float(np.quantile(a,.9))) if len(a) else dict(n=0)
def strict(t,s,known,cent,env,op):
    native=s[s.origin_status.eq('native')];occ=native.groupby('species').island_id.nunique()
    e=known[known.is_endemic.eq(1)&known.species.isin(t.byname)]
    e=e[e.species.map(occ).eq(1)]
    bycent={i:d.set_index('species') for i,d in cent.groupby('island_id')}
    records=[]; climate_n=0;climate_islands=set();climate_tips=0;climate_genus=set()
    for (i,g),d in e.groupby(K,sort=False):
        if len(d)<3:continue
        counts=collections.Counter()
        for nm in d.species:counts.update(t.ancestors(t.byname[nm]))
        viable={u for u,n in counts.items() if n>=3 and n==t.ntips[u]}
        for u in viable:
            if any(k in viable for k in t.ancestors(u)[1:]):continue
            age=t.root_age-t.depth[u];par=t.parent[u]
            if age<=.01 or par<0 or t.nonbinary[u]>0 or t.sub_length[u]<=0:continue
            stem=t.root_age-t.depth[par]
            # Conditional bracket only if the entire clade has a single island
            # origin and no missing/back-colonization/extinction complications.
            names=[nm for nm in d.species if u in t.ancestors(t.byname[nm])]
            assert len(names)==t.ntips[u] and stem>=age
            records.append((i,g,len(names),age,stem,(len(names)-2)/t.sub_length[u]))
            z=bycent.get(i)
            if z is not None:
                nn=len(set(names)&set(z.index))
                if nn>=3:
                    climate_n+=1;climate_islands.add(i);climate_tips+=nn;climate_genus.add(g)
    f=pd.DataFrame(records,columns=['island_id','genus','n','crown','stem','yule'])
    return {'clades':len(f),'islands':int(f.island_id.nunique()),'genera':int(f.genus.nunique()),'tips':int(f.n.sum()),
            'conditional_crown_Ma':summary(f.crown),'conditional_stem_Ma':summary(f.stem),
            'stem_minus_crown_Ma':summary(f.stem-f.crown),'conditional_pure_birth_per_Ma':summary(f.yule),
            'clades_with_3_coordinate_tips':climate_n,'coordinate_islands':len(climate_islands),'coordinate_genera':len(climate_genus),'coordinate_tips':climate_tips}
def external_reference(t,genus_refs,native_focal,focal_ids,u,i,genus,env):
    """Nearest upstream sibling branch(es) containing ≥2 external congener species.
    No focal island occurrence or focal species contributes. Native focal ledger
    absence is NOT proven mainland provenance. Species averaged across other islands.
    """
    pool=genus_refs.get(genus)
    if pool is None:return None
    # Filter once, using numeric node IDs; avoid rebuilding a large native-name set at every ancestral step.
    keep=np.fromiter((int(tip) not in native_focal and island!=i for tip,island in zip(pool.tip,pool.island_id)),dtype=bool,count=len(pool))
    pool=pool.loc[keep & ~pool.tip.isin(focal_ids)].copy()
    if pool.tip.nunique()<2 or pool.island_id.nunique()<2:return None
    node=u;steps=0
    while t.parent[node]>=0:
        p=int(t.parent[node]);steps+=1
        # Descendants under p but not the branch leading to the focal crown.
        a=pool[(pool.tip>=p)&(pool.tip<t.end[p])&~((pool.tip>=node)&(pool.tip<t.end[node]))]
        # A single geographic island or single tip is insufficient.
        if a.species.nunique()>=2 and a.island_id.nunique()>=2:
            z=a.groupby(['species','tip'],as_index=False)[env].mean().sort_values('tip')
            # Bound the dimension; deterministic phylogenetic order; no outcome selection.
            if len(z)>40:
                ix=np.linspace(0,len(z)-1,40,dtype=int);z=z.iloc[ix]
            ids=z.tip.to_list();Y=z[env].to_numpy()
            dep=t.depth[ids]-t.depth[p]
            C=np.diag(dep)
            for j in range(len(ids)):
                for k in range(j):
                    C[j,k]=C[k,j]=t.depth[t.lca(ids[j],ids[k])]-t.depth[p]
            try:
                one=np.linalg.solve(C,np.ones(len(ids)))
                if not np.isfinite(one).all() or one.sum()<=0:raise np.linalg.LinAlgError
                mu=one@Y/one.sum()
            except np.linalg.LinAlgError:
                return None
            return mu,Y.mean(axis=0),len(ids),int(a.island_id.nunique()),steps,float(t.root_age-t.depth[p]),float(1/one.sum())
        if steps>=8:break
        node=p
    return None
def main(private):
    a=c.paths(private);s,known,counts,T,g=r.f.load_public_own(a)
    tree,_=c.mod.latest.load(a.latest)
    tree.end=np.arange(len(tree.parent))+1
    for u in range(len(tree.parent)-1,0,-1):
        p=tree.parent[u];tree.end[p]=max(tree.end[p],tree.end[u])
    panels,_,_=r.load_centroids(a,known);cent,m=panels[500];env=m['env'];cent=cent[cent.n_cells.ge(3)].copy()
    cent=cent[cent.species.isin(tree.byname)];cent['tip']=cent.species.map(tree.byname)
    native=s[s.origin_status.eq('native')];native=native[native.species.isin(tree.byname)].copy();native['tip']=native.species.map(tree.byname);nf={i:set(d.tip) for i,d in native.groupby('island_id')}
    refs={g:d[['island_id','species','tip']+env].copy() for g,d in cent.groupby('genus')}
    # Raster mean expressed on exactly the same scale as point centroids.
    cols=['bio1_mean','bio4_mean','bio12_mean','bio15_mean']
    rm=pd.read_csv(a.raster,usecols=['island_id']+cols).set_index('island_id')
    rm=(rm-np.array([m['mean'][k] for k in env]))/np.array([m['sd'][k] for k in env])
    op,_=r.ra.opportunity(a,m['sd']);op=op.set_index('island_id').raster_V
    D,_,_=r.gift.source(a,known)
    dest=private/'v167_history';dest.mkdir(exist_ok=True)
    out={'tree':tree.taxonomy_audit,'reference_population':{'species_island_rows':len(cent),'unique_species':int(cent.species.nunique()),'islands':int(cent.island_id.nunique())},'strict_candidate_brackets':strict(tree,s,known,cent,env,op),'panels':[]}
    print('STRICT',out['strict_candidate_brackets'],flush=True)
    for axis in ['coordinate_only','height_max','seed_mass_mean','SLA_mean','reported_guild']:
        base=cent.copy()
        if axis in D:
            tr=D[axis].copy();tr['value']=(tr.value-tr.value.mean())/tr.value.std(ddof=0)
            base=base.merge(tr[['value']],left_on='species',right_index=True,how='inner',validate='many_to_one')
        elif axis=='reported_guild':
            base=base.merge(T['reported'][['pollination_guild']],left_on='species',right_index=True,how='left',validate='many_to_one').dropna(subset=['pollination_guild'])
        v=pd.read_csv(private/'v166_carrier'/(axis+'.csv.gz'),dtype={'island_id':str})
        base=base.merge(v[K],on=K,validate='many_to_one')
        records=[];refcache={}
        for (i,g),d in base.groupby(K,sort=False):
            d=d.sort_values('species'); ids=d.tip.tolist();u=tree.crown(ids);age=float(np.mean(tree.depth[ids])-tree.depth[u])
            a0=d[env].to_numpy();cv=float(2*np.var(a0,axis=0,ddof=1).sum())
            # Absolute observed disparity (not evolutionary rate and avoids
            # the mathematical crown-age denominator in diffusion/split density).
            z=dict(island_id=i,genus=g,n_check=len(d),crown_check=np.log(age),
                   climate_disparity=np.log1p(cv),climate_rel_disparity=np.log1p(cv/(2*op.loc[i])),
                   # Exact algebraic age-dependent quantities retained separately.
                   focal_climate_mean_norm=float(np.linalg.norm(a0.mean(axis=0))))
            if axis in D:z['functional_disparity']=float(np.log1p(2*np.var(d.value,ddof=1)))
            elif axis=='reported_guild':
                ct=d.pollination_guild.value_counts().to_numpy();n=len(d)
                z['functional_disparity']=float(1-np.sum(ct*(ct-1))/(n*(n-1)))
            ref=external_reference(tree,refs,nf[i],ids,u,i,g,env) if axis=='coordinate_only' else None
            if ref is not None:
                mu,avg,nr,ni,st,ra,info=ref;cl=rm.loc[i].to_numpy()
                z.update(reference_mismatch=float(np.log1p(np.sum((mu-cl)**2))),
                         reference_mean_mismatch=float(np.log1p(np.sum((avg-cl)**2))),
                         reference_shift=float(np.log1p(np.sum((mu-a0.mean(axis=0))**2))),
                         ref_species=np.log1p(nr),ref_islands=np.log1p(ni),ref_steps=st,
                         ref_log_age=np.log(ra),ref_uncertainty=np.log1p(info))
            records.append(z)
        q=v.merge(pd.DataFrame(records),on=K,validate='one_to_one')
        assert len(q)==len(v) and q.n_species.eq(q.n_check).all() and np.allclose(q.crown_age,q.crown_check,atol=1e-9)
        q=q.drop(columns=['n_check','crown_check'])
        q.to_csv(dest/(axis+'.csv.gz'),index=False)
        z=q.dropna(subset=['reference_mismatch']) if 'reference_mismatch' in q else q.iloc[:0]
        immediate=z[z.ref_steps.eq(1)] if len(z) else z
        p={'axis':axis,'v166_support':c.supp(q),'crown_Ma':summary(np.exp(q.crown_age)),
           'reference_estimated':axis=='coordinate_only','reference_support':c.supp(z),'immediate_sister_reference_support':c.supp(immediate),
           'reference_steps':summary(z.ref_steps) if len(z) else {'n':0}}
        out['panels'].append(p);print(p,flush=True)
        (dest/'receipt.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);main(pathlib.Path(p.parse_args().private))
