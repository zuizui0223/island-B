"""Macro comparison of occupancy-cluster number, clustered surplus and niches."""
import argparse,json,pathlib,sys,hashlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v169'))
import fit as v
K=['island_id','genus'];A=v.A;FD=v.FD
U='unit_count';B='clustered_surplus';S='strict_endemic_surplus';ER='endemic_remainder';N='native_count';E='endemic_count'
CA='climate_absolute';CR='climate_relative';W='within_contribution';G='between_contribution';WR='within_relative';GR='between_relative'
def read(p):return pd.read_csv(p,dtype={'island_id':str})
def held(d,x,y,pairs,terms):
    """Five whole spatial folds, train-only scale and genus effects."""
    n=d.groupby('block').island_id.nunique();loads=[0]*5;assign={}
    for b in sorted(n.index,key=lambda b:(-n[b],str(b))):
        i=int(np.argmin(loads));assign[b]=i;loads[i]+=int(n[b])
    f=d.block.map(assign);recs=[]
    for i in range(5):
        tr=v.clean(d[f.ne(i)],x+y);te=d[f.eq(i)].copy();te=te[te.genus.isin(tr.genus)]
        if len(tr)<200 or len(te)<30:continue
        w=v.weights(tr);a=tr[x+y].to_numpy(float);b=te[x+y].to_numpy(float);mu,sd=v.scale(a,w)
        if np.min(sd)<=1e-10:continue
        a=(a-mu)/sd;b=(b-mu)/sd;k=len(x)
        mg=pd.DataFrame(a*w[:,None],index=tr.index).groupby(tr.genus).sum().div(pd.Series(w,index=tr.index).groupby(tr.genus).sum(),axis=0)
        a-=mg.reindex(tr.genus).to_numpy();b-=mg.reindex(te.genus).to_numpy()
        X=a[:,:k]*np.sqrt(w)[:,None];Y=a[:,k:]*np.sqrt(w)[:,None]
        if np.linalg.matrix_rank(X)<k:continue
        def loss(ix):
            co=np.linalg.lstsq(X[:,ix],Y,rcond=None)[0];res=b[:,k:]-b[:,ix]@co;wt=v.weights(te)
            return np.array([np.average((res[:,y.index(u)]-res[:,y.index(w0)])**2,weights=wt) for u,w0 in pairs])
        full=loss(list(range(k)));recs.append({'islands':int(te.island_id.nunique()),'rows':len(te),
               'gain':{t:(loss([i for i,k in enumerate(x) if k!=t])-full).tolist() for t in terms if t in x}})
    return {'pairs':pairs,'folds':recs}
def main(p,out):
    des={x['axis']:x for x in json.loads((p/'v166_carrier/receipt.json').read_text())['panels']};src=p/'v170_partition'
    geo=read(p/'v166_carrier/full_ledger_counts.csv.gz');rank=read(p/'v168_context/rank_union_all_endpoints.csv.gz');fd=read(p/'v166_context/projected_FD.csv.gz')
    fruit=read(p/'v168_context/original_AF_FS.csv.gz');fa='af_original_FS'
    rx=[k for k in rank if k not in K];fx=[k for k in fd if k not in K];fs=[k for k in fruit if k not in K]
    hs=read(p/'v155_past_matched.csv')
    result={'scope':'Distinct maximal extant local-tip clusters and clustered surplus on UNGRAFTED molecular trees, not reconstructed colonization or speciation counts. Single-island recorded endemics additionally require all descendant tips to satisfy restriction. Counts partition N=units+surplus; nested endemic surplus and remainder partition recorded endemics. Isolation and climate opportunity associated with present occupancy, not causal. Full-tree and pruned/shared tree definitions have different missing tip sensitivities. Genus FE, equal island weights, genus/spatial two-way clusters. All outcomes within each panel use identical species roster. Relative dispersion contributions reflect pair allocation, not estimates of realized fitness niches.','partition_receipt':json.loads((src/'receipt.json').read_text()),'panels':[]}
    def add(axis,protocol,d,x,y,pairs,assay=None,interact=False,cv=False):
        d=v.clean(d,x+y);x=[k for k in x if d[k].nunique()>1]
        if interact:d,x=v.build(d,x,assay=assay)
        f=v.model(d,x,y,pairs,assay or A)
        panel={'axis':axis,'protocol':protocol,'fit':f}
        if f['status']=='fit' and cv:panel['held']=held(v.clean(d,f['predictors']+y),f['predictors'],y,pairs,['outer_gap','within_fragment','within_climate',A,FD,'assurance_x_outer_gap','assurance_x_within_fragment'])
        result['panels'].append(panel);print(axis,protocol,f['support'],f['status'],flush=True)
    x0=des['full_ledger_counts']['x']+['tree_coverage'];y0=[U,B,S,ER,N,E];pairs0=[(B,U),(S,ER),(E,N)]
    cc={}
    for name in ['full_2026','own_pruned_2026','shared_2026','shared_2018']:
        d=read(src/(name+'_counts.csv.gz')).merge(geo.drop(columns=['n_species','endemic_n_matched']),on=K,validate='one_to_one')
        for tag,col in [(U,'units'),(B,'surplus'),(S,'strict_surplus'),(ER,'endemic_remainder'),(N,'n_species'),(E,'endemic_n_matched')]:d[tag]=np.log1p(d[col])
        d['cluster_share']=d.surplus/d.n_species
        d['strict_share_of_endemic']=d.strict_surplus/d.endemic_n_matched.replace(0,np.nan)
        cc[name]=d
        add(name,'geography',d,x0,y0,pairs0,cv=name=='full_2026')
        if name!='full_2026':add(name,'multi_species_cluster_share',d[d.n_species.ge(2)],x0+[N],['cluster_share'],[])
        if name=='full_2026':
            # Fixed complete joint biotic roster, compare geo-only on same keys.
            q=d.merge(rank,on=K,validate='one_to_one').merge(fd,on=K,validate='one_to_one');q=v.clean(q,x0+rx+fx+y0)
            add(name,'matched_geography',q,x0,y0,pairs0)
            add(name,'joint_rank',q,x0+rx+fx,y0,pairs0,assay=A,interact=True,cv=True)
            q=d.merge(fruit,on=K,validate='one_to_one').merge(fd,on=K,validate='one_to_one')
            add(name,'joint_fruit',q,x0+fs+fx,y0,pairs0,assay=fa,interact=True)
            q=d.merge(hs,on='island_id',validate='many_to_one');add(name,'historical_no_LGM',q[q.no_lgm_connection.eq(1)],x0,y0,pairs0)
            add(name,'historical_multi_species_cluster_share',q[q.no_lgm_connection.eq(1)&q.n_species.ge(2)],x0+[N],['cluster_share'],[])
            # Richness conditional share is compositional association, not total count or rate.
            add(name,'multi_species_cluster_share',d[d.n_species.ge(2)],x0+[N],['cluster_share'],[])
            add(name,'endemic_positive_strict_share',d[d.endemic_n_matched.ge(1)],x0+[E],['strict_share_of_endemic'],[])
    # Topology comparison on exactly identical shared tip sets: assert counts and supports.
    a,b=cc['shared_2026'],cc['shared_2018']
    jj=a[K+['n_species','endemic_n_matched','units','strict_surplus']].merge(b[K+['n_species','endemic_n_matched','units','strict_surplus']],on=K,suffixes=('_new','_old'),validate='one_to_one')
    assert len(jj)==len(a)==len(b) and jj.n_species_new.eq(jj.n_species_old).all() and jj.endemic_n_matched_new.eq(jj.endemic_n_matched_old).all()
    result['topology_agreement']={'keys':len(jj),'same_unit_count':int(jj.units_new.eq(jj.units_old).sum()),'same_strict_surplus':int(jj.strict_surplus_new.eq(jj.strict_surplus_old).sum()),'new_units':int(jj.units_new.sum()),'old_units':int(jj.units_old.sum()),'new_strict_surplus':int(jj.strict_surplus_new.sum()),'old_strict_surplus':int(jj.strict_surplus_old.sum())}
    for axis in ['coordinate_only','reported_guild','height_max','seed_mass_mean']:
        d=read(p/'v167_history'/(axis+'.csv.gz')).merge(read(src/(axis+'_climate.csv.gz')),on=K,validate='one_to_one');x=des[axis]['x']+['crown_age']
        d[U]=np.log1p(d.coordinate_units);d[B]=np.log1p(d.coordinate_surplus)
        d['native_count']=np.log1p(d.n_species)
        # Raw arithmetic totals from the exact same matched centroids and partition.
        assert np.allclose(d.raw_D,d.raw_within+d.raw_between)
        yy=[U,B,CA,CR,W,G,WR,GR];pairs=[(B,U),(U,CA),(B,CA),(W,G),(WR,GR)]
        if axis!='coordinate_only':
            yy+=['functional_disparity'];pairs +=[(U,'functional_disparity'),(B,'functional_disparity'),(CA,'functional_disparity')]
        add(axis,'geography_climate',d,x,yy,pairs,cv=axis=='coordinate_only')
        q=d.merge(rank,on=K,validate='one_to_one').merge(fd,on=K,validate='one_to_one')
        add(axis,'joint_rank_climate',q,x+rx+fx,yy,pairs,assay=A,interact=True,cv=axis=='coordinate_only')
        if axis=='coordinate_only':
            # Conditional pair-class means don't mechanically change with #within pairs.
            # All data for the comparison are drawn from the same genus-island group.
            z=d[(d.within_pairs>0)&(d.between_pairs>0)].copy()
            result['pair_class_support']={'rows':len(z),'islands':int(z.island_id.nunique()),'genera':int(z.genus.nunique()),'within_pairs':int(z.within_pairs.sum()),'between_pairs':int(z.between_pairs.sum())}
            for key in ['within_mean','between_mean','within_share_excess','within_patristic','between_patristic']:
                result['pair_class_support'][key+'_equal_island_mean']=float(np.average(z[key],weights=v.weights(z))) if len(z) else None
            # Equal-island descriptive difference and whole-block bootstrap
            # interval for the paired contrast; genera are not independently resampled.
            zi=z.assign(pair_difference=z.within_mean-z.between_mean).groupby(['island_id','block'])[['pair_difference','within_share_excess']].mean().reset_index()
            stats=zi.groupby('block')[['pair_difference','within_share_excess']].sum();ns=zi.groupby('block').size()
            rng=np.random.default_rng(170);ind=rng.integers(len(stats),size=(1999,len(stats)));boots=stats.to_numpy()[ind].sum(axis=1)/ns.to_numpy()[ind].sum(axis=1)[:,None]
            result['pair_class_support']['descriptive_block_bootstrap']={k0:{'mean':float(zi[k0].mean()),'low':float(np.quantile(boots[:,j],.025)),'high':float(np.quantile(boots[:,j],.975))} for j,k0 in enumerate(stats.columns)}
            add(axis,'pair_class_conditional',z,x,['within_mean','between_mean'],[('within_mean','between_mean')])
            z['log_within_patristic']=np.log1p(z.within_patristic);z['log_between_patristic']=np.log1p(z.between_patristic)
            add(axis,'pair_class_conditional_distance_adjusted',z,x+['log_within_patristic','log_between_patristic'],['within_mean','between_mean'],[('within_mean','between_mean')])
    for p0 in result['panels']:
        f=p0['fit']
        if f['status']!='fit':continue
        for typ in [False,True]:
            ts=[t for t in f['tests'] if (' minus ' in t['response'])==typ and 'p' in t];h=0
            for j,t0 in enumerate(sorted(ts,key=lambda t:t['p'])):h=max(h,min(1,(len(ts)-j)*t0['p']));t0['p_holm_panel']=h
    result['input_hashes']={name:hashlib.sha256((p/name).read_bytes()).hexdigest() for name in ['v160_carruthers_tree.zip','v160_trees.zip','v161_carrier/native.csv.gz','v161_carrier/known.csv.gz','v166_carrier/receipt.json','v166_carrier/full_ledger_counts.csv.gz','v167_history/coordinate_only.csv.gz','v168_context/rank_union_all_endpoints.csv.gz','v166_context/projected_FD.csv.gz']}
    out.write_text(json.dumps(result,allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--output',required=True,type=pathlib.Path);q=a.parse_args();main(q.private,q.output)
