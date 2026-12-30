"""Global reproductive assurance × environment, cohort decomposition, island holdout.
Uses exact v167 rosters; raw species counts/disparity paired separately from dated rates.
"""
import pathlib,sys,argparse,json
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v167'))
import fit_history as h
vf=h.vf;r=h.r;K=h.K;AUTO=h.AUTO;FD=h.FD;AGE=h.AGE;PL='natural_adequacy'
mods=[FD,'outer_gap','inner_gap','within_fragment','within_climate']
extra_bio=['af_index','assurance_rank','compatibility_proxy']
vf.BIO.extend(extra_bio)
vf.GROUPS['reproductive_assurance']=[AUTO,'af_index','assurance_rank']
for m in mods+[PL]:
    name='assurance_x_'+m;vf.BIO.append(name);vf.GROUPS[name]=[name]
def interactions(d,a,ms):
    d=d.copy();z=h.wscale(d,a);names=[]
    for m in ms:
        k='assurance_x_'+m;d[k]=z*h.wscale(d,m);names.append(k)
    return d,names
def simple_slopes(f,d,a,ms):
    if f['result']['status']!='fit':return {}
    from scipy.stats import t
    q=r.v.clean(d,f['result']['anonymous_moments']['responses'],f['predictors'])
    w=1/q.groupby('island_id').island_id.transform('size');X=f['predictors']
    M=np.array(f['result']['anonymous_moments']['matrix']);k=len(X);bread=np.linalg.inv(M[:k,:k]);Y=f['result']['anonymous_moments']['responses'];B=bread@M[:k,k:];out={}
    cl=f.get('primary_cluster_moments')
    if cl is None:return {}
    for m in ms:
        j='assurance_x_'+m
        if j not in X:continue
        p=q[j].to_numpy();s=np.sqrt(np.average((p-np.average(p,weights=w))**2,weights=w))
        if s<=0:continue
        for y in cl['pooled_score_covariances']:
            if ' minus ' not in y:continue
            u,v=y.split(' minus ');b=B[:,Y.index(u)]-B[:,Y.index(v)]
            V=bread@np.array(cl['pooled_score_covariances'][y])@bread
            rows={}
            for name,q0 in [('low',-1),('mean',0),('high',1)]:
                c=np.zeros(k);c[X.index(a)]=1;c[X.index(j)]=q0/s
                b0=float(c@b);s2=float(c@V@c);se=np.sqrt(s2) if s2>0 else None
                rows[name]={'beta':b0,'lo':float(b0-t.ppf(.975,cl['df'])*se) if se is not None else None,'hi':float(b0+t.ppf(.975,cl['df'])*se) if se is not None else None}
            out.setdefault(m,{})[y]=rows
    return out
def holdout(d,ys,xs,a,guild_islands):
    # Train on entire guild-supported-island set (coordinate species roster),
    # evaluate entirely different islands; no test-derived means/SDs or genus means.
    train=d[d.island_id.isin(guild_islands)].copy();test=d[~d.island_id.isin(guild_islands)].copy()
    rep=train.genus.value_counts();rep=rep[rep.ge(2)].index
    tr=train[train.genus.isin(rep)];te=test[test.genus.isin(rep)]
    out={'training_rows':len(tr),'training_islands':int(tr.island_id.nunique()),'all_test_rows':len(test),
         'all_test_islands':int(test.island_id.nunique()),'evaluated_rows':len(te),'evaluated_islands':int(te.island_id.nunique()),'evaluated_genera':int(te.genus.nunique())}
    if len(tr)<200 or len(te)<30 or te.island_id.nunique()<5:return out
    cols=xs+ys;w=(1/tr.groupby('island_id').island_id.transform('size')).to_numpy()
    aa=tr[cols].to_numpy(float);zz=te[cols].to_numpy(float)
    mu=np.average(aa,axis=0,weights=w);sd=np.sqrt(np.average((aa-mu)**2,axis=0,weights=w))
    if np.any(sd<=1e-10):out['issue']='constant';return out
    aa=(aa-mu)/sd;zz=(zz-mu)/sd
    g=pd.DataFrame(aa*w[:,None],columns=cols,index=tr.index).groupby(tr.genus).sum().div(pd.Series(w,index=tr.index).groupby(tr.genus).sum(),axis=0)
    aa=aa-g.reindex(tr.genus).to_numpy();zz=zz-g.reindex(te.genus).to_numpy()
    k=len(xs);X,Y=aa[:,:k]*np.sqrt(w)[:,None],aa[:,k:]*np.sqrt(w)[:,None]
    if np.linalg.matrix_rank(X)<k:out['issue']='rank';return out
    def loss(ix):
        b=np.linalg.lstsq(X[:,ix],Y,rcond=None)[0];e=zz[:,k:]-zz[:,ix]@b;de=e[:,[0]]-e[:,1:]
        return pd.DataFrame(de**2,index=te.index).groupby(te.island_id).mean().mean().to_numpy()
    full=loss(list(range(k)))
    omit=loss([i for i,x in enumerate(xs) if x!=a and not x.startswith('assurance_x_')])
    out['mse_gain_full_vs_without_assurance']={ys[0]+' minus '+v:float(omit[i]-full[i]) for i,v in enumerate(ys[1:])}
    return out
def main(p,output):
    hist=p/'v167_history';old=p/'v166_context';new=p/'v168_context'
    des={x['axis']:x for x in json.loads((p/'v166_carrier'/'receipt.json').read_text())['panels']}
    ctx={k:pd.read_csv(old/(k+'.csv.gz'),dtype={'island_id':str}) for k in ['projected_auto','projected_FD','projected_PL','SC_proxy','local_FD','local_auto','local_PL']}
    for k in ['rank_union','curated_AF','rodger_exact']:ctx[k]=pd.read_csv(new/(k+'.csv.gz'),dtype={'island_id':str})
    ctx['rank_union']=ctx['rank_union'].drop(columns='rank_Rodger_supplied') # AF+Rodger-both=1
    cd={k:pd.read_csv(hist/(k+'.csv.gz'),dtype={'island_id':str}) for k in ('coordinate_only','reported_guild','height_max','seed_mass_mean')}
    for d in cd.values():d['native_accumulation']=d.log_n_species
    def outputs(axis,kind):
        if kind=='dated':return des[axis]['y']
        return ['native_accumulation','climate_disparity','climate_rel_disparity']+(['functional_disparity'] if axis!='coordinate_only' else [])
    out={'scope':'Projected nonfocal autonomous reproductive context; measured assays, curated AF indices, source-relative rank union and SC proxy NOT interchangeable. Exact same-species v167 response rosters; equal-island weighted genus FE, two-way clusters. Preplanned additive and assay×guild FD/outer/inner isolation/fragmentation/climate heterogeneity models; pollen adequacy separate complete-support model. Age proxy not arrival. Same-key guild ascertainment decomposition and held out islands, no trait missingness treated as biology. New raw source fetch failure documented separately if unavailable.',
         'source':json.loads((new/'receipt.json').read_text()),'carrier':json.loads((hist/'receipt.json').read_text()),'panels':[],'island_holdout':{}}
    def save(axis,scope,kind,z,y,x,assay=None,moderators=(),cv=False, family=None):
        f=h.fit(z,y,x,kind,cv);a={'axis':axis,'scope':scope,'kind':kind,'family':family or scope+'_'+kind,'assurance_measure':assay,'fit':f}
        if assay and moderators:a['simple_slopes']=simple_slopes(f,z,assay,moderators)
        out['panels'].append(a);print(axis,scope,kind,f['support'],f['result']['status'],flush=True)
    specs=[('projected_auto',AUTO,'projected'),('rank_union','assurance_rank','rank'),('curated_AF','af_index','AF'),('SC_proxy','compatibility_proxy','SC')]
    guild0,gx=vf.join(cd['reported_guild'],ctx,['projected_auto','projected_FD'])
    g0=r.v.clean(guild0,outputs('reported_guild','dated')+outputs('reported_guild','accumulation'),des['reported_guild']['x']+gx+[AGE])
    guild_islands=set(g0.island_id)
    out['guild_reference']={'islands':len(guild_islands),'groups':len(g0)}
    # Primary coordinate comparison never requires focal pollination guild.
    d=cd['coordinate_only'];x=des['coordinate_only']['x']+[AGE]
    for name,a,label in specs:
        z,e=vf.join(d,ctx,[name,'projected_FD']);xx=x+e
        z=r.v.clean(z,outputs('coordinate_only','dated')+outputs('coordinate_only','accumulation'),xx)
        zz,ix=interactions(z,a,mods)
        for kind in ('dated','accumulation'):
            y=outputs('coordinate_only',kind)
            save('coordinate_only',label+'_additive',kind,z,y,xx,a,cv=label in ('projected','rank'))
            save('coordinate_only',label+'_moderation',kind,zz,y,xx+ix,a,mods,cv=label in ('projected','rank'))
            if label in ('projected','rank'):
                # Hold out all islands not in v167 reported-guild complete cohort.
                out['island_holdout'][label+'_'+kind+'_additive']=holdout(z,y,xx,a,guild_islands)
                out['island_holdout'][label+'_'+kind+'_moderation']=holdout(zz,y,xx+ix,a,guild_islands)
        if label=='projected':coord=z;coordx=xx
    # Frozen common support from prior positive guild cohort: anatomy of selection.
    common=coord[K].merge(g0[K],on=K,validate='one_to_one')
    g0=g0.merge(common,on=K,validate='one_to_one');c0=coord.merge(common,on=K,validate='one_to_one')
    m=c0[K+['n_species']].merge(g0[K+['n_species']],on=K,suffixes=('_coordinate','_guild'),validate='one_to_one')
    m['guild_fraction']=m.n_species_guild/m.n_species_coordinate;assert m.guild_fraction.le(1).all()
    for direct,q in [('matched_coordinate_keys',c0),('matched_guild_roster',g0)]:
        q=q.merge(m[K+['guild_fraction']],on=K,validate='one_to_one')
        # Identical covariate columns and group keys; same geography, distinct species
        # roster, and its corresponding tree/niche measures.
        for kind in ('dated','accumulation'):
            y=outputs('coordinate_only',kind)
            save('coordinate_only',direct,kind,q,y,coordx+['guild_fraction'],AUTO,cv=True,family='ascertainment_'+kind)
    # Completely disjoint genus-island keys, not necessarily disjoint islands.
    z=coord.merge(common.assign(in_guild=1),on=K,how='left',validate='one_to_one');z=z[z.in_guild.isna()].copy()
    for kind in ('dated','accumulation'):save('coordinate_only','outside_guild_keys',kind,z,outputs('coordinate_only',kind),coordx,AUTO,cv=True)
    # Pollen adequacy interaction; projected positive species assays, not local.
    for src,a,lab in [('projected_auto',AUTO,'projected'),('rank_union','assurance_rank','rank')]:
        z,e=vf.join(d,ctx,[src,'projected_FD','projected_PL']);xx=x+e
        z=r.v.clean(z,outputs('coordinate_only','dated')+outputs('coordinate_only','accumulation'),xx)
        zz,ix=interactions(z,a,[PL])
        for kind in ('dated','accumulation'):
            save('coordinate_only',lab+'_PL_moderation',kind,zz,outputs('coordinate_only',kind),xx+ix,a,[PL],cv=True)
    # Actual local visitor data / local experimental context kept distinct.
    for names,lab in [(['projected_auto','local_FD'],'local_FD_context'),(['local_auto','local_FD'],'local_both')]:
        z,e=vf.join(d,ctx,names);xx=x+e
        for kind in ('dated','accumulation'):save('coordinate_only',lab,kind,z,outputs('coordinate_only',kind),xx,AUTO)
    # Test climate-vs-functional comparison on same trait-matched species rosters,
    # not just the previously selected reported-guild subset.
    for axis in ('reported_guild','height_max','seed_mass_mean'):
        d=cd[axis];x=des[axis]['x']+[AGE]
        for name,a,label in [('projected_auto',AUTO,'projected'),('rank_union','assurance_rank','rank')]:
            z,e=vf.join(d,ctx,[name,'projected_FD']);xx=x+e
            z=r.v.clean(z,outputs(axis,'dated')+outputs(axis,'accumulation'),xx)
            zz,ix=interactions(z,a,mods)
            for kind in ('dated','accumulation'):
                save(axis,label+'_moderation',kind,zz,outputs(axis,kind),xx+ix,a,mods)
    # Full known status ledger count contrast before any tree/coordinate requirement.
    d=pd.read_csv(p/'v166_carrier'/'full_ledger_counts.csv.gz',dtype={'island_id':str});x=des['full_ledger_counts']['x'];y=des['full_ledger_counts']['y']
    for name,a,label in specs:
        z,e=vf.join(d,ctx,[name,'projected_FD']);xx=x+e;z=r.v.clean(z,y,xx)
        zz,ix=interactions(z,a,mods);save('full_ledger_counts',label+'_moderation','count',zz,y,xx+ix,a)
    vf.holm(out)
    output.write_text(json.dumps(out,separators=(',',':'),allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--output',required=True);a=p.parse_args();main(pathlib.Path(a.private),pathlib.Path(a.output))
