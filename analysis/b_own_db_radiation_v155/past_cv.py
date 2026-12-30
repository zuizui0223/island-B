"""Outcome-blind spatial CV, train-only normalization and genus intercepts.
Island-balanced WLS and island-equal held-out MSE; matched historical carrier.
"""
import argparse,hashlib,json,pathlib,sys
import numpy as np,pandas as pd
from past_connectivity_fit import v,j,load_public_own,mk_full,attach,traits_carrier,GROUPS
def cv(d,ys,xs,groups):
    d=v.clean(d,ys,xs)
    # Five folds allocate whole 10-degree blocks, balanced by island number,
    # never by response. No holdout genus intercept estimated from test data.
    load=[0]*5;assign={}
    n=d.groupby('block').island_id.nunique()
    for key in sorted(n.index,key=lambda k:(-n[k],str(k))):
        i=int(np.argmin(load));assign[key]=i;load[i]+=int(n[key])
    fold=d.block.map(assign);scores=[];held=0
    for i in range(5):
        tr=d[fold.ne(i)].copy();te=d[fold.eq(i)].copy();repeat=tr.genus.value_counts();repeat=repeat[repeat.ge(2)].index
        tr=tr[tr.genus.isin(repeat)];te=te[te.genus.isin(repeat)]
        if len(tr)<200 or tr.genus.nunique()<20 or len(te)<30 or te.island_id.nunique()<5:continue
        cols=xs+ys;w=(1/tr.groupby('island_id').island_id.transform('size')).to_numpy();a=tr[cols].to_numpy(float);z=te[cols].to_numpy(float)
        mu=np.average(a,axis=0,weights=w);sd=np.sqrt(np.average((a-mu)**2,axis=0,weights=w))
        if (sd<=1e-10).any():continue
        a=(a-mu)/sd;z=(z-mu)/sd
        aw=pd.DataFrame(a*w[:,None],columns=cols,index=tr.index);g=aw.groupby(tr.genus).sum().div(pd.Series(w,index=tr.index).groupby(tr.genus).sum(),axis=0)
        a=a-g.reindex(tr.genus).to_numpy();z=z-g.reindex(te.genus).to_numpy()
        k=len(xs);X,Y=a[:,:k]*np.sqrt(w)[:,None],a[:,k:]*np.sqrt(w)[:,None]
        if np.linalg.matrix_rank(X)<k:continue
        def loss(keys):
            ix=[xs.index(k) for k in keys];est=np.linalg.lstsq(X[:,ix],Y,rcond=None)[0];e=(z[:,k:]-z[:,ix]@est)**2
            return pd.DataFrame(e,columns=ys,index=te.index).groupby(te.island_id).mean().mean().to_numpy()
        full=loss(xs);gain={n:loss([x for x in xs if x not in keys])-full for n,keys in groups.items()};scores.append((full,gain));held+=te.island_id.nunique()
    if not scores:return {'supported_folds':0}
    return {'supported_folds':len(scores),'held_islands_across_folds':int(held),'full_mse':dict(zip(ys,np.mean([a for a,b in scores],axis=0).tolist())),
      'unique_mse_gain':{n:{y:{'mean':float(z[:,i].mean()),'min':float(z[:,i].min()),'max':float(z[:,i].max()),'positive_folds':int((z[:,i]>0).sum())} for i,y in enumerate(ys)} for n in groups for z in [np.stack([b[n] for a,b in scores])]}}
def main(a):
    s,known,c,T,g=load_public_own(a);links=pd.read_csv(a.match);assert links.island_id.is_unique and set(links.no_lgm_connection)<={0,1}
    base=[k for z in v.GROUPS.values() for k in z]+v.b.PC+['abs_lat','effort','status_coverage','guild_coverage_other','log_native_other']
    q=attach(mk_full(c),g,s,T['reported']);out={'scope':'5 spatial folds whole blocks, no held outcome used for scaling or genus intercept; equal-island WLS, equal-island test MSE; anonymous aggregate predictions only. Exact prior 90% area and unique centroid match.','panels':[]}
    for name,d,ys,xs in [('count',q[q.known_n.ge(3)],['endemic_full','native_full'],base),('fraction',q[q.known_n.ge(3)],['endemic_fraction'],base+['native_full'])]+[(mode,attach(traits_carrier(known,c,T[mode],3),g,s,T[mode]),['endemic','functional'],base+['trait_coverage']) for mode in ('reported','strict')]:
        d=d.merge(links,on='island_id',validate='many_to_one');xs=xs+['no_lgm_connection'];r=cv(d,ys,xs,GROUPS);out['panels'].append({'name':name,'result':r});print(name,r['supported_folds'],r.get('unique_mse_gain',{}).get('past_connectivity'),flush=True)
    pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','match','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
