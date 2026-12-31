"""Range-size null decomposition and matched niche/segregation comparisons."""
import argparse,gzip,json,pathlib,sys
import numpy as np,pandas as pd
from scipy.stats import t
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v176'))
# This script is __main__; import existing v176 fit utilities by explicit path.
import importlib.util
spec=importlib.util.spec_from_file_location('v176_fit',ROOT/'b_own_db_radiation_v176'/'fit.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
BASE,eff,holm,stats=mod.BASE,mod.eff,mod.holm,mod.stats
FD=['FD_projected','FD_local']
ASS=['assurance_rank','ctx_AF_rank','ctx_genetic_selfing']
AXES=['flower_color','flower_color_augmented','global_guild','global_identity','climate_union','availability_residual','height_max','seed_mass_mean']
CONT={'climate_union','availability_residual','height_max','seed_mass_mean'}

def fit(d,y,x,inter=(),mode='row',yscale=True):
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[y]+x).copy()
    if mode=='within_pair':d=d[d.pair_key.map(d.pair_key.value_counts()).ge(2)].copy()
    n=len(d);nr=d.region.nunique();npair=d.pair_key.nunique();nb=d.block.nunique();ng=d.genus.nunique()
    rec=dict(n=n,unique_pairs=npair,regions=nr,blocks=nb,genera=ng,disjoint=int(d.disjoint.sum()),status='insufficient support')
    if n<max(70,4*(len(x)+len(inter))) or npair<30 or min(nb,ng)<8:return None,rec
    w=np.ones(n)
    if mode in ['pair','within_pair']:w=1/d.pair_key.map(d.pair_key.value_counts()).to_numpy()
    elif mode=='region':w=1/d.region.map(d.region.value_counts()).to_numpy()
    w=w/w.mean()
    def standard(a):
        mu=np.average(a,axis=0,weights=w);sd=np.sqrt(np.average((a-mu)**2,axis=0,weights=w))
        return mu,sd
    ar=d[x].to_numpy(float);mu,sd=standard(ar);keep=[a for a,s in zip(x,sd) if s>1e-10]
    if any(a not in keep or b not in keep for a,b in inter):rec['status']='constant interaction';return None,rec
    X=pd.DataFrame((d[keep].to_numpy(float)-mu[sd>1e-10])/sd[sd>1e-10],columns=keep)
    for a,b in inter:X[a+':'+b]=X[a]*X[b]
    yy=d[y].to_numpy(float);my,sy=standard(yy)
    if sy<1e-10:rec['status']='constant outcome';return None,rec
    if yscale:yy=(yy-my)/sy
    else:yy=yy-my
    if mode=='within_pair':
        # Equal pair weights are constant within each pair; demeaning is exact.
        h=d.pair_key.to_numpy()
        X=X-X.groupby(h).transform('mean')
        yy=yy-pd.Series(yy).groupby(h).transform('mean').to_numpy()
        X=X.loc[:,np.sqrt(np.mean(X.to_numpy()**2,axis=0))>1e-10]
        if any(a+':'+b not in X for a,b in inter):rec['status']='no within-pair interaction variation';return None,rec
        nfe=npair
    else:
        X.insert(0,'intercept',1.);nfe=0
    a=X.to_numpy(float);aw=a*np.sqrt(w[:,None]);yw=yy*np.sqrt(w);k=a.shape[1]
    if n-k-nfe<20 or k==0 or np.linalg.matrix_rank(aw)<k or np.linalg.cond(aw)>1e5:
        rec['status']='singular or sparse';return None,rec
    xx=aw.T@aw;xy=aw.T@yw;b=np.linalg.solve(xx,xy);score=a*((yy-a@b)*w)[:,None]
    meat={};clusters={}
    # stats() uses residual n-k; absorb fixed-effect df into its meat scaling.
    dfadj=(n-k)/(n-k-nfe)
    for name,g in [('block',d.block),('genus',d.genus),('intersection',d.block.astype(str)+'|'+d.genus.astype(str))]:
        v=pd.DataFrame(score).groupby(g.to_numpy()).sum().to_numpy();meat[name]=(v.T@v*dfadj).tolist();clusters[name]=len(v)
    m=dict(columns=X.columns.tolist(),n=n,pairs=npair,regions=nr,disjoint=rec['disjoint'],clusters=clusters,xx=xx.tolist(),xy=xy.tolist(),yy=float(yw@yw),meat=meat,geo_z0=float(-mu[x.index('geo_jaccard')]/sd[x.index('geo_jaccard')]) if 'geo_jaccard' in keep else 0.,geo_z1=float((1-mu[x.index('geo_jaccard')])/sd[x.index('geo_jaccard')]) if 'geo_jaccard' in keep else 0.,within_pair_fixed_effects=nfe)
    # stats() assumes each interaction's first-order coefficient exists. For
    # within-pair models no interactions are used.
    c=stats(m);infl={}
    for term in [x for x in X.columns if x in FD+ASS or ':' in x]:
        vals=[]
        for g in d.block.unique():
            ix=d.block.ne(g).to_numpy();aw0=aw[ix]
            if len(aw0)<max(60,k*3) or np.linalg.matrix_rank(aw0)<k:continue
            vals.append(float(np.linalg.lstsq(aw0,yw[ix],rcond=None)[0][X.columns.get_loc(term)]))
        infl[term]={'n':len(vals),'min':min(vals) if vals else None,'max':max(vals) if vals else None,'fraction_positive':float(np.mean(np.array(vals)>0)) if vals else None}
    rec.update(status='fit',coefficients=c,clusters=clusters,condition=float(np.linalg.cond(aw)),influence=infl)
    return m,rec

def main(p,out):
    d=pd.read_csv(p/'v179_occupancy_pairs.csv.gz');assert len(d)==5424
    receipt=json.loads((p/'v179_occupancy_receipt.json').read_text())
    result={};mom={};primary={};decomps=[]
    def add(key,w,y,x,inter=(),mode='row',yscale=True,family=None,terms=()):
        x=list(dict.fromkeys(x));m,r=fit(w,y,x,inter,mode,yscale);result[key]=r
        if m is not None:
            mom[key]=m
            if family:
                for term in terms:primary.setdefault(family,[]).append([key,term])
    def z(s):
        a=s.std(ddof=0);return (s-s.mean())/a if a>1e-10 else np.nan
    for prot,dd in d.groupby('protocol'):
        eligible=dd[dd.feasible_width.gt(0)].copy()
        for fd in FD:
            for ass in ASS:
                base=BASE+['n_islands',fd,fd+'_log_visitors',fd+'_log_plants',fd+'_classified',fd+'_log_studies',ass,ass+'_n']
                w=eligible.dropna(subset=base).copy()
                # Raw Jaccard = range-size-expected Jaccard + excess Jaccard.
                # No outcome standardization for this exact algebraic decomposition.
                for mode in (['row','region','pair','within_pair'] if ass=='assurance_rank' else ['row']):
                    keys=[]
                    for y in ['geo_jaccard','expected_jaccard','excess_jaccard']:
                        key=f'{prot}/{fd}/{ass}/{mode}/decomposition/{y}';keys.append(key)
                        add(key,w,y,base,mode=mode,yscale=False,family='excess_main' if ass=='assurance_rank' and mode=='row' and y=='excess_jaccard' else None,terms=[fd,ass])
                    if all(k in mom for k in keys):
                        for term in mom[keys[0]]['columns']:
                            a,b,c=[result[k]['coefficients'][term]['beta'] for k in keys]
                            assert np.isclose(a,b+c,atol=1e-8)
                        decomps.append(keys)
                    # Weighted conditional overlap deficit and fragmentation interaction.
                    for y in ['excess_uniform','excess_weighted']:
                        add(f'{prot}/{fd}/{ass}/{mode}/{y}',w,y,base,
                            inter=[('within_fragment',fd),('within_fragment',ass)] if mode!='within_pair' else [],mode=mode,
                            family='weighted_geometry' if ass=='assurance_rank' and mode=='row' and y=='excess_weighted' else None,
                            terms=[fd,ass,'within_fragment:'+fd,'within_fragment:'+ass])
                # Structural zeros are retained on the whole roster as sensitivity.
                if ass=='assurance_rank':
                    allw=dd.dropna(subset=base).copy();allw['all_excess']=allw.geo_jaccard-allw.expected_jaccard
                    add(f'{prot}/{fd}/{ass}/whole_roster/excess',allw,'all_excess',base)
                # Niche outcome and geography on EXACT same support: estimate components
                # and direct standardized differences, conditional on range sizes.
                if ass!='assurance_rank' and fd!='FD_projected':continue
                axes=AXES if ass=='assurance_rank' else ['flower_color_augmented','global_guild']
                for ax in axes:
                    bx=base+list(eff(ax))+['min_occupancy','max_occupancy']
                    ww=w.dropna(subset=[ax]+bx).copy()
                    if len(ww)<2:continue
                    ww['niche']=np.log1p(ww[ax]/.01) if ax in CONT else ww[ax]
                    ww['raw_minus_niche']=z(ww.geo_jaccard)-z(ww.niche)
                    ww['excess_minus_niche']=z(ww.excess_jaccard)-z(ww.niche)
                    ww['weighted_minus_niche']=z(ww.excess_weighted)-z(ww.niche)
                    for y in ['geo_jaccard','excess_jaccard','niche','raw_minus_niche','excess_minus_niche','weighted_minus_niche']:
                        add(f'{prot}/{fd}/{ass}/same_support/{ax}/{y}',ww,y,bx,yscale=not y.endswith('_minus_niche'),
                            family='niche_contrast' if y=='excess_minus_niche' and ass=='assurance_rank' and ax in ['flower_color','flower_color_augmented','global_guild','global_identity'] else None,terms=[fd,ass])
                    if ax in ['flower_color','flower_color_augmented','global_guild','global_identity']:
                        for gg in ['geo_jaccard','excess_weighted']:
                            add(f'{prot}/{fd}/{ass}/coupling/{ax}/{gg}',ww,'niche',bx+[gg],inter=[(gg,fd),(gg,ass)],
                                family='coupling' if gg=='excess_weighted' and ass=='assurance_rank' and ax in ['flower_color','global_guild'] else None,terms=[gg+':'+fd,gg+':'+ass])
    # Holm within the four declared tests/families; scopes and scales aren't independent evidence.
    for fam,items in primary.items():
        ps={k+'|'+term:result[k]['coefficients'][term]['p'] for k,term in items}
        for tag,v in holm(ps).items():
            k,term=tag.split('|');result[k]['coefficients'][term]['holm']=v
    receipt.update(models={'attempted':len(result),'fitted':len(mom)},holm_families=primary,decompositions=decomps)
    out.mkdir(exist_ok=True,parents=True)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
    def shard(obj,prefix):
        i=0;b={}
        def save(): (out/f'{prefix}_{i:03}.json.gz').write_bytes(gzip.compress(json.dumps(b,separators=(',',':'),allow_nan=False).encode(),mtime=0))
        for k,v in obj.items():
            a={**b,k:v}
            if b and len(gzip.compress(json.dumps(a,separators=(',',':'),allow_nan=False).encode()))>80000:save();i+=1;b={k:v}
            else:b=a
        if b:save()
    shard(result,'results');shard(mom,'moments')
    print(receipt['models'],flush=True)
    for k,v in result.items():
        if v['status']!='fit':continue
        if '/assurance_rank/' not in k:continue
        if ('/decomposition/' in k or k.endswith('/excess_weighted') or k.endswith('/excess_minus_niche')) and ('/row/' in k or '/same_support/' in k or '/within_pair/' in k):
            tt={x:{a:round(y[a],4) for a in ['beta','lower','upper','p','holm'] if a in y} for x,y in v['coefficients'].items() if x in FD+ASS or x.startswith('within_fragment:')}
            print(k,v['n'],v['unique_pairs'],v['regions'],tt,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.output)
