"""Fixed sister roster; compare conditional geography and niche dissimilarities on same support."""
import argparse,gzip,json,pathlib,sys
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v179'))
from fit import fit,BASE,eff,holm
PRIMARY=['flower_color_augmented','global_guild']
SECONDARY=['flower_symmetry_augmented','flower_form_augmented','flower_corolla_length_nhm','climate_union','availability_residual']
def z(x):
    sd=x.std(ddof=0);return (x-x.mean())/sd if sd>1e-10 else np.nan

def main(p,o):
    d=pd.read_csv(p/'v179_alpha_beta_pairs.csv.gz')
    C=pd.read_csv(p/'v181_context.csv.gz')
    assert len(d)==5424
    receipt=json.loads((o/'context_receipt.json').read_text())
    result={};mom={};families={};decomps=[];panels={}
    # Remove old alpha/beta columns so the v181 contexts are authoritative.
    d=d.drop(columns=[k for k in d if k.startswith(('projected_','local_')) and k in C.columns])
    def add(k,w,y,x,inter=(),mode='row',yscale=True,family=None,terms=()):
        x=list(dict.fromkeys(x));m,r=fit(w,y,x,inter,mode,yscale);result[k]=r
        if m is not None:
            mom[k]=m
            if family:
                families.setdefault(family,[]).extend([[k,t] for t in terms if t in r['coefficients']])
    for prot,d0 in d.groupby('protocol'):
        for scope,pre in [('projected','projected'),('nonlocal','nonlocal'),('matched','local'),('matched','sampled')]:
            c=C[C.scope.eq(scope)&C.protocol.eq(prot)].drop(columns=['block','scope','pair_rows','distance'])
            # Complete same support for direct/projection comparisons.
            w=d0.merge(c,on=['protocol','region','genus'],validate='many_to_one',how='inner')
            w=w[w.feasible_width.gt(0)].copy()
            w['scope_coverage']=w.islands/w.n_total_islands
            assert w.scope_coverage.between(0,1).all()
            tag=f'{prot}/{pre}'
            panels[tag]={'rows':len(w),'regions':w.region.nunique(),'blocks':w.block.nunique(),'pairs':w.pair_key.nunique()}
            # Main functional turnover beta and identity replacement separately.
            # Conditional excess beta is a sensitivity, NOT a separate independent result.
            for turnover in ['beta','excess_beta']:
                if pre!='projected' and turnover=='excess_beta':continue
                w['functional']=w[pre+'_'+turnover];w['taxonomic']=w[pre+'_identity']
                # Native plant turnover adjusts spatial sorting underlying the projection;
                # documented plant turnover additionally adjusts source-specific representation.
                core=BASE+['n_islands','scope_coverage','native_plant_turnover',pre+'_plant_turnover',pre+'_alpha',pre+'_mean_visitors',pre+'_mean_plants',pre+'_mean_classified','min_occupancy','max_occupancy','functional','taxonomic']
                for ass in ['assurance_rank','ctx_genetic_selfing','f_AF_rank_min']:
                    # Focal paired experimental support is reported even where no model fits.
                    if ass!='assurance_rank' and (pre!='projected' or turnover!='beta'):continue
                    w['assurance']=w[ass]
                    cov=core+['assurance']
                    if ass!='f_AF_rank_min':cov+=[ass+'_n']
                    it=[('functional','assurance'),('taxonomic','assurance')]
                    # Primary prediction: high assurance + functional conservation
                    # (low beta) => larger geography-minus-niche contrast;
                    # functional × assurance coefficient therefore negative.
                    base=f'{tag}/{turnover}/{ass}'
                    wg=w.dropna(subset=list(dict.fromkeys(cov+['excess_weighted']))).copy()
                    add(base+'/all/geography',wg,'excess_weighted',cov,it,
                        family='all_geography' if pre=='projected' and turnover=='beta' and ass=='assurance_rank' else None,terms=['functional:assurance','taxonomic:assurance'])
                    axes=PRIMARY+SECONDARY if pre=='projected' and turnover=='beta' and ass=='assurance_rank' else PRIMARY
                    for ax in axes:
                        bx=list(dict.fromkeys(cov+eff(ax)))
                        ww=w.replace([np.inf,-np.inf],np.nan).dropna(subset=bx+[ax,'excess_weighted']).copy()
                        if ww.empty:
                            ww['geo']=np.nan;ww['niche']=np.nan;ww['contrast']=np.nan
                        else:
                            ww['geo']=z(ww.excess_weighted)
                            raw=np.log1p(ww[ax]/.01) if ax in ['climate_union','availability_residual'] else ww[ax]
                            ww['niche']=z(raw);ww['contrast']=ww.geo-ww.niche
                        stamp=base+'/'+ax
                        modes=['row','region','pair'] if pre=='projected' and turnover=='beta' and ass=='assurance_rank' and ax in PRIMARY else ['row']
                        for mode in modes:
                            keys=[stamp+'/'+mode+'/'+y for y in ['geo','niche','contrast']]
                            for k,y in zip(keys,['geo','niche','contrast']):
                                add(k,ww,y,bx,it,mode,False,
                                    family='primary_contrast' if pre=='projected' and turnover=='beta' and ass=='assurance_rank' and ax in PRIMARY and mode=='row' and y=='contrast' else None,
                                    terms=['functional:assurance','taxonomic:assurance','functional','taxonomic'])
                            if all(k in mom for k in keys):
                                for term in mom[keys[0]]['columns']:
                                    a,b,c=[result[k]['coefficients'][term]['beta'] for k in keys]
                                    assert np.isclose(a-b,c,atol=1e-8)
                                decomps.append(keys)
                    # Same-pair direct comparison of climate and flower/visitor
                    # niche responses: eliminates cross-endpoint support differences.
                    if turnover=='beta' and ass=='assurance_rank' and pre in ['projected','nonlocal']:
                        for ax in PRIMARY:
                            bx=list(dict.fromkeys(cov+eff(ax)))
                            ww=w.replace([np.inf,-np.inf],np.nan).dropna(subset=bx+[ax,'climate_union','excess_weighted']).copy()
                            ww['geo']=z(ww.excess_weighted);ww['niche']=z(ww[ax]);ww['climate']=z(np.log1p(ww.climate_union/.01))
                            ww['geo_minus_niche']=ww.geo-ww.niche
                            ww['geo_minus_climate']=ww.geo-ww.climate
                            ww['climate_minus_niche']=ww.climate-ww.niche
                            stem=base+'/same_climate/'+ax
                            for y in ['geo','niche','climate','geo_minus_niche','geo_minus_climate','climate_minus_niche']:
                                add(stem+'/'+y,ww,y,bx,it,'row',False,
                                    family='same_climate_contrast' if pre=='projected' and y=='climate_minus_niche' else None,
                                    terms=['functional:assurance'])
                            for a,b,c in [('geo','niche','geo_minus_niche'),('geo','climate','geo_minus_climate'),('climate','niche','climate_minus_niche'),('geo_minus_niche','geo_minus_climate','climate_minus_niche')]:
                                keys=[stem+'/'+y for y in [a,b,c]]
                                if all(k in mom for k in keys):
                                    for term in mom[keys[0]]['columns']:
                                        x,y,zv=[result[k]['coefficients'][term]['beta'] for k in keys]
                                        assert np.isclose(x-y,zv,atol=1e-8)
                                    decomps.append(keys)
    for fam,items in families.items():
        for tag,val in holm({k+'|'+term:result[k]['coefficients'][term]['p'] for k,term in items}).items():
            k,term=tag.split('|');result[k]['coefficients'][term]['holm']=val
    receipt.update(models={'attempted':len(result),'fitted':len(mom)},holm_families=families,decompositions=decomps,informative_panels=panels)
    (o/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
    def shard(obj,prefix):
        i=0;b={}
        def save(): (o/f'{prefix}_{i:03}.json.gz').write_bytes(gzip.compress(json.dumps(b,separators=(',',':'),allow_nan=False).encode(),mtime=0))
        for k,v in obj.items():
            a={**b,k:v}
            if b and len(gzip.compress(json.dumps(a,separators=(',',':'),allow_nan=False).encode()))>75000:save();i+=1;b={k:v}
            else:b=a
        if b:save()
    shard(result,'results');shard(mom,'moments')
    print(receipt['models'],flush=True)
    for k,v in result.items():
        if not k.endswith(('/contrast','/geography')):continue
        if v['status']=='fit':
            print(k,v['n'],v['blocks'],{a:{b:round(v['coefficients'][a][b],4) for b in ['beta','lower','upper','p','holm'] if b in v['coefficients'][a]} for a in ['functional','functional:assurance','taxonomic','taxonomic:assurance']},flush=True)
        else:print(k,v,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);args=a.parse_args();main(args.private,args.out)
