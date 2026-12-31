"""Independent alpha/beta contributions on same island-sampled support."""
import argparse,pathlib,gzip,json
import numpy as np,pandas as pd
from fit import fit,BASE,eff,holm
def main(p,out):
    d=pd.read_csv(p/'v179_alpha_beta_pairs.csv.gz');assert len(d)==5424
    rec=json.loads((p/'v179_alpha_beta_receipt.json').read_text())
    r={};mom={};families={}
    def add(k,w,y,x,inter=(),mode='row',family=None,terms=()):
        m,v=fit(w,y,list(dict.fromkeys(x)),inter,mode,True);r[k]=v
        if m is not None:
            mom[k]=m
            if family:
                families.setdefault(family,[]).extend([[k,t] for t in terms if t in v['coefficients']])
    def z(x):
        s=x.std(ddof=0);return (x-x.mean())/s if s>1e-10 else np.nan
    for prot,d0 in d.groupby('protocol'):
        e=d0[d0.feasible_width.gt(0)].copy()
        # Same-support check for the apparent contradiction between projected and direct FD.
        a,b='FD_projected','FD_local';ass='assurance_rank'
        ac=[a,a+'_log_visitors',a+'_log_plants',a+'_classified',a+'_log_studies']
        bc=[b,b+'_log_visitors',b+'_log_plants',b+'_classified',b+'_log_studies']
        base=BASE+['n_islands',ass,ass+'_n'];w=e.dropna(subset=base+ac+bc)
        for y in ['excess_jaccard','excess_weighted']:
            for label,x in [('projected',ac),('local',bc),('joint',ac+bc)]:
                add(f'{prot}/common_scope/{label}/{y}',w,y,base+x)
        for scope in ['local','projected']:
            alpha,beta,gamma=[scope+'_'+x for x in ['alpha','beta','gamma']]
            cov=base+[scope+'_'+x for x in ['covered','log_islands','mean_visitors','mean_plants','mean_studies','mean_classified']]
            w=e.dropna(subset=cov+[alpha,beta,gamma]).copy()
            for mode in ['row','region','pair','within_pair']:
                for y in ['geo_jaccard','excess_jaccard','excess_weighted']:
                    add(f'{prot}/{scope}/{mode}/{y}/alpha_beta',w,y,cov+[alpha,beta],mode=mode,
                        family='geo_alpha_beta' if mode=='row' and y=='excess_weighted' else None,terms=[alpha,beta])
                if mode=='row':
                    add(f'{prot}/{scope}/{mode}/excess_weighted/gamma',w,'excess_weighted',cov+[gamma])
            # Test whether alpha (within island) and beta (between islands) are
            # independently related to the balance of geography and niche distances.
            for ax in ['flower_color_augmented','global_guild','global_identity','climate_union','availability_residual']:
                ww=w.dropna(subset=[ax]+eff(ax)).copy()
                if len(ww)<2:continue
                ww['niche']=np.log1p(ww[ax]/.01) if ax in ['climate_union','availability_residual'] else ww[ax]
                ww['difference']=z(ww.excess_weighted)-z(ww.niche)
                x=cov+[alpha,beta,'min_occupancy','max_occupancy']+eff(ax)
                for y in ['excess_weighted','niche','difference']:
                    add(f'{prot}/{scope}/matched/{ax}/{y}',ww,y,x,
                        family='contrast_alpha_beta' if y=='difference' and ax in ['flower_color_augmented','global_guild'] else None,terms=[alpha,beta])
    for fam,items in families.items():
        ps={k+'|'+t:r[k]['coefficients'][t]['p'] for k,t in items}
        for tag,v in holm(ps).items():
            k,t=tag.split('|');r[k]['coefficients'][t]['holm']=v
    rec.update(models={'attempted':len(r),'fitted':len(mom)},holm_families=families,decompositions=[])
    out.mkdir(exist_ok=True,parents=True);(out/'receipt.json').write_text(json.dumps(rec,indent=2,allow_nan=False))
    def shard(obj,prefix):
        i=0;b={}
        def save(): (out/f'{prefix}_{i:03}.json.gz').write_bytes(gzip.compress(json.dumps(b,separators=(',',':'),allow_nan=False).encode(),mtime=0))
        for k,v in obj.items():
            a={**b,k:v}
            if b and len(gzip.compress(json.dumps(a,separators=(',',':'),allow_nan=False).encode()))>80000:save();i+=1;b={k:v}
            else:b=a
        if b:save()
    shard(r,'results');shard(mom,'moments')
    print(rec['models'],flush=True)
    for k,v in r.items():
        if '/row/excess_weighted/' not in k and '/common_scope/' not in k and '/within_pair/excess_weighted/' not in k and not k.endswith('/difference'):continue
        if v['status']=='fit':
            tt={x:{a:round(y[a],4) for a in ['beta','lower','upper','p','holm'] if a in y} for x,y in v['coefficients'].items() if x.endswith(('_alpha','_beta','_gamma')) or x in ['FD_projected','FD_local','assurance_rank']}
            print(k,v['n'],v['regions'],v['unique_pairs'],tt,flush=True)
        else:print(k,v,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.output)
