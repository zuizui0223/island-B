"""Integrate source-coded autofertility (binary AF) without treating it as a raw assay."""
import argparse,gzip,hashlib,json,pathlib,sys
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v179'))
from fit import fit,BASE,eff,holm
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v180'))
from calibrate import readmaster
from parse_sources import species
def z(x):
    a=x.std(ddof=0);return (x-x.mean())/a if a>1e-10 else np.nan
def main(p,o):
    folder=p/'v182_sources';src=folder/'threatened_AF_2633_upload.xlsx'
    raw=pd.read_excel(src,'PL_data');assert len(raw)==2633
    pin=json.loads((folder/'receipt.json').read_text());assert hashlib.sha256(src.read_bytes()).hexdigest()==pin[src.name]['sha256']
    raw['species']=raw.Species_accepted_names.map(lambda x:species(str(x).replace('_',' ')))
    raw['code']=raw.AF.map({'yes':1.,'no':0.})
    q=raw.dropna(subset=['species','code'])
    agg=q.groupby('species').code.agg(['nunique','first'])
    s=agg[agg['nunique'].eq(1)]['first']
    # Source AF reflects exclusion/supplement ratio >=.2 OR author description.
    # No numerical assay ratio appears in this file; do not convert to continuous AF.
    n,_=readmaster(p);d=pd.read_csv(p/'v179_alpha_beta_pairs.csv.gz')
    target=set(x for k in d.pair_key.unique() for x in k.split('|'))
    pair=np.array([[s.get(x,np.nan) for x in k.split('|')] for k in d.pair_key])
    d['coded_AF_n']=np.isfinite(pair).sum(axis=1)
    both=d.coded_AF_n.eq(2)
    d['coded_AF_min']=np.where(both,pair.min(axis=1),np.nan)
    d['coded_AF_max']=np.where(both,pair.max(axis=1),np.nan)
    d['coded_AF_mean']=np.where(both,pair.mean(axis=1),np.nan)
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    a=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(a[:,0])*np.cos(a[:,1]),np.cos(a[:,0])*np.sin(a[:,1]),np.sin(a[:,0])]
    Z=linkage(pdist(xyz),method='complete')
    rows=[]
    for dist in [250,500]:
        rmap=geo.set_index('island_id').assign(region=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')).region.map(lambda x:f'{dist}:{x}')
        nr=n.assign(region=n.island_id.map(rmap)).drop_duplicates(['region','species','genus'])
        nr['af']=nr.species.map(s)
        for ri,dd in d[d.protocol.eq('range'+str(dist))].groupby('region'):
            qq=nr[nr.region.eq(ri)].dropna(subset=['af'])
            for g,gg in dd.groupby('genus'):
                a=qq[qq.genus.ne(g)]
                if len(a)>=3 and a.genus.nunique()>=2:rows.append({'protocol':'range'+str(dist),'region':ri,'genus':g,'ctx_coded_AF':float(a.af.mean()),'ctx_coded_AF_n':len(a)})
    C=pd.DataFrame(rows)
    d=d.merge(C,on=['protocol','region','genus'],how='left',validate='many_to_one')
    context=pd.read_csv(p/'v181_context.csv.gz');c=context[context.scope.eq('projected')].drop(columns=['block','scope','pair_rows','distance'])
    d=d.drop(columns=[x for x in d if x.startswith('projected_') and x in c])
    d=d.merge(c,on=['protocol','region','genus'],validate='many_to_one')
    d['scope_coverage']=d.islands/d.n_total_islands
    d.to_csv(p/'v182_af_coded_pairs.csv.gz',index=False)
    receipt={'source_sha256':pin[src.name]['sha256'],'records':len(raw),'coded_records_exact_binomial':len(q),'unambiguous_species':len(s),'conflicting_species':int(agg['nunique'].gt(1).sum()),'native_species':int(s.index.isin(n.species).sum()),'focal_species':len(set(s.index)&target),'paired_support':{},'source_definition':'Binary AF: ratio bagged/supplemented >=0.2 or author-stated information; not a numeric direct experiment','acquisition':pin}
    result={};mom={};families={};decomps=[]
    def add(k,w,y,x,it=(),scale=True,fam=None,terms=()):
        m,r=fit(w,y,list(dict.fromkeys(x)),it,'row',scale);result[k]=r
        if m is not None:
            mom[k]=m
            if fam:families.setdefault(fam,[]).extend([[k,t] for t in terms if t in r['coefficients']])
    for prot,dd in d.groupby('protocol'):
        w=dd[dd.feasible_width.gt(0)].copy()
        old=dd.f_AF_rank_min.notna();new=dd.coded_AF_min.notna()
        rec={'rows':len(dd),'old_both_numeric_rows':int(old.sum()),'new_both_binary_rows':int(new.sum()),'new_both_not_old':int((new&~old).sum()),'new_both_unique_pairs':dd.loc[new,'pair_key'].nunique(),'new_both_blocks':dd.loc[new,'block'].nunique(),'informative_new_both_rows':int(w.coded_AF_min.notna().sum()),'informative_ctx_rows':int(w.ctx_coded_AF.notna().sum())}
        for ax in ['flower_color_augmented','global_guild','climate_union']:
            b=w[w.coded_AF_min.notna()&w[ax].notna()]
            rec[ax]={'focal_rows':len(b),'pairs':b.pair_key.nunique(),'blocks':b.block.nunique()}
        receipt['paired_support'][prot]=rec
        w['functional']=w.projected_beta;w['taxonomic']=w.projected_identity
        core=BASE+['n_islands','scope_coverage','native_plant_turnover','projected_plant_turnover','projected_alpha','projected_mean_visitors','projected_mean_plants','projected_mean_classified','min_occupancy','max_occupancy','functional','taxonomic']
        # Test community indicator against previous continuous experimental index
        # on EXACT identical rows, same predictors and coverage adjustment.
        for mode in ['coded_context','numeric_context','focal_binary']:
            if mode=='focal_binary':
                w['assurance']=w.coded_AF_min;w['assurance_n']=w.coded_AF_max
                base=core+['assurance','assurance_n']; ww=w.copy()
            else:
                ww=w.dropna(subset=['ctx_coded_AF','assurance_rank','ctx_coded_AF_n','assurance_rank_n']).copy()
                ww['assurance']=ww.ctx_coded_AF if mode=='coded_context' else ww.assurance_rank
                # Adjust both measurement-support counts in both scopes.
                base=core+['assurance','ctx_coded_AF_n','assurance_rank_n']
            it=[('functional','assurance'),('taxonomic','assurance')]
            stem=f'{prot}/{mode}'
            add(stem+'/all/geography',ww,'excess_weighted',base,it)
            for ax in ['flower_color_augmented','global_guild','climate_union']:
                bx=base+eff(ax)
                ww0=ww.replace([np.inf,-np.inf],np.nan).dropna(subset=bx+[ax,'excess_weighted']).copy()
                ww0['geo']=z(ww0.excess_weighted);ww0['niche']=z(np.log1p(ww0[ax]/.01) if ax=='climate_union' else ww0[ax]);ww0['contrast']=ww0.geo-ww0.niche
                keys=[stem+'/'+ax+'/'+y for y in ['geo','niche','contrast']]
                for key,y in zip(keys,['geo','niche','contrast']):
                    add(key,ww0,y,bx,it,False,'coded_primary' if mode=='coded_context' and y=='contrast' else None,['functional:assurance'])
                if all(k in mom for k in keys):decomps.append(keys)
    for fam,items in families.items():
        for k,v in holm({key+'|'+t:result[key]['coefficients'][t]['p'] for key,t in items}).items():
            kk,t=k.split('|');result[kk]['coefficients'][t]['holm']=v
    receipt.update(models={'attempted':len(result),'fitted':len(mom)},decompositions=decomps,holm_families=families)
    (o/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False,default=lambda x:x.item()))
    def shard(x,k):
        a={};i=0
        def save():(o/f'{k}_{i:03}.json.gz').write_bytes(gzip.compress(json.dumps(a,separators=(',',':'),allow_nan=False).encode(),mtime=0))
        for name,v in x.items():
            b={**a,name:v}
            if a and len(gzip.compress(json.dumps(b,separators=(',',':'),allow_nan=False).encode()))>75000:save();i+=1;a={name:v}
            else:a=b
        if a:save()
    shard(result,'results');shard(mom,'moments')
    print(json.dumps(receipt,indent=2,default=lambda x:x.item()),flush=True)
    for k,v in result.items():
        if not k.endswith(('/contrast','/geography')):continue
        print(k,v['n'],v.get('blocks'),v['status'],None if v['status']!='fit' else {q:round(v['coefficients']['functional:assurance'][q],4) for q in ['beta','lower','upper','p','holm'] if q in v['coefficients']['functional:assurance']},flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);args=a.parse_args();main(args.private,args.out)
