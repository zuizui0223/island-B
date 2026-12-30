"""Additional owner-curated quantitative autofertility, and source-relative rank union.
Source AF indices and bagged/open ratios have different denominators; never average raw values.
"""
import argparse,pathlib,zipfile,json,hashlib,sys,re
import numpy as np,pandas as pd
from scipy.stats import spearmanr
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v166'))
from context import amounts,AUTO,K
from parse_sources import species
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def source_curated(p):
    with zipfile.ZipFile(p/'master.zip') as z:
        n=next(n for n in z.namelist() if 'razanajatovo_2016' in n and n.endswith('trait_candidates.csv.gz'))
        b=z.read(n);d=pd.read_csv(z.open(n),compression='gzip')
    t=d[d.trait_name.eq('autonomous_selfing_capacity')&d.name_match_method.eq('accepted_name_exact')&
        d.candidate_kind.eq('source_backed')&d.evidence_scope.eq('species_direct')&d.confidence.isin(['medium','high'])&
        d.source_reliability.str.startswith(('A_','B_'),na=False)&d.source_record_id.notna()&d.source_url.notna()].copy()
    def parse(v):
        try:a=np.array([float(x.strip()) for x in str(v).split(',')])
        except ValueError:return np.nan
        return float(np.median(a)) if len(a) and np.isfinite(a).all() and ((a>=0)&(a<=1)).all() else np.nan
    t['af_index']=t.raw_value.map(parse);t=t.dropna(subset=['af_index'])
    assert t.accepted_species.is_unique
    return t.rename(columns={'accepted_species':'species'})[['species','af_index']],{'member':n,'member_sha256':hashlib.sha256(b).hexdigest(),'source_rows':len(t),'source_status':'owner-curated source index; pending human review; original supplement not assumed verified','source_doi':'10.1038/ncomms13313','protocol':'autofertility index, species-level median of curated numeric indices; not equated to bagged/open'}
def rodger(p):
    f=p/'v163_glopl'/'S3_pc_publish.csv';assert sha(f)=='38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a'
    d=pd.read_csv(f,encoding='latin1');assert len(d)==1528
    d['sp']=d['genus.species'].map(species)
    a=np.array([x['auto.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')])
    o=np.array([x['open.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')])
    ok=np.isfinite(a)&np.isfinite(o)&(o>0)&(a>=0);assert ok.sum()==1504
    d[AUTO]=np.nan;d.loc[ok,AUTO]=np.clip(a[ok]/o[ok],0,1)
    # Exact species only, source observed in native region.
    t=d[d.alien.eq('native')&d.sp.notna()&d[AUTO].notna()&d.study.notna()].copy()
    z=t.rename(columns={'sp':'species'}).groupby(['species','study'],as_index=False)[AUTO].median().groupby('species',as_index=False)[AUTO].median()
    return z,{'source_sha256':sha(f),'original_native_rows':len(t),'species':len(z),'source_studies':int(t.study.nunique())}
def context(native,keys,tab,value,prefix,other=None):
    # No fabricated study counts: rank/curated species-level sources are already
    # species means. Count and source composition of nonfocal measured species.
    d=native[K+['species']].merge(tab,on='species',validate='many_to_one')
    stat=d.groupby(K).agg(n=(value,'size'),s=(value,'sum'))
    tot=stat.groupby(level=0).agg(n=('n','sum'),s=('s','sum'),g=('n','size'))
    ix=pd.MultiIndex.from_frame(keys[K]);i=keys.island_id
    n=i.map(tot.n).fillna(0).to_numpy()-stat.n.reindex(ix).fillna(0).to_numpy()
    s=i.map(tot.s).fillna(0).to_numpy()-stat.s.reindex(ix).fillna(0).to_numpy()
    g=i.map(tot.g).fillna(0).to_numpy()-stat.n.reindex(ix).notna().to_numpy()
    ok=(n>=3)&(g>=2);z=keys.loc[ok,K].copy()
    z[value]=s[ok]/n[ok];z[prefix+'_log_species']=np.log1p(n[ok])
    if other:
        for k in other:
            x=d.groupby(K)[k].sum();v=i.map(x.groupby(level=0).sum()).fillna(0).to_numpy()-x.reindex(ix).fillna(0).to_numpy()
            z[prefix+'_'+k]=v[ok]/n[ok]
    return z,{'native_species':int(d.species.nunique()),'native_species_island_rows':len(d),'keys':len(z),'islands':int(z.island_id.nunique()),'genera':int(z.genus.nunique())}
def main(p):
    dest=p/'v168_context';dest.mkdir(exist_ok=True)
    n=pd.read_csv(p/'v161_carrier'/'native.csv.gz',dtype={'island_id':str})
    k=pd.read_csv(p/'v161_carrier'/'known.csv.gz',dtype={'island_id':str})[K].drop_duplicates().reset_index(drop=True)
    af,a=source_curated(p);rd,b=rodger(p)
    # Rank each source on all original species before matching to island flora.
    # Midrank scaling preserves order and does not equate denominators.
    af['r_af']=af.af_index.rank(method='average',pct=True)
    rd['r_rodger']=rd[AUTO].rank(method='average',pct=True)
    z=af.merge(rd,on='species',how='outer',validate='one_to_one')
    ov=z.dropna(subset=['r_af','r_rodger'])
    rho=float(spearmanr(ov.af_index,ov[AUTO]).statistic) if len(ov)>2 else None
    z['assurance_rank']=z[['r_af','r_rodger']].mean(axis=1)
    z['AF_supplied']=z.r_af.notna().astype(float);z['Rodger_supplied']=z.r_rodger.notna().astype(float)
    z['both_supplied']=(z.AF_supplied*z.Rodger_supplied)
    rec={'curated_AF':a,'rodger_exact':b,'overlap_species':len(ov),'overlap_spearman':rho,
         'union_species':len(z),'union_rank_definition':'average source-relative percentile across available species assays; not an estimated ratio, not independent replication of overlapping studies','contexts':{}}
    for name,tab,value,pref,extra in [('curated_AF',af,'af_index','af',None),('rodger_exact',rd,AUTO,'rd',None),
      ('rank_union',z,'assurance_rank','rank',['AF_supplied','Rodger_supplied','both_supplied'])]:
        out,au=context(n,k,tab,value,pref,extra);out.to_csv(dest/(name+'.csv.gz'),index=False);rec['contexts'][name]=au
    (dest/'receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);main(pathlib.Path(p.parse_args().private))
