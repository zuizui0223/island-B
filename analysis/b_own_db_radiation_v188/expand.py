"""Expand observed nonfocal portfolios while holding the v187 native outcomes fixed."""
import argparse, pathlib, hashlib, json, zipfile, re, sys, collections
import numpy as np
import pandas as pd
HERE=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'b_own_db_radiation_v187'))
from fit import fit,GEO
K=['island_id','genus']
C=['backup','retention','portfolio_FD','log_degree','log_studies','classified']
def ident(prefix,s):return hashlib.sha256((prefix+':'+s).encode()).hexdigest()
def binom(g,s):
    n=' '.join((g+' '+s).split())
    return n if re.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+',n) and n.split()[1] not in ('sp','spp','indet','unknown','cf','aff') else None
def native(p):
    with zipfile.ZipFile(p/'master.zip') as z:
        e=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',usecols=['accepted_species','angiosperm_analysis_eligible'])
    elig=set(e.loc[e.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    n=pd.read_csv(p/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status'],dtype={'island_id':str}).rename(columns={'accepted_species':'species'})
    n=n[n.origin_status.eq('native')&n.species.isin(elig)&n.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)].copy()
    n['genus']=n.species.str.split().str[0];n=n[['island_id','species','genus']].drop_duplicates()
    assert (len(n),n.species.nunique(),n.island_id.nunique())==(150531,51881,425)
    return n
def registry(g,l):
    r=pd.concat([g[['visitor_key','guild']],l[['visitor_key','guild']]]).drop_duplicates()
    r=r[~r.guild.isin(['unresolved',''])];r=r[~r.visitor_key.duplicated(keep=False)]
    return r.set_index('visitor_key').guild.to_dict()
def portfolio(l,reg):
    l=l.assign(guild=l.visitor_key.map(reg).fillna('unresolved'))
    keys=['island_id','species']
    a=l.groupby(keys).agg(studies=('study','nunique'),total=('visitor_key','nunique'))
    q=l[l.guild.ne('unresolved')][keys+['visitor_key','guild']].drop_duplicates()
    c=q.groupby(keys+['guild']).size().unstack(fill_value=0);k=c.sum(axis=1)
    a=a.join(pd.DataFrame({'degree':k,'backup':1-c.eq(1).sum(axis=1)/k,'retention':1-c.max(axis=1)/k,'portfolio_FD':1-(c*(c-1)).sum(axis=1)/(k*(k-1))}))
    a['classified']=a.degree/a.total
    a=a[a.degree.ge(2)&a.classified.ge(.5)].copy()
    a['log_degree']=np.log1p(a.degree);a['log_studies']=np.log1p(a.studies)
    return a.reset_index()
def context(n,lp,mp,mg):
    d=n.merge(lp,on=['island_id','species'],validate='one_to_one')
    a=d.groupby(K)[C].mean();a['nprofiles']=d.groupby(K).size();a['one']=1
    x=pd.concat([a,n.groupby(K).size().rename('total')],axis=1).fillna(0)
    b=x.groupby(level=0).transform('sum')-x
    out=b[(b.nprofiles>=mp)&(b.one>=mg)&(b.total>0)].copy()
    for col in C:out[col]/=out.one
    out['coverage']=out.nprofiles/out.total;out['nprofiles']=np.log1p(out.nprofiles);out['ngenera']=np.log1p(out.one)
    return out[C+['coverage','nprofiles','ngenera']].add_prefix('local_').reset_index()
# Source taxonomy family mappings; no classification of Hemiptera as another
# functional group, no assignment from flower phenotype. Existing registry
# overrides nothing; contradictory classifications become unresolved.
FAMILY={}
for guild,f in {
'non_bombus_bees':'Apidae Halictidae Megachilidae Andrenidae Colletidae Melittidae',
'lepidoptera':'Pieridae Hesperiidae Lycaenidae Nymphalidae Papilionidae Crambidae',
'diptera':'Sarcophagidae Syrphidae Tachinidae Ulidiidae Chloropidae Calliphoridae Tipulidae Bombyliidae Agromyzidae Lauxaniidae Milichiidae Drosophilidae Ephydridae',
'nonbee_hymenoptera':'Scoliidae Braconidae Sphecidae Ichneumonidae Chalcididae'
}.items():
    FAMILY.update({v:guild for v in f.split()})
def source(p,n,l):
    path=p/'v188_sources/cyrille.tsv'
    raw=path.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='79b0034491fe52055eae1edc917afcfbdad1dc4a'
    # GloBI formatted TSV has repeated headings, non-data rows, malformed
    # tab counts. Never shift fields or rescue unverified labels.
    lines=[x.split('\t') for x in raw.decode().splitlines()]
    head=lines[0];d=pd.DataFrame([v for v in lines[1:] if len(v)==len(head)],columns=head)
    d=d[d.Period.str.fullmatch(r'P\d+')&d.Date.str.fullmatch(r'\d{1,2}/\d{1,2}/\d{2,4}')&d.Site.str.fullmatch(r'G\d+')].copy()
    d['species']=[binom(x,y) for x,y in zip(d.Plant_genus,d.Plant_species)]
    d['visitor']=[binom(x,y) for x,y in zip(d.Insect_genus,d.Insect_species)]
    d=d.dropna(subset=['species','visitor'])
    d['guild']=d.Insect_family.map(FAMILY).fillna('unresolved')
    d.loc[d.Insect_genus.eq('Bombus'),'guild']='bombus'
    d['plant_genus']=d.species.str.split().str[0]
    # Config source explicitly labels Martinique; exact point in existing
    # island polygon confirmed using GSHHG. Do not assign other islands.
    island='gshhg_2.3.7_h_8ea75c5ed6daac3857f8'
    d['island_id']=island
    d['plant_key']=d.species.map(lambda x:ident('plant',x))
    d['visitor_key']=d.visitor.map(lambda x:ident('visitor',x))
    d['study']=ident('reference','10.1007/s10531-026-03395-9')
    d['provider']=ident('provider','globalbioticinteractions/cyrille2026')
    d['relation']='flower'
    a=d[['island_id','plant_genus','plant_key','visitor_key','guild','study','provider','relation','species']].drop_duplicates()
    b=a.merge(n,on=['island_id','species'],validate='many_to_one')
    cols=['island_id','plant_key','visitor_key']
    old=l[cols].drop_duplicates()
    m=b.merge(old,on=cols,how='left',indicator=True)
    add=m[m._merge.eq('left_only')].drop(columns='_merge')
    rec={'source_physical_lines':len(lines)-1,'strict_species_visit_rows':len(d),'species_pairs':int(a[cols].drop_duplicates().shape[0]),'native_species_pairs':int(b[cols].drop_duplicates().shape[0]),'already_observed_native_pairs':int(m[m._merge.eq('both')][cols].drop_duplicates().shape[0]),'new_native_pairs':int(add[cols].drop_duplicates().shape[0]),'new_native_plants':int(add.species.nunique()),'new_native_visitors':int(add.visitor_key.nunique()),'source_git_blob':'79b0034491fe52055eae1edc917afcfbdad1dc4a','source_sha256':hashlib.sha256(raw).hexdigest()}
    return add,rec
def main(p,out):
    n=native(p);names=n[['species','genus']].drop_duplicates().assign(plant_key=lambda x:x.species.map(lambda v:ident('plant',v)))
    def load(f):
        d=pd.read_csv(f,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
        return d[d.plant_genus.eq(d.genus)]
    g=load(p/'recovered_176/v176_network/global.csv.gz')
    l=load(p/'recovered_183/v183_network/local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
    old=portfolio(l,registry(g,l))
    extra,sr=source(p,n,l)
    plus=pd.concat([l,extra[l.columns]],ignore_index=True)
    updated=portfolio(plus,registry(g,plus))
    base=pd.read_csv(p/'recovered_187/v187_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    original=base.dropna(subset=['local_retention'])[K+[c for c in base if c.startswith('local_')]].drop_duplicates(K)
    control=context(n,old,10,5).merge(base[K].drop_duplicates(),on=K,validate='one_to_one')
    both=original.merge(control,on=K,suffixes=('_old','_rebuilt'))
    errs={c:float(np.max(np.abs(both[c+'_old']-both[c+'_rebuilt']))) for c in original if c.startswith('local_')}
    receipt={'native_species':n.species.nunique(),'native_islands':n.island_id.nunique(),'native_rows':len(n),'old_profiles':len(old),'updated_profiles':len(updated),'raw_matched_islands':l.island_id.nunique(),'source':sr,'baseline_rebuild':{'old_context_rows':len(original),'recovered_context_rows':len(control),'shared_rows':len(both),'max_abs':errs},'thresholds':{}}
    print('receipt',receipt,flush=True)
    same=(len(both)==len(original)==len(control) and max(errs.values())<1e-8)
    assert same, 'Recovery does not exactly reproduce v187 contexts; do not publish an incomparable expansion'
    base=base.drop(columns=[c for c in base if c.startswith('local_')])
    result={};mom={}
    for source_label,prof in [('existing',old),('expanded',updated)]:
      for mp,mg in [(10,5),(5,3),(3,2)]:
        tag=f'{source_label}/{mp}_{mg}'
        ctx=context(n,prof,mp,mg);d=base.merge(ctx,on=K,how='left',validate='many_to_one')
        receipt['thresholds'][tag]={'context_rows':len(ctx),'context_islands':ctx.island_id.nunique(),'context_plant_profiles':len(prof),'panels':{}}
        d['endemic_log']=np.log1p(d.endemic_n);d['log_n']=np.log(d.n_species);d['climate_log']=np.log1p(d.climate/.01);d['local_concentration']=1-d.local_retention
        if source_label=='expanded' and mp==3:d.to_csv(p/'v188_macro.csv.gz',index=False)
        for panel,w in d.groupby('panel'):
            # Documented_guild_set target is held out from main ecological
            # inference since the outcome is constructed from global links.
            if panel not in ['full','climate','dated','color_augmented','form_augmented','symmetry_augmented']:continue
            y=['endemic_log']+(['climate_log'] if panel!='full' else [])+(['floral'] if panel.endswith('augmented') else [])+(['split_density','BM','OU'] if panel=='dated' else [])
            x='local_concentration'
            cv=['local_'+k for k in ['log_degree','log_studies','classified','coverage','nprofiles']]
            ctrl=GEO+cv+['coverage']+([] if panel=='full' else ['mean_cells'])
            w=w.dropna(subset=ctrl+y+[x])
            receipt['thresholds'][tag]['panels'][panel]={'rows':len(w),'islands':w.island_id.nunique(),'blocks':w.block.nunique()}
            reduced=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','local_log_degree','local_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            for mode,terms,inter,focus in [('base',ctrl+[x],None,[x,'outer_gap','fragment','climate_heterogeneity']),('reduced',reduced+[x],None,[x]),('size_adjusted',ctrl+['log_n',x],None,[x]),('assurance',ctrl+[x,'assurance','assurance_n'],(x,'assurance'),[x,'assurance',x+':assurance']),('geographic_moderation',ctrl+[x],(x,'fragment'),[x,'fragment',x+':fragment'])]:
                k=f'{tag}/{panel}/{mode}';r,m=fit(w,y,terms,inter,focus);result[k]=r
                if m is not None:mom[k]=m
            print(tag,panel,receipt['thresholds'][tag]['panels'][panel],flush=True)
    out.mkdir(parents=True,exist_ok=True)
    default=lambda x:x.item()
    (out/'support.json').write_text(json.dumps(receipt,indent=2,default=default,allow_nan=False))
    (out/'models.json').write_text(json.dumps({'attempted':len(result),'fitted':len(mom),'models':result},indent=2,default=default,allow_nan=False))
    import gzip
    raw=gzip.compress(json.dumps(mom,default=default,separators=(',',':'),allow_nan=False).encode(),mtime=0)
    for i in range(0,len(raw),45000):(out/f'moments.gz.part{i//45000:02d}').write_bytes(raw[i:i+45000])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
