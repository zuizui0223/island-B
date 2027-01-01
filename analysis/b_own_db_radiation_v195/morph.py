"""Integrate verified adult bee morphology across public primary and Safeguard
sources; no inferred morphologies or unverified cross-species substitution.
Owner-only taxon/region joins; export pooled model moments and summaries."""
import argparse, gzip, hashlib, json, pathlib, re, sys
import pandas as pd
import numpy as np
from scipy.spatial.distance import cdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
for v in [188,189,190,191]:
    sys.path.insert(0,str(ROOT/f'b_own_db_radiation_v{v}'))
from pool import native,load_network,ident,fit,GEO,K
from matched_refresh import adequate

BIN=re.compile(r'^([A-Z][A-Za-z-]+)[ _]+([a-z][a-z-]+)(?:$|\s+\(|\s+[A-Z])')
def binom(s):
    x=BIN.match(str(s).strip())
    return ' '.join(x.groups()) if x and x.group(2) not in ('sp','spp','cf','aff','indet','unknown') else None

def source_traits(src):
    d=pd.read_csv(src/'bee_morphology_primary/Sup Table 4 Morphological Dataset Revised.csv',encoding='latin1',low_memory=False)
    d['name']=d.verbatimAcceptedNameUsage.map(binom)
    # Only unique full names within a source accepted GBIF ID can resolve
    # abbreviated names. No guessed initials or GBIF ID/name substitution.
    names=d[['acceptedNameUsageID','name']].dropna().drop_duplicates()
    names=names[names.acceptedNameUsageID.str.fullmatch('gbif:[0-9]+')]
    names=names[~names.acceptedNameUsageID.duplicated(keep=False)]
    d=d.merge(names.rename(columns={'name':'resolved'}),on='acceptedNameUsageID',how='left',validate='many_to_one')
    d['sex_norm']=d.sex.fillna('').str.lower().str.strip()
    d['type']=d.measurementType.map({'ITD':'itd','tongue length':'tongue'})
    d['value']=pd.to_numeric(d.measurementValue,errors='coerce')
    # Adult female/worker and unknown sex retained as separate sensitivity;
    # omit male, mixed/queen and community-weighted summaries.
    q=d[d.type.notna()&d.measurementUnit.eq('mm')&d.lifeStage.eq('adult')&d.sex_norm.isin(['f','female','female (assumed)','worker',''])&~d.valueSummary.fillna('').str.contains('community',case=False)&d.value.gt(0)&d.resolved.notna()&d.associatedReferences.notna()].copy()
    q=q[q.name.isna()|q.name.eq(q.resolved)]
    q=q[q.value.between(.05,60)]
    study=q.groupby(['resolved','type','associatedReferences']).value.median().reset_index()
    a=study.groupby(['resolved','type']).value.median().unstack()
    a.index.name='species'
    sf=pd.read_csv(src/'Safeguard_european_pollinators/bee_trait_20240922.csv',encoding='cp1252',sep=';',low_memory=False)
    sf['species']=sf.Species.map(binom)
    rows=[]
    for f in ['ITD','TongueLength']:
        val=pd.Series(np.nan,index=sf.index)
        # female before worker, actual positive n only; no male/queen.
        for sex in ['F','W']:
            v=pd.to_numeric(sf[f'{f}_{sex}_mm'].astype(str).str.replace(',','.',regex=False),errors='coerce')
            n=pd.to_numeric(sf[f'{f}_{sex}_n'].astype(str).str.replace(',','.',regex=False),errors='coerce')
            val=val.fillna(v.where(n.gt(0)&v.between(.05,60)))
        rows.append(pd.DataFrame({'species':sf.species,'type':'itd' if f=='ITD' else 'tongue','value':val}).dropna())
    b=pd.concat(rows).groupby(['species','type']).value.median().unstack()
    combined=pd.concat([a,b]).groupby(level=0).median()
    result={'primary':a,'safeguard':b,'combined':combined}
    info={'primary_raw_rows':len(d),'primary_qualified_rows':len(q),'primary_unique_source_ids':d.acceptedNameUsageID.nunique(),'unique_name_ids':len(names),'primary_study_medians':len(study),'safeguard_rows':len(sf),'sources':{}}
    for k,v in result.items():
        v['visitor_key']=[ident('visitor',s) for s in v.index]
        info['sources'][k]={'named_species':len(v),'itd':int(v.itd.notna().sum()),'tongue':int(v.tongue.notna().sum()),'joint':int(v[['itd','tongue']].notna().all(axis=1).sum())}
    return result,info

def network(p):
    n=native(p);l,oldreg,_=load_network(p,n,True)
    for f in ['v191_owner/alias_new.csv.gz','v192_owner/locality_new.csv.gz','v193_owner/all_new_links.csv.gz']:
        q=pd.read_csv(p/f,keep_default_na=False,dtype={'island_id':str});l=pd.concat([l,q[l.columns]],ignore_index=True)
    known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(oldreg.items()),columns=['visitor_key','guild'])]).drop_duplicates()
    known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)]
    reg=known.set_index('visitor_key').guild.to_dict()
    assert len(l[['island_id','plant_key','visitor_key']].drop_duplicates())==16581
    bees=l[l.visitor_key.map(reg).isin(['bombus','non_bombus_bees'])].drop_duplicates(['island_id','plant_key','visitor_key'])
    return n,l,reg,bees

def measure(n,bees,tr,cols,threshold=.5):
    t=tr.set_index('visitor_key')[cols].dropna()
    x=np.log(t);x=(x-x.mean())/x.std(ddof=0)
    # Profile backup: proportion of measured bee identities with at least
    # one distinct measured bee visitor nearby in trait space, per plant.
    prof=[]
    for (i,g,p),w in bees.groupby(['island_id','genus','plant_key']):
        keys=w.visitor_key.unique();v=x.reindex(keys).dropna().to_numpy()
        if len(v)<2 or len(v)/len(keys)<.5:continue
        dist=cdist(v,v)/np.sqrt(len(cols));np.fill_diagonal(dist,np.inf)
        prof.append((i,g,p,np.mean(dist.min(axis=1)<=threshold),np.mean(dist.min(axis=1)<=1.),len(v),len(v)/len(keys)))
    q=pd.DataFrame(prof,columns=['island_id','genus','plant_key','morph_backup','morph_backup1','n','cov'])
    out=[]
    for i,w in bees.groupby('island_id'):
        g=w.genus.unique()
        plants=n.loc[n.island_id.eq(i),'genus'].unique()
        prof_i=q[q.island_id.eq(i)]
        for f in [None]+list(set(g)&set(plants)):
            v=w if f is None else w[w.genus.ne(f)]
            keys=v.visitor_key.unique();m=x.reindex(keys).dropna();z=m.to_numpy()
            r={'morph_n':len(z),'morph_total':len(keys),'morph_cov':len(z)/max(len(keys),1)}
            if len(z)>=3:
                r['morph_fd']=float(2*np.var(z,axis=0,ddof=1).mean())
                r['morph_size']=float(np.mean(z[:,0]))
            s=prof_i if f is None else prof_i[prof_i.genus.ne(f)]
            r['morph_nprofiles']=len(s);r['morph_ngenera']=s.genus.nunique()
            if len(s)>=3 and s.genus.nunique()>=2:
                for c in ['morph_backup','morph_backup1']:
                    r[c]=float(s.groupby('genus')[c].mean().mean())
            if f is None:
                out.extend([dict(island_id=i,genus=g1,**r) for g1 in set(plants)-set(g)])
            else:out.append(dict(island_id=i,genus=f,**r))
    return pd.DataFrame(out),len(t),int(q.shape[0]),int(q.island_id.nunique())

def main(p,o):
    o.mkdir(parents=True,exist_ok=True);sources,receipt=source_traits(p/'v194_sources');n,l,reg,bees=network(p)
    receipt['network']={'bees':bees.visitor_key.nunique(),'bee_islands':bees.island_id.nunique(),'bee_edges':len(bees),'all_edges':16581}
    b=pd.read_csv(p/'v194_owner/private_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    results={};moments={};covs={}
    def add(k,z,y,c,x,inter=None):
        r,m=fit(z,y,c+x,inter,x+([':'.join(inter)] if inter else []));results[k]=r
        if m is not None:moments[k]=m
    for source,tr in sources.items():
        tr.to_csv(o/f'{source}_species_traits.csv.gz')
        for name,cols in [('itd',['itd']),('joint',['itd','tongue'])]:
            m,N,pr,pi=measure(n,bees,tr,cols);m.to_csv(o/f'{source}_{name}_context.csv.gz',index=False)
            d=b.merge(m,on=K,how='left',validate='many_to_one')
            k=f'{source}/{name}';covs[k]={'traits_available':N,'measured_profiles':pr,'profile_islands':pi,'measured_network_visitors':int(bees.visitor_key.isin(tr.dropna(subset=cols).visitor_key).groupby(bees.visitor_key).max().sum()),'coverage':{}}
            for lev in ['strict','moderate']:
                for panel in ['full','climate','dated','color_augmented']:
                    zz=d[d.panel.eq(panel)&adequate(d,lev)].copy()
                    if lev=='strict':zz=zz[zz.strict_portfolio]
                    y=['endemic_log']+(['native_log'] if panel=='full' else ['climate_log'])+(['split_density','BM','OU'] if panel=='dated' else [])+(['floral'] if panel=='color_augmented' else [])
                    for cut in [.3,.5]:
                        w=zz[zz.morph_n.ge(3)&zz.morph_cov.ge(cut)].copy()
                        c=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','pool_coverage','coverage','morph_cov','morph_n','morph_size']+([] if panel=='full' else ['mean_cells'])
                        z=w.dropna(subset=y+c+['pool_fd','morph_fd'])
                        key=f'{k}/{lev}/{panel}/{cut}'
                        covs[k]['coverage'][key]={'rows':len(z),'islands':z.island_id.nunique(),'blocks':z.block.nunique()}
                        add(key+'/morph',z,y,c,['morph_fd'])
                        add(key+'/guild_and_morph',z,y,c,['pool_fd','morph_fd'])
                        q=z.dropna(subset=['morph_backup','morph_backup1','local_backup'])
                        add(key+'/joint_backup',q,y,c+['local_backup'],['pool_fd','morph_fd','morph_backup'])
                        add(key+'/wide_backup',q,y,c+['local_backup'],['pool_fd','morph_fd','morph_backup1'])
                        if panel=='dated':
                            add(key+'/rate_conversion',z,['BM','OU'],c+['pool_fd','split_density','crown_age'],['morph_fd'],('morph_fd','split_density'))
    payload={'receipt':receipt,'coverage':covs,'results':results,'moments':moments}
    with gzip.open(o/'morph_replay.json.gz','wt') as f:json.dump(payload,f,allow_nan=False,separators=(',',':'),default=lambda x:int(x) if isinstance(x,np.integer) else float(x))
    print('receipt',json.dumps(receipt,default=str),'fits',len(moments),'attempts',len(results))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
