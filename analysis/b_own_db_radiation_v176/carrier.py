"""Fixed v175 pair roster, expanded source-backed floral observations and original positive interactions."""
import argparse,collections,hashlib,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v175'),str(ROOT/'b_own_db_radiation_v161')]
from restore_pairs import labels,source_traits,ident,fs_source
from parse_sources import species
def readmaster(p):
    with zipfile.ZipFile(p/'master.zip') as z:
        def read(name):return pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/'+name))),compression='gzip',low_memory=False)
        el=read('acquisition_status_by_species.csv.gz');e=read('all_species_trait_evidence.csv.gz')
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    s,k,_=labels(p/'chapter1_status_flora.csv.gz',eligible)
    n=s[s.origin_status.eq('native')][['island_id','species','genus']].drop_duplicates()
    return n,e
CMAP={'white':'white','cream':'white','yellow/orange':'yellow_orange','yellow':'yellow_orange','orange':'yellow_orange','blue/purple':'blue_purple','purple':'blue_purple','blue':'blue_purple','pink':'red_pink','red':'red_pink','red/pink':'red_pink','green/brown/inconspicuous':'green_brown_inconspicuous','green':'green_brown_inconspicuous','brown':'green_brown_inconspicuous'}
SMAP={'actinomorphic / radially symmetric':'actinomorphic','zygomorphic / bilaterally symmetric':'zygomorphic','asymmetric':'asymmetric'}
FMAP={'tubular':'tubular','funnel / trumpet-shaped':'funnel_trumpet','bell-shaped':'bell_campanulate','open / bowl / cup-shaped':'open_radial','bilabiate / two-lipped':'bilabiate','salverform':'salverform','urn-shaped':'urn_urceolate'}
DMAP={'composite head / capitulum':'composite_display','spike / elongated inflorescence':'raceme_spike_panicle','globose / spherical flower head':'globose_display'}
def floral(p,e,n):
    strict,a=source_traits(p/'master.zip')
    # Historical flora / monograph and GBIF species description records backed by
    # source evidence. No cultivation, Wikipedia, LLM labels or low confidence.
    v=e[e.source_backed.astype(str).str.lower().eq('true')&e.confidence.isin(['medium','high'])&e.evidence_type.eq('flora')&e.source_kind.isin(['flora_or_monograph','gbif_species_description'])&e.source_url.notna()&e.source_record_id.notna()&e.source_excerpt.notna()].copy()
    out={};rec={}
    for name,f,mp in [('color','flower_color',CMAP),('symmetry','flower_shape',SMAP),('form','flower_shape',FMAP),('display','flower_shape',DMAP)]:
        old={'color':'flower_primary_color','symmetry':'floral_symmetry','form':'floral_form'}.get(name)
        s=strict[old].dropna() if old else pd.Series(dtype=object)
        q=v[v.field.eq(f)].copy();q['norm']=q.value.map(mp);q=q.dropna(subset=['norm'])
        t=q.groupby('species').norm.agg(lambda x:(x.iloc[0],) if x.nunique()==1 else None).dropna()
        # Source-native standardized evidence takes precedence, no voting;
        # fill missing only if legacy flora is unambiguous. A disagreement is
        # explicitly counted, not averaged. Additional axis display in Pladias.
        if name=='display':
            with zipfile.ZipFile(p/'master.zip') as z:
                k=next(k for k in z.namelist() if 'pladias_czech_flora/trait_candidates' in k)
                dd=pd.read_csv(z.open(k),compression='gzip')
            dd=dd[dd.trait_name.eq('inflorescence_display')&dd.name_match_method.eq('accepted_name_exact')&dd.candidate_kind.eq('source_backed')&dd.evidence_scope.eq('species_direct')&dd.confidence.isin(['medium','high'])&dd.source_reliability.str.startswith(('A_','B_'),na=False)&dd.source_url.notna()&dd.source_record_id.notna()]
            def norm(x):
                a=json.loads(x) if x.startswith('[') else [x]
                return tuple(sorted(set(a))) if all(v in ['raceme_spike_panicle','composite_display','umbel_corymb','solitary','few_flowered'] for v in a) else None
            dd['norm']=dd.standardized_value.map(norm);s=dd.dropna(subset=['norm']).groupby('accepted_species').norm.agg(lambda x:x.iloc[0] if len(set(x))==1 else None).dropna()
        common=s.index.intersection(t.index);out[name+'_strict']=s.to_dict()
        # Broad floral form and symmetry are distinct; cannot infer one from other.
        union=pd.concat([s,t[~t.index.isin(s.index)]]);out[name]=union.to_dict()
        rec[name]={'strict_native_species':int(s.index.isin(n.species).sum()),'legacy_added_native_species':int((~t.index.isin(s.index)&t.index.isin(n.species)).sum()),'expanded_native_species':int(union.index.isin(n.species).sum()),'legacy_strict_disagreement':sum(not set(s[k])&set(t[k]) for k in common)}
    return out,rec
def diff(a,b):
    return 1-len(a&b)/len(a|b) if a and b else np.nan
def prep(d,registry):
    d=d.copy();d['guild']=d.visitor_key.map(registry).fillna('unresolved');return d
def profile(d):
    # distinct observed visitor identities (not visitation-frequency weights), study counts.
    out={}
    for s,q in d.groupby('species',sort=False):
        v=q[['visitor_key','guild']].drop_duplicates();c=v[v.guild.ne('unresolved')];cat=c.guild.value_counts()
        out[s]=(set(v.visitor_key),set(c.visitor_key),cat.to_dict(),q.study.nunique(),q.provider.nunique())
    return out
def pair_profiles(a,b,pre,mn,ms,trait):
    if a is None or b is None:return {}
    va,ca,ga,sa,pa=a;vb,cb,gb,sb,pb=b
    if min(len(va),len(vb))<mn or min(sa,sb)<ms:return {}
    o={pre+'_identity':diff(va,vb),pre+'_log_min_partners':np.log1p(min(len(va),len(vb))),pre+'_log_max_partners':np.log1p(max(len(va),len(vb))),pre+'_log_studies':np.log1p(min(sa,sb))}
    cv=min(len(ca)/len(va),len(cb)/len(vb))
    if cv>=.5 and min(len(ca),len(cb))>=mn:
        cats=set(ga)|set(gb);p=np.array([ga.get(k,0)/len(ca) for k in cats]);q=np.array([gb.get(k,0)/len(cb) for k in cats])
        o[pre+'_guild']=float(.5*((np.sqrt(p)-np.sqrt(q))**2).sum());o[pre+'_guild_set']=diff(set(ga),set(gb));o[pre+'_classified']=cv
    # Continuous measured pollinator traits, equal partner weights.
    xt=trait.loc[trait.index.intersection(va)];yt=trait.loc[trait.index.intersection(vb)]
    if len(xt)>=2 and len(yt)>=2:
        o[pre+'_bee_trait']=float(np.mean((xt.mean()-yt.mean())**2))
        o[pre+'_bee_n']=np.log1p(min(len(xt),len(yt)))
    return o
def fd(z,pre,trait):
    # Distinct nonfocal observed partners and flower-visitor links within region.
    if len(z)==0:return {}
    links=z[['species','visitor_key','guild']].drop_duplicates();v=links[['visitor_key','guild']].drop_duplicates();c=v[v.guild.ne('unresolved')]
    n=len(c);cl=links.guild.ne('unresolved').mean()
    if len(links)<10 or links.species.nunique()<2 or n<5 or cl<.5:return {}
    cat=c.guild.value_counts().to_numpy();d={pre:1-float((cat*(cat-1)).sum()/(n*(n-1))),pre+'_log_links':np.log1p(len(links)),pre+'_log_visitors':np.log1p(len(v)),pre+'_log_plants':np.log1p(links.species.nunique()),pre+'_classified':float(cl),pre+'_log_studies':np.log1p(z.study.nunique())}
    t=trait.loc[trait.index.intersection(v.visitor_key)]
    if len(t)>=5:d[pre+'_bee']=float(2*t.var(ddof=1).mean());d[pre+'_bee_n']=np.log1p(len(t));d[pre+'_bee_frac']=len(t)/len(v)
    return d
def assurance(p,n):
    # Source-specific AF_FS plus original Rodger native region exclusion/open.
    f=fs_source(p)['Autofertility_index_FS']
    path=p/'v176_sources/v163/S3_pc_publish.csv';assert hashlib.sha256(path.read_bytes()).hexdigest()=='38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a'
    d=pd.read_csv(path,encoding='latin1');assert len(d)==1528
    d['species']=d['genus.species'].map(species);a=np.array([x['auto.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')]);o=np.array([x['open.'+x['pc.comb.fec.var']+'.x'] for x in d.to_dict('records')])
    ok=np.isfinite(a)&np.isfinite(o)&(o>0)&(a>=0);assert ok.sum()==1504
    d['rodger']=np.nan;d.loc[ok,'rodger']=np.clip(a[ok]/o[ok],0,1)
    q=d[d.alien.eq('native')&d.species.notna()&d.rodger.notna()&d.study.notna()].groupby(['species','study']).rodger.median().groupby('species').median()
    z=pd.concat([f.rename('FS'),q.rename('Rodger')],axis=1);z['assurance_rank']=z.rank(pct=True).mean(axis=1)
    return z,{'FS_species':len(f),'Rodger_species':len(q),'rank_union_species':len(z),'native_rank_species':int(z.index.isin(n.species).sum())}
def main(p):
    pairs=pd.read_csv(p/'v175_pairs.csv.gz');assert len(pairs)==5424
    n,e=readmaster(p);F,fr=floral(p,e,n);ass,ar=assurance(p,n)
    names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda s:ident('plant',s));assert names.plant_key.is_unique
    def match(x):
        y=x.merge(names,on='plant_key',validate='many_to_one');return y[y.plant_genus.eq(y.genus)].drop(columns='plant_genus')
    s=p/'v176_network';glob=match(pd.read_csv(s/'global.csv.gz',keep_default_na=False));local=match(pd.read_csv(s/'local.csv.gz',keep_default_na=False,dtype={'island_id':str}))
    local=local.merge(n,on=['island_id','species','genus'],validate='many_to_one')
    gm=pd.concat([glob[['visitor_key','guild']],local[['visitor_key','guild']]]).drop_duplicates();gm=gm[~gm.guild.isin(['unresolved',''])];gm=gm[~gm.visitor_key.duplicated(keep=False)];registry=gm.set_index('visitor_key').guild.to_dict()
    glob=prep(glob,registry);local=prep(local,registry)
    traits=pd.read_csv(s/'visitor_traits.csv.gz').set_index('visitor_key');traits=traits[['itd','body_length']].where(lambda x:x>0).dropna();traits=np.log(traits);traits=(traits-traits.mean())/traits.std(ddof=0)
    print('matched',len(glob),len(local),'flora',fr,'assurance',ar,'traits',len(traits),flush=True)
    # Different evidence scopes: all positive flower visits/pollination claims;
    # strict explicit pollination GloBI records only (do not promote visitation).
    globp=profile(glob);pollp=profile(glob[glob.relation.eq('pollination')])
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str});rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])];Z=linkage(pdist(xyz),method='complete')
    # Aggregate globally documented positives per plant once.
    rows=[]
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
        q=pairs[pairs.protocol.eq('range'+str(dist))];nr=n.assign(region=n.island_id.map(rm));lr=local.assign(region=local.island_id.map(rm))
        for ri,z in q.groupby('region'):
            nn=nr[nr.region.eq(ri)];R=nn[['species','genus']].drop_duplicates();occ=nn.groupby('species').island_id.agg(set).to_dict()
            zz=lr[lr.region.eq(ri)];lp=profile(zz);proj=R.merge(glob,on=['species','genus'],validate='one_to_many')
            # Same-island, same-study networks support within-network contrasts,
            # never assume unobserved links are true absences.
            ls={k:profile(v) for k,v in zz.groupby(['island_id','study'])}
            bysp=collections.defaultdict(set)
            for k,d in ls.items():
                for sp in d:bysp[sp].add(k)
            ctx={}
            for g in z.genus.unique():
                c={**fd(proj[proj.genus.ne(g)],'FD_projected',traits),**fd(zz[zz.genus.ne(g)],'FD_local',traits)}
                oth=R[R.genus.ne(g)];a=oth.merge(ass,left_on='species',right_index=True,how='inner')
                for k in ['Rodger','assurance_rank']:
                    w=a.dropna(subset=[k])
                    if len(w)>=3 and w.genus.nunique()>=2:c[k]=w[k].mean();c[k+'_n']=np.log1p(len(w))
                ctx[g]=c
            for i,r in z.iterrows():
                a,b=r.pair_key.split('|');o=dict(index=int(i),**ctx[r.genus]);sa,sb=occ[a],occ[b];o['geo_jaccard']=diff(sa,sb);assert int(not sa&sb)==r.disjoint
                for k,d in F.items():
                    if a in d and b in d:o['flower_'+k]=diff(set(d[a]),set(d[b]))
                for k in ['color','form','symmetry','display']:
                    if 'flower_'+k in o:pass
                if 'flower_color' in o and 'flower_symmetry' in o:o['flower_color_symmetry']=(o['flower_color']+o['flower_symmetry'])/2
                if 'flower_color' in o and 'flower_form' in o:o['flower_color_form']=(o['flower_color']+o['flower_form'])/2
                for pre,prof,mn,ms in [('global',globp,2,1),('global_strict',globp,2,2),('pollination',pollp,2,1),('local',lp,2,1)]:
                    o.update(pair_profiles(prof.get(a),prof.get(b),pre,mn,ms,traits))
                v=[]
                for k in bysp[a]&bysp[b]:
                    w=pair_profiles(ls[k].get(a),ls[k].get(b),'same_network',2,1,traits)
                    if w:v.append(w)
                if v:
                    vv=pd.DataFrame(v);o.update(vv.mean().to_dict());o['same_network_n']=len(v)
                rows.append(o)
        print('regions complete',dist,len(rows),flush=True)
    results=pairs.join(pd.DataFrame(rows).set_index('index').sort_index(),validate='one_to_one');assert len(results)==5424 and results.geo_jaccard.notna().all()
    results.to_csv(p/'v176_pairs.csv.gz',index=False)
    out={'roster':{'rows':len(n),'native_species':n.species.nunique(),'islands':n.island_id.nunique()},'flower':fr,'assurance':ar,'global_native':{'claims':len(glob),'plants':glob.species.nunique(),'edges':len(glob[['species','visitor_key']].drop_duplicates())},'local_native':{'claims':len(local),'plants':local.species.nunique(),'islands':local.island_id.nunique(),'edges':len(local[['island_id','species','visitor_key']].drop_duplicates())},'network_source':json.loads((s/'receipt.json').read_text()),'panels':{}}
    axes=[k for k in results if k.startswith(('flower_','global_','local_','pollination_','same_network_','FD_projected','FD_local')) and not any(x in k for x in ['_log_','_classified','_n','_frac'])]
    for prot,d in results.groupby('protocol'):
        out['panels'][prot]={'total':len(d),'disjoint':int(d.disjoint.sum()),'axes':{k:{'rows':int(d[k].count()),'unique_pairs':d.loc[d[k].notna(),'pair_key'].nunique(),'disjoint':int(d.loc[d[k].notna(),'disjoint'].sum()),'regions':d.loc[d[k].notna(),'region'].nunique()} for k in axes}}
    (p/'v176_receipt.json').write_text(json.dumps(out,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
    print('carrier complete',flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);main(a.parse_args().private)
