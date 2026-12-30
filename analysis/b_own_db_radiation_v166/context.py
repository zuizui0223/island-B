"""Whole-ledger, nonfocal-genus context: directly measured, projected documentary and trait proxy kept separate."""
import pathlib,sys,argparse,json,zipfile
import pandas as pd,numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v165'))
from expand import local_assays,networks
from sources import a,assay,additional_network,emln,receipt
from emln import read as previous_emln
from globi_source import ident
from carrier import K
AUTO=a.AUTO;PL=a.PL;FD='partner_guild_fd'
FD_E=['fd_log_links','fd_log_plants','fd_classified_fraction','fd_log_studies','fd_log_visitors']
def audit(x):
    return {'rows':len(x),'islands':int(x.island_id.nunique()),'genera':int(x.genus.nunique())}
def coverage(q,d):
    return {**audit(d),'fraction_of_keys':len(d)/len(q)}
def amounts(t,keys,key,prefix):
    """Same equal-study then equal-species measure as v163, vectorized whole-ledger."""
    d=t.dropna(subset=[key]).groupby(K+['species','study'],as_index=False)[key].median()
    z=d.groupby(K+['species'],as_index=False)[key].median()
    gf=z.groupby(K)[key].agg(['size','sum']);tf=gf.groupby(level=0).agg(['sum','count'])
    ix=pd.MultiIndex.from_frame(keys[K]);ii=keys.island_id
    n=ii.map(tf['size']['sum']).fillna(0).to_numpy()-gf['size'].reindex(ix).fillna(0).to_numpy()
    s=ii.map(tf['sum']['sum']).fillna(0).to_numpy()-gf['sum'].reindex(ix).fillna(0).to_numpy()
    ng=ii.map(tf['size']['count']).fillna(0).to_numpy()-gf['size'].reindex(ix).notna().to_numpy()
    ds=d[K+['study']].drop_duplicates()
    st=ds.groupby('island_id').study.nunique();exclusive=ds[ds.groupby(['island_id','study']).study.transform('size').eq(1)].groupby(K).size()
    nst=ii.map(st).fillna(0).to_numpy()-exclusive.reindex(ix).fillna(0).to_numpy()
    ok=(n>=3)&(ng>=2);q=keys.loc[ok,K].copy()
    q[key]=s[ok]/n[ok];q[prefix+'_log_species']=np.log1p(n[ok]);q[prefix+'_log_studies']=np.log1p(nst[ok])
    return q
def guild_union(raw,site):
    # One exact positive pair; conflicting known classifications unresolved.
    keys=(['island_id'] if site else [])+['visitor_key']
    k=(['island_id'] if site else [])+['plant_genus','plant_key','visitor_key']
    g=raw.loc[~raw.guild.isin(['','unresolved']),keys+['guild']].drop_duplicates()
    g=g[~g.duplicated(keys,keep=False)]
    return raw[k].drop_duplicates().merge(g,on=keys,how='left',validate='many_to_one')
def fd_one(e,claims,keys):
    # All metrics after removing every plant of focal genus. Vectorized
    # subtraction of partners/studies supported exclusively by focal genus.
    if len(e)<20 or e.plant_genus.nunique()<2:return None
    gg=keys.genus
    sub=lambda v:gg.map(v).fillna(0).to_numpy()
    n=len(e)-sub(e.groupby('plant_genus').size())
    p0=e[['plant_genus','plant_key']].drop_duplicates();np0=len(p0)-sub(p0.groupby('plant_genus').size())
    ng=e.plant_genus.nunique()-gg.isin(e.plant_genus).to_numpy().astype(int)
    known=e[e.guild.notna()];nk=len(known)-sub(known.groupby('plant_genus').size())
    vg=known[['plant_genus','visitor_key','guild']].drop_duplicates()
    vv=vg[['visitor_key','guild']].drop_duplicates()
    cats=vv.guild.value_counts();exc=vg[vg.groupby('visitor_key').visitor_key.transform('size').eq(1)]
    exc=exc.groupby(['plant_genus','guild']).size().unstack(fill_value=0).reindex(columns=cats.index,fill_value=0)
    if len(cats)==0:return None
    cc=cats.to_numpy()[None,:]-exc.reindex(gg).fillna(0).to_numpy()
    nv=cc.sum(1)
    allv=e[['plant_genus','visitor_key']].drop_duplicates()
    ec=allv[allv.groupby('visitor_key').visitor_key.transform('size').eq(1)]
    nall=allv.visitor_key.nunique()-sub(ec.groupby('plant_genus').size())
    cs=claims[['plant_genus','study']].drop_duplicates()
    csx=cs[cs.groupby('study').study.transform('size').eq(1)]
    ns=cs.study.nunique()-sub(csx.groupby('plant_genus').size())
    ok=(n>=20)&(np0>=5)&(ng>=2)&(nk>=10)&(nv>=5)&(nk>=.5*n)&(nall>=5)
    if not ok.any():return None
    q=keys.loc[ok,K].copy()
    q[FD]=1-(cc[ok]*(cc[ok]-1)).sum(1)/(nv[ok]*(nv[ok]-1))
    q['fd_log_links']=np.log1p(n[ok]);q['fd_log_plants']=np.log1p(np0[ok]);q['fd_classified_fraction']=nk[ok]/n[ok];q['fd_log_studies']=np.log1p(ns[ok]);q['fd_log_visitors']=np.log1p(nall[ok])
    assert q[FD].between(0,1).all()
    return q
def fd_context(raw,keys,native,project):
    if project:
        e=guild_union(raw,False);claims=raw[['plant_genus','plant_key','study']].drop_duplicates()
        ei=e.groupby('plant_key',sort=False).indices;ci=claims.groupby('plant_key',sort=False).indices
        eg={i:t for i,t in native.groupby('island_id',sort=False)}
    else:
        e=guild_union(raw,True);claims=raw[['island_id','plant_genus','plant_key','study']].drop_duplicates()
        eg={i:t for i,t in e.groupby('island_id',sort=False)}
        cg={i:t for i,t in claims.groupby('island_id',sort=False)}
    acc=[];edge_n=0;isls=0;maxe=0
    for i,kk in keys.groupby('island_id',sort=False):
        if i not in eg:continue
        if project:
            plants=eg[i][['plant_key','genus']].rename(columns={'genus':'plant_genus'})
            # Positive source pairs projected only to native flora: NOT local record.
            def get(d,ix):
                pp=[ix[k] for k in plants.plant_key if k in ix]
                return plants.merge(d.iloc[np.concatenate(pp)] if pp else d.iloc[:0],on=['plant_key','plant_genus'],validate='one_to_many')
            ed=get(e,ei);cr=get(claims,ci)
        else:ed=eg[i];cr=cg[i]
        edge_n+=len(ed);isls+=int(len(ed)>0);maxe=max(maxe,len(ed))
        v=fd_one(ed,cr,kk)
        if v is not None:acc.append(v)
    out=pd.concat(acc,ignore_index=True) if acc else pd.DataFrame(columns=K+[FD]+FD_E)
    return out,{'distinct_edges':edge_n,'islands_with_edges':isls,'max_edges_per_island':maxe,**coverage(keys,out)}
def trait_rows(p,native,keys,autod):
    # Reported channel only; exact SC and SI, not "likely" and not inferred.
    with zipfile.ZipFile(p/'master.zip') as z:
        d=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/all_species_trait_value_channels.csv.gz'))),compression='gzip')
    sc=d[d.field.eq('self_incompatibility')&d.reported_value.isin(['SC','SI'])][['species','reported_value']].copy()
    assert not sc.species.duplicated().any();sc['compatibility_proxy']=sc.reported_value.eq('SC').astype(float)
    sc['study']='reported_species_channel'
    s=native.merge(sc[['species','study','compatibility_proxy']],on='species',validate='many_to_one')
    xx=amounts(s,keys,'compatibility_proxy','sc').drop(columns='sc_log_studies')
    # Calibration diagnostic at species level (not a new independent assay).
    real=autod.groupby(['species','study'])[AUTO].mean().groupby('species').median().rename(AUTO).reset_index()
    z=real.merge(sc,on='species');z['genus']=z.species.str.split().str[0]
    # Grouped genus-held-out prediction vs training mean, never treating SC as actual autonomy.
    import hashlib
    z['fold']=z.genus.map(lambda g:int(hashlib.sha256(g.encode()).hexdigest(),16)%5)
    loss=[];stats=[]
    for i in range(5):
        tr=z[z.fold.ne(i)];te=z[z.fold.eq(i)]
        if te.empty or tr.compatibility_proxy.nunique()!=2:continue
        mu=tr[AUTO].mean();est=tr.groupby('compatibility_proxy')[AUTO].mean()
        loss.append((float(((te[AUTO]-mu)**2).mean()),float(((te[AUTO]-te.compatibility_proxy.map(est))**2).mean())))
    for k,t in z.groupby('reported_value'):
        stats.append({'state':k,'species':len(t),'mean_measured_auto':float(t[AUTO].mean())})
    return xx,{'reported_SC_SI_species':len(sc),'native_species':int(s.species.nunique()),'native_species_island_rows':len(s),'overlap_measured_species':len(z),'overlap_genera':int(z.genus.nunique()),'grouped_CV_folds':len(loss),'mean_baseline_mse':float(np.mean([v[0] for v in loss])) if loss else None,'mean_SC_mse':float(np.mean([v[1] for v in loss])) if loss else None,'by_state':stats}
def main(p,global_only=False):
    c=p/'v161_carrier';s=p/'v161_sources';dest=p/('v166_context_globalonly' if global_only else 'v166_context');dest.mkdir(exist_ok=True)
    native=a.net.read(c/'native.csv.gz');known=a.net.read(c/'known.csv.gz')
    keys=known[K].drop_duplicates().reset_index(drop=True)
    assert not native.duplicated(['island_id','species']).any()
    gpkg=str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
    # Archive receipt digests from v164/v165; original published assays kept separate.
    rr=receipt(p/'v164_sources');rr165=receipt(p/'v165_sources')
    lp,pp,_,_=a.pl_data(p,native);la,aa,_=a.auto_data(p,native)
    src,new,_=assay(p/'v164_sources',gpkg)
    match=new.merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
    proj=src.drop(columns=['latitude','longitude']).merge(native[['island_id','species','genus']],on='species',validate='many_to_many')
    na,aliasa,aliasp,bounded,au=local_assays(p,native,gpkg)
    # Only original quantitative measurements and two-backbone verified alias matches.
    further=pd.concat([na,aliasa],ignore_index=True)
    furtherproj=further[['species','study',AUTO]].drop_duplicates().merge(native[['island_id','species','genus']],on='species',validate='many_to_many')
    ap=pd.concat([aa,proj,furtherproj],ignore_index=True)
    pp=pd.concat([pp,proj[proj[PL].notna()]],ignore_index=True)
    localauto=pd.concat([la,match,further],ignore_index=True)
    localpl=pd.concat([lp,match[match[PL].notna()],aliasp],ignore_index=True)
    ctx={}
    for name,t,k,pr in [('projected_auto',ap,AUTO,'auto'),('projected_PL',pp,PL,'pl'),('local_auto',localauto,AUTO,'auto'),('local_PL',localpl,PL,'pl')]:
        q=amounts(t,keys,k,pr);ctx[name]=coverage(keys,q);q.to_csv(dest/(name+'.csv.gz'),index=False)
    sc,ca=trait_rows(p,native,keys,ap);sc.to_csv(dest/'SC_proxy.csv.gz',index=False);ctx['SC_proxy']=coverage(keys,sc)
    out={'all_keys':audit(keys),'source_assays':{'original_v165':au,'calibration_SC_only_not_imputed':ca},'context_support':ctx,'networks':{}}
    (dest/'receipt.json').write_text(json.dumps(out,indent=2))
    print('ASSAYS',json.dumps(out),flush=True)
    # All original source positive records, including v165, before island projection.
    pool=pd.concat([a.net.read(s/k) for k in ['globi_global.csv.gz','noori_global.csv.gz','fontaine_positive.csv.gz']],ignore_index=True)
    loc=pd.concat([a.net.older(p,k) for k in ['flower','eu','wol']]+[a.net.read(s/'noori_local.csv.gz')],ignore_index=True)
    gm=pd.concat([loc[['visitor_key','guild']],pool[['visitor_key','guild']]]).drop_duplicates()
    gm=gm[~gm.guild.isin(['','unresolved'])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
    registry=dict(zip(gm.visitor_key,gm.guild))
    old,glob,_=previous_emln(p,registry)
    nw,_=additional_network(p/'v164_sources',gpkg,registry)
    ee,_=emln(p/'v164_sources',gpkg,registry)
    further,au_net=networks(p,gpkg,registry)
    loc=pd.concat([loc,old,nw,ee,further],ignore_index=True)
    loc=loc[['island_id','plant_genus','plant_key','visitor_key','guild','study','provider']].drop_duplicates()
    direct=a.net.native_context(loc,native)
    q,dd=fd_context(direct,keys,native,False);q.to_csv(dest/'local_FD.csv.gz',index=False);ctx['local_FD']=coverage(keys,q);out['networks']['local']=dd
    print('LOCAL FD',dd,flush=True)
    # Globally documented potential includes genuine positive links even when absent
    # from a given island's records; do not infer measured local partners from this.
    cols=['plant_genus','plant_key','visitor_key','guild','study','provider']
    (dest/'receipt.json').write_text(json.dumps(out,indent=2))
    if global_only:
        pool=pool[cols].drop_duplicates()
        out['networks']['projected_source_scope']='pinned GloBI, Noori and Fontaine global positive source claims only; local v165 additions analyzed in local network separately'
    else:
        pool=pd.concat([pool[cols],glob[cols],loc[cols]],ignore_index=True).drop_duplicates()
        out['networks']['projected_source_scope']='pinned GloBI, Noori, Fontaine and v165 expanded observed-positive source union, projected by species identity'
    q,dd=fd_context(pool,keys,native,True);q.to_csv(dest/'projected_FD.csv.gz',index=False);ctx['projected_FD']=coverage(keys,q);out['networks']['projected_not_local']=dd
    out['networks']['v165_source_scan']=au_net
    (dest/'receipt.json').write_text(json.dumps(out,indent=2))
    print('PROJECTED FD',dd,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);p.add_argument('--global-only',action='store_true');q=p.parse_args();main(pathlib.Path(q.private),q.global_only)
