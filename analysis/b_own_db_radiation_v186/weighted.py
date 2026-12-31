"""Compare count, visits and visit x effectiveness on identical measured category sets.
No unmeasured pollinator inferred to have zero efficiency. Loss arithmetic is not a removal experiment.
"""
import argparse,pathlib,json,hashlib,zipfile
import pandas as pd,numpy as np,geopandas as gp
from scipy.stats import t
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def summaries(d,group):
    if d.empty:return {'profiles':0,'units':0}
    axes=['identity_retention','visit_retention','eff_retention','eff_minus_identity','eff_minus_visit','guild_identity_retention','guild_visit_retention','guild_eff_retention','guild_eff_minus_identity','guild_eff_minus_visit','guild_switch','identity_switch','fixed_count_guild_eff_minus_identity','fixed_visit_guild_eff_minus_visit']
    a=d.groupby(group)[[k for k in axes if k in d]].mean()
    r={'profiles':len(d),'units':len(a),'metrics':{}}
    for k,v in a.items():
        v=v.dropna();n=len(v);m=v.mean();se=v.std(ddof=1)/np.sqrt(n) if n>1 else np.nan
        r['metrics'][k]={'mean':float(m),'ci':list(map(float,[m-t.ppf(.975,n-1)*se,m+t.ppf(.975,n-1)*se])) if n>1 else None}
    return r
def loss(z):
    c=z['count'].to_numpy(float);v=z['visits'].to_numpy(float);e=z['eff'].to_numpy(float)
    if min(c.sum(),v.sum(),e.sum())<=0:return None
    cs=c/c.sum();vs=v/v.sum();es=e/e.sum()
    g=z.groupby('guild')[['count','visits','eff']].sum()
    gc=g['count']/c.sum();gv=g['visits']/v.sum();ge=g['eff']/e.sum()
    ic=1-cs.max();iv=1-vs.max();ie=1-es.max();a=1-gc.max();b=1-gv.max();d=1-ge.max()
    return dict(identity_retention=ic,visit_retention=iv,eff_retention=ie,eff_minus_identity=ie-ic,eff_minus_visit=ie-iv,guild_identity_retention=a,guild_visit_retention=b,guild_eff_retention=d,guild_eff_minus_identity=d-a,guild_eff_minus_visit=d-b,guild_switch=float(not set(gv[gv.eq(gv.max())].index)&set(ge[ge.eq(ge.max())].index)),identity_switch=float(not np.any((vs==vs.max())&(es==es.max()))),fixed_count_guild_eff_minus_identity=float(gc.max()-ge[gc.eq(gc.max())].mean()),fixed_visit_guild_eff_minus_visit=float(gv.max()-ge[gv.eq(gv.max())].mean()),nguild=len(g),ncategory=len(z))
def main(p,o):
    q=p/'v186_public';receipt=json.loads((q/'receipt.json').read_text())
    for r in [x for a in receipt['figshare_articles'] for x in a['files']]+receipt['seychelles_files']:
        assert digest(q/r['name'])==r['sha256']
    d=pd.read_csv(next(q.glob('*regression*')))
    N=len(d);assert N==623
    native=pd.read_csv(p/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status']).rename(columns={'accepted_species':'species'});native=native[native.origin_status.eq('native')][['island_id','species']].drop_duplicates()
    with zipfile.ZipFile(p/'master.zip') as zz:
        el=pd.read_csv(zz.open(next(k for k in zz.namelist() if k.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',usecols=['angiosperm_analysis_eligible','accepted_species'])
    native=native[native.species.isin(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])]
    portfolio=pd.read_csv(p/'v185_portfolios.csv.gz',usecols=['scope','island_id','species']);portfolio=portfolio[portfolio.scope.eq('visitation')][['island_id','species']].drop_duplicates();geo=gp.read_file(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')[['island_id','geometry']].to_crs(4326)
    d['species']=d['plant.species'].str.replace('_',' ',regex=False)
    for c in ['latitude','longitude','effectiveness.average','visit.value']:d[c]=pd.to_numeric(d[c],errors='coerce')
    # source studies without real per-flower/time counts excluded. Keep measured zeros.
    d=d[d['visit.metric'].isin(['number of visits per unit time per unit area','number of flowers visited per unit time per unit area'])&d['effectiveness.average'].ge(0)&d['visit.value'].ge(0)].copy()
    pt=d[d.latitude.between(-90,90)&d.longitude.between(-180,180)]
    m=gp.sjoin(gp.GeoDataFrame(pt,geometry=gp.points_from_xy(pt.longitude,pt.latitude),crs=4326),geo,predicate='within')
    m=m[~m.index.duplicated(keep=False)]
    d['island_id']=m.island_id
    d['own_native']=pd.MultiIndex.from_frame(d[['island_id','species']]).isin(pd.MultiIndex.from_frame(native))
    d['own_network']=pd.MultiIndex.from_frame(d[['island_id','species']]).isin(pd.MultiIndex.from_frame(portfolio))
    d['guild']=d['pollinator.group'].replace({'butterfly/moth':'lepidoptera','butterfly':'lepidoptera','moth':'lepidoptera'})
    # Ant/wasp split per source; categories are not assumed all species.
    key=['studyID','study.year','latitude','longitude','species','effectiveness.metric','visit.metric']
    out=[];amb=0;one=0;zero=0
    for k,w in d.groupby(key,dropna=False):
        if w['pollinator.taxon'].duplicated().any():amb+=1;continue
        w=w[w['visit.value'].gt(0)].copy()
        if len(w)<2:one+=1;continue
        z=pd.DataFrame({'count':1.,'visits':w['visit.value'],'eff':w['visit.value']*w['effectiveness.average'],'guild':w.guild})
        r=loss(z)
        if r is None:zero+=1;continue
        out.append(dict(study=k[0],species=k[4],metric=k[5],visit_metric=k[6],island_id=w.island_id.iloc[0],own_native=bool(w.own_native.all()),own_network=bool(w.own_network.all()),source_native=bool(w['plant.native.status'].eq('native').all()),**r))
    a=pd.DataFrame(out);a.to_csv(p/'v186_effectiveness_profiles.csv.gz',index=False)
    r={'source_rows':N,'usable_rate_rows':len(d),'ambiguous_duplicate_profiles':amb,'singleton_or_zero_visit_profiles':one,'zero_total_effectiveness_profiles':zero,'exact_native_rate_rows':int(d.own_native.sum()),'exact_native_network_rate_rows':int((d.own_native&d.own_network).sum()),'summary':{}}
    for label,w in [('all',a),('source_native',a[a.source_native]),('own_native',a[a.own_native]),('own_native_network',a[a.own_native&a.own_network]),('own_native_source_native',a[a.own_native&a.source_native]),('pollen_deposition',a[a.metric.eq('number of conspecific pollen grains')]),('fruit_or_seed',a[a.metric.isin(['percent fruit set','number of seeds','number of seeds per fruit'])]),('multiple_guilds',a[a.nguild.ge(2)])]:
        r['summary'][label]={**summaries(w,'study'),'plants':w.species.nunique(),'islands':w.island_id.nunique()}
    # Seychelles site-month weighted and binary networks are paired on same rows.
    x=pd.ExcelFile(next(q.glob('seychelles*.xlsx')))
    u=pd.read_excel(x,'64 networks_no.visits');v=pd.read_excel(x,'64 networks_visitfreq');plants=pd.read_excel(x,'Plant species',header=1);vis=pd.read_excel(x,'Pollinator species',header=1)
    assert u.iloc[:,:6].equals(v.iloc[:,:6]) and (u.iloc[:,6:].gt(0)==v.iloc[:,6:].gt(0)).all().all()
    plant=plants.set_index('Plant species ID');guild=vis.set_index('Pollinator species ID')['Class/order'];assert set(guild.index)==set(u.columns[6:])
    # Workbook locality coordinates at island level, not site precision.
    mp=gp.sjoin(gp.GeoDataFrame({'x':[1]},geometry=gp.points_from_xy([55+26/60],[-4-40/60]),crs=4326),geo,predicate='within');assert len(mp)==1
    iid=mp.island_id.iloc[0];roster=set(native.loc[native.island_id.eq(iid),'species'])
    z=[]
    for i,row in u.iterrows():
        if row['Plant species ID'] not in plant.index:
            assert row.iloc[6:].astype(float).sum()==0
            continue
        sp=plant.loc[row['Plant species ID']];name=sp['Plant species name']
        if sp.Origin not in ['Native','Endemic'] or name not in roster:continue
        ids=u.columns[6:][row.iloc[6:].astype(float).gt(0)]
        if len(ids)<2:continue
        cc=row[ids].astype(float);ww=v.loc[i,ids].astype(float);g=guild.reindex(ids)
        gc=g.value_counts();gg=cc.groupby(g).sum();gw=ww.groupby(g).sum()
        z.append(dict(site=row.Site,treatment=row.Treatment,network=row['Network ID'],species=name,degree=len(ids),guilds=len(gc),identity_retention=1-1/len(ids),count_retention=1-cc.max()/cc.sum(),visit_retention=1-ww.max()/ww.sum(),guild_identity_retention=1-gc.max()/len(ids),guild_visit_retention=1-gw.max()/ww.sum()))
    b=pd.DataFrame(z);b['guild_weight_minus_binary']=b.guild_visit_retention-b.guild_identity_retention
    b.to_csv(p/'v186_seychelles_profiles.csv.gz',index=False)
    r['seychelles']={'source_networks':u['Network ID'].nunique(),'source_rows':len(u),'native_ledger_species':len(set(plant['Plant species name'])&roster),'matched_profiles':len(b),'matched_plants':b.species.nunique(),'networks':b.network.nunique(),'sites':b.site.nunique(),'by_treatment':{}}
    for tr,w in b.groupby('treatment'):
        a1=w.groupby(['site','network'])[['degree','guilds','identity_retention','visit_retention','guild_identity_retention','guild_visit_retention','guild_weight_minus_binary']].mean().groupby('site').mean()
        r['seychelles']['by_treatment'][tr]={'profiles':len(w),'plants':w.species.nunique(),'networks':w.network.nunique(),'sites':len(a1),'equal_site_means':a1.mean().to_dict()}
    (o/'weighted_support.json').write_text(json.dumps(r,indent=2,allow_nan=False,default=lambda x:x.item()))
    print(json.dumps(r,indent=2,default=lambda x:x.item()))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
