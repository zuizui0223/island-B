"""Independent exact-name EMLN recovery and original study-local guild frequency test.
Unverified names are not silently promoted to species: require an exact native
plant match and exact previously classified visitor name in non-EMLN records.
Morphotypes are used only within the original study, never in pooled species sets.
"""
import argparse,hashlib,itertools,json,pathlib,sys,warnings
import numpy as np,pandas as pd,rdata
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v180'))
from calibrate import readmaster,ident,prep,profile
from parse_sources import points,species,make
from scipy.spatial.distance import jensenshannon
warnings.filterwarnings('ignore',module='rdata')
COL=['plant_genus','plant_key','visitor_key','guild','study','provider','relation']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def exact(s):return species(str(s).replace('_',' '))
def main(p,out):
    n,_=readmaster(p)
    names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda s:ident('plant',s))
    natives=set(names.species)
    path=p/'v180_network'
    old=pd.read_csv(path/'local.csv.gz',dtype={'island_id':str},keep_default_na=False)
    global0=pd.read_csv(path/'global.csv.gz',keep_default_na=False)
    ex=global0[global0.provider.ne(ident('provider','EMLN'))][['visitor_key','guild']].drop_duplicates()
    ex=ex[~ex.guild.isin(['','unresolved'])];ex=ex[~ex.visitor_key.duplicated(keep=False)]
    registry=ex.set_index('visitor_key').guild.to_dict()
    folder=p/'v176_sources/v164/emln';gpk=str(p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg')
    info=next(iter(rdata.read_rda(folder/'descriptions.rda').values()))
    fn=sorted(set(info.loc[info.ecological_network_type.isin(['Pollination','Multiples']),'network_name']))
    rows=[];audit=[]
    for name in fn:
        f=folder/(name+'.rda')
        if not f.exists():continue
        try:
            obj=next(iter(rdata.read_rda(f).values()))
            def wide(k,i):return obj[k].pivot_table(index=i,columns='attribute',values='value',aggfunc='first')
            N=wide('nodes','node_id').set_index('node_name');L=wide('layers','layer')
            if 'name' in L.columns:L=L.set_index('name')
            else:L.index=L.index.map(lambda q:str(int(q)) if float(q).is_integer() else str(q))
            N=N[~N.index.duplicated(keep=False)];L=L[~L.index.duplicated(keep=False)]
            E=wide('interactions','interaction_id')
            E=E[E.type.eq('pollination')&E.layer_from.eq(E.layer_to)&pd.to_numeric(E.weight,errors='coerce').gt(0)]
            add=[]
            for x in E.itertuples(index=False):
                if x.node_from not in N.index or x.node_to not in N.index or x.layer_from not in L.index:continue
                a,b,l=N.loc[x.node_from],N.loc[x.node_to],L.loc[x.layer_from]
                if a.get('type')!='plant' or b.get('type') not in ['pollinator','bird']:continue
                pn,vn=exact(x.node_from),exact(x.node_to)
                if pn not in natives or not vn:continue
                def ok(t):
                    if str(t.get('taxa_verified'))=='TRUE':return str(t.get('verification_level'))=='species'
                    return str(t.get('taxa_verified'))=='FALSE' and pd.isna(t.get('verification_level'))
                if not ok(a) or not ok(b):continue
                g=registry.get(ident('visitor',vn))
                if not g:continue
                # We only recover records absent from the strict verified panel
                # due to a missing verification flag, not those confirmed at higher rank.
                if str(a.get('taxa_verified'))==str(b.get('taxa_verified'))=='TRUE':continue
                try:lat,lon=float(l.latitude),float(l.longitude)
                except (ValueError,TypeError,AttributeError):continue
                if not(-90<=lat<=90 and -180<=lon<=180) or (lat==0 and lon==0):continue
                rec=make(pn,vn,g,ident('study',f.name),ident('provider','EMLN'),'flower')
                add.append((lat,lon,*rec))
            rows+=add;audit.append({'study':name,'positive_pollination_rows':len(E),'recovered_exact_label_records':len(add)})
        except (KeyError,AttributeError,ValueError,TypeError) as e:audit.append({'study':name,'status':'ineligible','reason':str(e)[:100]})
    frame=pd.DataFrame(rows,columns=['latitude','longitude']+COL).drop_duplicates()
    z=points(frame,gpk)
    z=z.merge(names,on='plant_key',validate='many_to_one');z=z[z.plant_genus.eq(z.genus)].merge(n,on=['island_id','species','genus'],validate='many_to_one')
    keys=['island_id','plant_key','visitor_key']
    oldlink=old[keys].drop_duplicates();diff=z.merge(oldlink.assign(exists=True),on=keys,how='left')
    new=diff[diff.exists.isna()][['island_id']+COL].drop_duplicates()
    union=pd.concat([old,new],ignore_index=True).drop_duplicates()
    dest=p/'v182_network';dest.mkdir(exist_ok=True)
    union.to_csv(dest/'local.csv.gz',index=False)
    if not (dest/'global.csv.gz').exists():(dest/'global.csv.gz').symlink_to((path/'global.csv.gz').resolve())
    rec={'old_claims':len(old),'new_claims':len(union),'new_exact_native_links':len(new[keys].drop_duplicates()),'new_link_islands':new.island_id.nunique(),'recovered_located_native_records':len(z),'old_islands':old.island_id.nunique(),'new_islands':union.island_id.nunique(),'audit':audit}
    # Independently analyse original Ogasawara observations including original study morphotype IDs.
    # Positive event counts may be integrated by function, not treated as species identity.
    # Exact original named-island anchors, as pinned in v164.
    anchors={'Chichijima':(27+4/60+12/3600,142+12/60+33/3600),'Hahajima':(26+40/60+1/3600,142+9/60+20/3600),'Anijima':(27+7/60+21/3600,142+12/60+35/3600),'Ototojima':(27+9/60+59/3600,142+11/60+27/3600)}
    m=points(pd.DataFrame([(k,*v) for k,v in anchors.items()],columns=['named_island','latitude','longitude']),gpk)
    assert not m.named_island.duplicated().any()
    f=p/'v176_sources/v164/ogasawara/Data_Quitianetal2026_B.xlsx'
    d=pd.read_excel(f);d['species']=d.Plant_sp.map(exact);d['named_island']=d.Island.str.split('_').str[-1]
    d=d.merge(m,on='named_island',validate='many_to_one').merge(n,on=['island_id','species'],validate='many_to_one')
    d=d[d['N.Int'].gt(0)&d.Clase.ne('No_pollinator')].copy()
    def guild(r):
        v=exact(r.Poll_sp)
        if v:
            g=registry.get(ident('visitor',v))
            if g:return g
        # Original explicit group labels only. Apoidea not treated as bees unless exact species known.
        if r.Clase=='Aves':return 'flower_visiting_birds'
        if r.Order=='Coleoptera':return 'beetle'
        if r.Order=='Diptera':return 'diptera'
        if r.Order=='Lepidoptera':return 'lepidoptera'
        if r.Order=='Hymenoptera' and r.Ord_Fam in ['Formicidae','Wasps']:return 'nonbee_hymenoptera'
        return 'unresolved'
    d['guild']=d.apply(guild,axis=1)
    guilds=sorted(set(registry.values()))
    counts=[];plantpairs=[]
    for i,q in d.groupby('named_island'):
        counts.append({'island':i,'native_plants':q.species.nunique(),'original_visits':int(q['N.Int'].sum()),'classified_visits':int(q.loc[q.guild.ne('unresolved'),'N.Int'].sum()),'source_morphotype_labels':q.Poll_sp.nunique(),'known_species_labels':q.Poll_sp.map(exact).nunique()})
    for season in ['all']+sorted(d.Season.unique()):
        q=d if season=='all' else d[d.Season.eq(season)]
        for i,j in itertools.combinations(sorted(q.named_island.unique()),2):
            a=q[q.named_island.eq(i)];b=q[q.named_island.eq(j)]
            both=set(a.species)&set(b.species)
            for sp in sorted(both):
                aa=a[a.species.eq(sp)];bb=b[b.species.eq(sp)]
                v=[]
                for z0 in [aa,bb]:
                    z1=z0[z0.guild.ne('unresolved')]
                    v.append((z1.groupby('guild')['N.Int'].sum().reindex(guilds,fill_value=0).to_numpy(float),int(z0['N.Int'].sum())))
                if min(vv.sum() for vv,_ in v)<5 or min(vv.sum()/nt for vv,nt in v)<.5:continue
                x,y=[vv/vv.sum() for vv,_ in v]
                # Saturating dissimilarity of actual visited functional groups;
                # equal plant weights, no cross-study morphotype identity.
                plantpairs.append({'season':season,'island1':i,'island2':j,'species':sp,'guild_hellinger':float(np.sqrt(((np.sqrt(x)-np.sqrt(y))**2).sum()/2)),'guild_turnover':float(np.abs(x-y).sum()/2),'min_classified_visits':int(min(vv.sum() for vv,_ in v))})
    R=pd.DataFrame(plantpairs,columns=['season','island1','island2','species','guild_hellinger','guild_turnover','min_classified_visits'])
    R.to_csv(p/'v182_ogasawara_frequency.csv.gz',index=False)
    rec['ogasawara']={'source_sha256':sha(f),'native_island_summaries':counts,'same_plant_pairs':len(R),'all_seasons':[]}
    for (i,j),a in R[R.season.eq('all')].groupby(['island1','island2']):
        rec['ogasawara']['all_seasons'].append({'island1':i,'island2':j,'shared_native_plants_with_support':len(a),'mean_guild_hellinger':float(a.guild_hellinger.mean()),'mean_total_variation':float(a.guild_turnover.mean())})
    (out/'observed_receipt.json').write_text(json.dumps(rec,indent=2,allow_nan=False,default=lambda x:x.item()))
    print(json.dumps(rec,indent=2,default=lambda x:x.item()),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);args=a.parse_args();main(args.private,args.out)
