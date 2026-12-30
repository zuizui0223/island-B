"""v165 original-source local observations; named anchors are island identifiers, never sample points."""
import pathlib,sys,json,re,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v164'))
from sources import a,receipt,guild,COL,points,species,ident,make
from parse_sources import fontaine
# Anchors only to identify polygons, never reported as experimental coordinates.
ANCHORS={'Mallorca':(39+46/60+31/3600,3+7/60+45/3600),
'South Island':(-43.03,171.76),'North Island':(-41.286,174.776),
'Tenerife':(28.3531,-16.9123),'Chiloe':(-42.48,-73.78),
'Miyake':(34.08,139.53),'Honshu':(35.03,135.76)}
def named(d,gpkg):
    p=points(pd.DataFrame([(k,*v) for k,v in ANCHORS.items()],columns=['named_island','latitude','longitude']),gpkg)
    assert not p.named_island.duplicated().any()
    return d.merge(p,on='named_island',validate='many_to_one')
def source_sites(p,native,gpkg):
    az=pd.read_csv(p/'v163_glopl/S3_pc_publish.csv',encoding='latin1')
    az['species']=az['genus.species'].map(species)
    pl=pd.read_csv(p/'v163_glopl/GloPL.csv',encoding='latin1').rename(columns={'Latitude':'latitude','Longitude':'longitude'})
    pl['species']=pl.Species_accepted_names.map(species);pl['study']=pl.DOI.fillna(pl.Author+'|'+pl.Year.astype(str))
    out=[]
    for d in [az,pl]:
        d=points(d,gpkg)
        d['native_match']=d[['island_id','species']].merge(native[['island_id','species']].assign(matched=True),on=['island_id','species'],how='left',validate='many_to_one').matched.notna().values
        out.append(d)
    return out
def local_assays(p,native,gpkg):
    folder=p/'v165_sources'; rows=[]; raw=[]
    z=zipfile.ZipFile(next((folder/'serapias').glob('*.zip')))
    d=pd.read_csv(z.open(next(n for n in z.namelist() if 'Breeding-System' in n)),sep=None,engine='python')
    for sp,t in d.groupby('Species'):
        q=t.groupby('Treat').FruitSet.mean()
        assert q.Control>0 and q.Spont>=0
        rows.append(('Mallorca','Serapias '+sp,'10.5281/zenodo.11004179',q.Spont,q.Control,min(1,q.Spont/q.Control),'mean_individual_fruitset'))
        raw.append({'species':'Serapias '+sp,'mean_individual_bagged':q.Spont,'mean_individual_open':q.Control,'mean_individual_bagged_hand_cross':q.Cross, 'n_bagged':int(t.Treat.eq('Spont').sum()),'n_open':int(t.Treat.eq('Control').sum()),'n_hand_cross':int(t.Treat.eq('Cross').sum())})
    # Published direct experiment; ratio from reported fruit-set percentages, not imputed counts.
    rows.append(('Mallorca','Aristolochia bianorii','10.1111/plb.13497',.34,.46,.34/.46,'published_fruitset_percentages'))
    # 40 spontaneous bagged flowers, zero fruits, positive natural fruit production reported.
    rows.append(('Mallorca','Anacamptis coriophora','10.1007/s11258-022-01221-0',0.,np.nan,0.,'zero_bagged_positive_open_reported'))
    d=pd.DataFrame(rows,columns=['named_island','species','study','bagged','open',a.AUTO,'endpoint'])
    m=named(d,gpkg).merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
    # Existing exact two-backbone table only; no fuzzy matches or transfer across geography.
    x=pd.read_csv(p/'v163_glopl/rodger_2021_two_backbone_synonyms_20260811.csv')
    x=x[x.resolution_method.eq('strict_exact_two_backbone_agreement')&x.gbif_match_type.eq('EXACT')]
    assert not x.submitted_name.duplicated().any()
    syn=dict(zip(x.submitted_name,x.accepted_species))
    d0,u=source_sites(p,native,gpkg)
    d0=d0[d0.alien.eq('native')&~d0.native_match&d0.study.notna()].copy()
    av=np.array([v['auto.'+v['pc.comb.fec.var']+'.x'] for v in d0.to_dict('records')])
    ov=np.array([v['open.'+v['pc.comb.fec.var']+'.x'] for v in d0.to_dict('records')])
    ok=np.isfinite(av)&np.isfinite(ov)&(av>=0)&(ov>0)
    d0=d0.loc[ok].copy();d0[a.AUTO]=np.clip(av[ok]/ov[ok],0,1);d0['species']=d0.species.map(syn)
    aa=d0.dropna(subset=['species']).merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')

    u=u[u.PL_Effect_Size_Type2.eq('Sup')&u.Included_Bennett_et_al_meta_analysis.eq('yes')].copy()
    u['natural']=[v['Natural_X_'+v['PL_Effect_Size_Type1']] for v in u.to_dict('records')]
    u['augmented']=[v['Sup_X_'+v['PL_Effect_Size_Type1']] for v in u.to_dict('records')]
    pos=u[~u.native_match&~u.Constant_added&u.natural.gt(0)&u.augmented.gt(0)].copy()
    pos['species']=pos.species.map(syn);pos[a.PL]=np.log(pos.natural/pos.augmented)
    pap=pos.dropna(subset=['species']).merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
    # Secondary bounded endpoint includes observed zero open; do not use pseudo-counts.
    u=u[u.natural.ge(0)&u.augmented.gt(0)].copy()
    u.loc[~u.native_match,'species']=u.loc[~u.native_match,'species'].map(syn)
    bound=u.dropna(subset=['species']).merge(native[['island_id','species','genus']],on=['island_id','species'],validate='many_to_one')
    bound[a.PL]=np.clip(bound.natural/bound.augmented,0,1)
    return m,aa,pap,bound,{'original_assays':len(rows),'original_native_matches':a.audit(m),'alias_auto_native':a.audit(aa),'alias_PL_native':a.audit(pap),'bounded_PL_native':a.audit(bound),'bounded_PL_zero_open':a.audit(bound[bound.natural.eq(0)]),'serapias_treatment_summary':raw,'hand_cross_not_supplementation':True}
# Only explicit, unique mainland locality names within the respective New Zealand main island.
# Crosby et al. 1998 10.1080/03014223.1998.9518148 is area-code corroboration; ambiguous
# area-only, island names, lakes with multiple referents and offshore islands are not assigned.
SOUTH=r'\b(?:mid canterbury|craigieburn|mount cook national park|aoraki|arthurs pass national park|arthur.s pass|christchurch|kaikoura|banks peninsula|lake coleridge|harihari|hanmer forest park|porters pass|mount dobson skifield|mou w[ah]ho|garston|dunstan peaks|hollyford river|mueller hut|sealy tarns|lake ohau)\b|^cass, (?:mc|mid canterbury)$'
# Mou Waho is an island within Lake Wanaka, not South Island proper.
SOUTH=SOUTH.replace('|mou w[ah]ho','')
NORTH=r'\b(?:wellington|tongariro national park|mount taranaki)\b'
def locality(s):
    s=str(s).lower()
    if 'island' in s or 'mou waho' in s:return None
    p=bool(re.search(SOUTH,s));q=bool(re.search(NORTH,s))
    return 'South Island' if p and not q else 'North Island' if q and not p else None
def networks(p,gpkg,registry):
    folder=p/'v165_sources';out=[];aud={}
    d=pd.read_excel(next((folder/'life4').glob('*.xlsx')))
    rows=[]
    for x in d.to_dict('records'):
        pl,v=species(x['Plant taxon']),species(x['Floral visitor taxon'])
        if not pl or not v:continue
        try:lat,lon=float(x['Latitude']),float(x['Longitude'])
        except (ValueError,TypeError):continue
        if not(-90<=lat<=90 and -180<=lon<=180) or (lat==0 and lon==0):continue
        rows.append((lat,lon,*make(pl,v,registry.get(ident('visitor',v),'unresolved'),ident('study','LIFE4Pollinators'),ident('provider','LIFE4Pollinators'),'flower')))
    z=pd.DataFrame(rows,columns=['latitude','longitude']+COL).drop_duplicates()
    zz=points(z,gpkg);out.append(zz)
    aud['life4']={'original_rows':len(d),'species_point_claims':len(z),'island_claims':len(zz)}
    # Reconciled positive CSV with independent order/family from confirmed original workbook.
    d=pd.read_csv(next((folder/'canterbury').glob('CMNZ_Insect*.csv')))
    w=pd.read_excel(next((folder/'canterbury').glob('*.xlsx')),sheet_name='Insec_flower_inter_confirmed')
    tax=w[['Genus species subspecies','Order','Family']].drop_duplicates()
    tax=tax[~tax['Genus species subspecies'].duplicated(keep=False)].set_index('Genus species subspecies')
    rows=[]
    for x in d[d.interactionTypeName.eq('pollinates')&d.sourceTaxonRank.eq('species')&d.targetTaxonRank.eq('species')].to_dict('records'):
        loc=locality(x['locality']);pl,v=species(x['targetTaxonName']),species(x['sourceTaxonName'])
        if not pl or not v or not loc:continue
        g=guild(v,*tax.loc[v,['Order','Family']].tolist(),'Insecta',registry) if v in tax.index else registry.get(ident('visitor',v),'unresolved')
        rows.append((loc,*make(pl,v,g,ident('study','10.5281/zenodo.15429172'),ident('provider','CMNZ'),'flower')))
    z=pd.DataFrame(rows,columns=['named_island']+COL).drop_duplicates()
    zz=named(z,gpkg);out.append(zz)
    aud['canterbury']={'original_rows':len(d),'positive_rows':int(d.interactionTypeName.eq('pollinates').sum()),'named_location_strict_species_pairs':len(z),'island_claims':len(zz),'named_islands':sorted(zz.named_island.unique().tolist()),'historical_flower_associations_not_effective_pollination':True}
    # Fontaine's recovered PDF metadata: single explicitly named island in original title.
    # Exclude Galapagos IDs 153-158 and Ryukyu aggregate 51 (multi-island ambiguity).
    ids={'4':'Tenerife','30':'Chiloe','119':'Miyake','181':'Miyake','182':'Miyake','118':'Honshu'}
    class Files:
        def open(self,f):return open(folder/'fontaine_metadata'/f,'rb')
    z,fa=fontaine(Files());z=z[z.aggreg_id.isin(ids)].copy();z['named_island']=z.aggreg_id.map(ids)
    zz=named(z,gpkg);out.append(zz)
    aud['fontaine']={**fa,'explicit_named_aggregate_ids':ids,'island_claims':len(zz)}
    return pd.concat(out,ignore_index=True),aud
