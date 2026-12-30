"""Original source additions; raw joins stay inside the owner workspace."""
import pathlib,sys,json,hashlib
import numpy as np,pandas as pd,rdata
from pyproj import Transformer
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v163'))
import assurance as a
from parse_sources import points,species,flower_guild,ident,make
COL=['plant_genus','plant_key','visitor_key','guild','study','provider','relation']
# Named-island anchors only, NOT visit coordinates. UNESCO component coordinates
# https://whc.unesco.org/en/list/1362/maps/ ; Ishigaki observatory location
# https://airmass.org/observatories/ishigaki ; Tenerife EMLN60 source site.
ANCHORS={'Chichijima':(27+4/60+12/3600,142+12/60+33/3600),
 'Hahajima':(26+40/60+1/3600,142+9/60+20/3600),
 'Anijima':(27+7/60+21/3600,142+12/60+35/3600),
 'Ototojima':(27+9/60+59/3600,142+11/60+27/3600),
 'Ishigaki':(24.373311,124.139217),'Tenerife':(28.3531,-16.9123)}
HAWAII=[('Argemone glauca',151.03,249.04,138.28),('Bidens menziesii',.16,2.87,3.61),
 ('Dubautia linearis',.56,1.78,2.72),('Sida fallax',3.63,6.42,5.89),
 ('Haplostachys haplostachya',.23,2.84,1.22),('Silene lanceolata',51.20,59.49,53.14),
 ('Stenogyne angustifolia',.05,2.07,1.14),('Tetramolopium arenarium',11.84,10.24,18.18)]
def receipt(folder):
    rr=json.loads((folder/'receipt.json').read_text())
    for s in rr:
        for f in s['files']:
            p=folder/s['source']/f['name'];assert p.stat().st_size==f['bytes'] and a.sha(p)==f['sha256']
    return rr
def named(d,gpkg):
    z=pd.DataFrame([(k,*v) for k,v in ANCHORS.items()],columns=['named_island','latitude','longitude'])
    m=points(z,gpkg)
    assert not m.named_island.duplicated().any()
    return d.merge(m,on='named_island',validate='many_to_one'),m
def assay(folder,gpkg):
    xs=[]
    def push(sp,study,bag,op,hand=np.nan,loc=None,lat=np.nan,lon=np.nan):
        assert bag>=0 and op>0
        xs.append((sp,study,bag,op,hand,loc,lat,lon,min(1.,bag/op),np.log(op/hand) if np.isfinite(hand) and hand>0 else np.nan))
    m=pd.read_csv(folder/'magnolia/compressabaggeddata.csv');m0=m.groupby('treatment').fruited.mean()
    push('Magnolia compressa','figshare:31856383',m0.fine,m0.control,loc='Ishigaki')
    f=next((folder/'lotus').glob('*.xlsx'));l=pd.read_excel(f,'Visitor-exclusion experiment');l0=l.groupby('Treatment').Fruit.mean()
    push('Lotus maculatus','figshare:25559724',l0.Exclusion,l0.Control,loc='Tenerife')
    lon,lat=Transformer.from_crs(32605,4326,always_xy=True).transform(222105,2185212)
    for sp,b,h,o in HAWAII:push(sp,'10.1002/ajb2.1233',b,o,h,lat=lat,lon=lon)
    d=pd.DataFrame(xs,columns=['species','study','bagged','open','hand','named_island','latitude','longitude',a.AUTO,a.PL])
    z,anchors=named(d[d.named_island.notna()].drop(columns=['latitude','longitude']),gpkg)
    y=points(d[d.named_island.isna()],gpkg)
    audit={'source_species':len(d),'hawaii_table_means':len(HAWAII),'magnolia_excluded_n':int(m.treatment.eq('fine').sum()),'magnolia_control_n':int(m.treatment.eq('control').sum()),'lotus_excluded_n':int(l.Treatment.eq('Exclusion').sum()),'lotus_control_n':int(l.Treatment.eq('Control').sum()),'named_islands_matched':sorted(anchors.named_island),'island_resolved_species':len(z)+len(y)}
    return d,pd.concat([z,y],ignore_index=True),audit
def guild(v,order,fam,cls,registry):
    g=registry.get(ident('visitor',v),'unresolved')
    if g not in ['','unresolved']:return g
    if str(fam).lower()=='apoidea':fam='' # not a family; do not classify as non-bee
    if str(cls).lower()=='reptilia' or str(order).lower()=='squamata':return 'unresolved' # fixed v163 guild ontology
    g=flower_guild(v,order,fam,cls)
    return registry.get(ident('visitor',v),'unresolved') if g in ['','unresolved'] else g
def additional_network(folder,gpkg,registry):
    d=pd.read_excel(next((folder/'ogasawara').glob('*.xlsx')))
    rs=[]
    for x in d.to_dict('records'):
        if x['N.Int']<=0:continue
        p,v=species(x['Plant_sp']),species(x['Poll_sp'])
        if not p or not v:continue
        loc=str(x['Island']).split('_')[-1]
        assert loc in ANCHORS,loc
        rec=make(p,v,guild(v,x['Order'],x['Ord_Fam'],x['Clase'],registry),ident('study','10.5281/zenodo.19221853'),ident('provider','Quitian2026'),'flower')
        rs.append((loc,*rec))
    o=pd.DataFrame(rs,columns=['named_island']+COL).drop_duplicates()
    f=next((folder/'lotus').glob('*.xlsx'));l=pd.read_excel(f,'Legitimacy of flower visits')
    rs=[]
    for v,n,_ in l.itertuples(index=False,name=None):
        v=species(v)
        if v and v!='Other invertebrates' and n>0:
            od,fa,cl=('Hymenoptera','Apidae' if v.startswith('Apis') else 'Halictidae','Insecta') if v.startswith(('Apis ','Lasioglossum ')) else ('Squamata','Lacertidae','Reptilia')
            rs.append(('Tenerife',*make('Lotus maculatus',v,guild(v,od,fa,cl,registry),ident('study','figshare:25559724'),ident('provider','GonzalezCastro2024'),'flower')))
    l=pd.DataFrame(rs,columns=['named_island']+COL)
    z,anchors=named(pd.concat([o,l],ignore_index=True),gpkg)
    return z,{'ogasawara_original_rows':len(d),'ogasawara_positive_species_pairs_named_island':len(o),'lotus_positive_legitimate_species_pairs':len(l),'exact_named_island_claims':len(z),'named_islands_matched':sorted(set(z.named_island))}
def emln(folder,gpkg,registry):
    folder=folder/'emln'
    info=next(iter(rdata.read_rda(folder/'descriptions.rda').values()))
    names=sorted(set(info.loc[info.ecological_network_type.isin(['Pollination','Multiples']),'network_name']))
    loc=[];audit={}
    for name in names:
        f=folder/(name+'.rda')
        if not f.exists():audit[name]={'status':'source_not_acquired'};continue
        try:
            obj=next(iter(rdata.read_rda(f).values()))
            def wide(k,i):return obj[k].pivot_table(index=i,columns='attribute',values='value',aggfunc='first')
            N=wide('nodes','node_id').set_index('node_name');L=wide('layers','layer')
            if 'name' in L.columns:L=L.set_index('name')
            else:L.index=L.index.map(lambda q:str(int(q)) if float(q).is_integer() else str(q))
            N['binomial']=[species(' '.join(str(n).replace('.','_').split('_')[:2])) if str(x.get('taxa_verified'))=='TRUE' and str(x.get('verification_level'))=='species' else None for n,x in N.iterrows()]
            N=N[~N.index.duplicated(keep=False)];L=L[~L.index.duplicated(keep=False)]
            E=wide('interactions','interaction_id')
            pos=E[E.type.eq('pollination')&E.layer_from.eq(E.layer_to)&pd.to_numeric(E.weight,errors='coerce').gt(0)]
            rows=[]
            for x in pos.itertuples(index=False):
                if x.node_from not in N.index or x.node_to not in N.index or x.layer_from not in L.index:continue
                p,v,l=N.loc[x.node_from],N.loc[x.node_to],L.loc[x.layer_from]
                if p.get('type')!='plant' or v.get('type') not in ['pollinator','bird'] or pd.isna(p.binomial) or pd.isna(v.binomial):continue
                try:lat,lon=float(l.latitude),float(l.longitude)
                except (ValueError,TypeError,AttributeError):continue
                if not(-90<=lat<=90 and -180<=lon<=180) or (lat==0 and lon==0):continue
                rec=make(p.binomial,v.binomial,guild(v.binomial,v.get('order',''),v.get('family',''),'Aves' if v.get('type')=='bird' else v.get('class',''),registry),ident('study',f.name),ident('provider','EMLN'),'flower')
                rows.append((lat,lon,*rec))
            z=pd.DataFrame(rows,columns=['latitude','longitude']+COL).drop_duplicates()
            loc.append(z)
            audit[name]={'status':'parsed','source_positive_pollination_rows':len(pos),'verified_located_species_claims':len(z)}
        except (KeyError,AttributeError,ValueError,TypeError) as e:audit[name]={'status':'schema_not_eligible','reason':str(e)[:150]}
        print('EMLN',name,audit[name],flush=True)
    z=pd.concat(loc,ignore_index=True)
    l=points(z,gpkg)
    return l,audit
