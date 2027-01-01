"""Source-verified additions to the frozen owner native roster.
Named island anchors are NOT observation coordinates. Bee-only records form
a separate sensitivity, not the primary estimate of all-pollinator FD."""
import sys,pathlib,json,io,zipfile,re
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v198'))
import pairs as base
from pairs import network,ident,exact_points,names,guild
P=pathlib.Path('private_inputs');S=P/'v199_sources';O=P/'v199_owner';O.mkdir(exist_ok=True)
G=P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'
K=['island_id','plant_key','visitor_key']
LOC={'tenerife':(28.32977,-16.5097),'mauritius':(-20.3,57.58333),'chiloe':(-42.55798,-73.94676),'mahe':(-4.67643,55.47426),'lesvos':(39.3,26.39),'borneo':(1.,114.),'oahu':(21.43333,-157.96667),'amami':(28.377248,129.493741),'miyake':(34.079,139.53),'fuerteventura':(28.564,-13.891),'grancanaria':(27.904,-15.433),'gomera':(28.039,-17.226),'hierro':(27.804,-17.895)}
MAP={4:'tenerife',30:'chiloe',36:'mauritius',42:'mahe',46:'borneo',47:'oahu',51:'amami',128:'lesvos',181:'miyake',182:'miyake',225:'tenerife'}
def points(d):
    p=d[['latitude','longitude']].drop_duplicates().reset_index(drop=True);p['point_id']=p.index
    a=exact_points(p,G).merge(p,on='point_id',validate='one_to_one')
    return d.merge(a[['latitude','longitude','island_id']],on=['latitude','longitude'],validate='many_to_one')
def old_network(n,l,reg):
    q=pd.read_csv(P/'v198_owner/new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False)
    l=pd.concat([l,q[l.columns]],ignore_index=True)
    known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(reg.items()),columns=['visitor_key','guild'])]).drop_duplicates()
    known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)]
    return l,known.set_index('visitor_key').guild.to_dict()
def main():
    n,l,reg,_=network(P);l,reg=old_network(n,l,reg)
    assert len(l[K].drop_duplicates())==17097
    rec={'old_edges':17097,'sources':{}}
    a=pd.DataFrame([(k,*v) for k,v in LOC.items()],columns=['point_id','latitude','longitude'])
    il=exact_points(a,G).set_index('point_id').island_id.to_dict()
    rec['island_anchor_mapped']=sorted(il);native=set(n.species)
    alias=pd.read_csv(P/'v191_aliases.csv').dropna(subset=['provided','resolved'])[['provided','resolved']].drop_duplicates()
    alias=alias[~alias.provided.duplicated(keep=False)].set_index('provided').resolved.to_dict()
    def accept(x):
        x=names(x); z=x.map(alias);return x.where(x.isin(native),z.where(z.isin(native)))
    def make(d,source):
        d=d.copy();d['species']=accept(d.species);d['visitor']=names(d.visitor)
        d=d.dropna(subset=['species','visitor','island_id']).merge(n,on=['island_id','species'],validate='many_to_one')
        d['plant_key']=d.species.map(lambda x:ident('plant',x));d['visitor_key']=d.visitor.map(lambda x:ident('visitor',x))
        d['guild']=[guild(o,v.split()[0],f,reg.get(k)) for o,v,f,k in zip(d.order,d.visitor,d.family,d.visitor_key)]
        d['plant_genus']=d.genus;d['study']=d.ref.fillna(source).map(lambda x:ident('reference',str(x)));d['provider']=ident('provider',source);d['relation']='flower'
        return d[l.columns].drop_duplicates()
    d=pd.read_csv(S/'thebault/network interaction data.txt',sep='\t',encoding='latin1',low_memory=False)
    x=d[d.id_network_aggreg.isin(MAP)&d.identification_tot.eq('ok')].copy()
    x['species']=x.plantgenus+' '+x.plantspecies;x['visitor']=x.pollinatorgenus+' '+x.pollinatorspecies;x['family']=x.pollinatorfamily;x['order']=x.pollinatororder
    x['island_id']=x.id_network_aggreg.map(MAP).map(il);x['ref']='Parra2022_aggregate_'+x.id_network_aggreg.astype(str)
    rec['thebault_raw']=len(d);rec['thebault_local_networks']=d.id_network.nunique();rec['thebault_selected']=x.id_network.nunique()
    # Establish family/order for exact name pairs across the entire source.
    ty=d.assign(visitor=names(d.pollinatorgenus+' '+d.pollinatorspecies))[['visitor','pollinatorfamily','pollinatororder']].dropna().drop_duplicates()
    ty=ty[~ty.visitor.duplicated(keep=False)].set_index('visitor')
    def typefill(d):
        d['family']=d.visitor.map(ty.pollinatorfamily).fillna('');d['order']=d.visitor.map(ty.pollinatororder).fillna('');return d
    additions={'Parra2022':make(x,'Parra2022')}
    rows=[]
    for f in (S/'canary_archive').glob('Site*.csv'):
        k=re.match(r'Site\d+_(.+?)\d+\.csv',f.name)[1].lower().replace('tenerifeteno','tenerife').replace('tenerifesouth','tenerife')
        if k not in il:continue
        w=pd.read_csv(f,index_col=0)
        for v,row in w.iterrows():
            for p in row.index[pd.to_numeric(row,errors='coerce').gt(0)]:
                rows.append((il[k],re.sub(r' \([fm]\)$','',p),v,'Trøjelsgaard2015'))
    w=pd.DataFrame(rows,columns=['island_id','species','visitor','ref']);additions['CanaryOriginal']=make(typefill(w),'CanaryOriginal')
    h=json.load(open(S/'amami_hif/plant-pollinator-mpl-044.json'));ps={v['node']:v['attrs']['plant'] for v in h['nodes']};vs={v['edge']:v['attrs']['pollinator'] for v in h['edges']}
    a=pd.DataFrame([(il.get('amami'),ps[v['node']],vs[v['edge']],'Amami_original') for v in h['incidences']],columns=['island_id','species','visitor','ref']);additions['AmamiHIF']=make(typefill(a),'AmamiHIF')
    z=zipfile.ZipFile(next((S/'dopi').glob('*.zip')));a=zipfile.ZipFile(io.BytesIO(z.read(next(x for x in z.namelist() if x.endswith('DoPI_dataset.zip')))))
    d=pd.read_csv(a.open(next(x for x in a.namelist() if x.endswith('.csv'))),encoding='latin1',low_memory=False,dtype={'Grid Code':str});rec['dopi_raw']=len(d)
    x=d[d.Methodology.eq('DO')&d.Pollination.isin([1,2,3])&d.Interactions.gt(0)&d['Grid Code'].str.fullmatch(r'(\d{4}|\d{6}|\d{8}|\d{10})',na=False)&d.Latitude.between(49,61)&d.Longitude.between(-9,3)].copy()
    x=x.rename(columns={'Plant Species':'species','Pollinator Species':'visitor','Latitude':'latitude','Longitude':'longitude','Title':'ref'});x=x[accept(x.species).notna()&names(x.visitor).notna()];rec['dopi_qualified']=len(x)
    additions['DoPI']=make(typefill(points(x)),'DoPI')
    # Curated GloBI explicitly typed flower visitation or pollination only.
    # Exclude generic visits/interacts/hasHost records.
    cols=['bee_species','bee_family','interactionTypeName','plant_species','x','y','coordinated','plant_level','database','referenceDoi','referenceCitation']
    d=pd.read_csv(P/'v199_bees/GloBI_Curated.csv.gz',encoding='latin1',low_memory=False,usecols=cols)
    rec['bees_raw']=len(d);rec['bees_flower']=int(d.interactionTypeName.isin(['visitsflowersof','pollinates']).sum())
    x=d[d.coordinated.eq(True)&d.plant_level.eq('species_level')&d.interactionTypeName.isin(['visitsflowersof','pollinates'])&d.x.between(-180,180)&d.y.between(-90,90)&~(d.x.eq(0)&d.y.eq(0))].copy()
    x=x.rename(columns={'bee_species':'visitor','bee_family':'family','plant_species':'species','x':'longitude','y':'latitude'});x=x[accept(x.species).notna()&names(x.visitor).notna()].copy();x['order']='Hymenoptera';x['ref']=x.referenceDoi.fillna(x.referenceCitation).fillna(x.database);rec['bee_qualified']=len(x)
    b=make(points(x),'CuratedGloBI_bees') 
    def integrate(a,l,tag):
        d=a.merge(l[K].drop_duplicates(),on=K,how='left',indicator=True)
        new=d[d._merge.eq('left_only')][l.columns].drop_duplicates()
        rec['sources'][tag]=dict(native_edges=len(a[K].drop_duplicates()),novel_edges=len(new[K].drop_duplicates()),plants=a.species.nunique(),islands=a.island_id.nunique(),classified_edges=len(a[a.guild.ne('unresolved')][K].drop_duplicates()))
        return new
    allnew=[]
    for tag,a in additions.items():
        q=integrate(a,l,tag);allnew.append(q);l=pd.concat([l,q],ignore_index=True)
    pd.concat(allnew).to_csv(O/'new_edges.csv.gz',index=False);rec['primary_edges']=len(l[K].drop_duplicates());rec['primary_islands']=l.island_id.nunique()
    q=integrate(b,l,'CuratedGloBI_bees');q.to_csv(O/'bee_new_edges.csv.gz',index=False);rec['bee_union_edges']=len(pd.concat([l,q])[K].drop_duplicates());rec['bee_union_islands']=pd.concat([l,q]).island_id.nunique()
    (O/'sources.json').write_text(json.dumps(rec,indent=2,default=lambda x:x.item()));print(rec,flush=True)
def run(mode):
    out=O if mode=='primary' else P/'v199_bee_owner';out.mkdir(exist_ok=True)
    def read(n,l,reg):
        l,reg=old_network(n,l,reg);q=pd.read_csv(O/'new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False)
        if mode=='bees':q=pd.concat([q,pd.read_csv(O/'bee_new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False)])
        l=pd.concat([l,q[l.columns]],ignore_index=True)
        known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(reg.items()),columns=['visitor_key','guild'])]).drop_duplicates();known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)]
        return l,known.set_index('visitor_key').guild.to_dict(),dict(json.loads((O/'sources.json').read_text()),mode=mode)
    base.O=out;base.read_sources=read;base.main()
    import gzip
    f=out/'replay.json.gz';d=json.loads(gzip.decompress(f.read_bytes()));d['source']['old_edges']=17097;f.write_bytes(gzip.compress(json.dumps(d,allow_nan=False,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':
    if len(sys.argv)==1:main()
    else:run(sys.argv[1])
