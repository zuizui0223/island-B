"""Add open author floral traits and bird-bill morphology; audit real island
network intersections. Flower measurement types kept separate."""
import sys,pathlib,zipfile,re,json,gzip
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v199'))
import join as j
from paired_excess import model
P=j.P;E=P/'v200_extra';S=P/'v200_sources';O=P/'v200_owner';O.mkdir(exist_ok=True)
K=['island_id','genus','block'];I=['island_id','genus','sa','sb'];EK=['island_id','plant_key','visitor_key']
def named(s):
    return j.names(s.astype(str).str.replace('_',' ',regex=False))
def flowers(n):
    native=set(n.species);frames=[];receipt={}
    def add(k,x):
        x=x[x.gt(0)&np.isfinite(x)]
        q=x.rename('value').reset_index().rename(columns={x.index.name or 'index':'species'});q['axis']=k;q['native']=q.species.isin(native);frames.append(q)
        receipt[k]={'named_species':len(q),'native_species':int(q.native.sum())}
    a=pd.read_csv(E/'canary_mirror/TraitTable_DRYAD.csv',sep=';',encoding='latin1');a['species']=named(a.Species);a['value']=pd.to_numeric(a['Flower length [mm]'],errors='coerce')
    # Maximum flower length, not effective tube; status not used to relabel owner roster.
    q=a[a.species.notna()&a['Source of information'].notna()&a.value.between(.01,500)]
    add('canary_max_flower_length',q.groupby('species').value.median())
    q=q[q.Status.ne('A')];add('canary_non_alien_max_flower_length',q.groupby('species').value.median())
    with zipfile.ZipFile(E/'flores_raw/Data.zip') as z:d=pd.read_csv(z.open('Data/0_Raw_data.csv'),low_memory=False)
    d['species']=named(d.species);d=d[d.species.notna()].copy()
    for tag,var,unitfactor,flower in [('flores_corolla_depth','corolla',{'mm':1},False),('flores_nectar_volume','nectar_volume',{'ml':1000,'µl':1},True),('flores_sugar_per_flower','nectar_sugar_content',{'mg':1000,'µg':1},True),('flores_pollen_mass','pollen',{'g':1000,'mg':1,'µg':.001},True)]:
        q=d[d[var+'_references'].notna()&d[var+'_unit'].isin(unitfactor)].copy()
        if flower:q=q[q[var+'_regarding_flowering_unit'].eq('single flower')]
        q['value']=pd.to_numeric(q[var],errors='coerce')*q[var+'_unit'].map(unitfactor);q=q[q.value.gt(0)]
        add(tag,q.groupby(['species',var+'_references']).value.median().groupby('species').median())
    a=pd.read_excel(E/'hummingbird_mirror/0_Plant_names_and_traits.xlsx')
    a['species']=named(a['Plant species (following The Plant List)']);a['value']=pd.to_numeric(a['Corolla length (mm)'],errors='coerce')
    add('hummingbird_effective_corolla',a[a.species.notna()&a.value.between(.01,500)&a['Network ID (or reference) with corolla length measurements'].notna()].groupby('species').value.median())
    # Source-backed native Flora excerpts ALREADY present in owner DB. Tight
    # regex, never infer units/scope from adjacent organs. Keep explicit excerpt.
    with zipfile.ZipFile(P/'master.zip') as z:
        p=pd.read_csv(z.open(next(x for x in z.namelist() if x.endswith('all_species_trait_evidence.csv.gz'))),compression='gzip',low_memory=False)
    p=p[p.source_backed.astype(str).str.lower().eq('true')&p.source_kind.isin(['flora_or_monograph','gbif_species_description'])&p.confidence.isin(['medium','high'])&p.source_url.notna()&p.source_record_id.notna()&p.source_excerpt.notna()].copy()
    num=r'(\d+(?:\.\d+)?)\s*(?:[–—-]\s*(\d+(?:\.\d+)?)\s*)?(mm|cm)\b'
    pre=r'\s*(?:is|are|length|about|ca\.|c\.)?\s*'
    patterns={'own_explicit_tube':r'\bcorolla\s+tubes?'+pre+num+r'\s*(?:long|in length|;|,|\.)',
              'own_explicit_flower_length':r'\bflowers?'+pre+num+r'\s*(?:long|in length)\b',
              'own_explicit_flower_diameter':r'\bflowers?'+pre+num+r'\s*(?:in\s+diam(?:eter)?\.?|diameter|wide|across)\b',
              'own_explicit_petal_width':r'\bpetals?'+pre+num+r'\s*(?:wide|in width|broad)\b'}
    rows=[]
    for r in p[['species','source_url','source_record_id','source_excerpt']].drop_duplicates().itertuples(index=False):
        for tag,pat in patterns.items():
            for m in re.finditer(pat,r.source_excerpt,re.I):
                lo=float(m[1]);hi=float(m[2] or m[1]);mul=10 if m[3].lower()=='cm' else 1
                if 0<lo<=hi<=500/mul and hi/lo<=10:
                    rows.append(dict(species=r.species,axis=tag,value=np.sqrt(lo*hi)*mul,source_url=r.source_url,source_record_id=r.source_record_id,matched_text=m[0]))
    ev=pd.DataFrame(rows).drop_duplicates();ev.to_csv(O/'own_excerpt_evidence.csv.gz',index=False)
    for tag,q in ev.groupby('axis'):
        q=q.groupby(['species','source_url','source_record_id']).value.median().groupby('species').agg(['median','min','max'])
        add(tag,q.loc[q['max']/q['min']<=3,'median'])
    out=pd.concat(frames,ignore_index=True);out.to_csv(O/'extra_flower_traits.csv.gz',index=False)
    return out,receipt
def bird(n,l,reg,F):
    a=pd.read_excel(E/'hummingbird_mirror/00_Hummingbird_names_and_traits.xlsx');a['visitor']=named(a['Taxonomy following IOC 2019']);a['bill']=pd.to_numeric(a['mean bill length (mm)'],errors='coerce')
    a=a[a.visitor.notna()&a.bill.gt(0)&pd.to_numeric(a['n (total)'],errors='coerce').gt(0)].copy();a['visitor_key']=a.visitor.map(lambda v:j.ident('visitor',v));bill=np.log(a.drop_duplicates('visitor_key').set_index('visitor_key').bill)
    md=pd.read_excel(E/'hummingbird_mirror/000_Networks_metadata.xlsx');assert len(md)==93
    z=md.rename(columns={'Network ID':'point_id','Latitude':'latitude','Longitude':'longitude'})
    mp=j.exact_points(z[['point_id','latitude','longitude']],j.G).set_index('point_id').island_id.to_dict()
    files=list((E/'hummingbird_mirror').glob('[0-9]*.csv'));assert len(files)==93
    rows=[];raw=0
    for f in files:
        id=int(f.name.split('_')[0])
        try:d=pd.read_csv(f,sep=';',encoding='utf-8-sig',index_col=0)
        except UnicodeDecodeError:d=pd.read_csv(f,sep=';',encoding='latin1',index_col=0)
        a0=d.stack().rename('weight').reset_index();a0.columns=['species','visitor','weight'];a0['weight']=pd.to_numeric(a0.weight,errors='coerce');a0=a0[a0.weight.gt(0)];raw+=len(a0)
        if id not in mp:continue
        a0['island_id']=mp[id];a0['network_id']=id;rows.append(a0)
    q=pd.concat(rows,ignore_index=True);q['species']=named(q.species);q['visitor']=named(q.visitor);q=q.dropna(subset=['species','visitor']).merge(n,on=['island_id','species'],validate='many_to_one')
    q['plant_key']=q.species.map(lambda v:j.ident('plant',v));q['visitor_key']=q.visitor.map(lambda v:j.ident('visitor',v));q['guild']='flower_visiting_birds'
    q=q.merge(l[EK].drop_duplicates(),on=EK,how='left',indicator=True);new=q[q._merge.eq('left_only')].copy();new.to_csv(O/'bird_native_new_edges.csv.gz',index=False)
    # Bird native records added for bird-only sensitivity; baseline remains v199.
    b=l[l.visitor_key.isin(bill.index)][['island_id','species','genus','visitor_key']].drop_duplicates()
    q=q[['island_id','species','genus','visitor_key']].drop_duplicates();b0=b.copy();b=pd.concat([b,q],ignore_index=True).drop_duplicates();b['value']=b.visitor_key.map(bill)
    rec=dict(networks=len(files),raw_positive_edges=raw,polygon_mapped_networks=len(mp),matched_native_edges=len(q),novel_native_edges=len(new[EK].drop_duplicates()),native_islands=q.island_id.nunique(),native_species=q.species.nunique(),bill_species=len(bill))
    gg=pd.read_csv(P/'corrected_geo.csv',dtype={'island_id':str}).drop_duplicates('island_id').set_index('island_id')
    c=F[F.axis.eq('hummingbird_effective_corolla')].set_index('species').value
    rows=[]
    for (i,s),w in b.groupby(['island_id','species']):
        g=w.genus.iloc[0];a=w.value.dropna().to_numpy();p=b[b.island_id.eq(i)&b.genus.ne(g)][['visitor_key','value']].drop_duplicates().value.dropna().to_numpy()
        if not len(a) or len(p)<2 or i not in gg.index:continue
        rows.append(dict(island_id=i,species=s,genus=g,block=gg.loc[i,'spatial_block'],mean_bill=float(np.mean(a)),pool_bill=float(np.mean(p)),bill_resid=float(np.mean(a)-np.mean(p)),n_bill=len(a),pool_n=len(p),flower=np.log(c.get(s,np.nan))))
    d=pd.DataFrame(rows);d.to_csv(O/'bird_profiles.csv.gz',index=False)
    rec['bill_profile_species']=d.species.nunique();rec['bill_profile_islands']=d.island_id.nunique();rec['bill_and_flower_species']=d.loc[d.flower.notna(),'species'].nunique()
    # Exact fixed strict pair intersections, do not manufacture new radiation pairs.
    p=pd.read_csv(P/'v199_owner/pairs.csv.gz',low_memory=False);p=p[p.strict].copy()
    lookup=d.set_index(['island_id','species']).to_dict('index');hits=[]
    for r in p.itertuples():
        i,h=r.island_id.split('|');a=lookup.get((i,r.sa));b=lookup.get((h,r.sb))
        if a is not None and b is not None:
            hits.append(dict(island_id=r.island_id,genus=r.genus,sa=r.sa,sb=r.sb,block=r.block,bill_diff=b['mean_bill']-a['mean_bill'],flower_diff=b['flower']-a['flower'],min_bill=min(a['n_bill'],b['n_bill'])))
    z=pd.DataFrame(hits,columns=['island_id','genus','sa','sb','block','bill_diff','flower_diff','min_bill']);z.to_csv(O/'bird_strict_pairs.csv.gz',index=False)
    rec['strict_bill_pairs']=len(z);rec['strict_bill_m2']=int(z.min_bill.ge(2).sum());rec['strict_joint_pairs']=int(z.flower_diff.notna().sum())
    results={};mom={}
    for m in [1,2]:
        w=d[d.n_bill.ge(m)].dropna(subset=['flower']).copy();rec[f'joint_local_m{m}']=dict(rows=len(w),islands=w.island_id.nunique(),genera=w.genus.nunique(),blocks=w.block.nunique())
        for y,tt in [('mean_bill',['flower','pool_bill']),('bill_resid',['flower'])]:
            group=w.groupby(K)[[y]+tt].mean().reset_index()
            a,b=model(group,y,tt,['flower']);key=f'{m}/{y}';results[key]=a
            if b is not None:mom[key]=b
    return dict(receipt=rec,results=results,moments=mom)
def main():
    n,l,reg,_=j.network(P);l,reg=j.old_network(n,l,reg);q=pd.read_csv(P/'v199_owner/new_edges.csv.gz',dtype={'island_id':str},keep_default_na=False);l=pd.concat([l,q[l.columns]],ignore_index=True);l=l.drop_duplicates(EK)
    assert len(l)==19965
    f,r=flowers(n);b=bird(n,l,reg,f);b['floral_receipt']=r
    (O/'extra_results.json.gz').write_bytes(gzip.compress(json.dumps(b,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0));print(r,b['receipt'],flush=True)
if __name__=='__main__':main()
