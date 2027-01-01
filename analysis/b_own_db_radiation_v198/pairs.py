"""v198: exact named-island published network expansion and native congener pair
design. Island-level locality does not assert exact site coordinates. Source
records without verified island or valid species identity are excluded."""
import sys,pathlib,zipfile,itertools,functools,json,gzip,re
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1]
for v in [188,189,190,191,193,195]:sys.path.insert(0,str(R/f'b_own_db_radiation_v{v}'))
from morph import network,ident
from pool import pool_context,portfolio,context
from point_join import exact_points
from observed_niche import metrics
from paired_excess import model
from rarefied_endemic import expected
from endemic_pairs import hav
from expand import FAMILY
P=pathlib.Path('private_inputs'); O=P/'v198_owner'; O.mkdir(exist_ok=True)
S=P/'v198_sources'
BIN=r'[A-Z][A-Za-z-]+ [a-z][a-z-]+'
def names(s):
    s=s.astype(str).str.strip()
    return s.where(s.str.fullmatch(BIN)&~s.str.split().str[1].isin(['sp','spp','cf','aff','unknown','indet']))
def guild(order,genus,fam,old):
    # Hymenoptera without family is not automatically a bee.
    if old is not None:return old
    if genus=='Bombus':return 'bombus'
    if fam in FAMILY:return FAMILY[fam]
    return {'Diptera':'diptera','Lepidoptera':'lepidoptera','Coleoptera':'beetle','Aves':'flower_visiting_birds'}.get(order,'unresolved')
def read_sources(n,l,reg):
    with zipfile.ZipFile(P/'recovered_191/v191_gazetteer.zip') as z:
        g=pd.read_csv(z.open('island_names.csv.gz'),compression='gzip',low_memory=False)
    # Dore references: exact island in title or primary location text.
    # Lesvos: Kantsa et al 2018 doi:10.1038/s41467-018-03448-w;
    # Tenerife elevational network doi:10.1111/jbi.13615.
    # Mahe: independent explicit locality in IWDB workbook info.
    nodes={'tenerife':(2510529,'ES'),'mauritius':(934293,'MU'),'chiloe':(3895071,'CL'),'mahe':(241274,'SC')}
    rows=[]
    for k,(gid,cc) in nodes.items():
        z=g[g.geoname_id.eq(gid)&g.country.eq(cc)][['latitude','longitude']].drop_duplicates()
        assert len(z)==1
        rows.append((k,*z.iloc[0]))
    rows.append(('lesvos',39.3,26+23.4/60))
    islands=exact_points(pd.DataFrame(rows,columns=['point_id','latitude','longitude']),P/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg').set_index('point_id').island_id.to_dict()
    d=pd.read_csv(S/'dore/network interaction data.txt',sep='\t',encoding='latin1',low_memory=False)
    # Source title/verified source explicitly names a single island; do not
    # impute Galapagos, Azores, Amami or mixed-island network identities.
    lookup={6:'tenerife',40:'mauritius',41:'mauritius',34:'chiloe',346:'lesvos',408:'tenerife',409:'tenerife',410:'tenerife',411:'tenerife',**{i:'mahe' for i in range(63,71)}}
    x=d[d.id_network.isin(lookup)].copy()
    x['island_id']=x.id_network.map(lookup).map(islands)
    x['species']=names(x.plantgenus+' '+x.plantspecies);x['visitor']=names(x.pollinatorgenus+' '+x.pollinatorspecies)
    x['order']=x.pollinatororder;x['family']='';x['ref']=x.Complete_ref;x.loc[x.id_network.between(63,70),'ref']='10.1038/nature21071';x['source']='Dore'
    # Restoration source has species IDs and full names, plus explicitly named
    # island. Only actual observed nonzero interactions and full binomials.
    w=pd.ExcelFile(next((S/'iwdb').glob('*.xlsx')))
    meta=pd.read_excel(w,'info',header=None);assert meta.astype(str).apply(lambda c:c.str.contains('Mahé',regex=False)).any().any()
    a=pd.read_excel(w,'Plant species',header=1);b=pd.read_excel(w,'Pollinator species',header=1)
    ps=a.set_index('Plant species ID')['Plant species name'].to_dict()
    vs=b.set_index('Pollinator species ID')['Pollinator species name'].to_dict()
    fam=b.set_index('Pollinator species ID')['Family'].to_dict();order=b.set_index('Pollinator species ID')['Class/order'].to_dict()
    t=pd.read_excel(w,'64 networks_no.visits');cols=[c for c in t.columns if c in vs]
    y=t.melt(id_vars=['Plant species ID','Network ID'],value_vars=cols,var_name='vid',value_name='visits')
    y=y[pd.to_numeric(y.visits,errors='coerce').gt(0)].copy();y['species']=names(y['Plant species ID'].map(ps));y['visitor']=names(y.vid.map(vs));y['family']=y.vid.map(fam);y['order']=y.vid.map(order);y['island_id']=islands.get('mahe');y['ref']='10.1038/nature21071';y['source']='IWDB'
    cols=['island_id','species','visitor','family','order','ref','source']
    u=pd.concat([x[cols],y[cols]],ignore_index=True).dropna(subset=['species','visitor','island_id'])
    u['plant_key']=u.species.map(lambda x:ident('plant',x));u['visitor_key']=u.visitor.map(lambda x:ident('visitor',x))
    u['guild']=[guild(o,v.split()[0],f,reg.get(k)) for o,v,f,k in zip(u.order,u.visitor,u.family,u.visitor_key)]
    # Match by fixed native roster, never redefine nativeness.
    u=u.merge(n,on=['island_id','species'],validate='many_to_one')
    u['plant_genus']=u.genus;u['study']=u.ref.map(lambda x:ident('reference',x));u['provider']=u.source.map(lambda x:ident('provider',x));u['relation']='flower'
    keys=['island_id','plant_key','visitor_key'];z=u.merge(l[keys].drop_duplicates(),on=keys,how='left',indicator=True)
    add=z[z._merge.eq('left_only')][l.columns].drop_duplicates()
    rec={'dore_rows':len(d),'dore_networks':int(d.id_network.nunique()),'dore_studies':int(d.Complete_ref.nunique()),'dore_selected_networks':int(x.id_network.nunique()),'iwdb_networks':int(t['Network ID'].nunique()),'iwdb_positive_visits':len(y),'mapped_islands':len(islands),'sources':{}}
    for k,v in z.groupby('source'):
        rec['sources'][k]={'native_edges':len(v[keys].drop_duplicates()),'novel_edges':len(v[v._merge.eq('left_only')][keys].drop_duplicates()),'native_plants':v.species.nunique(),'islands':v.island_id.nunique()}
    add.to_csv(O/'new_edges.csv.gz',index=False)
    m=pd.concat([l,add],ignore_index=True);known=pd.concat([m[['visitor_key','guild']],pd.DataFrame(list(reg.items()),columns=['visitor_key','guild'])]).drop_duplicates();known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)]
    return m,known.set_index('visitor_key').guild.to_dict(),rec
def bsdb(n):
    t=pd.read_csv(S/'bsdb/Zell_df_12_29_23.csv',low_memory=False)
    t['species']=names(t.tnrs_Sciname)
    t=t[t.species.notna()&t.tnrs_infrasp_rank.isna()&t.Infrasp.isna()&t.tnrs_status.isin(['Accepted','Synonym'])].copy()
    native=set(n.species)
    t=t[t.species.isin(native)]
    # Species-level floral evidence only. Exclude genus/family label where
    # direct trait-source field is missing; source-provided categorical states.
    sym=t[t['trait.source'].notna()&t.FlrSymCheck.isin(['radial','bilateral','slightly zygomorphic','asymmetric'])]
    def unambiguous(q,c):
        q=q[['species',c]].dropna().drop_duplicates();q=q[~q.species.duplicated(keep=False)];return q.set_index('species')[c]
    sym=unambiguous(sym,'FlrSymCheck')
    t['compat']=1-pd.to_numeric(t.ISI_value,errors='coerce')
    q=t[t.ISItype.eq('ISIfruits')&t['bs.Source'].notna()&t.compat.between(0,3)].groupby('species').compat.median()
    sc=unambiguous(t[t['bs.Source'].notna()],'BreedingSys')
    out=pd.concat([sym.rename('symmetry'),q.rename('compat'),sc.rename('SC')],axis=1);out.to_csv(O/'bsdb_native.csv.gz')
    return out,{'rows_native':len(t),'native_names':t.species.nunique(),'symmetry_species':len(sym),'manual_fruit_compat_species':len(q),'SC_species':len(sc)}
def contextual(n,s):
    a=n.merge(s.rename('value'),left_on='species',right_index=True,validate='many_to_one')
    g=a.groupby(['island_id','genus']).value.agg(['sum','size']).reset_index();t=g.groupby('island_id').agg(total=('sum','sum'),count=('size','sum'),ng=('genus','size'))
    z=n[['island_id','genus']].drop_duplicates().merge(t,on='island_id').merge(g,on=['island_id','genus'],how='left');z['n']=z['count']-z['size'].fillna(0);z['g']=z.ng-z['size'].notna().astype(int);z['compat']=(z.total-z['sum'].fillna(0))/z.n.where(z.n>0)
    return z.loc[z.n.ge(5)&z.g.ge(3),['island_id','genus','compat']]
def main():
    n,l,reg,_=network(P);l,reg,source=read_sources(n,l,reg);traits,breeding=bsdb(n)
    K=['island_id','genus']
    C=pool_context(n,l,reg);C=C[C.plants.ge(5)&C.genera.ge(3)&C.visitors.ge(8)&C.links.ge(10)&C.pool_classified.ge(.5)].copy();C['fd']=1-C.pool_simp
    C=C.merge(context(n,portfolio(l,reg),3,2)[K+['local_backup']],on=K,how='left',validate='one_to_one')
    af=pd.read_csv(P/'v197_owner/autofertility_context.csv.gz',dtype={'island_id':str});af=af[af.autofertility_n.ge(5)&af.autofertility_genera.ge(3)]
    C=C.merge(af[K+['autofertility']],on=K,how='left',validate='one_to_one').merge(contextual(n,traits.compat.dropna()),on=K,how='left',validate='one_to_one')
    geo=pd.read_csv(P/'v190_macro.csv.gz',low_memory=False,dtype={'island_id':str});geo=geo[geo.panel.eq('full')][K+['area','outer_gap','nearest_island','fragment','climate_heterogeneity']]
    C=C.merge(geo,on=K,validate='one_to_one');ctx=C.set_index(K).to_dict('index')
    gg=pd.read_csv(P/'corrected_geo.csv',dtype={'island_id':str}).drop_duplicates('island_id').set_index('island_id')
    t=l.assign(guild=l.visitor_key.map(reg).fillna('unresolved'));prof={}
    for (i,s),z in t.groupby(['island_id','species']):
        v=z[['visitor_key','guild']].drop_duplicates();w=v[v.guild.ne('unresolved')]
        if len(w) and len(w)/len(v)>=.5:prof[i,s]=(set(w.visitor_key),w.guild.value_counts().to_dict(),set(z.study))
    pools={i:z[['genus','visitor_key','guild']].drop_duplicates() for i,z in t[t.guild.ne('unresolved')].groupby('island_id')}
    @functools.lru_cache(None)
    def poolprof(i,g):
        q=pools[i];q=q[q.genus.ne(g)][['visitor_key','guild']].drop_duplicates();return set(q.visitor_key),q.guild.value_counts().to_dict(),set()
    cats=sorted(set(reg.values()))
    def vct(a):return tuple(a[1].get(c,0) for c in cats)
    @functools.lru_cache(None)
    def rare(a,b,m):return expected(a,b,m)
    status=pd.read_csv(P/'chapter1_status_flora.csv.gz',dtype={'island_id':str},usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    status=status[status.origin_status.eq('native')&status.endemic_status.isin(['endemic','nonendemic'])][['island_id','species','endemic_status']].drop_duplicates()
    status=n.merge(status,on=['island_id','species'],validate='one_to_one')
    ranges=n.groupby('species').island_id.agg(set).to_dict()
    status=status.merge(C[K],on=K,validate='many_to_one')
    st=status[(status.endemic_status.eq('endemic')&status.species.map(lambda s:len(ranges[s])==1))|status.apply(lambda r:(r.island_id,r.species) in prof,axis=1)|status.species.isin(traits.index[traits.symmetry.notna()])]
    sy=traits.symmetry.dropna().to_dict()
    rows=[]
    for g,w in st.groupby('genus'):
        for (i,a),(j,b) in itertools.combinations(w.groupby('island_id'),2):
            if i not in gg.index or j not in gg.index:continue
            aa=gg.loc[i,['island_latitude','island_longitude']].to_numpy(float);bb=gg.loc[j,['island_latitude','island_longitude']].to_numpy(float)
            km=hav(aa,bb)
            if not np.isfinite(km) or km>1000:continue
            x,z=ctx[i,g],ctx[j,g];pp,pq=poolprof(i,g),poolprof(j,g)
            if min(len(pp[0]),len(pq[0]))<8:continue
            midlat=(aa[0]+bb[0])/2;midlon=(aa[1]+((bb[1]-aa[1]+180)%360-180)/2+180)%360-180
            base=dict(island_id=i+'|'+j,genus=g,block=f'{int((midlat+90)//15)}:{int((midlon+180)//15)}',log_distance=np.log1p(km),pool_turnover=metrics(pp,pq)[1])
            for c in ['fd','local_backup','autofertility','compat','pool_log_visitors','pool_coverage','area','outer_gap','nearest_island','fragment','climate_heterogeneity']:base[c]=(x[c]+z[c])/2
            for sa,ea in a[['species','endemic_status']].itertuples(index=False,name=None):
              for sb,eb in b[['species','endemic_status']].itertuples(index=False,name=None):
                strict=ea==eb=='endemic' and len(ranges[sa])==len(ranges[sb])==1 and sa!=sb
                pa,pb=prof.get((i,sa)),prof.get((j,sb));sym=(sa in sy and sb in sy and sa!=sb)
                if not strict and not sym and (pa is None or pb is None):continue
                r=dict(base,sa=sa,sb=sb,strict=strict,conspecific=sa==sb,disjoint=not bool(ranges[sa]&ranges[sb]))
                if sym:r['symmetry']=int(sy[sa]!=sy[sb])
                if pa is not None and pb is not None:
                    r['identity'],r['guild'],shared=metrics(pa,pb)
                    r['min_degree']=min(len(pa[0]),len(pb[0]));r['log_degree']=np.log1p(r['min_degree']);r['shared_study']=int(shared)
                    for m in (2,3):
                        if r['min_degree']>=m:r[f'rare{m}']=rare(vct(pa),vct(pb),m);r[f'poolrare{m}']=rare(vct(pp),vct(pq),m)
                rows.append(r)
    d=pd.DataFrame(rows);d.to_csv(O/'pairs.csv.gz',index=False);print('pairs',d.shape,flush=True)
    source['old_edges']=16581;source['total_edges']=len(l[['island_id','plant_key','visitor_key']].drop_duplicates());source['total_network_islands']=l.island_id.nunique()
    results={};mom={};support={};keys=['island_id','genus','block']
    def add(label,w,y,terms):
        q=w.dropna(subset=[y]+terms);u=q.groupby(keys)[[y]+terms].mean().reset_index()
        r,m=model(u,y,terms,['mean','fd','local_backup','fd_backup','autofertility','compat','symmetry','pool_turnover','fd_assurance'])
        results[label]=r
        if m is not None:mom[label]=m
    def cov(w):return dict(pairs=len(w),units=len(w[keys].drop_duplicates()),islands_pairs=w.island_id.nunique(),genera=w.genus.nunique(),blocks=w.block.nunique())
    def inter(w,a,b,new):
        w=w.copy()
        # Equal geographic-pair weight at the analysis unit level.
        u=w.groupby(keys)[[a,b]].mean().reset_index().dropna()
        if not len(u):w[new]=np.nan;return w
        wt=1/u.groupby('island_id').island_id.transform('size')
        for c in [a,b]:
            mu=np.average(u[c],weights=wt);sd=np.sqrt(np.average((u[c]-mu)**2,weights=wt))
            w[c+'_z']=(w[c]-mu)/sd if sd>0 else np.nan
        w[new]=w[a+'_z']*w[b+'_z'];return w
    for label,w in [('strict',d[d.strict]),('all_congeners',d[~d.conspecific]),('disjoint',d[d.disjoint])]:
        support[label]=cov(w)
        for y in ['symmetry','guild','rare2','rare3']:
            q=w.dropna(subset=[y]).copy();support[label+'/'+y]=cov(q)
            if y!='symmetry':
                q=q[q.min_degree.ge(2 if y!='rare3' else 3)]
                if y.startswith('rare'):q['response']=q[y]-q['pool'+y]
                else:q['response']=q[y]
            else:q['response']=q[y]
            terms=['fd','pool_turnover','log_distance','pool_log_visitors']+([] if y=='symmetry' else ['log_degree'])
            for spec,tt in [('fd',['fd']),('adjusted',terms),('geography',terms+['area','outer_gap','nearest_island','fragment','climate_heterogeneity'])]:
                add(label+'/'+y+'/'+spec,q,'response',tt)
            q=inter(q,'fd','local_backup','fd_backup')
            add(label+'/'+y+'/backup',q,'response',terms+['local_backup','fd_backup'])
            for var in ['autofertility','compat']:
                v=inter(q,'fd',var,'fd_assurance')
                add(label+'/'+y+'/'+var,v,'response',terms+['local_backup','fd_backup',var,'fd_assurance'])
            if y!='symmetry':
                add(label+'/'+y+'/flower',q,'response',terms+['symmetry'])
    for m in [2,3]:
        y='rare'+str(m)
        w=d.dropna(subset=[y]);cons=w[w.conspecific]
        ref=cons.groupby(keys)[y].mean().rename('ref').reset_index()
        # Focal-identity anchor: one of the same species occurs on both islands
        # with a measured profile; average two possible identity anchors.
        lookup={(r.island_id,r.genus,r.sa):getattr(r,y) for r in cons.itertuples()}
        q=w[~w.conspecific].copy()
        def anchor(r):
            z=[lookup[k] for k in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if k in lookup]
            return np.mean(z) if z else np.nan
        q['anchor']=q.apply(anchor,axis=1)
        for label,v in [('genus',q.merge(ref,on=keys,validate='many_to_one')),('anchor',q.dropna(subset=['anchor']).assign(ref=lambda x:x.anchor))]:
            v=v.copy();v['excess']=v[y]-v.ref;support[f'{label}_{m}']=cov(v)
            v=inter(v,'fd','local_backup','fd_backup')
            for spec,tt in [('mean',[]),('fd',['fd']),('adjusted',['fd','pool_turnover','log_distance','pool_log_visitors']),('backup',['fd','pool_turnover','log_distance','local_backup','fd_backup']),('geography',['fd','pool_turnover','log_distance','local_backup','fd_backup','area','outer_gap','nearest_island','fragment','climate_heterogeneity'])]:
                add(f'{label}_{m}/{spec}',v,'excess',tt)
            for var in ['autofertility','compat']:
                z=inter(v,'fd',var,'fd_assurance')
                add(f'{label}_{m}/{var}',z,'excess',['fd','pool_turnover','log_distance','local_backup','fd_backup',var,'fd_assurance'])
    out=dict(source=source,traits=breeding,support=support,results=results,moments=mom)
    (O/'replay.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
    print('receipt',source,breeding,'support',support,'fitted',len(mom),flush=True)
if __name__=='__main__':main()
