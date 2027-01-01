"""Independent published radiation membership vs own native roster and realized networks.
Require exact island aliases/point-in-polygon and area agreement; validate species
presence counts against source table. Never substitute genus for species."""
import argparse,pathlib,subprocess,re,unicodedata,zipfile,json
import numpy as np,pandas as pd
from morph import network,binom
from scipy.spatial.distance import pdist
PAGES={15:'Adenophorus',16:'Aeonium_Alliance',17:'Argyranthemum',18:'Bidens',21:'Coprosma',22:'Crambe',23:'Cyrtandra_Fiji',24:'Cyrtandra_Hawaii',26:'Echium',27:'Euphorbia',28:'Helianthemum',29:'Kadua',30:'Labordia',31:'Limonium',32:'Lipochaeta',33:'Lobeliads',34:'Lotus',35:'Melicope',36:'Micromeria',37:'Mints',38:'Myrsine',39:'Panicum',40:'Peperomia',41:'Pittosporum',42:'Polyscias',43:'Pritchardia',44:'Psychotria',45:'Scalesia',46:'Schiedea',47:'Sicyos',48:'Sideritis',49:'Silversword_Alliance',50:'Sonchus_Alliance',51:'Tetramolopium',52:'Tolpis'}
def norm(x):
    return ''.join(c for c in unicodedata.normalize('NFKD',x.lower().replace('_',' ')) if not unicodedata.combining(c)).strip()
def parse(pdf):
    out=[]
    for page,r in PAGES.items():
        lines=subprocess.check_output(['pdftotext','-f',str(page),'-l',str(page),'-layout',str(pdf),'-'],text=True).splitlines()
        h=next(x for x in lines if 'Species' in x and 'Type' in x)
        cols=[(m.group(),(m.start()+m.end()-1)/2) for m in re.finditer(r'\S+',h) if m.group() not in ['Species','Type']]
        for line in lines:
            m=re.search(r'\s+(SP|COMB|SUB)(?=\s|$)',line)
            if not m or m.group(1)=='SUB':continue
            label=unicodedata.normalize('NFKC',line[:m.start()].strip())
            species=binom(label) if re.fullmatch(r'[A-Z][A-Za-z-]+_[a-z-]+',label) else None
            for v in re.finditer(r'(?<!\S)1(?!\S)',line[m.end():]):
                pos=m.end()+v.start();i,x=min(cols,key=lambda t:abs(t[1]-pos))
                if abs(x-pos)<=3.5:out.append((r,i,label,species))
    return pd.DataFrame(out,columns=['Radiation','Islands','label','species'])
def crosswalk(p,d):
    g=pd.read_csv(zipfile.ZipFile(p/'recovered_191/v191_gazetteer.zip').open('island_names.csv.gz'),compression='gzip')
    g['norm']=g.name.map(norm)
    # Permit only generic geographical prefixes/suffixes, not fuzzy matches.
    def strip(x):return re.sub(r' (islands?|uhartea)$','',re.sub(r'^(?:isla de |isla |island of |ile de |ilha de |isola di |isola )','',x))
    g['base']=g.norm.map(strip)
    polygon=p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'
    geo=pd.read_csv(p/'corrected_geo.csv',usecols=['island_id','area_km2'])
    bounds={'Canary_Islands':('ES',27,30,-19,-13),'Fiji':('FJ',-22,-12,170,-175),'Hawaii':('US',18,24,-166,-154),'Galápagos':('EC',-2,2,-93,-88)}
    rows=[]
    for (a,i),w in d.groupby(['Archipelago','Islands']):
        c,lo,hi,x,y=bounds[a];name=norm(i);name={'g canaria':'gran canaria'}.get(name,name)
        # Rambi/Rabi is not auto-resolved: no undocumented synonym substitution.
        longitude=(g.longitude.between(x,y) if x<y else (g.longitude.ge(x)|g.longitude.le(y)))
        q=g[(g.country.eq(c))&g.latitude.between(lo,hi)&longitude&(g.norm.eq(name)|g.base.eq(name))].drop_duplicates(['latitude','longitude'])
        helper="""from osgeo import ogr
import json,sys
ds=ogr.Open(sys.argv[1]);layer=ds.GetLayer()
assert layer.GetSpatialRef().GetAuthorityCode(None)=='4326'
ids=[]
for lon,lat in json.load(sys.stdin):
    point=ogr.Geometry(ogr.wkbPoint);point.AddPoint_2D(lon,lat)
    layer.SetSpatialFilter(point);layer.ResetReading()
    ids.extend(f.GetField('island_id') for f in layer if f.GetGeometryRef().Contains(point))
print(json.dumps(ids))
"""
        ids=json.loads(subprocess.check_output(['/usr/bin/python3','-c',helper,str(polygon)],input=json.dumps(q[['longitude','latitude']].values.tolist()),text=True))
        hits=pd.DataFrame({'island_id':ids},dtype=object).merge(geo,on='island_id')
        hits=hits[hits.area_km2.div(w.Area.median()).between(.5,2)]
        keys=hits.island_id.unique()
        rows.append((a,i,keys[0] if len(keys)==1 else None,'matched' if len(keys)==1 else ('ambiguous' if len(keys)>1 else 'unmatched'),len(q),len(keys)))
    return pd.DataFrame(rows,columns=['Archipelago','Islands','island_id','match_status','gazetteer_points','polygon_candidates'])
def main(p,o):
    src=p/'v194_sources/Bree2026';d=pd.read_csv(src/'all_radiations_data.csv',sep=';');d=d[d.Classification.eq('Plants')&d.Radiation.ne('Adenophorus')].copy()
    mat=parse(src/'Supplementary_Online_Data.pdf');mat=mat[mat.Radiation.ne('Adenophorus')]
    counts=mat.groupby(['Radiation','Islands']).size().rename('parsed_count').reset_index();d=d.merge(counts,on=['Radiation','Islands'],how='left');d['count_valid']=d.parsed_count.eq(d.SpIsland)
    geo=crosswalk(p,d);d=d.merge(geo,on=['Archipelago','Islands'],validate='many_to_one')
    n,l,reg,bees=network(p);l=l.assign(guild=l.visitor_key.map(reg)).dropna(subset=['guild']).drop_duplicates(['island_id','plant_key','visitor_key'])
    m=mat.dropna(subset=['species']);out=[]
    for row in d.itertuples():
        if not row.count_valid or row.island_id is None:continue
        k=row.island_id;s=m[(m.Radiation.eq(row.Radiation))&m.Islands.eq(row.Islands)].species.unique()
        genera=set(m[m.Radiation.eq(row.Radiation)].species.str.split().str[0])
        exact=n[n.island_id.eq(k)&n.species.isin(s)]
        z=l[l.island_id.eq(k)]
        pool=z[~z.genus.isin(genera)]
        vc=pool[['visitor_key','guild']].drop_duplicates().guild.value_counts();N=vc.sum()
        fd=1-(vc*(vc-1)).sum()/(N*(N-1)) if N>=2 else np.nan
        prof=z[z.species.isin(exact.species)]
        c=prof.groupby(['species','guild']).visitor_key.nunique().unstack(fill_value=0)
        nprof=len(c);hel=np.mean(pdist(np.sqrt(c.div(c.sum(axis=1),axis=0)),metric='euclidean'))/np.sqrt(2) if nprof>=2 else np.nan
        # Retain only actual multi-partner plant profiles for overlap.
        q=pool.groupby(['genus','species','guild']).visitor_key.nunique().unstack(fill_value=0)
        q=q[q.sum(axis=1)>=2];backup=((q*(q-1)).sum(axis=1)/(q.sum(axis=1)*(q.sum(axis=1)-1))).groupby(level=0).mean().mean()
        out.append(dict(Radiation=row.Radiation,Archipelago=row.Archipelago,Islands=row.Islands,island_id=k,SpIsland=row.SpIsland,SIE=row.SIE,source_named=len(s),native_exact=exact.species.nunique(),network_species=nprof,pool_visitors=int(N),pool_genera=pool.genus.nunique(),guild_fd=fd,backup=backup,hellinger=hel))
    x=pd.DataFrame(out);x.to_csv(o/'radiation_join.csv.gz',index=False);d.to_csv(o/'radiation_audit.csv.gz',index=False);geo.to_csv(o/'radiation_crosswalk.csv.gz',index=False)
    def support(z):
        return {'rows':len(z),'radiations':z.Radiation.nunique(),'islands':z.Islands.nunique(),'archipelagos':z.Archipelago.nunique()}
    r={'published':support(d),'count_valid':support(d[d.count_valid]),'geography':{'source_named_islands':len(geo),'matched':int(geo.match_status.eq('matched').sum())},'validated_join':support(x),'native_overlap':support(x[x.native_exact.gt(0)]),'direct_at_least_one':support(x[x.network_species.ge(1)]),'direct_at_least_two':support(x[x.network_species.ge(2)]),'direct_at_least_three':support(x[x.network_species.ge(3)]),'pool_ge_8':support(x[x.pool_visitors.ge(8)&x.pool_genera.ge(3)]),'by_archipelago':{},'paired_descriptive':[]}
    for a,z in x.groupby('Archipelago'):
        r['by_archipelago'][a]={'joined':support(z),'native':support(z[z.native_exact.gt(0)]),'profiles2':support(z[z.network_species.ge(2)])}
    # Only paired direct niche rows. Report support and descriptive associations;
    # do not use repeated clade-island cells as independent islands.
    for nmin in [2,3]:
        z=x[x.network_species.ge(nmin)&x.pool_visitors.ge(8)&x.pool_genera.ge(3)].dropna(subset=['guild_fd','hellinger'])
        item={'min_profiles':nmin,**support(z)}
        if len(z)>=3:
            for v in ['SpIsland','SIE','hellinger']:
                item['rho_'+v]=float(z.guild_fd.corr(z[v],method='spearman')) if z[v].nunique()>1 and z.guild_fd.nunique()>1 else None
        r['paired_descriptive'].append(item)
    (o/'radiation_summary.json').write_text(json.dumps(r,indent=2,allow_nan=False));print(json.dumps(r,indent=2))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
