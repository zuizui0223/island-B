"""Integrate independently acquired positive visits using exact name, explicit
island and fixed owner native roster. Preserve source-only records separately.
Hawaii pollen-contact evidence is group-level and experimentally potted plants;
do NOT count it as individual visitors or wild island-network links."""
import argparse,pathlib,sys,json,zipfile,re,subprocess,hashlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/f'b_own_db_radiation_v{v}') for v in [195,193,191]]
from morph import network
from pool import ident
from point_join import exact_points
from recover import aliases
BIN=re.compile(r'^[A-Z][A-Za-z-]+ [a-z][a-z-]+$')
def name(s):
    s=str(s).replace('_',' ').strip()
    if BIN.fullmatch(s) and s.split()[1] not in ['sp','spp','cf','aff','indet','unknown']:return s
def run(p,o):
    o.mkdir(exist_ok=True,parents=True);n,l,reg,_=network(p)
    f=p/'v196_sources/Ogasawara2026/Data_Quitianetal2026_B.xlsx'
    assert hashlib.md5(f.read_bytes()).hexdigest()=='68f295b91605ea82bce0c05bffc7f884'
    d=pd.read_excel(f);assert len(d)==2745
    d['plant']=d.Plant_sp.map(name);d['visitor']=d.Poll_sp.map(name);d['visits']=pd.to_numeric(d['N.Int'],errors='coerce')
    d=d[d.visits.gt(0)].copy();positive_raw=len(d);visits_raw=int(d.visits.sum());by_raw=d.groupby('Island').visits.agg(['size','sum']).to_dict('index')
    g=pd.read_csv(zipfile.ZipFile(p/'recovered_191/v191_gazetteer.zip').open('island_names.csv.gz'),compression='gzip')
    g=g[g.country.eq('JP')&g.latitude.between(26.5,27.3)&g.longitude.between(142,142.5)].copy();g['norm']=g.name.str.replace(r' island$','',regex=True).str.replace(r'[- ]','',regex=True)
    x=g[g.norm.isin(['chichijima','hahajima','anijima','ototojima'])][['norm','latitude','longitude']].drop_duplicates().reset_index(drop=True);
    # Official World Heritage nomination Table 1: Anijima N27°07′21″ E142°12′35″.
    # https://ogasawara-info.jp/pdf/isan/en/Table1_E.pdf (812 ha, incl. reefs).
    x=pd.concat([x,pd.DataFrame([dict(norm='anijima',latitude=27+7/60+21/3600,longitude=142+12/60+35/3600)])],ignore_index=True);x['point_id']=x.index
    q=x.merge(exact_points(x,p/'original_gshhg_v237_h_candidate21_exact_shared_ids.gpkg'),on='point_id',validate='one_to_one')
    z=q[['norm','island_id']].drop_duplicates();z=z[~z.norm.duplicated(keep=False)]
    d['norm']=d.Island.str.split('_').str[-1].str.lower();d=d.merge(z,on='norm',validate='many_to_one')
    d.to_csv(o/'ogasawara_observed_source.csv.gz',index=False)
    # Restrict global identity analysis to named binomials. Source morphotypes
    # preserved in source-only table, not merged with a global taxon identity.
    q=d.dropna(subset=['plant','visitor']).copy()
    # Source explicit visitor order/family; only known bee genera in Apoidea.
    def guild(r):
        if r.Ord_Fam=='Apoidea' and r.visitor.split()[0] in ['Apis','Heriades','Xylocopa','Ceratina','Lithurgus','Hylaeus','Megachile']:return 'non_bombus_bees'
        if r.Ord_Fam in ['Wasps','Formicidae']:return 'nonbee_hymenoptera'
        if r.Order=='Lepidoptera':return 'lepidoptera'
        if r.Order=='Diptera':return 'diptera'
        if r.Order=='Coleoptera':return 'beetle'
        if r.Clase=='Aves':return 'flower_visiting_birds'
        return 'unresolved'
    q['visitor_key']=q.visitor.map(lambda x:ident('visitor',x));q['source_guild']=[guild(r) for r in q.itertuples()]
    q['guild']=q.visitor_key.map(reg).fillna(q.source_guild)
    # Conflicting explicit classifications are unresolved rather than override.
    q.loc[q.source_guild.ne('unresolved')&q.guild.ne(q.source_guild),'guild']='unresolved'
    q['species']=q.plant
    a,_=aliases(p,n,p/'v191_aliases.csv');aa=a.set_index('alias').species.to_dict()
    # Owner roster names take precedence globally before alias resolution.
    q.loc[~q.species.isin(n.species),'species']=q.loc[~q.species.isin(n.species),'species'].map(aa)
    q=q.dropna(subset=['species'])
    q=q.merge(n,on=['island_id','species'],validate='many_to_one')
    q['plant_genus']=q.genus;q['plant_key']=q.species.map(lambda x:ident('plant',x));q['study']=ident('study','10.5281/zenodo.19221853');q['provider']=ident('provider','10.5281/zenodo.19221853');q['relation']='flower_visit'
    K=['island_id','plant_key','visitor_key']
    q=q[l.columns].drop_duplicates()
    prior=l[K].drop_duplicates();new=q.merge(prior,on=K,how='left',indicator=True);new=new[new._merge.eq('left_only')].drop(columns='_merge')
    # Keep all observed named pairs from source in the extended carrier including overlapping evidence.
    q.to_csv(o/'ogasawara_native_links.csv.gz',index=False)
    new.to_csv(o/'ogasawara_new_links.csv.gz',index=False)
    status=pd.read_csv(p/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status'],dtype={'island_id':str}).rename(columns={'accepted_species':'species'})
    ss=q.merge(status,on=['island_id','species'],how='left',validate='many_to_one')
    newss=new.merge(status,on=['island_id','species'],how='left',validate='many_to_one')
    # New source pollen transport evidence of potted plants: parse public PDF
    # denominators and numerators without elevating guild groups to species.
    txt=subprocess.check_output(['pdftotext','-layout',str(p/'v196_sources/Hawaii2022_pollen/article.pdf'),'-'],text=True)
    lines=txt.split('Effective pollinators based on specimen collection',1)[1].split('Abbreviation: NA',1)[0]
    labels=['Bidens menziesii','Dubautia linearis','Haplostachys haplostachya','Sida fallax','Silene lanceolata','Tetramolopium arenarium']
    pp=[]
    for sp in labels:
        row=next(x for x in lines.splitlines() if re.search(r'^\s*'+re.escape(sp.split()[0])+r'\s',x))
        vals=re.findall(r'\b\d+/\d+\b|\bNA\b',row)
        assert len(vals)==6,(sp,vals)
        for c,v in zip(['solitary_bees','honeybees','lepidoptera','other_flies','syrphids','other_wasps'],vals):
            if v!='NA':
                a,b=map(int,v.split('/'));pp.append(dict(species=sp,guild=c,pollen=a,captured=b))
    pp=pd.DataFrame(pp);pp.to_csv(o/'hawaii_pollen_contact.csv',index=False)
    result={'raw_rows':2745,'positive_raw_records':positive_raw,'raw_observed_visits':visits_raw,'positive_records':len(d),'total_observed_visits':int(d.visits.sum()),'raw_by_island':by_raw,'positive_source_islands':d.island_id.nunique(),'source_named_plant_species':d.plant.nunique(),'source_named_visitor_species':d.visitor.nunique(),'named_source_pairs':len(d.dropna(subset=['plant','visitor'])[['island_id','plant','visitor']].drop_duplicates()),'native_species':q.species.nunique(),'native_islands':q.island_id.nunique(),'native_links':len(q[K].drop_duplicates()),'new_links':len(new[K].drop_duplicates()),'new_endemic_species_with_links':newss[newss.endemic_status.eq('endemic')].species.nunique(),'new_endemic_links':len(newss[newss.endemic_status.eq('endemic')][K].drop_duplicates()),'source_by_island':{},'hawaii_pollen':{'species':pp.species.nunique(),'observed_plant_guild_cells':len(pp),'captured':int(pp.captured.sum()),'pollen_positive':int(pp.pollen.sum()),'guild_counts':{c:{'captured':int(w.captured.sum()),'pollen':int(w.pollen.sum())} for c,w in pp.groupby('guild')}}}
    for a,w in d.groupby('Island'):
        i=w.island_id.iloc[0];r=q[q.island_id.eq(i)];ne=new[new.island_id.eq(i)]
        result['source_by_island'][a]={'positive_rows':len(w),'source_species':w.plant.nunique(),'native_species':r.species.nunique(),'native_links':len(r[K].drop_duplicates()),'new_links':len(ne[K].drop_duplicates())}
    (o/'source_join_summary.json').write_text(json.dumps(result,indent=2,default=lambda x:x.item()));print(json.dumps(result,indent=2,default=lambda x:x.item()))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();run(v.private,v.out)
