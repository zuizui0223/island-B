"""Direct primary field record integration. Table 9 Jaca 2019 and Lotus
original spreadsheet. Ambiguous spelling and morphotaxa remain source-local.
No occurrence-only data or unverified inferred pollination links."""
import pathlib,sys,csv,json,gzip,collections
import pandas as pd,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'b_own_db_radiation_v208'))
import species_pairs208 as v
from new_sources import j
P=v.P;O=P/'v211_owner';O.mkdir(exist_ok=True);S=P/'v211_sources';K=['island_id','plant_key','visitor_key']
baseline=v.load
# Table 9, source spelling preserved. These are observed flower visitors, not
# all effective pollinators. Only clearly binomial rows are candidates for global identity.
TABLE={
 'beetle': 'Acalles sp|Anaspis proteus|Attalus pellucidus|Attalus sp (red)|Attalus sp1|Attalus sp2|Attalus sp 2 (dark)|Attalus sp3|Calomicrus sp|Ceutorhinchini sp1|Cryptocephalus sp|Cryptolestes|Dasytes sp|Longitarsus persimilis|Longitarsus sp|Maltinus mutabilis|Maltinus sp|Melyrosoma hyrtum|Mesites sp|Mordellistena sp|Nesotes transversus|Scolitidae sp|Scymnus sp|Tropinota squalida',
 'diptera':'Agromyzidae sp1|Agromyzidae sp2|Calliphora vicina|Calliphora sp|Campiglossa sp|Chloropidae sp1|Delia sp|Dilophis sp|Estheritia simonyi|Lucilia serrata|Musca domestica|Myopa sp|Mythicomyiidae sp|Sarcophagidae sp1|Sarcophagidae sp2|Sarcophagidae sp3|Sphunculina|Syrphidae sp1|Tephritiidae sp|Thereva sp',
 'lepidoptera':'Thymelicus christi|Pararge xiphiodes|Danaus chrysippus',
 'non_bombus_bees':'Andrena sp1|Andrena sp2|Anthophora alluaudi|Apis mellifera|Euzera gracillipes|Hylaeus canariensis|Lassioglossum sp|Osmia canaria',
 'bombus':'Bombus canariensis',
 'nonbee_hymenoptera':'Aphelinidae sp|Bracon sp|Braconidae sp1|Braconidae sp2|Braconidae sp3|Chelonus sp|Eumenidae sp|Microgastrinae sp1|Parasitica sp2|Paravespula germanica|Pimpla sp|Torymidae sp',
 'flower_visiting_birds':'Phylloscopus canariensis|Serinus canarius|Cyanistes teneriffae|Sylvia atricapilla|Sylvia melanocephala',
 'unresolved':'Camponotus (subg Mymosericus) sp|Camponotus (subg Tamaemyrmex) sp|Crematogaster alluaudi|Formicidae sp1|Formicidae sp|Lasiussp|Aphidoidea|Brachycarinatus tigrinus|Lygaeidae sp1|Miridae sp1|Miridae sp2|Miridae sp3|Nysius sp1|Orius sp|Oxycarenus lavaterae|Sphilostethus pandurus|Tingidae sp1|Tingidae sp2|Chrysoperla carnea|Guanchia sp|Linyphiidae sp1|Phyllodromica brullei|Thysanoptera sp|Gallotia galloti'
}
# Do not globally resolve source spelling variants by guess. Named positives
# use exact independently classifiable binomials, plus confirmed existing registry names.
SAFE=set('Anaspis proteus|Attalus pellucidus|Longitarsus persimilis|Nesotes transversus|Tropinota squalida|Calliphora vicina|Lucilia serrata|Musca domestica|Thymelicus christi|Danaus chrysippus|Anthophora alluaudi|Apis mellifera|Hylaeus canariensis|Osmia canaria|Bombus canariensis|Phylloscopus canariensis|Serinus canarius|Cyanistes teneriffae|Sylvia atricapilla|Sylvia melanocephala|Gonepteryx cleobule|Lasioglossum arctifrons'.split('|'))
def base():
 n,l,reg=baseline();a=pd.read_csv(P/'v210_owner/annotation_new_edges.csv.gz',keep_default_na=False)
 l=pd.concat([l,a[l.columns]],ignore_index=True).drop_duplicates(K)
 return n,l,registry(l,reg)
def registry(l,reg):
 a=pd.concat([l[['visitor_key','guild']],pd.DataFrame(reg.items(),columns=['visitor_key','guild'])]).drop_duplicates();a=a[a.guild.ne('unresolved')];a=a[~a.visitor_key.duplicated(keep=False)]
 return a.set_index('visitor_key').guild.to_dict()
def integrate():
 n,l,reg=base();geo=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').set_index('geo_entity')
 island=geo.loc['Tenerife','island_id'];assert isinstance(island,str)
 rows=[]
 for guild,names in TABLE.items():
  # Attalus sp2 and sp 2 dark may overlap; keep one conservative local label.
  for label in names.split('|'):
   if label=='Attalus sp 2 (dark)':continue
   rows.append(('Echium simplex',label,guild,'Jaca2019_Echium','Jaca2019'))
 for label,guild in [('Phylloscopus canariensis','flower_visiting_birds'),('Cyanistes teneriffae','flower_visiting_birds'),('Sylvia melanocephala','flower_visiting_birds'),('Apis mellifera','non_bombus_bees'),('Gonepteryx cleobule','lepidoptera'),('Gallotia galloti','unresolved')]:
  rows.append(('Canarina canariensis',label,guild,'Jaca2019_Canarina','Jaca2019'))
 z=pd.read_excel(S/'lotus2024/Dataset for statistical analyses.xlsx',sheet_name='Legitimacy of flower visits');z=z[z['Legitimate visits']>0]
 for label,guild in [('Gallotia galloti','unresolved'),('Apis mellifera','non_bombus_bees'),('Lasioglossum arctifrons','non_bombus_bees'),('Other invertebrates','unresolved')]:
  assert label in set(z['Flower visitor']);rows.append(('Lotus maculatus',label,guild,'GonzalezCastroSiverio2024','Lotus2024'))
 q=pd.DataFrame(rows,columns=['species','label','guild','survey','source']);q['island_id']=island;q=q.merge(n,on=['island_id','species'],validate='many_to_one')
 q['visitor_key']=q.label.map(lambda s:j.ident('visitor',s));q['named']=q.label.isin(SAFE)|(q.visitor_key.isin(reg)&j.names(q.label).notna())
 # Existing classification disagreements rejected rather than overwritten.
 old=q.visitor_key.map(reg);bad=old.notna()&q.guild.ne('unresolved')&q.guild.ne(old);q.loc[bad,'guild']='unresolved'
 q.loc[q.guild.eq('unresolved')&old.notna()&~bad,'guild']=old
 prim=q[q.named&q.guild.ne('unresolved')].copy();prim['plant_key']=prim.species.map(lambda s:j.ident('plant',s));prim['plant_genus']=prim.genus;prim['study']=prim.survey.map(lambda s:j.ident('reference',s));prim['provider']=prim.source.map(lambda s:j.ident('provider',s));prim['relation']='flower_visit'
 add=prim.merge(l[K].drop_duplicates().assign(existing=True),on=K,how='left');add=add[add.existing.isna()][l.columns].drop_duplicates(K)
 add.to_csv(O/'new_named_edges.csv.gz',index=False)
 q[['island_id','species','label','guild','survey','source','named','genus']].to_csv(O/'field_survey_local.csv.gz',index=False)
 # Galapagos specimen archive has nested quoting; only exactly parseable records
 # plus exact positive named flower association are screened. They are ant-only
 # flower occupancy (not proven legitimate visitation), kept separate.
 lines=list(csv.reader(open(S/'galapagos_hymenoptera2026/occurrences.csv',encoding='utf-8-sig'),delimiter=';'))
 inner=[]
 for row in lines:
  if len(row)!=2 or row[-1]!='':continue
  try:x=next(csv.reader([row[0]],strict=True))
  except (csv.Error,StopIteration):continue
  inner.append(x)
 names=inner[0];g=pd.DataFrame([x for x in inner[1:] if len(x)==len(names)],columns=names)
 pat={'Collected in flowers of Cordia lutea':'Cordia lutea','In flower of Tournefortia rufo-sericea':'Tournefortia rufosericea'}
 a=g[g.occurrenceRemarks.isin(pat)].copy();a['species']=a.occurrenceRemarks.map(pat);a['island_name']=a.island.replace({'Santa Cruz':'Santa Cruz, Galapagos'});a['island_id']=a.island_name.map(geo.island_id.to_dict())
 a=a.merge(n,on=['island_id','species'],validate='many_to_one');a=a[['island_id','species','scientificName','occurrenceRemarks']].drop_duplicates();a.to_csv(O/'galapagos_ant_occupancy.csv.gz',index=False)
 # Relative fruit/seed output here uses open control, not hand cross; never
 # insert into the bag/cross experimental assurance index.
 e=pd.read_excel(S/'lotus2024/Dataset for statistical analyses.xlsx',sheet_name='Visitor-exclusion experiment')
 q1=e.groupby('Treatment').agg(n=('Fruit','size'),fruit=('Fruit','mean'),seed=('Number of seeds','mean')).to_dict('index')
 rec=dict(base_edges=len(l),novel_named=len(add),core_edges=len(l)+len(add),field_local_rows=len(q),field_classified_rows=int(q.guild.ne('unresolved').sum()),field_named_rows=int(q.named.sum()),new_by_source=add.groupby('species').size().to_dict(),field_profiles=q.groupby('species').guild.apply(lambda a:int(a.ne('unresolved').sum())).to_dict(),conflicts=int(bad.sum()),galapagos_source_records=len(lines)-1,galapagos_parseable_rows=len(g),galapagos_named_native_ant_occupancy=len(a),lotus_exclusion=q1,lotus_fruit_exclusion_over_open=q1['Exclusion']['fruit']/q1['Control']['fruit'],lotus_seed_exclusion_over_open=q1['Exclusion']['seed']/q1['Control']['seed'])
 (O/'integration_receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2),flush=True)
def expanded():
 n,l,reg=base();a=pd.read_csv(O/'new_named_edges.csv.gz',keep_default_na=False)
 l=pd.concat([l,a[l.columns]],ignore_index=True).drop_duplicates(K);return n,l,registry(l,reg)
if __name__=='__main__':integrate()
