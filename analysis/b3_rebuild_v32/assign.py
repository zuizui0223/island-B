import pandas as pd,numpy as np
a=pd.read_csv('v32/base.csv',index_col=0,keep_default_na=False)
for g,f in dict(Ardisia='Primulaceae',Eubotrys='Ericaceae',Rumex='Polygonaceae',Zornia='Fabaceae').items():
 a.loc[a.genus==g,'family']=f
for g,h in a.groupby('genus'):
 fs=set(h.family)-{''}
 if len(fs)==1:a.loc[h.index,'family']=fs.pop()
print(a.index[a.family==''])
def fam(s):return a.family.isin(s.split())
def gen(s):return a.genus.isin(s.split())
tepal=fam('Amaryllidaceae Asparagaceae Asphodelaceae Blandfordiaceae Burmanniaceae Cactaceae Colchicaceae Doryanthaceae Hypoxidaceae Iridaceae Juncaceae Lauraceae Liliaceae Magnoliaceae Myristicaceae Nartheciaceae Polygonaceae Proteaceae Pontederiaceae')
absent=fam('Amaranthaceae Araceae Aristolochiaceae Elaeagnaceae Moraceae Nyctaginaceae Phyllanthaceae Potamogetonaceae Salicaceae Santalaceae Thymelaeaceae Urticaceae')|gen('Mallotus Euphorbia Anemone Caltha Clematis Pulsatilla Thalictrum Herniaria')|(a.index=='Fraxinus chinensis')
fused=fam('Acanthaceae Apocynaceae Asteraceae Bignoniaceae Boraginaceae Campanulaceae Caprifoliaceae Columelliaceae Convolvulaceae Cucurbitaceae Ebenaceae Ericaceae Gelsemiaceae Gentianaceae Gesneriaceae Goodeniaceae Lamiaceae Lentibulariaceae Loganiaceae Menyanthaceae Montiaceae Oleaceae Orobanchaceae Phrymaceae Plantaginaceae Plumbaginaceae Polemoniaceae Primulaceae Rubiaceae Scrophulariaceae Solanaceae Styracaceae Verbenaceae Viburnaceae Zingiberaceae')&~gen('Pyrola Fraxinus')|gen('Adromischus Cotyledon Kalanchoe Umbilicus Jatropha')
brush=gen('Acacia Acaciella Albizia Anadenanthera Archidendron Archidendropsis Calliandra Chloroleucon Cojoba Enterolobium Inga Kanaloa Macrosamanea Mimosa Neptunia Parkia Piptadenia Senegalia Serianthes Sphinga Stryphnodendron Vachellia Zygia')
fused |= gen('Albizia Archidendron Archidendropsis Calliandra Cojoba Enterolobium Inga')
a['petals']=np.select([tepal,absent],['tepal','absent'],'present')
a['corolla']=np.select([tepal|absent,fused],['na','fused'],'free')
a['uncertain']=brush|gen('Leea Jatropha Croton Fraxinus Lepidium Sagina Herniaria Theligonum Crassula Echeveria Dudleya Xanthium Montia Clematis')|fam('Cucurbitaceae Arecaceae Loranthaceae Polygalaceae Malvaceae Combretaceae Basellaceae')
a['source']='taxon_proxy'
x=a.inflorescence_display
a['display']=x.map(dict(solitary='single',few_flowered='single',umbel_corymb='cluster',raceme_spike_panicle='axis',composite_display='other_head')).fillna('unknown')
a['display_source']=np.where(a.display.eq('unknown'),'missing_or_multiple','ledger')
for sel,val in [(fam('Asteraceae'),'capitulum'),(brush,'brush'),(gen('Euphorbia'),'cyathium'),(gen('Dipsacus Knautia Succisella Eryngium Adina Mitragyna Nauclea Neonauclea'),'other_head'),(gen('Plantago Salix'),'axis')]:
 a.loc[sel,['display','display_source']]=[val,'taxon_proxy']
b=pd.read_csv('B3_flora_v31.csv',index_col=0,keep_default_na=False)
for s,r in b.iterrows():
 a.loc[s,'petals']={'undifferentiated':'tepal'}.get(r.petals,r.petals)
 if r.tube!='uncertain':
  a.loc[s,['corolla','uncertain','source']]=[{'tube':'fused','short':'fused'}.get(r.tube,r.tube),False,'v31_review']
 a.loc[s,['display','display_source']]=[dict(ordinary='single',solitary='single',spike='axis',panicle='axis').get(r.display,r.display),'v31_review']
for species,display in [('Morinda citrifolia','other_head'),('Mitracarpus hirtus','other_head'),('Lysimachia iniki','single'),('Stylosanthes viscosa','axis')]:
 a.loc[species,['display','display_source']]=[display,'v32_review']
a['unit']=a.display.replace(dict(single='ordinary',cluster='ordinary',axis='ordinary',unknown='ordinary'))
a['short_class']=np.where(a.corolla=='fused',np.where(a.floral_form.isin(['open_radial','other_described'])|a.tube_depth_class.isin(['shallow','absent_or_open']),'short','tube'),a.corolla)
for s,r in b.iterrows():
 if r.tube in ('short','tube'):a.loc[s,'short_class']=r.tube
assert len(a)==2214 and a.index.is_unique
print(a.groupby(['petals','corolla']).size(),a.display.value_counts(),a.uncertain.sum())
a.to_csv('B3_space_v32.csv')
