from base import *
import zipfile,glob
added={i:{'I':set(),'N':set()} for i in reg}
names=pd.read_csv('map_private.csv').query('iou>.8').set_index('island').name.to_dict()
codes={"Läna'i":"L","Kaua'i":"K","O'ahu":"O","Moloka'i":"Mo","Hawai'i (Big Island)":"H","Maui":"M"}
h=pd.read_excel('v26/h.xlsx',sheet_name='Checklist long')
h=h[(h.Questionable==False)&(h['Extirpated island level']==False)&(h['Extinct/extirpated species level']==False)&(h['Extinct/extirpated taxon level']==False)&h.Species.str.fullmatch('[A-Z][a-z]+ [a-z-]+',na=False)]
for i,r in reg.items():
 if r=='HAW':
    x=h[h['Island Code']==codes[names[i]]]
    for k,v in [('N',['ind','end']),('I',['nat'])]:added[i][k].update(x[x.Status.isin(v)].Species)
 if r=='PHI':
    for path in sorted(glob.glob('v26/*.html')):
        for x in open(path).read().split('<li class="species_record">')[1:]:
            x=x.split('</li>')[0]
            q=re.search(r'<b><i>([A-Z][a-z]+ [a-z-]+)</i></b>',x)
            if not q or '<b>Distribution:</b>' not in x:continue
            dist=x.split('<b>Distribution:</b>')[1].split('<b>Notes:')[0]
            if not re.search(r'\bMINDANAO\b(?!\s*\?)',dist):continue
            for status,k in [('naturalized','I'),('native','N')]:
                if 'annotation '+status+'"' in x:added[i][k].add(q[1])
 if r=='JAM':
    z=zipfile.ZipFile('v26/jamaica.zip')
    t,d=[pd.read_csv(z.open(j+'.txt'),sep='\t') for j in ['taxon','distribution']]
    y=t.merge(d,on='id').query("countryCode=='JM' and occurrenceStatus=='present' and establishmentMeans=='introduced' and kingdom=='Plantae' and taxonRank=='SPECIES' and taxonomicStatus=='ACCEPTED'")
    added[i]['I'].update(y.scientificName.str.extract(r'^([A-Z][a-z]+ [a-z-]+)\b')[0].dropna())
for i in reg:print(reg[i],*[len(v) for v in added[i].values()])
alltax=set(f.accepted_species)|set.union(*extra.values())|set().union(*local.values())|set().union(*(v for h in added.values() for v in h.values()))
pickle.dump((added,alltax),open('v26/input.pkl','wb'))
