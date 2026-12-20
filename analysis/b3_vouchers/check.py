"""Conditional contrasts. Always use native candidate minus introduced candidate."""
import itertools,json,pathlib,sys,urllib.request,time
root=pathlib.Path(__file__).resolve().parent
summary=json.loads((root/'summary.json').read_text())
def verify():
    for key,taxon,number in [(2827453083,'Myristica fragrans','NSW501243'),(2516109986,'Jatropha curcas','L.2236303'),(912562004,'Calliandra surinamensis','K000724433'),(912561978,'Calliandra surinamensis','K000724434')]:
        for attempt in range(3):
            try:
                with urllib.request.urlopen(f'https://api.gbif.org/v1/occurrence/{key}',timeout=15) as res:
                    r=json.load(res)
                break
            except OSError:
                if attempt==2:raise
                time.sleep(2)
        assert r['catalogNumber']==number and r['species']==taxon and r['basisOfRecord']=='PRESERVED_SPECIMEN'
        if key==2827453083:assert r['establishmentMeans']=='native'
        if key==912562004:assert 'montane' in r['habitat'].lower() and 'pods' in r['eventRemarks'].lower()
        if key==912561978:assert 'road' in r['eventRemarks'].lower()
        print(f'- Verified [{number}](https://www.gbif.org/occurrence/{key})')
if '--live' in sys.argv:verify()
print('\n|Tree|Island|Mainland|Native candidate|Introduced candidate|Difference|LOO range|')
print('|---|---|---|---|---|---|---|')
for t in ['ALLMB','ALLOTB','WP']:
    gaps=[]
    for place in ('Ambon','Mindanao'):
        r=summary[t+'/'+place]
        a,b=r['native'],r['introduced']
        d=a-b
        l,h=r['loo']
        assert r['positive']==r['n'] and r['ties']==0 and 0<l<=d<=h and r['nearest_gap']>0
        if t!='WP':assert r['n']==r['total']
        if place=='Mindanao':assert abs(r['drop_legume']-l)<1e-6
        gaps.append(d)
        print(f"|{t}|{place}|{r['n']}/{r['total']}|{a:.3f}|{b:.3f}|{d:+.3f}|{l:.3f} to {h:.3f}|")
    draws=[sum(x*y for x,y in zip(gaps,s))/2 for s in itertools.product([-1,1],repeat=2)]
    obs=sum(gaps)/2
    upper=sum(v>=obs for v in draws)/4
    two=sum(abs(v)>=abs(obs) for v in draws)/4
    assert upper==.25 and two==.5
print('\nEach tree has four paired label configurations. Exploratory upper tail 0.25, absolute tail 0.50.')
