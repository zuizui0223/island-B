import csv,json,sys,statistics
from pathlib import Path
data=json.loads(Path(__file__).with_name('aggregate.json').read_text())
w=csv.writer(sys.stdout)
w.writerow('panel n I N mean_correct recall_I recall_N BA fraction_beating_always_I p025_correct p975_correct ensemble_correct ensemble_I ensemble_N min_train'.split())
for key,r in sorted(data.items()):
    I,N=r['I'],r['N']
    if '/strict/' not in key:assert I+N==(3 if '/three/' in key else 13 if '/MA/' in key else 11)
    scores=[];i=n=0
    for a,b,c in r['hist']:
        assert 0<=a<=I and 0<=b<=N and c>0
        i+=a*c;n+=b*c;scores.extend([a+b]*c)
    B=len(scores);assert B==(10000 if key.endswith('/matched') else 1)
    scores.sort()
    row=[statistics.mean(scores),i/B/I if I else '',n/B/N if N else '',(i/I+n/N)/2/B if I*N else '',sum(x>I for x in scores)/B]
    w.writerow([key,I+N,I,N,*[round(x,5) if x!='' else '' for x in row],scores[int(.025*B)],scores[int(.975*B)],r['avgI']+r['avgN'],r['avgI'],r['avgN'],r['minimum']])
