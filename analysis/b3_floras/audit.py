from panels import panel,cols,pd
from joint import joint,json
from disjoint import subsets
import pickle
env=pickle.load(open('red_private.pkl','rb'))[-2]
def island(lat,lon):
 a=env[(abs(env.island_latitude-lat)<.03)&(abs(env.island_longitude-lon)<.03)]
 assert len(a)==1
 return a.index[0]
additions={
 'M':(island(7.856,124.816),'Litsea garciae','Calliandra surinamensis'),
 'A':(island(-3.654,128.127),'Myristica fragrans','Jatropha curcas'),
 'C':(island(17.071,-25.177),'Parietaria judaica','Dysphania ambrosioides')}
out={}
for tree in ['ALLMB','ALLOTB']:
 raw=pd.read_csv('v19/'+tree+'_private.csv')
 base=panel(tree,'local')
 java=base[base.region=='JAW']
 assert set(java[java.status=='N'].species)=={'Acacia mearnsii','Acacia melanoxylon','Litsea garciae'}
 base=base[base.region!='JAW']
 assert set(base[base.status=='N'].ext)=={'N'}
 for label in ['screened','noJAM','noHAW','dual','M','A','MA','MAC']:
    d=base.copy()
    if label=='noJAM':d=d[d.region!='JAM']
    if label=='noHAW':d=d[d.region!='HAW']
    if label=='dual':d=d[d.ext==d.status]
    if label in ['M','A','MA','MAC']:
        for key in label:
            i,n,x=additions[key]
            a=raw[(raw.island==i)&raw.species.isin([n,x])].copy()
            assert len(a) and a.profile.nunique()==1 and set(a.species)=={n,x}
            a['status']=a.species.map({n:'N',x:'I'})
            d=pd.concat([d,a])
    d=d[d.groupby(cols).status.transform('nunique')==2]
    assert d.dropna(subset=['accepted']).groupby('accepted').species.nunique().max()==1
    for j,u in enumerate([d]+(list(subsets(d)) if label in ['screened','M','A','MA','MAC'] else [])):
        r=joint(u,cols,'linked')
        if j:assert r['components']==r['blocks']
        out[f'{tree}/{label}/{j}']=r
        v,h=r['pivot']
        print(tree,label,j,r['islands'],r['blocks'],r['components'],r['positive'],round(r['delta'],2),r['n'],round(sum(n for k,n in h if abs(k)>=abs(v))/r['n'],5))
json.dump(out,open('v20/aggregate.json','w'),separators=(',',':'))
