from panels import panel,cols,pd
from joint import joint,json
import pickle
env=pickle.load(open('red_private.pkl','rb'))[-2]
def island(lat,lon):
 a=env[(abs(env.island_latitude-lat)<.03)&(abs(env.island_longitude-lon)<.03)]
 assert len(a)==1
 return a.index[0]
additions={
 'M':(island(7.856,124.816),'Litsea garciae','Calliandra surinamensis'),
 'A':(island(-3.654,128.127),'Myristica fragrans','Jatropha curcas')}
out={}
def sample(tree,label):
 raw=pd.read_csv('v19/'+tree+'_private.csv')
 base=panel(tree,'local')
 d=base[base.region!='JAW'].copy()
 for key in label:
    i,n,x=additions[key]
    a=raw[(raw.island==i)&raw.species.isin([n,x])].copy()
    a['status']=a.species.map({n:'N',x:'I'})
    d=pd.concat([d,a])
 return d
