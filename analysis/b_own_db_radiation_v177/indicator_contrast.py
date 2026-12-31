"""Direct contrast of standardized effect modifications on exact common support."""
import gzip,json,pathlib,numpy as np
from scipy.stats import t
P=pathlib.Path(__file__).parent/'results'
def run():
 m={}
 for f in sorted(P.glob('moments_*.json.gz')):
  with gzip.open(f,'rt') as fh:m.update(json.load(fh))
 r={}
 for prot in ['range250','range500']:
  for col in ['flower_color','flower_color_augmented']:
   key=f'{prot}/ctx_genetic_selfing/assurance_rank/{col}/mutual_coupling'
   z=m.get(key)
   if not z:continue
   A=np.array(z['xx']);I=np.linalg.inv(A);b=I@np.array(z['xy']);c=np.zeros(len(b))
   c[z['columns'].index(col+':ctx_genetic_selfing')]=1;c[z['columns'].index(col+':assurance_rank')]=-1
   vs=[I@np.array(z['meat'][g])@I*z['clusters'][g]/(z['clusters'][g]-1)*(z['n']-1)/(z['n']-len(b)) for g in ['block','genus','intersection']]
   se=np.sqrt(max(0,*[c@v@c for v in [vs[0],vs[1],vs[0]+vs[1]-vs[2]]]))
   be=c@b;df=min(z['clusters']['block'],z['clusters']['genus'])-1;ci=t.ppf(.975,df)*se
   r[key]={'n':z['n'],'pairs':z['pairs'],'beta':float(be),'se':float(se),'lower':float(be-ci),'upper':float(be+ci),'p':float(2*t.sf(abs(be/se),df)) if se>0 else 1.,'contrast':c.tolist()}
 last=0
 for i,k in enumerate(sorted(r,key=lambda x:r[x]['p'])):
  last=max(last,min(1,(len(r)-i)*r[k]['p']));r[k]['holm']=last
 (P/'indicator_contrast.json').write_text(json.dumps(r,indent=2,allow_nan=False))
 print({k:{x:round(y,4) for x,y in v.items() if isinstance(y,float)} for k,v in r.items()})
if __name__=='__main__':run()
