"""Digitize factual Table 2 data (Kato & Kawakita 2004, doi:10.3732/ajb.91.11.1814).
Original page images and parsed plant-row metadata are retained privately.
Digit positions from actual page, not potentially shifted PDF text table.
Use group presence in primary analysis; never invent visitor species.
"""
from pathlib import Path
import numpy as np,pandas as pd,json,re
from PIL import Image
P=Path('private_inputs/v222_source_manual');O=Path('private_inputs/v222_owner');O.mkdir(exist_ok=True)
C=['thrips','neuropterans','beetle','honey_bee','leafcutter_bee','small_bee','wasp','ant','diptera','hawkmoth','gracillariid','micropterigid','other_moth','butterfly','bird','bat','total']
def rows(p,x0,x1,lo,hi):
 im=np.asarray(Image.open(P/f'nc_page{p}.png').convert('L'))
 k=((im[:,x0:x1]<180).sum(axis=1)>=1);a=np.where(k & (np.arange(len(k))>lo)&(np.arange(len(k))<hi))[0]
 v=[int(round(np.mean(x))) for x in np.split(a,np.where(np.diff(a)>3)[0]+1) if len(x)>=3]
 return im,v
def pixels(im,y,cx):
 # Number centres differ by at most five pixels because typeset digits right-aligned.
 a=im[y-7:y+8,int(cx)-16:int(cx)+14]
 b=(a<155).astype('uint8')
 return b
def glyph(z):
 a=np.where(z)
 if not len(a[0]):return None
 b=z[min(a[0]):max(a[0])+1,min(a[1]):max(a[1])+1]
 return b
def shape(z):
 return np.asarray(Image.fromarray((z*255).astype('uint8')).resize((20,28),Image.Resampling.BILINEAR),float)/255.
def main():
 x=json.loads((P/'nc_text_rows.json').read_text());rs=[];templates={}
 for part,(p,x0,x1,lo,hi,centers,expected) in enumerate([
  (5,1017,1043,285,1344,[126,186,256,310,373,454,502,527,577,640,710,785,862,923,974,1002,1035],60),
  (7,1000,1025,249,1420,[126,180,245,300,370,442,490,517,559,622,688,762,844,906,952,978,1015],66)]):
  im,y=rows(p,x0,x1,lo,hi);assert len(y)==expected==len(x['rows'][part])==len(x['counts'][part])
  # Train integer-image templates with printed totals transcribed by source OCR.
  # Two rows are clearly printed as blank/mismatched, excluded from training.
  for k,(a,b,cy) in enumerate(zip(x['rows'][part],x['counts'][part],y)):
   zz=[glyph(pixels(im,cy,c)) for c in centers]
   total=int(b[2][-2]);v=zz[-1]
   if part==1 and k in (52,): continue
   if v is not None:templates.setdefault(total,[]).append(shape(v))
  for k,(a,b,cy) in enumerate(zip(x['rows'][part],x['counts'][part],y)):
   # For tightly adjacent columns, use midpoint rather than overlapping bounding boxes.
   edges=[centers[0]-18]+[(a+b)/2 for a,b in zip(centers,centers[1:])]+[centers[-1]+16]
   cell=[glyph((im[cy-7:cy+8,int(lo):int(hi)]<155).astype('uint8')) for lo,hi in zip(edges,edges[1:])]
   rs.append((part,k,a,b,cy,cell))
 # Integer labels observed in printed totals, and absence from actual raster.
 # Use matching normalized integer template; report ambiguity and row-check mismatch.
 out=[]
 for part,k,a,b,cy,cell in rs:
  d=dict(page=1819+2*part,row=k+1,species_raw=a[1],code=a[2],status=a[3],shape=a[4],symmetry=a[5],color=a[6],site=a[7],
         date=a[8],flower_bin=a[9],daynight=a[10])
  for c,v in zip(C,cell):
   if v is None:d[c]=0;d[c+'_unc']=0;continue
   s=shape(v);sc=sorted((min(float(np.mean((s-q)**2)) for q in y),i) for i,y in templates.items())
   d[c]=int(sc[0][1]);d[c+'_unc']=round(sc[0][0],4)
  for (page,row,col),v in {(1819,27,'honey_bee'):42,(1821,22,'beetle'):60,(1821,61,'honey_bee'):34}.items():
   if (d['page'],d['row'])==(page,row):d[col]=v
  d['row_checked']=sum(d[c] for c in C[:-1])==d['total']
  # Primary presence does not depend on OCR count classification.
  out.append(d)
 q=pd.DataFrame(out);q.to_csv(O/'nc222_groups.csv',index=False)
 print('rows',len(q),'row total exact',q.row_checked.sum(),'totals',q[C].sum().to_dict())
 print(q.loc[~q.row_checked,['species_raw','row','page']+C].to_string(index=False))
 print('target',q[q.species_raw.str.startswith(('Agatea','Hedycarya','Pancheria','Dracophyllum','Syzygium','Stenocarpus','Geissois'))][['species_raw']+C].to_string(index=False))
if __name__=='__main__':main()
