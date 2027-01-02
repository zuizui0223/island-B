"""Known-tree and Gaussian model numerical checks (no owner data)."""
from tempfile import TemporaryDirectory
from pathlib import Path
import sys, numpy as np
from tree221 import Tree
from rates221 import fm,glim
def main():
 with TemporaryDirectory() as tmp:
  p=Path(tmp)/'tiny.tre';p.write_text('((Aaa_aaa:1,Aaa_bbb:1):3,(Aaa_ccc:2,Aaa_ddd:2):2);')
  t=Tree(p);sp=['Aaa aaa','Aaa bbb','Aaa ccc','Aaa ddd'];ids,K,D=t.matrix(sp)
  assert np.allclose(D,[[0,2,8,8],[2,0,8,8],[8,8,0,4],[8,8,4,0]])
  assert np.allclose(t.pairage([sp[0],sp[0]],[sp[1],sp[2]])[0],[1,4])
  assert list(t.pairage([sp[0],sp[0]],[sp[1],sp[2]])[1])==[True,False]
  assert np.isclose(np.sum(D[np.arange(4),np.roll(np.arange(4),1)])/2,11)
  C=np.eye(2);X=np.array([[0.],[2.]]);D=np.array([[0,2],[2,0]])
  assert np.isclose(glim(C,X),2)
  r=fm(C,D,X);assert np.isclose(r['BM'],2)
  for h in [3,10,30]:
   alpha=np.log(2)/h;v=-np.expm1(-2*alpha)/(2*alpha);assert np.isclose(r['OU'+str(h)],2/v)
 print('Known LCA, branch length, sister flags, BM and OU numerical checks passed.')
if __name__=='__main__':main()
