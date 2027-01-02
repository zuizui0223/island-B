"""Iterative parser and exact unique binomial join to published molecular trees."""
import re,collections,hashlib
import numpy as np
from pathlib import Path
class Tree:
 def __init__(self,path):
  self.path=Path(path);raw=self.path.read_text();self.sha=hashlib.sha256(self.path.read_bytes()).hexdigest()
  parent=[];branch=[];labels=[];stack=[];closed=False;last=None
  def new(p):parent.append(p);branch.append(0.);labels.append(None);return len(parent)-1
  def lab(k,z):
   z=z.strip();a,b=z.rsplit(':',1) if ':' in z else (z,'0')
   branch[k]=float(b.split('[')[0]);labels[k]=a.strip().strip("'").strip('"') or None
  for m in re.finditer(r'[(),;]|[^(),;]+',raw):
   x=m.group().strip()
   if not x:continue
   if x=='(':
    k=new(stack[-1] if stack else -1);stack.append(k);closed=False
   elif x==')':
    last=stack.pop();closed=True
   elif x==',':closed=False
   elif x==';':break
   else:
    if closed:lab(last,x);closed=False
    else:lab(new(stack[-1] if stack else -1),x)
  assert not stack
  self.p=np.array(parent);self.bl=np.array(branch);self.lab=labels
  assert np.isfinite(self.bl).all() and (self.bl>=-1e-8).all() and (self.p<np.arange(len(self.p))).all() and (self.p<0).sum()==1
  self.bl=np.maximum(self.bl,0);self.bl[0]=0
  self.dep=np.zeros(len(parent));self.lev=np.zeros(len(parent),np.int32)
  for i in range(1,len(parent)):self.dep[i]=self.dep[parent[i]]+self.bl[i];self.lev[i]=self.lev[parent[i]]+1
  self.children=np.bincount(self.p[1:],minlength=len(parent));self.leaf=np.where(self.children==0)[0]
  # Accept exact binomials only; recognized numeric database identifiers as metadata.
  def name(s):
   if not s:return None
   s=s.replace('_',' ').strip();s=re.sub(r'\s+(?:ott|ncbi)\s*\d+$','',s,flags=re.I)
   return s if re.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+',s) else None
  d=collections.defaultdict(list)
  for i in self.leaf:
   n=name(labels[i])
   if n:d[n].append(int(i))
  self.tips={s:ids[0] for s,ids in d.items() if len(ids)==1}
  self.duplicate_names=sum(len(v)>1 for v in d.values())
  p=self.p.copy();p[0]=0;self.up=[p]
  for k in range(int(np.ceil(np.log2(max(self.lev)+1)))):self.up.append(self.up[-1][self.up[-1]])
  self.up=np.array(self.up)
  self.height=float(np.median(self.dep[self.leaf]))
  self.info={'file':self.path.name,'sha256':self.sha,'tips':len(self.leaf),'unique_binomials':len(self.tips),'duplicate_binomials_excluded':self.duplicate_names,'root_height_median':self.height,'tip_depth_min':float(self.dep[self.leaf].min()),'tip_depth_max':float(self.dep[self.leaf].max()),'sample_labels':[labels[i] for i in self.leaf[:8]]}
 def lca(self,a,b):
  a=np.asarray(a,dtype=int).copy();b=np.asarray(b,dtype=int).copy();s=self.lev[a]<self.lev[b];a,b=np.where(s,b,a),np.where(s,a,b)
  k=self.lev[a]-self.lev[b]
  for j in range(len(self.up)):a=np.where((k>>j)&1,self.up[j,a],a)
  for j in range(len(self.up)-1,-1,-1):
   u,v=self.up[j,a],self.up[j,b];d=u!=v;a=np.where(d,u,a);b=np.where(d,v,b)
  return np.where(a==b,a,self.up[0,a])
 def matrix(self,sp):
  ids=np.array([self.tips[s] for s in sp]);k=self.lca(ids[:,None],ids[None,:]);d=self.dep[ids,None]+self.dep[ids][None,:]-2*self.dep[k];return ids,k,d
 def pairage(self,a,b):
  a=np.array([self.tips[x] for x in a]);b=np.array([self.tips[x] for x in b]);k=self.lca(a,b);return (self.dep[a]+self.dep[b])/2-self.dep[k],(self.p[a]==self.p[b])&(self.children[self.p[a]]==2)
