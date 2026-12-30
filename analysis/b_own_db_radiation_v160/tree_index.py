"""Exact indexed Newick dated tree; no grafting, fuzzy matches or zero-edge repair."""
import collections,functools,hashlib,json,pathlib,re,sys,zipfile
import numpy as np
PIN='48611e1a7e65b0f1b1bdc7785eefd0738a1081b4a3789fb028f80518e3eb314e'
NAMES={'GBOTB.tre':79881,'GBMB.tre':79874}
TOK=re.compile(r"\(|\)|,|:|;|'(?:''|[^'])*'|[^\s(),:;]+")
EXACT=re.compile(r'[A-Z][A-Za-z-]+ [a-z][a-z-]+')
class Tree:
    def __init__(self,txt, allow_zero=False, normalize=None):
        tokens=TOK.findall(txt);i=0;parents=[];length=[];labels=[];children=[]
        sys.setrecursionlimit(100000)
        def take(p):
            nonlocal i
            idx=len(parents);parents.append(p);length.append(0.);labels.append('');children.append([])
            if tokens[i]=='(':
                i+=1
                while True:
                    kids=take(idx);children[idx].append(kids)
                    if tokens[i]==',':i+=1;continue
                    assert tokens[i]==')';i+=1;break
                if tokens[i] not in (':',',',')',';'):labels[idx]=tokens[i];i+=1
            else:
                labels[idx]=tokens[i].strip("'").replace("''","'");i+=1
            if tokens[i]==':':i+=1;length[idx]=float(tokens[i]);i+=1
            return idx
        root=take(-1);assert root==0 and tokens[i]==';' and i==len(tokens)-1
        self.parent=np.array(parents,int);self.length=np.array(length,float);self.length[0]=0
        self.labels=labels;self.children=children;self.depth=np.zeros(len(parents));self.ntips=np.zeros(len(parents),int);self.sub_length=np.zeros(len(parents));self.nonbinary=np.zeros(len(parents),int)
        assert (self.length[1:]>=0).all() if allow_zero else (self.length[1:]>0).all()
        for u in range(1,len(parents)):self.depth[u]=self.depth[self.parent[u]]+self.length[u]
        for u in range(len(parents)-1,-1,-1):
            if not children[u]:self.ntips[u]=1
            else:
                self.ntips[u]=sum(self.ntips[k] for k in children[u]);self.sub_length[u]=sum(self.sub_length[k]+self.length[k] for k in children[u]);self.nonbinary[u]=sum(self.nonbinary[k] for k in children[u])+int(len(children[u])!=2)
        tipidx=[u for u,ch in enumerate(children) if not ch];tipdepth=self.depth[tipidx]
        self.root_age=float(tipdepth.mean());self.root_tip_range=float(tipdepth.max()-tipdepth.min())
        nm=collections.defaultdict(list)
        for u in tipidx:
            n=normalize(labels[u]) if normalize else labels[u].replace('_',' ')
            if EXACT.fullmatch(n):nm[n].append(u)
        self.byname={n:ids[0] for n,ids in nm.items() if len(ids)==1}
        self.taxonomy_audit={'tips':len(tipidx),'exact_unique_binomials':len(self.byname),'ambiguous_binomials':sum(len(ids)>1 for ids in nm.values()),'nonbinomial_tips':len(tipidx)-sum(map(len,nm.values())),'root_age_Ma':self.root_age,'root_tip_range_Ma':self.root_tip_range}
        self.tipidx=set(tipidx)
    @functools.lru_cache(maxsize=100000)
    def ancestors(self,u):
        x=[int(u)]
        while self.parent[x[-1]]>=0:x.append(int(self.parent[x[-1]]))
        return tuple(x)
    def lca(self,a,b):
        aa=set(self.ancestors(a));return next(k for k in self.ancestors(b) if k in aa)
    def crown(self,ids):
        z=ids[0]
        for w in ids[1:]:z=self.lca(z,w)
        return z
    def matrix(self,ids):
        n=len(ids);D=np.zeros((n,n));z=self.crown(ids);edges=set()
        for u in ids:
            for k in self.ancestors(u):
                if k==z:break
                edges.add(k)
        for i in range(n):
            for k in range(i):
                l=self.lca(ids[i],ids[k]);D[i,k]=D[k,i]=self.depth[ids[i]]+self.depth[ids[k]]-2*self.depth[l]
        age=float(np.mean(self.depth[ids])-self.depth[z]);L=float(self.length[list(edges)].sum())
        return D,age,L,z
def load(path):
    b=pathlib.Path(path).read_bytes();assert hashlib.sha256(b).hexdigest()==PIN
    with zipfile.ZipFile(path) as z:
        r=json.loads(z.read('source_receipt.json'));trees={}
        for name,n in NAMES.items():
            x=z.read(name);assert hashlib.sha256(x).hexdigest()==r['trees'][name]['sha256']
            t=Tree(x.decode());assert t.ntips[0]==n and t.root_tip_range<.01
            trees[name]=t
    return trees,r
def selftest():
    t=Tree('((Alpha_aa:1,Alpha_bb:1):2,(Beta_aa:2,Beta_bb:2):1);')
    ids=[t.byname[k] for k in ['Alpha aa','Alpha bb','Beta aa']]
    D,a,L,r=t.matrix(ids)
    assert np.allclose(D,[[0,2,6],[2,0,6],[6,6,0]]) and a==3 and L==7 and t.ntips[0]==4
    assert t.ntips[t.lca(ids[0],ids[1])]==2
    print('PASS exact tip and patristic/crown/lineage exposure arithmetic')
if __name__=='__main__':selftest()
