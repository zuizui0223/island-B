from test import joint,cols,panel,subsets,out,json
for name in ['ALLMBmulti','ALLOTBmulti']:
 for mode in ['full','local']:
    z=panel(name,mode)
    for i,a in enumerate([z]+list(subsets(z))):
        r=joint(a,cols,'linked')
        out[name+'/'+mode+('_disjoint'+str(i) if i else '')]=r
        print(name,mode,i,r['islands'],r['components'],r['positive'],round(r['delta'],2),r['n'],*[sum(n for t,n in h if abs(t)>=abs(v))/r['n'] for v,h in [r['pivot'],r['centered']]])
json.dump(out,open('v19/aliases.json','w'),separators=(',',':'))
