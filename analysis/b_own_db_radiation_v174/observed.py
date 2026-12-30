"""Observed native tip sister distributions from fixed induced molecular trees."""
import argparse,pathlib,json
import numpy as np,pandas as pd
def classify(pa,lens,mask):
    ch=[[] for _ in pa]
    for u in range(1,len(pa)):ch[pa[u]].append(u)
    pairs=[]
    for c in ch:
        if len(c)!=2 or any(ch[u] for u in c):continue
        a,b=c;ma,mb=mask[a]>>1,mask[b]>>1
        if not ma or not mb:continue
        pairs.append((a,b,bool(ma&mb),ma==mb and ma.bit_count()==1,lens[a]+lens[b]))
    return pairs
def scan(file):
    result=[]
    with open(file) as f:
        while (h:=f.readline()):
            ix,n,k,unc,g,l=h.split();rows=[f.readline().split() for _ in range(int(n))]
            pa=[int(a) for a,_,_ in rows];lens=[float(b) for _,b,_ in rows];mask=[int(c) for _,_,c in rows]
            pairs=classify(pa,lens,mask);rr={'case':int(ix)}
            for tag,c in [('all',pairs),('recent',[x for x in pairs if x[-1]<=10])]:
                ov=sum(x[2] for x in c);di=len(c)-ov;ss=sum(x[3] for x in c)
                rr.update({f'{tag}_n':len(c),f'{tag}_overlap':ov,f'{tag}_disjoint':di,f'{tag}_strict':ss,f'{tag}_age':float(np.mean([x[-1]/2 for x in c])) if c else np.nan})
            result.append(rr)
    return pd.DataFrame(result)
def main(p):
    out=p/'v174/observed';out.mkdir(exist_ok=True);receipt={}
    for kind in ['ranges','matched','functional']:
        q=scan(p/f'v172_{kind}/cases.txt');d=pd.read_csv(p/f'v172_{kind}/recon.csv.gz',usecols=['case','protocol','island_id','genus'])
        q=q.merge(d,on='case',validate='one_to_one');assert len(q)==len(d)
        q.to_csv(out/f'{kind}.csv.gz',index=False)
        receipt[kind]={}
        for prot,z in q.groupby('protocol'):
            receipt[kind][prot]={tag:{'rows_with_pair':int(z[tag+'_n'].gt(0).sum()),'regions':int(z.loc[z[tag+'_n'].gt(0),'island_id'].nunique()),**{k:int(z[f'{tag}_{k}'].sum()) for k in ['n','overlap','disjoint','strict']}} for tag in ['all','recent']}
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print('observed complete',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);a=p.parse_args();main(a.private)
