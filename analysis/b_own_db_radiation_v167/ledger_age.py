"""Extra count-only age sensitivity on all native ledger tree-matched groups.
No climate-coordinate or pollinator eligibility prerequisite.
"""
import argparse,pathlib,sys,json
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v166'))
import carrier as c
import fit as vf
r=c.r;K=c.K
def main(private):
    a=c.paths(private);t,_=c.mod.latest.load(a.latest)
    known=pd.read_csv(private/'v161_carrier'/'known.csv.gz',dtype={'island_id':str})
    assert len(known)==135873 and known.island_id.nunique()==425
    n=known.groupby(K).size()
    z=known[known.species.isin(t.byname)].copy();z['tip']=z.species.map(t.byname)
    out=[]
    for (i,g),d in z.groupby(K,sort=False):
        if len(d)<3:continue
        ids=d.tip.tolist();u=t.crown(ids);age=float(np.mean(t.depth[ids])-t.depth[u])
        if age<=.01:continue
        out.append((i,g,len(d),int(d.is_endemic.sum()),np.log(age),len(d)/n.loc[(i,g)]))
    q=pd.DataFrame(out,columns=K+['tree_n','tree_endemic','crown_age','tree_coverage'])
    d=pd.read_csv(private/'v166_carrier'/'full_ledger_counts.csv.gz',dtype={'island_id':str})
    d=d.merge(q,on=K,validate='one_to_one')
    d['endemic_full']=np.log1p(d.tree_endemic);d['native_full']=np.log1p(d.tree_n)
    d['n_species']=d.tree_n;d['endemic_n_matched']=d.tree_endemic
    rec=next(x for x in json.loads((private/'v166_carrier'/'receipt.json').read_text())['panels'] if x['axis']=='full_ledger_counts')
    x=rec['x']+['tree_coverage','crown_age'];y=rec['y']
    vf.GROUPS['sampled_crown_depth']=['crown_age'];vf.BIO.append('crown_age')
    result=[]
    def save(scope,z,xx):
        f=vf.fit(z,y,xx,'count',True);result.append({'axis':'ledger_tree_counts','kind':'count','scope':scope,'family':scope+'_count','fit':f});print(scope,f['support'],f['result']['status'],flush=True)
    save('ledger_geo_age',d,x)
    save('ledger_geo_tree_matched_no_age',d,[k for k in x if k!='crown_age'])
    contexts={n:pd.read_csv(private/'v166_context'/(n+'.csv.gz'),dtype={'island_id':str}) for n in ('projected_auto','projected_FD')}
    z,extra=vf.join(d,contexts,['projected_auto','projected_FD'])
    save('ledger_joint_age',z,x+extra)
    save('ledger_joint_tree_matched_no_age',z,[k for k in x if k!='crown_age']+extra)
    (private/'v167_ledger_age.json').write_text(json.dumps({'coverage':{'tree_matched_known_rows':int(known.species.isin(t.byname).sum()),'tree_matched_known_species':int(known[known.species.isin(t.byname)].species.nunique()),'age_eligible_all_keys':len(q),'age_eligible_all_islands':int(q.island_id.nunique()),'geography_support':c.supp(d)},'panels':result},separators=(',',':'),allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);main(pathlib.Path(p.parse_args().private))
