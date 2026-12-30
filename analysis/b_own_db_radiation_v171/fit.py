"""Anonymous matched-response regional genus models, owner-side."""
import argparse,json,pathlib,sys,importlib.util
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v169'))
import fit as v
K=['island_id','genus']
G=['area','outer_gap','inner_gap','within_relief','within_fragment','within_climate','abs_lat','effort','survey_coverage','island_coverage','status_coverage','dem_coverage','clim_coverage','tree_coverage','log_native_other']+[f'climate_pc{i}' for i in range(1,5)]
A=v.A;FD=v.FD
B=[A,'rank_all_log_species','rank_all_AF_supplied','rank_all_both_supplied','rank_all_SFL_supplied',FD,'fd_log_links','fd_log_plants','fd_classified_fraction','fd_log_studies','fd_log_visitors']
Y=['log_entry','log_move','log_regional_split','log_same_split','log_local_tips','log_endemics']
P=[('log_regional_split','log_entry'),('log_move','log_entry'),('log_same_split','log_move'),('log_endemics','log_local_tips')]
def main(p,out):
    d=pd.read_csv(p/'v171_regional/recon.csv.gz')
    for k,x in zip(Y,['entry','move','regional_split','same_split','local_tips','endemic_n_matched']):d[k]=np.log1p(np.maximum(0,d[x]))
    result={'scope':'Single-area reconstructed ancestral endpoint changes conditional on outside root, not directly measured colonization, migration or speciation; geography groups are complete linkage of all island centroids; ledger coverage incomplete. Equal-region weighted genus fixed effects and two-way spatial/genus clustered contrasts. Projected nonfocal source metrics are not local observations. Climate centroid disparity is not evolutionary rate.','receipt':json.loads((p/'v171_regional/receipt.json').read_text()),'panels':[]}
    def add(axis,protocol,q,x,y,pairs,interaction=False,cv=False):
        q=v.clean(q,x+y);x=[i for i in x if q[i].nunique()>1]
        if interaction:q,x=v.build(q,x,assay=A)
        # Remove exact/near-exact redundancy after genus demeaning, outcome-blind;
        # geographic hypotheses take precedence over coverage/effort nuisances.
        dropped=[]
        if len(q)>=200 and q.island_id.nunique()>=15 and q.block.nunique()>=15:
            try:
                mat,_,_,_,_=v.prepare(q,x,y);X=mat[:,:len(x)];keep=[]
                for i,name in enumerate(x):
                    candidate=X[:,keep+[i]]
                    if np.linalg.matrix_rank(candidate,tol=np.linalg.norm(candidate,ord=2)*1e-10)>len(keep):keep.append(i)
                    else:dropped.append(name)
                x=[x[i] for i in keep]
            except AssertionError:pass
        f=v.model(q,x,y,pairs,assay=A if A in x else None,cv=cv)
        for typ in (False,True):
            ts=[t for t in f.get('tests',[]) if (' minus ' in t['response'])==typ and 'p' in t];h=0
            for j,t in enumerate(sorted(ts,key=lambda z:z['p'])):
                h=max(h,min(1,(len(ts)-j)*t['p']));t['p_holm_panel']=h
        result['panels'].append(dict(axis=axis,protocol=protocol,dropped_collinear=dropped,fit=f));print(axis,protocol,f['status'],f['support'],flush=True)
    for axis,q in d.groupby('protocol'):
        if axis.startswith('climate'):
            y=Y+['climate_absolute','climate_relative'];pairs=P+[(a,b) for a in Y[:3] for b in y[-2:]]
            x=G+['coordinate_coverage']
        else:y=Y;pairs=P;x=G
        add(axis,'geography',q,x,y,pairs)
        if axis in ['primary250','climate250','distance500','climate500']:
            add(axis,'multi_island_genus',q[q.occupied_islands.gt(1)],x,y,pairs)
            add(axis,'remote_geography',q[q.outer_gap.ge(np.log1p(300))],x,y,pairs)
            add(axis,'well_surveyed',q[q.island_coverage.ge(.5)],x,y,pairs)
            qq=v.clean(q,x+B+y)
            add(axis,'matched_geography',qq,x,y,pairs)
            add(axis,'joint_rank_fd',qq,x+B,y,pairs,interaction=True,cv=True)
    out.write_text(json.dumps(result,separators=(',',':'),allow_nan=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);p.add_argument('--output',type=pathlib.Path,required=True);a=p.parse_args();main(a.private,a.output)
