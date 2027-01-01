"""Same row, same controls: actual nonfocal guild FD and backup versus
documented global potential portfolios. Positive and negative slopes are
not a causal contrast or interchangeable estimands."""
import argparse,pathlib,sys,json,gzip,base64
import pandas as pd,numpy as np
from scipy.stats import t
import dual
from pool import fit,GEO
from matched_refresh import adequate

def contrast(M,f,g):
    terms=M['terms'];j,k=map(terms.index,[f,g])
    X=np.array(M['xx']);iv=np.linalg.inv(X);B=iv@np.array(M['xy'])
    z=np.eye(len(terms))[j]-np.eye(len(terms))[k];out={}
    for i,y in enumerate(M['outcomes']):
        b=float(z@B[:,i]);d={'beta':b}
        for c,H in M['meat'].items():
            G=M['clusters'][c];se=np.sqrt(max(0,z@iv@H[i]@iv@z*G/(G-1)));h=t.ppf(.975,G-1)*se;d[c]=[b-h,b+h]
        out[y]=d
    return out

def run(p):
    d=pd.read_csv(p/'private_macro.csv.gz',low_memory=False,dtype={'island_id':str})
    r={};mom={};contrasts={}
    x=['pool_fd','local_backup','projected_portfolio_FD','projected_backup']
    for lev in ['strict','moderate']:
        for panel in ['full','climate','dated','color_augmented']:
            q=d[d.panel.eq(panel)&adequate(d,lev)]
            if lev=='strict':q=q[q.strict_portfolio]
            y=['endemic_log']+(['native_log'] if panel=='full' else ['climate_log'])+(['split_density','BM','OU'] if panel=='dated' else [])+(['floral'] if panel=='color_augmented' else [])
            full=GEO+['pool_log_visitors','pool_log_studies','pool_classified','pool_coverage','local_log_degree','local_coverage','projected_log_degree','projected_log_studies','projected_classified','projected_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            red=['area','outer_gap','nearest_island','fragment','climate_heterogeneity','pool_log_visitors','local_log_degree','local_coverage','projected_log_degree','projected_coverage','coverage']+([] if panel=='full' else ['mean_cells'])
            q=q.dropna(subset=full+x+y+['sharing_excess'])
            for name,c in [('full',full),('reduced',red)]:
                for spec,terms in [('joint',x),('sharing',x+['sharing_excess']),('potential_only',x[2:]),('local_only',x[:2])]:
                    k=f'{lev}/{panel}/{name}/{spec}';a,b=fit(q,y,c+terms,None,terms);r[k]=a
                    if b is not None:
                        mom[k]=b
                        if spec in ['joint','sharing']:
                            for a1,b1 in zip(x[:2],x[2:]):
                                if a1 in b['terms'] and b1 in b['terms']:contrasts[k+'/'+a1+'_minus_'+b1]=contrast(b,a1,b1)
    payload=dict(result=r,moments=mom,contrasts=contrasts)
    (p/'bridge.json').write_text(json.dumps(payload,allow_nan=False,default=lambda z:z.item(),separators=(',',':')))
    print('bridge',len(mom),len(r),'contrasts',len(contrasts))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private-results',required=True,type=pathlib.Path);v=a.parse_args();run(v.private_results)
