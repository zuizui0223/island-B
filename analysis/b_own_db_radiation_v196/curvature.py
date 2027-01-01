"""Check whether the FD x backup result is merely curved bounded proxies or
an interaction extrapolated into unobserved combinations. Same fixed carrier."""
import argparse,pathlib,json,gzip,sys
import pandas as pd,numpy as np
from scipy.stats import t
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v195'))
from morph import fit,adequate,GEO,K
def main(p,o):
    j=json.load(gzip.open(o/'partition_replay.json.gz','rt'))
    x=pd.read_csv(p/'v194_owner/private_macro.csv.gz',dtype={'island_id':str},low_memory=False)
    q=pd.read_csv(o/'partition_context.csv.gz',dtype={'island_id':str})
    d=x.merge(q,on=K,validate='many_to_one');d['log_part_genera']=np.log1p(d.part_genera);d['log_part_mean_degree']=np.log1p(d.part_mean_degree)
    results={};mom={};support={};marginal={}
    for level in ['strict','moderate']:
      for panel in ['climate','dated']:
        w=d[d.panel.eq(panel)&adequate(d,level)].copy()
        if level=='strict':w=w[w.strict_portfolio&w.part_genera.ge(5)]
        y=['endemic_log','climate_log']+(['split_density','BM','OU'] if panel=='dated' else [])
        g=GEO+['pool_log_visitors','pool_log_studies','pool_classified','pool_coverage','local_log_degree','local_coverage','coverage','log_part_genera','log_part_mean_degree','mean_cells']
        x=['pool_fd','local_backup','guild_partition_excess']
        w=w.dropna(subset=y+g+x);w=w[w.groupby('genus').island_id.transform('nunique').ge(2)].copy()
        key=level+'/'+panel
        assert len(w)==j['results'][key+'/opportunity_x_backup']['support']['rows']
        weights=1/w.groupby('island_id').island_id.transform('size')
        for v in x[:2]:
            mu=np.average(w[v],weights=weights);sd=np.sqrt(np.average((w[v]-mu)**2,weights=weights));w[v+'_z']=(w[v]-mu)/sd;w[v+'_sq']=w[v+'_z']**2
        # common FD range actually observed in low/high backup groups.
        lo=w[w.local_backup_z.le(-.5)];hi=w[w.local_backup_z.ge(.5)]
        L=max(lo.pool_fd.min(),hi.pool_fd.min());H=min(lo.pool_fd.max(),hi.pool_fd.max())
        trim=w[w.pool_fd.between(L,H)].copy()
        support[key]={'condition':j['results'][key+'/opportunity_x_backup']['condition'],'low_islands':lo.island_id.nunique(),'high_islands':hi.island_id.nunique(),'common_FD_range':[float(L),float(H)],'trim_rows':len(trim),'trim_islands':trim.island_id.nunique(),'FD_backup_corr':float(w[['pool_fd','local_backup']].corr().iloc[0,1])}
        m=j['moments'][key+'/opportunity_x_backup'];B=np.linalg.solve(m['xx'],m['xy']);V=np.linalg.inv(m['xx']);terms=m['terms']
        for z in [-.75,.75]:
            for outcome in ['endemic_log','climate_log','endemic_log_minus_climate_log']:
                idx=m['outcomes'].index(outcome);v=np.zeros(len(terms));v[terms.index('pool_fd')]=1;v[terms.index('pool_fd:local_backup')]=z;b=float(v@B[:,idx]);ci={}
                for scope,H0 in m['meat'].items():
                    G=m['clusters'][scope];se=np.sqrt(max(0,v@V@H0[idx]@V@v*G/(G-1)));a=t.ppf(.975,G-1)*se;ci[scope]=[b-a,b+a]
                marginal[f'{key}/{z}/{outcome}']={'beta':b,**ci}
        for label,zz,c in [('quadratic',w,g+x+['pool_fd_sq','local_backup_sq']),('common_support',trim,g+x),('trim_quadratic',trim,g+x+['pool_fd_sq','local_backup_sq'])]:
            k=key+'/'+label;r,m=fit(zz,y,c,('pool_fd','local_backup'),['pool_fd','local_backup','pool_fd:local_backup']);results[k]=r
            if m is not None:mom[k]=m
            print(k,r['status'],r.get('support'),{y:[round(z['beta'],3),[round(v,3) for v in z['block']]] for y,z in r.get('coefficients',{}).get('pool_fd:local_backup',{}).items()},flush=True)
    j['sensitivity_results']=results;j['sensitivity_moments']=mom;j['interaction_support']=support;j['marginal']=marginal
    (o/'partition_replay.json.gz').write_bytes(gzip.compress(json.dumps(j,allow_nan=False,separators=(',',':'),default=lambda z:z.item()).encode(),mtime=0))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
