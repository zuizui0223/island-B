"""Prespecified simpler adjustment and nonlinear support checks. No sample
replacement for missing experiments. Main checks use identical complete cases."""
import argparse,pathlib,sys,json,gzip
import pandas as pd,numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
for v in [188,189,190,191,195]:sys.path.insert(0,str(ROOT/f'b_own_db_radiation_v{v}'))
from morph import adequate,K,GEO
from fit_multi import fit
def main(p,o):
    j=json.load(gzip.open(o/'replay.json.gz','rt'))
    b=pd.read_csv(p/'v194_owner/private_macro.csv.gz',low_memory=False,dtype={'island_id':str});q=pd.read_csv(p/'v196_owner/partition_context.csv.gz',dtype={'island_id':str})
    b=b.merge(q,on=K,how='left',validate='many_to_one')
    b['log_part_genera']=np.log1p(b.part_genera);b['log_part_mean_degree']=np.log1p(b.part_mean_degree);b['assurance_log_n']=b.assurance_n
    for v in ['autofertility','exclusion_open','pollen_deficit']:
        q=pd.read_csv(o/(v+'_context.csv.gz'),dtype={'island_id':str})
        b=b.merge(q,on=K,how='left',validate='many_to_one');b[v+'_log_n']=np.log1p(b[v+'_n'])
    results={};mom={};support={}
    for lev in ['moderate','strict']:
      for panel in ['climate','dated']:
        z=b[b.panel.eq(panel)&adequate(b,lev)&b.part_genera.ge(3)].copy()
        if lev=='strict':z=z[z.strict_portfolio&z.part_genera.ge(5)]
        y=['endemic_log','climate_log']+(['split_density','BM','OU'] if panel=='dated' else [])
        c=GEO+['pool_log_visitors','pool_log_studies','pool_classified','pool_coverage','local_log_degree','local_coverage','coverage','log_part_genera','log_part_mean_degree','mean_cells']
        reduced=['area','outer_gap','nearest_island','relief','fragment','climate_heterogeneity','abs_lat','effort','pool_log_visitors','pool_coverage','local_log_degree','local_coverage','coverage','mean_cells']
        x=['pool_fd','local_backup','guild_partition_excess']
        for v in ['assurance','autofertility','exclusion_open','pollen_deficit']:
            w=z.dropna(subset=y+c+x+[v,v+'_log_n']).copy()
            if v!='assurance':w=w[w[v+'_n'].ge(5)&w[v+'_genera'].ge(3)]
            w=w[w.groupby('genus').island_id.transform('nunique').ge(2)].copy()
            key=f'{lev}/{panel}/{v}';assert len(w)==j['results'][key+'/joint']['support']['rows']
            weights=1/w.groupby('island_id').island_id.transform('size')
            for f in ['pool_fd','local_backup',v]:
                mu=np.average(w[f],weights=weights);sd=np.sqrt(np.average((w[f]-mu)**2,weights=weights));w[f+'_z']=(w[f]-mu)/sd;w[f+'_sq']=w[f+'_z']**2
            lo=w[w[v+'_z'].le(-.5)];hi=w[w[v+'_z'].ge(.5)];L=max(lo.local_backup.min(),hi.local_backup.min());H=min(lo.local_backup.max(),hi.local_backup.max())
            tr=w[w.local_backup.between(L,H)].copy()
            support[key]={'low_islands':lo.island_id.nunique(),'high_islands':hi.island_id.nunique(),'overlap_backup_range':[float(L),float(H)],'trim_islands':tr.island_id.nunique(),'trim_rows':len(tr)}
            iset=[('pool_fd','local_backup'),(v,'local_backup'),(v,'fragment'),(v,'outer_gap')]
            f=['pool_fd','local_backup',v,'fragment','outer_gap']+[':'.join(a) for a in iset]
            base=reduced+x+[v,v+'_log_n'];sq=['pool_fd_sq','local_backup_sq',v+'_sq']
            for label,zz,terms in [('reduced',w,base),('quadratic',w,base+sq),('trim_quadratic',tr,base+sq)]:
                k=key+'/'+label;r,m=fit(zz,y,terms,iset,f);results[k]=r
                if m is not None:mom[k]=m
                print(k,r['status'],r['support']['islands'],flush=True)
    j['sensitivity_results']=results;j['sensitivity_moments']=mom;j['overlap']=support
    (o/'replay.json.gz').write_bytes(gzip.compress(json.dumps(j,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
    print('sensitivity fits',len(mom),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
