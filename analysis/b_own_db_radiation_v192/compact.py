"""Build anonymized sufficient statistics for CI replay. No IDs/coordinates."""
import argparse,gzip,json,pathlib
import numpy as np
import pandas as pd
def moments(p):
    d=pd.read_csv(p/'private_endemic_pairs.csv.gz',low_memory=False)
    r=json.loads((p/'endemic_pairs.json').read_text());m=json.loads(gzip.decompress((p/'endemic_moments.gz').read_bytes()))
    desc={}
    for key,z in r['exploratory'].items():
        rad,y,tag=key.split('/');q=d[d.km.le(int(rad))]
        if tag=='two_visitors':q=q[q.min_degree.ge(2)]
        q=q.dropna(subset=[y]);u=q.groupby(['island_id','genus','block'])[['fd','pool_guild_turnover',y]].mean().reset_index()
        def stats(x):
            X=x[['fd','pool_guild_turnover',y]].to_numpy(float)
            return dict(n=len(X),sum=X.sum(axis=0).tolist(),cross=(X.T@X).tolist())
        desc[key]={'all':stats(u),'by_block':{b:stats(x) for b,x in u.groupby('block')}}
    return {'result':r,'model_moments':m,'descriptive_moments':desc}
def main(p,out):
    r={'baseline':moments(p),'recent':moments(p/'with_recent'),'locality':json.loads((p/'locality_receipt.json').read_text()),'locality_source':json.loads((p/'locality_source_receipt.json').read_text()),'recent_source':json.loads((p/'inat_recent/source_receipts.json').read_text())[0],'recent_join':json.loads((p/'inat_recent/join_receipt.json').read_text())}
    if (p/'with_canary/endemic_pairs.json').exists():
        r['canary']=moments(p/'with_canary')
        r['canary_source']=json.loads((p/'canary/canary_source_receipt.json').read_text())
        r['canary_join']=json.loads((p/'canary/join_receipt.json').read_text())
        src=json.loads((p/'published_receipt.json').read_text())
        r['published_manifest']=[{'source':x['source'],'title':x.get('title'),'files_listed':len(x.get('files',[])),'files_received':sum('bytes' in v for v in x.get('files',[])),'unauthorized_files':sum('401 Client Error' in v.get('error','') for v in x.get('files',[]))} for x in src]
    out.mkdir(parents=True,exist_ok=True)
    a=gzip.compress(json.dumps(r,separators=(',',':'),allow_nan=False).encode(),mtime=0)
    for i in range(0,len(a),45000):(out/f'replay.gz.part{i//45000:02d}').write_bytes(a[i:i+45000])
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private-results',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private_results,v.out)
