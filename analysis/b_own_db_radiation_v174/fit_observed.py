"""No ancestral CTMC required: extant native sister tip overlap as separate outcome."""
import argparse,json,pathlib
import numpy as np,pandas as pd
from fit import r,co
def main(p,base,out):
    result=json.loads(base.read_text());result['observed_tip_receipt']=json.loads((p/'v174/observed/receipt.json').read_text());res={'panels':[]}
    for kind in ['ranges','matched','functional']:
        d=pd.read_csv(p/f'v172_{kind}/recon.csv.gz');q=pd.read_csv(p/f'v174/observed/{kind}.csv.gz')
        d=r.r.ready(d.merge(q,on=['case','protocol','island_id','genus'],validate='one_to_one'))
        if kind=='ranges':d=d[d.protocol.isin(['range250','range500'])]
        for axis,z in d.groupby('protocol'):
            dist=int(axis[-3:]);modes=['regional','FS'] if kind=='ranges' or kind=='matched' and z.axis.iloc[0]=='coordinate_only' else ['regional']
            for tag in (['all','recent'] if kind=='ranges' else ['all']):
                v=z[z[tag+'_n'].gt(0)].copy()
                v['observed_overlap_fraction']=v[tag+'_overlap']/v[tag+'_n']
                v['observed_strict_fraction']=v[tag+'_strict']/v[tag+'_n']
                v['observed_overlap_balance']=np.log((v[tag+'_overlap']+.5)/(v[tag+'_disjoint']+.5))
                v['log_sister_age']=np.log1p(v[tag+'_age']);v['log_sister_n']=np.log1p(v[tag+'_n'])
                y=['observed_overlap_fraction','observed_strict_fraction','observed_overlap_balance'];extra=['log_sister_age','log_sister_n']
                if kind=='matched':y+=['climate_BM','climate_OU10'];extra+=['coordinate_coverage','crown_age']
                if kind=='functional' or kind=='matched' and z.axis.iloc[0]!='coordinate_only':y+=['functional_BM','functional_OU10'];extra+=['trait_coverage','log_trait_refs']
                pairs=[(y[0],a) for a in y[3:]]
                for mode in modes:
                    a,eff=r.context(p,v,dist,mode)
                    f=r.model(a,r.G+extra+eff,y,pairs)
                    res['panels'].append({'axis':axis,'protocol':f'observed_{kind}_{tag}','source_scope':mode,'fragment':'frag250','fit':f})
                    print(axis,tag,mode,f['status'],f['support'],flush=True)
    aa=co.compact(res);result['panels']+=aa['panels'];out.write_text(json.dumps(result,allow_nan=False,separators=(',',':')))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--base',type=pathlib.Path,required=True);a.add_argument('--output',type=pathlib.Path,required=True);b=a.parse_args();main(b.private,b.base,b.output)
