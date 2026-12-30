"""Acquire public GIFT v3.2 raw structural traits, with provenance.
Documented public API only; no authenticated endpoint or private species roster.
No analysis or assumed trait values in this acquisition job.
"""
import argparse,concurrent.futures,hashlib,io,json,pathlib,re,sys,time,zipfile
import pandas as pd,requests
from cryptography.hazmat.primitives import serialization
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v148'))
from seal import encrypt
API='https://gift.uni-goettingen.de/api/extended/index3.2.php'
PAT=re.compile(r'growth.?form|woodiness|plant.?height|leaf.?area|specific.?leaf.?area|leaf.?mass|leaf.?dry.?matter|seed.?mass|diaspore.?mass|seed.?dispersal|dispersal.?syndrome|stem.?density|wood.?density',re.I)
def sha(x):return hashlib.sha256(x).hexdigest()
def get(query,**kw):
    params={'query':query,**kw}
    msg=''
    for n in range(3):
        try:
            r=requests.get(API,params=params,timeout=(20,90),headers={'User-Agent':'island-B research data retrieval (public GIFT API)'})
            if r.status_code in (401,403,404):return None,{'query':params,'http':r.status_code,'error':'not accessible; no bypass'}
            r.raise_for_status();b=r.content;d=r.json()
            if not isinstance(d,list) or not all(isinstance(x,dict) for x in d):raise ValueError('expected list of records')
            return d,{'query':params,'http':r.status_code,'rows':len(d),'sha256':sha(b)}
        except (requests.RequestException,ValueError) as e:
            msg=type(e).__name__;time.sleep(2**n)
    return None,{'query':params,'error':msg}
def main(a):
    out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True);rec={'api':API,'version':'3.2','scope':'Raw bibliographic species records of structural and vegetative traits from public GIFT. Derived=0, biasderiv=0, ref bias 0/nonflagged. No genus inference or target roster. Archive preserves raw responses; exact identity and source verification still required.','receipts':[]}
    data={}
    for q in ['traits_meta','reference_traits','references']:
        d,r=get(q);rec['receipts'].append(r)
        if d is not None:data[q]=d
    traits=data.get('traits_meta',[]);refs=data.get('reference_traits',[])
    chosen={str(x['Lvl3']):x for x in traits if 'Lvl3'in x and PAT.search(' '.join(str(x.get(k,'')) for k in ('Trait1','Trait2')))}
    rec['selected_traits']=list(chosen.values())
    jobs=set()
    for row in refs:
        ref=row.get('ref_ID');bias=row.get('bias')
        if ref is None or str(bias) not in ('None','0','0.0',''):continue
        for k,v in row.items():
            if k.startswith('trait') and str(v) in chosen:jobs.add((str(v),str(ref)))
    rec['planned_queries']=len(jobs)
    def fetch(z):
        trait,ref=z;d,r=get('traits_raw',traitid=trait,deriv=0,biasderiv=0,refid=ref)
        return z,d,r
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for k,d in data.items():z.writestr(k+'.json',json.dumps(d,separators=(',',':')))
        valid=0;counts={}
        # Bound simultaneous load on source; do not try restricted API.
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
            for (tid,rid),d,r in pool.map(fetch,sorted(jobs)):
                rec['receipts'].append(r)
                if d is None:continue
                valid+=1;counts[tid]=counts.get(tid,0)+len(d);z.writestr(f'raw/{tid}/{rid}.json',json.dumps(d,separators=(',',':')))
                if valid%20==0:print('Retrieved raw queries',valid,'/',len(jobs),flush=True)
        rec.update(successful_queries=valid,rows_by_trait=counts,complete=bool(jobs) and valid==len(jobs) and len(data)==3)
        z.writestr('receipt_preseal.json',json.dumps(rec,separators=(',',':')))
    blob=encrypt(buf.getvalue(),serialization.load_pem_public_key(pathlib.Path(a.public_key).read_bytes()))
    (out/'gift_structural_raw.sealed').write_bytes(blob);rec['sealed_sha256']=sha(blob)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2))
    print('GIFT RESULT',json.dumps({k:rec[k] for k in ('planned_queries','successful_queries','rows_by_trait','complete')}),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--public-key',required=True);main(p.parse_args())
