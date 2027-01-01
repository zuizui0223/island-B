"""Recompute v201 decomposition using the integrated v202 owner panel."""
import gzip,json,shutil
from integrate202 import O,P,load
import dual
if __name__=='__main__':
    shutil.copyfile(P/'v201_owner/brood_source.csv.gz',O/'brood_source.csv.gz')
    dual.O=O;dual.load=load;dual.main()
    p=O/'dual_results.json.gz'
    d=json.loads(gzip.decompress(p.read_bytes()))
    d['receipt']['strict_v202']=d['receipt'].pop('strict_v201')
    p.write_bytes(gzip.compress(json.dumps(d,separators=(',',':'),allow_nan=False).encode(),mtime=0))
