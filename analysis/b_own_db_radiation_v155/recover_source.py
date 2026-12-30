"""Replay both exact source scans under a fresh owner-held scientific data key.
No own DB or geospatial identifiers are published. Original v151/v154 gates retained.
"""
import argparse,json,pathlib,sys,tempfile
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'b_own_db_radiation_v151'),str(ROOT/'b_own_db_radiation_v154')]
import globi_source as flower
import nonflower_source as other
def main(a):
    flower.selftest();other.selftest()
    out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        wd=pathlib.Path(tmp);p=wd/'interactions.tsv.gz';n=flower.acquire(p)
        # Nonflower first so it can be recovered even if the second scan fails.
        for name,fn in [('nonflower',lambda o:other.process(p,wd,o,a.public_key)),('flower',lambda o:flower.process(p,o,a.public_key))]:
            dest=out/name;dest.mkdir(exist_ok=True)
            r=fn(dest);r['archive_bytes']=n
            (dest/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False))
            print('SOURCE_RECEIPT',name,json.dumps(r,allow_nan=False),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--public-key',required=True);main(p.parse_args())
