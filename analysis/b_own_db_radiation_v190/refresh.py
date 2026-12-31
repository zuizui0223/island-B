"""Owner-side refresh, retain the old v189 outcome/context checkpoint."""
import argparse,pathlib,sys,os
HERE=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'b_own_db_radiation_v189'))
from pool import run
def main(p,o):
    old=p/'v189_macro.csv.gz'
    assert old.exists(), 'restore the original v189 checkpoint first'
    backup=old.read_bytes()
    try:
        run(p,o,refresh=True)
        os.replace(old,p/'v190_macro.csv.gz')
    finally:
        old.write_bytes(backup)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.out)
