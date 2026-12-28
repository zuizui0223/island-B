"""Freeze the published-data target roster before opening Zizka labels."""
import argparse, hashlib, importlib.util, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_dated_wood_origin_v120'))
from prepare import build
from run import decompose

def v121():
    spec=importlib.util.spec_from_file_location('v121_wood',ROOT/'b_expanded_dated_wood_v121'/'run.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod

def freeze(d,m,age,out):
    _,coverage,primary=decompose(d,m,age,'GBOTB_synonym_ER')
    primary.to_csv(out/'BASELINE_ARCHIPELAGO.csv',index=False)
    pd.DataFrame(coverage).to_csv(out/'BASELINE_COVERAGE.csv',index=False)
    unitset=set(primary.unit)
    s=d['s'];q=d['q'];wd=d['wd']
    a=s[s.u.isin(unitset)&s.end].copy()
    a=a[a.sp.map(d['K']).fillna(False)&a.sp.map(wd).eq(1)]
    a['genus']=a.sp.map(q.genus);a['family']=a.sp.map(q.family);a['p_woody']=a.sp.map(m)
    a['prior_class']=np.select([a.p_woody.ge(.8),a.p_woody.le(.2),a.p_woody.notna()],['woody','herb','ambiguous'],default='unmatched')
    a=a[['u','sp','family','genus','p_woody','prior_class']].sort_values(['u','sp'])
    assert not a.duplicated(['u','sp']).any()
    g=a.groupby(['u','family','genus','prior_class']).size().unstack(fill_value=0).reset_index()
    g.to_csv(out/'FROZEN_ALL_WOODY_ENDEMIC_GENERA.csv',index=False)
    roster=a[['u','sp']].to_csv(index=False).encode()
    receipt=dict(archipelagos=sorted(unitset),archipelago_count=len(unitset),expected_from_user_report=26,
                 matches_expected_count=len(unitset)==26,woody_endemic_rows=len(a),
                 genera=int(a.genus.nunique()),roster_sha256=hashlib.sha256(roster).hexdigest(),
                 prior_class_counts=a.prior_class.value_counts().to_dict(),
                 rule='v121 GBOTB synonym ER complete matched primary archipelagos, all land-screened woody endemic species including unmatched; no Zizka data read')
    (out/'FROZEN_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
    print('FROZEN',json.dumps(receipt),flush=True)
    # Full species roster is ephemeral; distributed artifact contains genus counts and digest.
    return a

def main():
    p=argparse.ArgumentParser()
    for x in ('pre','wgs','geo','isl','gbotb','names','out'):p.add_argument('--'+x,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    d=build(a);m121=v121()
    names=next(iter(pyreadr.read_r(a.names).values()))
    aliases=m121.make_alias(names,d['q'])
    m,age,meta,_=m121.model(a.gbotb,'GBOTB_synonym_ER',d,aliases)
    (out/'TREE_AUDIT.json').write_text(json.dumps(meta,indent=2))
    freeze(d,m,age,out)
if __name__=='__main__':main()
