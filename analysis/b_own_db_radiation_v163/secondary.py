"""Separate declared secondary family: all joint tests on seed/SLA/reported guild."""
import json,pathlib,sys
def adjust(d):
    q=[]
    for p in d['panels']:
        if p['scope'] in ['local','projected'] and p['axis'] in ['seed_mass_mean','SLA_mean','reported_guild'] and p['design']=='joint':
            q.extend(t for t in p['extended']['result'].get('models',[]) if t['predictor'] in p['targets'])
    h=0
    for i,t in enumerate(sorted(q,key=lambda t:t.get('p',1))):
        h=max(h,min(1,(len(q)-i)*t.get('p',1)));t['p_holm_secondary_joint']=h
    d['secondary_estimable_tests']=len(q)
    return d
if __name__=='__main__':
    p=pathlib.Path(sys.argv[1]);p.write_text(json.dumps(adjust(json.loads(p.read_text())),allow_nan=False,separators=(',',':')))
