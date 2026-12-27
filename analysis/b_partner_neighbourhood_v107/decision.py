"""Apply original v107 decision rule, not a relaxed or retrospective gate."""
import json,sys
from pathlib import Path
a,b=[json.loads(Path(p).read_text()) for p in sys.argv[1:3]]
def passed(x):
    t=x['tests'][0];return t['status']=='evaluated' and t['slope']>0 and t['p']<.05
if not (a['baseline_matched'] and b['baseline_matched']):
    decision='baseline_drift_unresolved'
elif any(x['tests'][0]['status']!='evaluated' for x in (a,b)):
    decision='support_stop'
else:
    n=sum(passed(x) for x in (a,b));decision={2:'main_consistent_with',1:'supporting_only',0:'drop_from_claims'}[n]
out=dict(decision=decision,gbif_new_pairs=dict(a['tests'][0],pass_positive=passed(a)),
         gift=dict(b['tests'][0],pass_positive=passed(b)),baseline_matched=[a['baseline_matched'],b['baseline_matched']])
Path(sys.argv[3]).write_text(json.dumps(out,indent=2));print('V107_DECISION',json.dumps(out))
