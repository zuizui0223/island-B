import argparse, sys, types
from pathlib import Path
# The original module uses sm only inside fit(), replaced below in this replay.
try:
    import statsmodels.api
except ImportError:
    sys.modules['statsmodels']=types.ModuleType('statsmodels')
    sys.modules['statsmodels.api']=types.ModuleType('statsmodels.api')
    sys.modules['statsmodels'].api=sys.modules['statsmodels.api']
import run
from cluster_fit import fit
run.fit=fit
a=argparse.ArgumentParser()
for x in ['occurrence','symmetry','geography','islands','output','status']: a.add_argument('--'+x,type=Path,required=True)
a.add_argument('--status-column',default='origin_status')
a.add_argument('--min-species',type=int,default=30)
run.main(a.parse_args())
