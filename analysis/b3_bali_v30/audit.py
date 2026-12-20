from pathlib import Path
import os
# Apply exactly the same gap and comparison functions to alternative native filters.
code=Path('v30/run.py').read_text()
for variant in ['conflict','corroborated']:
 Path('v30/'+variant).mkdir(exist_ok=True)
 apply="""
for region,code3 in {10757:'MLY',11390:'MLY',10888:'THA'}.items():
    gift[region]={s for s in gift[region] if w.get((m.get(s),code3),'U') in allowed}
"""
 temp=code.replace('sets=src.groupby',apply+'\nsets=src.groupby')
 for file in ['results','leave','support','cells']:
    temp=temp.replace('v30/'+file+'.csv','v30/'+variant+'/'+file+'.csv')
 exec(compile(temp,'v30/run.py','exec'),dict(allowed={'N','U'} if variant=='conflict' else {'N'}))
