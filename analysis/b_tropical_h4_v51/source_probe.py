"""Inventory independent pollinator-exclusion study data (not part of H4d fit)."""
import json,urllib.request
from pathlib import Path
url='https://api.figshare.com/v2/articles/14607882'
out={'url':url,'status':'unavailable','included_in_v51_fit':False}
try:
    with urllib.request.urlopen(url,timeout=30) as response:
        d=json.load(response)
    out.update(status='metadata_retrieved',title=d['title'],doi=d.get('doi'),
               license=d.get('license'),files=[{k:f.get(k) for k in ('name','size','downloadUrl','computed_md5')} for f in d['files']])
except Exception as e:
    out['error']=str(e)
Path('source_inventory.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
