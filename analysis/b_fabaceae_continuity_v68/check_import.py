import hashlib,json
from pathlib import Path
m=json.loads(Path('evidence/fd_fabaceae_20261226/manifest.json').read_text())
for row in m:
    raw=Path(row['local']).read_bytes()
    sha=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
    assert sha==row['source_blob'], (row['local'],sha,row['source_blob'])
print('Four imported source blobs verified; provenance only')
