"""Exact source re-acquisition for v112.1; fail closed on changed contents."""
import hashlib,io,zipfile
from pathlib import Path
import requests
P=Path('source112');P.mkdir(exist_ok=True)
base='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12654437/'
def get(endpoint):
    r=requests.get(base+endpoint,timeout=(15,90));r.raise_for_status();return r.content
def verify(b,h):
    assert hashlib.sha256(b).hexdigest()==h
    return b
x=verify(get('fullTextXML'),'cc00079e440dfebe0867193d33a94cfdc852fb9d44c74bde616bdcdc9ef43538')
(P/'msiza2025_xml.xml').write_bytes(x)
# The outer zip may change container metadata; verify immutable supplement member.
with zipfile.ZipFile(io.BytesIO(get('supplementaryFiles'))) as z:
    inner=verify(z.read('microorganisms-13-02463-s001.zip'),'ea9a257782c7e9c14bea44db7da24a1ea84116e67845e072c137f9a019a74687')
with zipfile.ZipFile(io.BytesIO(inner)) as z:
    name='microorganisms-3893257-supplementary.pdf'
    data=verify(z.read(name),'b47458d258e545b6750a0484b34d7cdc6debf81084aa3bcd42364551e64b046b')
    (P/name).write_bytes(data)
print("V112_MSIZA_SOURCES_VERIFIED")
