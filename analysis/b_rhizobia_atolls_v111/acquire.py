"""Retrieve pinned public archive and inventory schemas only; never fit outcomes."""
import hashlib, io, json, tarfile, zipfile
from pathlib import Path
import pandas as pd
import requests

out=Path("results111");out.mkdir(exist_ok=True)
session=requests.Session()
session.headers["User-Agent"]="island-B research data provenance audit"
record_id="18339504"
meta_url=f"https://zenodo.org/api/records/{record_id}"
r=session.get(meta_url,timeout=60);r.raise_for_status();meta=r.json()
assert str(meta["id"])==record_id
assert meta.get("doi")==f"10.5281/zenodo.{record_id}" or meta.get("metadata",{}).get("doi")==f"10.5281/zenodo.{record_id}"
(out/"record.json").write_text(json.dumps(meta,indent=2))
wanted={"atoll_diversity_plants.csv","atoll_diversity_plants_refs.csv","atoll_biogeography.csv"}
found={};manifest=[]
def inspect(name,data,source):
    base=Path(name).name
    if base not in wanted:return
    sha=hashlib.sha256(data).hexdigest()
    if base in found:
        assert found[base]["sha256"]==sha,f"conflicting versions: {base}"
        return
    f=out/base;f.write_bytes(data)
    df=pd.read_csv(io.BytesIO(data),low_memory=False)
    found[base]={"archive_member":name,"source":source,"sha256":sha,"rows":len(df),"columns":list(df.columns),"schema":{str(k):str(v) for k,v in df.dtypes.items()},"null_counts":{str(k):int(v) for k,v in df.isna().sum().items()}}
for item in meta["files"]:
    key=item["key"];size=int(item["size"])
    if Path(key).name not in wanted and not key.lower().endswith((".zip",".tar.gz",".tgz")):continue
    if size>150_000_000:raise ValueError(f"Archive too large for current audit: {key} {size}")
    url=item["links"].get("content") or item["links"].get("self")
    rr=session.get(url,timeout=120);rr.raise_for_status();data=rr.content
    assert len(data)==size,(key,len(data),size)
    alg,expected=item["checksum"].split(":",1)
    assert hashlib.new(alg,data).hexdigest()==expected,key
    manifest.append({"name":key,"url":url,"bytes":size,"checksum":item["checksum"],"sha256":hashlib.sha256(data).hexdigest()})
    if key.lower().endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for m in z.infolist():
                if Path(m.filename).name in wanted:
                    assert m.file_size<20_000_000
                    inspect(m.filename,z.read(m),key)
    elif key.lower().endswith((".tar.gz",".tgz")):
        with tarfile.open(fileobj=io.BytesIO(data),mode="r:gz") as t:
            for m in t:
                if m.isfile() and Path(m.name).name in wanted:
                    assert m.size<20_000_000
                    inspect(m.name,t.extractfile(m).read(),key)
    else:inspect(key,data,key)
result={"record":meta_url,"title":meta["metadata"]["title"],"record_version":meta["metadata"].get("version"),"files":manifest,"schema":found,"missing":sorted(wanted-set(found)),"status":"schema_audited" if wanted<=set(found) else "missing_required_tables","association_tested":False}
(out/"AUDIT.json").write_text(json.dumps(result,indent=2))
print("V111_SCHEMA",json.dumps(result))
assert wanted<=set(found),result["missing"]
