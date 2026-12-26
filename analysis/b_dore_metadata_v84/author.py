"""Retrieve and inspect author scripts for explicit aggregate identifiers (not inferred matches)."""
import requests, pathlib, re, json
pin="e87fb80d59ae66041977e70a035155d8c2ae6dc3"
root="https://api.github.com/repos/MaelDore/Pollination_networks"
r=requests.get(f"{root}/git/trees/{pin}?recursive=1",timeout=60);r.raise_for_status()
z=r.json();assert not z.get("truncated")
files=[f for f in z["tree"] if f["type"]=="blob" and f["path"].lower().endswith((".r",".rmd"))]
pat=re.compile(r"aggreg.webs_full|id_network_aggreg|latitude|longitude",re.I)
hits=[]
for f in files:
    q=requests.get(f"https://raw.githubusercontent.com/MaelDore/Pollination_networks/{pin}/{f['path']}",timeout=45);q.raise_for_status()
    lines=q.text.splitlines()
    for i,line in enumerate(lines):
        if pat.search(line):
            hits.append({"path":f["path"],"line":i+1,"context":lines[max(0,i-2):i+3]})
out={"source_commit":pin,"script_count":len(files),"matches":hits}
pathlib.Path("out/author_script_evidence.json").write_text(json.dumps(out,indent=2))
print("V84_AUTHOR_EVIDENCE",json.dumps(out))
