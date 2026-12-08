#!/usr/bin/env python3
"""Read-only verification of the pinned Article B editorial/aggregate inventory."""
import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
from pathlib import Path, PurePosixPath

INV = Path(__file__).resolve().parents[1] / "provenance/B_REVIEW_REPRODUCIBILITY_INVENTORY_20261208.json"

def require(condition, message):
    if not condition:
        raise ValueError(message)

def blocks(raw):
    return [m[0].rstrip() for m in re.finditer(r"(?:^\|[^\n]*\|\r?\n)+", raw.decode("utf-8"), re.M)]

def main(root, output):
    inv = json.loads(INV.read_text())
    require(inv["schema_version"] == 1, "schema")
    require(all(inv[k] is False for k in ("release_allowed","reviewer_access_verified","biological_reestimation_verified")), "not a release gate")
    commit = inv["source_commit"]
    require(re.fullmatch(r"[0-9a-f]{40}", commit), "source commit")
    require(subprocess.check_output(["git","rev-parse","HEAD"], cwd=root, text=True).strip() == commit, "wrong checkout")
    def git_bytes(rel):
        return subprocess.check_output(["git","show",f"{commit}:{rel}"], cwd=root)
    seen = {}
    for f in inv["files"]:
        rel = f["path"]
        p = PurePosixPath(rel)
        require(not p.is_absolute() and ".." not in p.parts and rel not in seen, "unsafe or duplicate path")
        require(p.parts[0] in ("docs","evidence","figures","manuscript","provenance","scripts"), "not on allowlist")
        require(p.suffix in (".md",".json",".csv",".svg",".mjs",".py"), "unexpected extension")
        raw = git_bytes(rel)
        blob = hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
        require(blob == f["git_blob_sha1"] and (root/rel).read_bytes() == raw, "pinned byte mismatch: "+rel)
        seen[rel] = {"role":f["role"],"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"git_blob_sha1":blob}
    si = blocks(git_bytes("manuscript/SUPPLEMENTARY_INFORMATION_JOINT_REPERTOIRE_20261207.md"))
    old = blocks(git_bytes("manuscript/SUPPLEMENTARY_INFORMATION_AUTHOR_REVIEW.md"))
    require(len(old)==21 and len(si)==23 and old[:20]==si[:20], "original tables differ")
    mapping = json.loads(git_bytes("provenance/FOCUSED_SI_TABLE_MAP_20261205.json"))
    require(len(mapping["tables"])==20, "source mapping")
    for i,t in enumerate(mapping["tables"]):
        rel = "evidence/"+t["source"]+".md"
        require(rel in seen and t["table"]==f"S{i+1}" and si[i] in blocks(git_bytes(rel)), f"S{i+1} source mismatch")
        require(len(si[i].splitlines())-2==t["rows"], f"S{i+1} row mismatch")
    require(sum(len(t.splitlines())-2 for t in si[:20])==157, "old row count")
    require([len(t.splitlines())-2 for t in si[20:22]]==[5,4], "new row count")
    csv5=list(csv.reader(io.StringIO(git_bytes("figures/joint_repertoire_review/figure_5.csv").decode("utf-8"))))
    require(csv5[1:]==[[c.strip() for c in l.split("|")[1:-1]] for l in si[21].splitlines()[2:]], "Figure 5 table mismatch")
    for rel in ("scripts/render_focused_review_figures.mjs","scripts/render_joint_repertoire_figure5_20261207.mjs"):
        subprocess.run(["node",rel,"--check"],cwd=root,check=True)
    require(sum(f["role"]=="figure_outputs" for f in inv["files"])==5, "figure count")
    receipt={"source_commit":commit,"files_verified":len(seen),"inventory_files":seen,"original_tables":20,"original_rows":157,"added_tables":2,"added_rows":9,"figure_count":5,"figure_byte_replay_passed":True,"figure5_table_match":True,"reviewer_access_verified":False,"release_allowed":False,"ready_to_submit":False,"biological_reestimation_verified":False,"blocked_components":inv["excluded_and_blocked"]}
    output.write_text(json.dumps(receipt,indent=2)+"\n")
    print("B_REVIEW_INVENTORY "+json.dumps({k:v for k,v in receipt.items() if k not in ("inventory_files","blocked_components")}))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-root",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    main(a.source_root.resolve(),a.output.resolve())
