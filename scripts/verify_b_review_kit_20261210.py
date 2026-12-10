#!/usr/bin/env python3
"""Standalone author-review integrity check. No network or empirical refit."""
import argparse,csv,hashlib,io,json,re,subprocess
from pathlib import Path,PurePosixPath
from urllib.parse import unquote

PIN="b3ad855e8efb6a412da2d0425b4a39f0c5e077bf"
PRIOR="1e9fbe3435dbc8fb6353ed4ad5dce69bfc2d8541"
SI="manuscript/SUPPLEMENTARY_INFORMATION_JOINT_REPERTOIRE_20261207.md"
OLD="manuscript/SUPPLEMENTARY_INFORMATION_AUTHOR_REVIEW.md"
AGG="evidence/B_HEAD_ISLAND_SENSITIVITY_AGGREGATE_20261209.json"
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def need(v,msg):
    if not v:raise ValueError(msg)
def tables(s):return [m[0].rstrip() for m in re.finditer(r"(?:^\|[^\n]*\|\r?\n)+",s,re.M)]
def rows(t):
    ls=t.splitlines()
    return [[v.strip() for v in l.split("|")[1:-1]] for l in [ls[0],*ls[2:]]]
def fmt(x):return f"{x[0]:.3f} [{x[1]:.3f}, {x[2]:.3f}]"
def head_rows(v):
    a=[];b=[]
    for reg,label in (("tropical","Tropical"),("northern_midlatitude","Northern midlatitude"),("southern_extratropical","Southern extratropical")):
        p=next(x for x in v["panels"] if x["region"]==reg)
        need(p["estimable"],"head support")
        for rarity,lab in (("species","Species"),("genera","Genus")):
            for rad in (0,1):
                d=next(x for x in p["definitions"] if x["rarity"]==rarity and x["radius"]==rad)
                for c,cl in (("block","Block"),("source","Source")):
                    a.append([label,lab,str(rad),cl]+[fmt(d["adjusted_gap"][s][c]) for s in ("frozen","head_fixed_bins","head_reestimated_bins")])
                    if rarity=="genera" and rad==1:
                        b.append([label,cl]+[fmt(d["paired_adjusted_change"][s][c]) for s in ("head_fixed_bins","head_reestimated_bins")])
    return a,b
def verify(root,node=True):
    read=lambda p:(root/p).read_bytes()
    m=json.loads(read("KIT_MANIFEST.json"))
    need(m["source_commit"]==PIN,"pin")
    need(not any(m[k] for k in ("rights_cleared","reviewer_access_verified","biological_reestimation_verified","submitted")),"release flags")
    for rel,x in m["files"].items():
        p=PurePosixPath(rel);need(not p.is_absolute() and ".." not in p.parts,"unsafe path")
        f=root/rel;need(f.is_file() and not f.is_symlink(),"missing file: "+rel)
        b=f.read_bytes();need(len(b)==x["bytes"] and sha(b)==x["sha256"],"digest: "+rel)
        if "git_blob_sha1" in x:need(blob(b)==x["git_blob_sha1"],"blob: "+rel)
    current=tables(read(SI).decode());old=tables(read(OLD).decode())
    need(len(current)==25 and len(old)==21 and current[:20]==old[:20],"historical tables")
    prior=json.loads(read("CHECKS/prior_S21_and_index.json"))
    need(prior["commit"]==PRIOR and current[20]==prior["S21"] and current[-1]==prior["figure_index"],"prior text")
    mp=json.loads(read("provenance/FOCUSED_SI_TABLE_MAP_20261205.json"))
    need(len(mp["tables"])==20,"source map")
    for i,t in enumerate(mp["tables"]):
        need(t["table"]==f"S{i+1}","source order")
        need(current[i] in tables(read("evidence/"+t["source"]+".md").decode()),"source table "+str(i+1))
        need(len(rows(current[i]))-1==t["rows"],"source rows")
    need(sum(len(rows(t))-1 for t in current[:20])==157,"historical row count")
    need(list(csv.reader(io.StringIO(read("figures/joint_repertoire_review/figure_5.csv").decode())))[1:]==rows(current[21])[1:],"S22 source")
    raw=read(AGG);need(sha(raw)=="95b116c3bd50d1902be2d1f5a63c8eb868c3d8bce896d796528f5f16de3df83c","head hash")
    v=json.loads(raw);need(v["matched_pairs"]==927 and v["counterfactual_form_changes"]==67 and v["original_traits_changed"]==0,"head scope")
    a,b=head_rows(v);need(rows(current[22])[1:]==a and rows(current[23])[1:]==b and len(a)==24 and len(b)==6,"S23/S24 source")
    index=json.loads(read("TABLES/index.json"));need(len(index)==24,"table index")
    total=0
    for i,x in enumerate(index):
        rr=rows(current[i]);total+=len(rr)-1
        need(x["table"]==f"S{i+1}" and x["columns"]==rr[0] and x["rows"]==len(rr)-1 and x["markdown_sha256"]==sha(current[i].encode()),"table index row")
        need(list(csv.reader(io.StringIO(read(x["csv"]).decode())))==rr,"CSV "+str(i+1))
        label="archived_report_exact" if i<20 else "prior_manuscript_only" if i==20 else "figure_input_exact" if i==21 else "head_aggregate_reconstructed"
        need(x["verification"]==label,"table verification class")
    need(total==196,"all numerical rows")
    inv=json.loads(read("analysis/legacy/SOURCE_INVENTORY.json"));need(len(inv["files"])==128,"code inventory")
    for x in inv["files"]:need(blob(read(x["destination"]))==x["git_blob_sha1"],"legacy code")
    links=0
    for rel in m["direct_link_roots"]:
        for link in re.findall(r"\]\(([^)\s]+)\)",read(rel).decode()):
            if re.match(r"^(https?:|mailto:|#)",link,re.I):continue
            p=(root/Path(rel).parent/unquote(link.split("#")[0])).resolve()
            need(p.is_relative_to(root.resolve()) and p.is_file(),"active link "+link);links+=1
    if node:
        for rel in ("scripts/render_focused_review_figures.mjs","scripts/render_joint_repertoire_figure5_20261207.mjs"):
            subprocess.run(["node",rel,"--check"],cwd=root,check=True)
    return {"source_commit":PIN,"manifest_files_verified":len(m["files"]),"numerical_tables":24,"numerical_rows":total,"direct_source_table_checks":23,"S21_prior_text_only":True,"new_source_rows":30,"legacy_code_files_verified":128,"active_links_verified":links,"figures_byte_replayed":5 if node else 0,"protected_inputs_opened":False,"biological_reestimation_verified":False,"rights_cleared":False,"reviewer_access_verified":False,"ready_to_submit":False}
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,default=Path(__file__).resolve().parent);p.add_argument("--skip-node",action="store_true");p.add_argument("--output",type=Path)
    a=p.parse_args();v=verify(a.root.resolve(),not a.skip_node)
    if a.output:a.output.write_text(json.dumps(v,indent=2)+"\n")
    print("B_REVIEW_KIT_VERIFY "+json.dumps(v,sort_keys=True))
