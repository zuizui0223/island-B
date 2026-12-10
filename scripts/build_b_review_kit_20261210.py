#!/usr/bin/env python3
"""Package only pinned, already committed Article B code and aggregate evidence."""
import argparse,ast,csv,io,json,posixpath,re,subprocess,zipfile
from pathlib import Path,PurePosixPath
from urllib.parse import unquote
from verify_b_review_kit_20261210 import PIN,PRIOR,SI,OLD,AGG,sha,blob,tables,rows,verify
ROOT=Path(__file__).resolve().parents[1]
SPEC="provenance/B_REVIEW_KIT_SPEC_20261210.json"
ACCESS="docs/ER_REVIEW_ACCESS_DECISION_20261210.md"
def git(*a):return subprocess.check_output(["git",*a],cwd=ROOT)
def source(rel,ref=PIN):return git("show",ref+":"+rel)
def build(out):
    out.mkdir(parents=True,exist_ok=False)
    spec=json.loads((ROOT/SPEC).read_bytes());assert spec["source_commit"]==PIN
    assert not any(spec[k] for k in ("rights_cleared","reviewer_access_verified","biological_reestimation_verified","submitted"))
    tree={}
    for x in git("ls-tree","-r","-z",PIN).split(b"\0"):
        if not x:continue
        meta,rel=x.decode().split("\t",1);mode,kind,h=meta.split()
        if kind=="blob":tree[rel]=(mode,h)
    oldinv="provenance/B_REVIEW_REPRODUCIBILITY_INVENTORY_20261208.json"
    selected={x["path"] for x in json.loads(source(oldinv))["files"]}|set(spec["extra_files"])|{oldinv}
    selected|={x for x in tree if x.startswith("analysis/")}
    for rel in spec["direct_link_roots"]:
        for link in re.findall(r"\]\(([^)\s]+)\)",source(rel).decode()):
            if re.match(r"^(https?:|mailto:|#)",link,re.I):continue
            selected.add(posixpath.normpath(posixpath.join(posixpath.dirname(rel),unquote(link.split("#")[0]))))
    mf={}
    def put(rel,b,**info):
        p=out/rel;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
        mf[rel]={"bytes":len(b),"sha256":sha(b),**info}
    def js(rel,v):put(rel,(json.dumps(v,indent=2,ensure_ascii=False)+"\n").encode(),kind="derived_review_metadata")
    for rel in sorted(selected):
        p=PurePosixPath(rel)
        assert not p.is_absolute() and ".." not in p.parts and (rel=="README.md" or rel.startswith(("analysis/","docs/","evidence/","figures/","manuscript/","provenance/","scripts/","submission/"))),rel
        assert rel in tree and tree[rel][0] in ("100644","100755"),rel
        assert p.suffix.lower() in (".md",".json",".csv",".svg",".mjs",".py",".txt",".r",".sh",".yml",".yaml"),rel
        b=source(rel);assert blob(b)==tree[rel][1]
        put(rel,b,kind="pinned_existing_git_file",git_blob_sha1=tree[rel][1])
    for p,q in (("scripts/verify_b_review_kit_20261210.py","verify_kit.py"),(SPEC,SPEC),(ACCESS,ACCESS)):
        put(q,(ROOT/p).read_bytes(),kind="kit_specific_tool_or_author_decision")
    t=tables(source(SI).decode());previous=tables(source(SI,PRIOR).decode())
    assert len(t)==25 and len(previous)==23 and t[20]==previous[20] and t[-1]==previous[-1]
    js("CHECKS/prior_S21_and_index.json",{"commit":PRIOR,"S21":previous[20],"figure_index":previous[-1],"scope":"Prior manuscript text identity, not independent full panel derivation."})
    mp=json.loads(source("provenance/FOCUSED_SI_TABLE_MAP_20261205.json"));idx=[]
    for i,table in enumerate(t[:24]):
        n=i+1;rr=rows(table);s=io.StringIO(newline="");csv.writer(s,lineterminator="\n").writerows(rr)
        rel=f"TABLES/S{n:02d}.csv";put(rel,s.getvalue().encode(),kind="derived_from_SI")
        if n<=20:src="evidence/"+mp["tables"][i]["source"]+".md";kind="archived_report_exact"
        elif n==21:src="CHECKS/prior_S21_and_index.json";kind="prior_manuscript_only"
        elif n==22:src="figures/joint_repertoire_review/figure_5.csv";kind="figure_input_exact"
        else:src=AGG;kind="head_aggregate_reconstructed"
        idx.append({"table":f"S{n}","csv":rel,"rows":len(rr)-1,"columns":rr[0],"markdown_sha256":sha(table.encode()),"source":src,"verification":kind})
    js("TABLES/index.json",idx)
    vals={}
    for n in ast.parse(source("analysis/replay_b.py").decode()).body:
        if isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name) and n.targets[0].id in ("FIXED","TASKS","PREDICTIONS"):
            vals[n.targets[0].id]=ast.literal_eval(n.value)
    assert len(vals["FIXED"])==5 and len(vals["TASKS"])==10 and len(vals["PREDICTIONS"])==3
    js("CHECKS/authorized_input_contract.json",{"fixed_members_sha256":vals["FIXED"],"tasks":{k:{"script":v[0],"required_named_inputs":v[1]} for k,v in vals["TASKS"].items()},"prediction_tasks":{k:{"script":v,"required_named_inputs":["analysis","ledger"],"ancillary_root":"exact source geography/config and prior aggregates required by pinned scripts"} for k,v in vals["PREDICTIONS"].items()},"head_sensitivity":"original private ZIP, private colour/form queue, prior geometry aggregate; separate diagnostic and validator","not_complete_data_inventory":True,"protected_data_included":False,"rights_cleared":False,"source_custody":"island"})
    put("START_HERE.md",("""# Article B standalone author-review reproducibility kit

Pinned source: """+PIN+""". Not a release, deposit, or grant of access.
The corrected formatted manuscript remains the independently verified GitHub
artifact 16357162416; see docs/ER_HEAD_CODING_REVIEW_READBACK_20261210.md.

Run python verify_kit.py (Python 3.11+ and Node). No Git or protected inputs
required. With --skip-node only bytes and tables are checked. TABLES contains
24 numerical SI tables as exact text-preserving CSVs, not raw source data.
S21 is verified against the prior manuscript only; full prediction panels
remain in source custody. Table/figure reproduction is not biological refitting.

With the numerical environment installed, analysis/run_core_checks.py and
analysis/run_replay_checks.py run synthetic checks. Legacy recipes remain inert
text. Empirical execution requires authorized external inputs and the named
input contract. No automatic acquisition, source archive, private queue,
protected biological rows or full prediction table is bundled. Existing
public Git files do not establish redistribution permission.
Read docs/ER_REVIEW_ACCESS_DECISION_20261210.md before sharing.
""").encode(),kind="kit_readme")
    m={"schema_version":1,"source_commit":PIN,"scope":spec["scope"],"direct_link_roots":spec["direct_link_roots"],"files":mf,"blocked":spec["blocked"],"rights_cleared":False,"reviewer_access_verified":False,"biological_reestimation_verified":False,"submitted":False}
    (out/"KIT_MANIFEST.json").write_text(json.dumps(m,indent=2,ensure_ascii=False)+"\n")
    return verify(out)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--zip",type=Path,required=True);a=p.parse_args()
    result=build(a.out)
    with zipfile.ZipFile(a.zip,"x",zipfile.ZIP_DEFLATED) as z:
        for f in sorted(a.out.rglob("*")):
            if f.is_file():z.write(f,f.relative_to(a.out).as_posix())
    with zipfile.ZipFile(a.zip) as z:assert z.testzip() is None
    print("B_REVIEW_KIT_BUILT "+json.dumps({**result,"zip_sha256":sha(a.zip.read_bytes()),"zip_bytes":a.zip.stat().st_size},sort_keys=True))
