#!/usr/bin/env python3
"""Authenticate the insertion-only integration and reproduce new SI tables.
No historical numerical claim, frozen source data, figure, or submission flag changes.
"""
import hashlib, json, re, subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
BASE="1e9fbe3435dbc8fb6353ed4ad5dce69bfc2d8541"
PLAN="provenance/B_HEAD_CODING_EDITORIAL_INTEGRATION_20261209.json"
SOURCE="evidence/B_HEAD_ISLAND_SENSITIVITY_AGGREGATE_20261209.json"
DIGEST="95b116c3bd50d1902be2d1f5a63c8eb868c3d8bce896d796528f5f16de3df83c"
REGIONS=(("tropical","Tropical"),("northern_midlatitude","Northern midlatitude"),("southern_extratropical","Southern extratropical"))
SCENARIOS=("frozen","head_fixed_bins","head_reestimated_bins")
CLUSTERS=(("block","Block"),("source","Source"))

def pin(path):
    return subprocess.check_output(["git","show",BASE+":"+path],cwd=ROOT).decode("utf-8")

def read(path):
    return (ROOT/path).read_bytes().decode("utf-8")

def edit(t,e):
    a=e["anchor"]
    assert t.count(a)==1 and e["where"] in ("before","after")
    return t.replace(a,e["text"]+a if e["where"]=="before" else a+e["text"],1)

def tables(t):
    return [x[0].rstrip() for x in re.finditer(r"(?:^\|[^\n]*\|\r?\n)+",t,re.M)]

def table(header,rows):
    return "\n".join("| "+" | ".join(row)+" |" for row in [header,["---"]*len(header),*rows])

def fmt(t):
    assert len(t)==3 and t[1]<=t[0]<=t[2]
    return f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"

def verify():
    plan=json.loads(read(PLAN)); assert plan["base_commit"]==BASE and plan["source_aggregate"]==SOURCE
    assert not any(plan[k] for k in ("author_approved","rights_cleared","submitted"))
    raw=(ROOT/SOURCE).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==DIGEST==plan["source_aggregate_sha256"]
    assert raw.decode()==pin(SOURCE)
    v=json.loads(raw)
    assert v["matched_pairs"]==927 and v["eligible_islands"]==928 and v["species"]==2234
    assert v["counterfactual_form_changes"]==67 and v["fixed_profile_set"]==100
    assert v["original_traits_changed"]==v["new_adjudicated_labels"]==0
    assert not v["rights_cleared"] and not v["strict_1e_10_full_replay_passed"]
    assert v["baseline_replay"]["raw"]["sets"]==v["baseline_replay"]["mc_adjusted"]["sets"]==72
    assert v["baseline_replay"]["raw"]["max_abs_error"]==0
    assert 1e-10<v["baseline_replay"]["mc_adjusted"]["max_abs_error"]<=1e-6
    old_main=pin(plan["main"]);old_si=pin(plan["si"])
    m=old_main
    for e in plan["main_edits"]: m=edit(m,e)
    assert read(plan["main"])==m, "main must equal frozen text plus declared insertions"
    rows23=[];rows24=[]
    for region,label in REGIONS:
        p=next(x for x in v["panels"] if x["region"]==region);assert p["estimable"]
        for rarity in ("species","genera"):
            for radius in (0,1):
                d=next(x for x in p["definitions"] if x["rarity"]==rarity and x["radius"]==radius)
                for c,lab in CLUSTERS:
                    rows23.append([label,"Species" if rarity=="species" else "Genus",str(radius),lab]+[fmt(d["adjusted_gap"][s][c]) for s in SCENARIOS])
                    if rarity=="genera" and radius==1:
                        rows24.append([label,lab]+[fmt(d["paired_adjusted_change"][s][c]) for s in SCENARIOS[1:]])
    t23=table(["Region","Rarity","Radius","Cluster","Frozen","Head, fixed bins","Head, re-estimated bins"],rows23)
    t24=table(["Region","Cluster","Fixed bins − frozen","Re-estimated bins − frozen"],rows24)
    note=plan["si_prefix"]+t23+plan["si_between"]+t24+plan["si_end"]
    expected=edit(edit(old_si,plan["si_guide_edit"]),{"anchor":plan["si_note_anchor"],"where":"before","text":note})
    current=read(plan["si"])
    assert current==expected,"SI must equal frozen text plus verified S15 additions"
    old_tables=tables(old_si);new_tables=tables(current)
    assert len(old_tables)==23 and len(new_tables)==25
    assert new_tables[:22]==old_tables[:22] and new_tables[-1]==old_tables[-1]
    assert new_tables[22:24]==[t23,t24] and [len(rows23),len(rows24)]==[24,6]
    assert current.count("## Note S15.")==1
    for rel in ("manuscript/FIGURE_CAPTIONS_JOINT_REPERTOIRE_20261207.md","figures/joint_repertoire_review/figure_5.csv",*[f"figures/focused_review/figure_{i}.svg" for i in range(1,5)],"figures/joint_repertoire_review/figure_5.svg"):
        assert read(rel)==pin(rel),rel
    receipt={"base_commit":BASE,"source_aggregate_sha256":DIGEST,"original_22_numerical_tables_exact":True,"original_figure_index_exact":True,"new_tables":["S23","S24"],"new_table_rows":[24,6],"SI_word_tables_expected":25,"existing_main_text_exact_after_removing_insertions":True,"figures_and_captions_exact":True,"new_biological_refit":False,"author_approved":False,"rights_cleared":False,"submitted":False}
    return old_main,old_si,receipt

if __name__=="__main__":
    print("HEAD_CODING_EDITORIAL_CHECK "+json.dumps(verify()[2],sort_keys=True))
