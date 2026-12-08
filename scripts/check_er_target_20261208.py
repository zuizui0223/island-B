#!/usr/bin/env python3
"""Check the active ER target, preserve numerical claims, no biological refit."""
import json
import subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
target=json.loads((ROOT/"submission/TARGET.json").read_text())
assert target["journal"]=="Ecological Research" and target["article_type"]=="Research Article"
assert target["submission_deadline_month"]=="2027-07" and target["submission_deadline_day"] is None
assert not any(target[k] for k in ("participant_eligibility_confirmed","invitation_confirmed","author_approval","rights_cleared","submitted"))
s=(ROOT/target["main"]).read_text()
a=s.split("## Abstract\n\n",1)[1].split("\n\n**Keywords:** ",1)
assert len(a)==2
kw=a[1].split("\n",1)[0].split("; ")
assert len(a[0].split())<=target["max_abstract_words"] and len(kw)<=target["max_keywords"]
assert "**Article type:** Research Article" in s and "**Affiliations:**" in s
assert "## Data availability statement" in s and "## Conflict of interest statement" in s
def body(t):
    start=t.index("## Introduction")
    end=t.index("## References (author-review format)")
    if "## Acknowledgments and funding" in t[start:end]:
        end=t.index("## Acknowledgments and funding",start)
    return t[start:end]
# The exact legacy source pin is checked in the CI checkout with fetch-depth: 0.
old=subprocess.check_output(["git","show",target["previous_candidate_commit"]+":"+target["main"]],cwd=ROOT).decode()
# Preserve the original scientific Methods and Results and every section outside
# the explicit editorial revision. No change to the previous scientific pin.
revision=target["editorial_revision"]
assert revision["base_commit"]=="0ebb02807c1f5585b9ecd89888ddd29433cd30b4" and not revision["author_approved"]
previous=subprocess.check_output(["git","show",revision["base_commit"]+":"+target["main"]],cwd=ROOT).decode()
assert body(previous)==body(old)
allowed=[["## Abstract\n\n","\n\n**Keywords:** "],["## Introduction\n\n","\n\n## Materials and methods"],["### Repertoire geometry matters beyond nominal diversity\n\n","\n\n### Joint occurrence is an additional dimension of repertoire representation"],["### Joint occurrence is an additional dimension of repertoire representation\n\n","\n\n### Taxonomic identity and the documented-native frame"],["## Conclusion\n\n","\n\n## Figure legends"]]
def mask(t):
    for start,end in allowed:
        assert t.count(start)==1
        i=t.index(start)+len(start)
        j=t.index(end,i)
        t=t[:i]+"<EDITORIAL_SECTION>"+t[j:]
    return t
assert mask(s)==mask(previous)
def methods_results(t):
    return t[t.index("## Materials and methods"):t.index("## Discussion")]
assert methods_results(s)==methods_results(previous)
assert len(body(s).split())<=target["approximate_main_text_word_limit_excluding_references"]
for rel in (target["supporting_information"],target["captions"],"figures/joint_repertoire_review/figure_5.csv"):
    original=subprocess.check_output(["git","show",target["previous_candidate_commit"]+":"+rel],cwd=ROOT)
    assert (ROOT/rel).read_bytes()==original
print(json.dumps({"target":target["journal"],"abstract_words":len(a[0].split()),"keywords":len(kw),"main_body_words_approx":len(body(s).split()),"methods_results_exact":True,"only_declared_prose_sections_changed":True,"SI_and_fig5_input_exact":True,"submitted":False}))
