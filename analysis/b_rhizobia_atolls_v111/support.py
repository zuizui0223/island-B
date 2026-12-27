"""Marginal support only, with exact v110 overlap removed; not an association test."""
import hashlib,json,re,sys,unicodedata
from pathlib import Path
import pandas as pd
import pyreadr
p=Path("results111");d=pd.read_csv(p/"atoll_diversity_plants.csv");r=pd.read_csv(p/"atoll_diversity_plants_refs.csv");bio=pd.read_csv(p/"atoll_biogeography.csv")
expected={"atoll_diversity_plants.csv":"9d6b80322d52f447ce94fc5f03e2ff1fad1007386f4bce30c7d4d2b2e82ede6e","atoll_diversity_plants_refs.csv":"0d6697ebe458e39ebd26d30ab27b5665c5f6fb69ff2e02a925174155b6e7b9cb","atoll_biogeography.csv":"3db3a6349975b1abd90f4dab3edc8402cc8fb92e73a61b6909984b517ad5606d"}
for f,h in expected.items():assert hashlib.sha256((p/f).read_bytes()).hexdigest()==h
assert set(d.presence)<=set("NIU"),set(d.presence)
assert bio.atoll.is_unique and set(d.atoll)<=set(bio.atoll)
def norm(x):return re.sub(r"[^a-z0-9]","",unicodedata.normalize("NFKD",str(x).casefold()))
old=pd.read_csv("v110_islets.csv")
assert hashlib.sha256(Path("v110_islets.csv").read_bytes()).hexdigest()=="990fd3a51577dd65138dfe5b10709a407c9304c10049ea9b3f036d8179205cb6"
old_names={norm(x) for x in old.atoll}
d["v110_exact_name_match"]=d.atoll.map(norm).isin(old_names)
# Use exact-name exclusions only. This is a generous bound; GIFT/GBIF overlap,
# aliases, geography, and coverage restrictions may only shrink eligible support.
sys.path.insert(0,str(Path("analysis/b_partner_neighbourhood_v107").resolve()))
from collect_verified import taxon_registry,host_genus
w=pyreadr.read_r("w/data/wcvp_names.rda");_,M,a,accepted=taxon_registry(w[next(iter(w))])
fp=Path("analysis/b_partner_neighbourhood_v107/frozen_hosts.csv")
assert hashlib.sha256(fp.read_bytes()).hexdigest()==json.loads(fp.with_name("frozen_manifest.json").read_text())["hosts_sha256"]
H=pd.read_csv(fp);nod=set(H[H.nod_strains.ge(2)].genus)
t=d[["species"]].drop_duplicates().copy();t["genus"]=t.species.map(lambda s:host_genus(s,M,a,accepted));t["nod_supported"]=t.genus.isin(nod);t.to_csv(p/"TAXON_MAP.csv",index=False)
d=d.merge(t,on="species",validate="many_to_one")
rows=[]
panels={"all_origins_all_atolls":d,"native_all_atolls":d[d.presence.eq("N")],"native_exclude_exact_v110":d[d.presence.eq("N") & ~d.v110_exact_name_match]}
summary={}
for panel,q in panels.items():
    g=q[q.nod_supported].groupby("genus").atoll.nunique().sort_values(ascending=False)
    for tax,n in g.items():rows.append({"panel":panel,"genus":tax,"atolls":int(n),"eligible":bool(n>=8)})
    count=int(g.ge(8).sum())
    summary[panel]={"atolls":int(q.atoll.nunique()),"nod_supported_genera":len(g),"eligible_genera":count,"max_possible_pairs":count*(count-1)//2}
pd.DataFrame(rows).to_csv(p/"GENUS_SUPPORT.csv",index=False)
d[["atoll","v110_exact_name_match"]].drop_duplicates().to_csv(p/"ATOLL_NAMES.csv",index=False)
u=summary["native_exclude_exact_v110"];stop=u["atolls"]<80 or u["eligible_genera"]<10 or u["max_possible_pairs"]<30
result={"records":len(d),"species":d.species.nunique(),"atolls":d.atoll.nunique(),"status_counts":d.presence.value_counts().to_dict(),"matched_fabaceae_species":int(t.genus.notna().sum()),"source_references":int(r.reference.nunique()),"exact_v110_overlapping_atoll_names":sorted(d.loc[d.v110_exact_name_match,"atoll"].unique()),"panels":summary,"status":"support_stop" if stop else "pending_full_GBIF_GIFT_geographic_and_provenance_overlap_audit","association_tested":False}
(p/"SUPPORT.json").write_text(json.dumps(result,indent=2))
print("V111_SUPPORT",json.dumps(result))
print(pd.DataFrame(rows).to_string(index=False))
