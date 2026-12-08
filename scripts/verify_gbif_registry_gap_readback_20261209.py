#!/usr/bin/env python3
"""Independently authenticate the existing registry result; no new source queries."""
import argparse, collections, csv, hashlib, io, json, zipfile
from pathlib import Path
from datetime import datetime
from verify_gbif_campaign_readback_20261208 import sha
from audit_gbif_registry_citation_gaps_20261208 import load_targets, normalize_doi, API, FIELDS

REGISTRY_DIGEST="ac5ff9d989e4662aded798d8ce72d081e70646967b2276b2759123121bfc35a7"
EXPECTED_LICENSES={"http://creativecommons.org/licenses/by-nc/4.0/legalcode":166,
                   "http://creativecommons.org/licenses/by/4.0/legalcode":718,
                   "http://creativecommons.org/publicdomain/zero/1.0/legalcode":122}

def unpack(path,digest,names):
    raw=path.read_bytes()
    assert sha(raw)==digest
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        found=[n for n in z.namelist() if not n.endswith("/")]
        assert len(found)==len(set(found)) and set(found)==set(names)
        return {n:z.read(n) for n in found}

def csv_rows(raw,fields=None):
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8"),newline=""))
    if fields is not None:
        assert tuple(reader.fieldnames)==fields
    return list(reader)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--readback",type=Path,required=True)
    p.add_argument("--registry",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    targets=load_targets(a.readback)
    with zipfile.ZipFile(a.readback) as z:
        inventory=csv_rows(z.read("dataset_citation_candidate_inventory.csv"))
    inv={r["dataset_key"]:r for r in inventory}
    files=unpack(a.registry,REGISTRY_DIGEST,
                 ("registry_gap_receipt.json","current_registry_citation_candidates.csv"))
    receipt=json.loads(files["registry_gap_receipt.json"])
    rows=csv_rows(files["current_registry_citation_candidates.csv"],FIELDS)
    assert len(rows)==len({r["dataset_key"] for r in rows})==1007
    assert sorted((r["dataset_key"],r["historical_doi"],r["historical_citation_status"],
                   int(r["historical_missing_rows"])) for r in rows)==targets
    assert all(r["registry_url"]==API+r["dataset_key"] and r["retrieval_status"]=="retrieved" for r in rows)
    assert all(datetime.fromisoformat(r["retrieved_utc"]).utcoffset() is not None for r in rows)
    for r in rows:
        identity=("exact_uuid_and_doi" if normalize_doi(r["current_doi"])==normalize_doi(r["historical_doi"])
                  else "current_doi_missing" if not r["current_doi"] else "current_doi_disagreement")
        assert identity==r["identity_status"]
    exact=[r for r in rows if r["identity_status"]=="exact_uuid_and_doi"]
    assert len(exact)==1006
    missing=[r for r in rows if r["historical_citation_status"]=="no_observed_citation"]
    matched=[r for r in missing if r["identity_status"]=="exact_uuid_and_doi" and r["current_citation"]]
    assert len(missing)==1004 and len(matched)==1003
    assert sum(int(r["historical_missing_rows"]) for r in matched)==5126
    assert dict(collections.Counter(r["current_license"] for r in exact))==EXPECTED_LICENSES
    assert sum(bool(r["current_deleted"]) for r in exact)==2
    assert sum(bool(r["current_duplicate_of_dataset_key"]) for r in exact)==2
    for k in ("historical_citations_modified","original_historical_citation_identity_certified",
              "historical_record_licenses_certified","article_b_record_level_attribution_certified",
              "rights_cleared","submitted"):
        assert receipt[k] is False
    assert receipt["new_biological_fits"]==0
    by_key={r["dataset_key"]:r for r in rows}
    assert set(by_key)=={x[0] for x in targets}
    final=[]; exceptions=[]
    for key,r in sorted(inv.items()):
        old_citations=json.loads(r["observed_citations"])
        old_doi=json.loads(r["observed_dois"])[0]
        cur=by_key.get(key)
        status=r["citation_candidate_status"]
        disposition="historical_unique"
        if cur:
            if cur["identity_status"]!="exact_uuid_and_doi":
                disposition="doi_disagreement_hold"
            elif status=="multiple_observed_citations_review":
                disposition=("historical_variants_current_matches_one" if cur["current_citation"] in old_citations
                             else "historical_variants_current_differs")
            elif not cur["current_citation"]:
                disposition="current_citation_missing"
            elif cur["current_deleted"] or cur["current_duplicate_of_dataset_key"]:
                disposition="current_candidate_status_review"
            else:
                disposition="current_candidate_exact_identity"
        out={"dataset_key":key,"historical_doi":old_doi,
             "historical_citations":r["observed_citations"],
             "historical_citation_status":status,
             "historical_missing_rows":r["missing_citation_rows"],
             "campaign_records_not_deduplicated":r["campaign_records_not_deduplicated"],
             "current_doi":cur["current_doi"] if cur else "",
             "current_citation":cur["current_citation"] if cur else "",
             "current_license":cur["current_license"] if cur else "",
             "current_deleted":cur["current_deleted"] if cur else "",
             "current_duplicate_of_dataset_key":cur["current_duplicate_of_dataset_key"] if cur else "",
             "registry_retrieved_utc":cur["retrieved_utc"] if cur else "",
             "disposition":disposition}
        final.append(out)
        if disposition not in ("historical_unique","current_candidate_exact_identity"):
            exceptions.append({"dataset_key":key,"historical_doi":old_doi,
                               "current_doi":out["current_doi"],
                               "disposition":disposition,"current_deleted":out["current_deleted"],
                               "current_duplicate_of_dataset_key":out["current_duplicate_of_dataset_key"]})
    assert len(final)==2963
    assert sum(int(r["campaign_records_not_deduplicated"]) for r in final)==120388699
    counts=dict(collections.Counter(r["disposition"] for r in final))
    result={"registry_artifact":16169902065,"registry_zip_sha256":REGISTRY_DIGEST,
            "member_sha256":{k:sha(v) for k,v in files.items()},
            "input_target_count":1007,"unique_dataset_count":2963,
            "missing_current_citation_candidates":1003,"missing_rows_with_current_candidates":5126,
            "dispositions":counts,"exception_count":len(exceptions),
            "historical_citations_modified":False,"historical_record_licenses_certified":False,
            "rights_cleared":False,"article_b_record_level_attribution_certified":False,
            "new_biological_fits":0,"submitted":False,"new_registry_requests":0}
    a.output.mkdir(parents=True,exist_ok=True)
    with (a.output/"campaign_dataset_citation_inventory.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(final[0])); w.writeheader(); w.writerows(final)
    (a.output/"readback_receipt.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    (a.output/"exceptions.json").write_text(json.dumps(exceptions,indent=2)+"\n",encoding="utf-8")
    print("GBIF_REGISTRY_READBACK "+json.dumps(result,sort_keys=True))
    print("GBIF_PUBLIC_METADATA_EXCEPTIONS "+json.dumps(exceptions,sort_keys=True))
if __name__=="__main__":
    main()
