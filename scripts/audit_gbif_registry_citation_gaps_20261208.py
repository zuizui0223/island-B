#!/usr/bin/env python3
"""Bounded public registry enrichment; keep current metadata distinct from historical citation rows."""
import argparse
import collections
import csv
import hashlib
import io
import json
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from uuid import UUID
import zipfile

API="https://api.gbif.org/v1/dataset/"
ARTIFACT=16167110793
DIGEST="21f4b6491508fc019cfa3cbe4989b88f51f76dfad3c61dd924caecc3d40c799d"
OLD_DIGEST="77d7e4eed4af2097023529e7e22d69d57b299a1ecaa26b78f879fc319ae46b8f"
COUNTS={"unique_observed_citation_candidate":1956,"no_observed_citation":1004,
        "multiple_observed_citations_review":3}
FIELDS=("dataset_key","historical_doi","historical_citation_status","historical_missing_rows",
        "retrieved_utc","registry_url","retrieval_status","identity_status","current_doi",
        "current_title","current_citation","current_citation_identifier","current_license",
        "current_modified","current_deleted","current_duplicate_of_dataset_key",
        "current_publishing_organization_key","reason")
class LookupError(Exception):
    pass

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def load_targets(path):
    raw=path.read_bytes()
    assert sha(raw)==DIGEST, "readback artifact digest mismatch"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        names=[n for n in z.namelist() if not n.endswith("/")]
        assert len(names)==len(set(names))
        assert set(names)=={"dataset_citation_candidate_inventory.csv","readback_receipt.json"}
        receipt=json.loads(z.read("readback_receipt.json"))
        reader=csv.DictReader(io.StringIO(z.read("dataset_citation_candidate_inventory.csv").decode("utf-8"),newline=""))
        rows=list(reader)
    assert receipt["zip_sha256"]==OLD_DIGEST and receipt["zip_crc_pass"] is True
    assert receipt["verified_dataset_keys"]==2963 and receipt["dataset_status_counts"]==COUNTS
    assert receipt["original_download_citations_modified"] is False
    assert receipt["rights_cleared"] is False
    assert len(rows)==len({r["dataset_key"] for r in rows})==2963
    assert collections.Counter(r["citation_candidate_status"] for r in rows)==COUNTS
    assert all(str(UUID(r["dataset_key"]))==r["dataset_key"] for r in rows)
    assert sum(int(r["missing_citation_rows"]) for r in rows)==5129
    targets=[]
    for r in rows:
        dois=json.loads(r["observed_dois"])
        assert len(dois)==1 and normalize_doi(dois[0]), "ambiguous historical DOI"
        if r["citation_candidate_status"]!="unique_observed_citation_candidate":
            targets.append((r["dataset_key"],dois[0],r["citation_candidate_status"],int(r["missing_citation_rows"])))
    assert len(targets)==1007
    return sorted(targets)

def normalize_doi(value):
    if not isinstance(value,str):
        return ""
    value=value.strip().lower()
    for prefix in ("https://doi.org/","http://doi.org/","https://dx.doi.org/","http://dx.doi.org/","doi:"):
        if value.startswith(prefix):
            value=value[len(prefix):].strip()
            break
    return value if value.startswith("10.") and "/" in value else ""

def s(value):
    return value.strip() if isinstance(value,str) else ""

def get(url):
    assert url.startswith(API) and str(UUID(url.removeprefix(API)))==url.removeprefix(API)
    for attempt in range(4):
        time.sleep(0.35)
        try:
            req=urllib.request.Request(url,headers={"Accept":"application/json",
                 "User-Agent":"island-B-public-citation-gap-audit/1.0"})
            with urllib.request.urlopen(req,timeout=35) as f:
                if f.geturl()!=url:
                    raise LookupError("unexpected_redirect")
                return json.load(f)
        except urllib.error.HTTPError as exc:
            if exc.code not in (429,500,502,503,504) or attempt==3:
                raise LookupError("http_"+str(exc.code)) from None
            retry=exc.headers.get("Retry-After","")
            time.sleep(min(60,int(retry)) if retry.isdigit() else 2**(attempt+1))
        except (urllib.error.URLError,TimeoutError,OSError,ValueError):
            if attempt==3:
                raise LookupError("network_or_json_failure") from None
            time.sleep(2**(attempt+1))

def resolve(target, fetch=get):
    key,doi,status,missing=target
    row=dict.fromkeys(FIELDS,"")
    row.update(dataset_key=key,historical_doi=doi,historical_citation_status=status,
               historical_missing_rows=missing,registry_url=API+key,
               retrieved_utc=datetime.now(timezone.utc).isoformat(),
               retrieval_status="failed",identity_status="not_verified")
    try:
        meta=fetch(row["registry_url"])
    except LookupError as exc:
        row["reason"]=str(exc)
        return row
    if not isinstance(meta,dict) or meta.get("key")!=key:
        row["reason"]="registry_key_mismatch"
        return row
    current_doi=s(meta.get("doi"))
    identity=("exact_uuid_and_doi" if normalize_doi(current_doi)==normalize_doi(doi)
              else "current_doi_missing" if not current_doi else "current_doi_disagreement")
    citation=meta.get("citation")
    text=s(citation.get("text")) if isinstance(citation,dict) else s(citation)
    identifier=s(citation.get("identifier")) if isinstance(citation,dict) else ""
    # Only allowlisted public dataset metadata. No contacts, endpoints, descriptions,
    # request emails, occurrence data, or inferred historical record licences.
    row.update(retrieval_status="retrieved",identity_status=identity,
        current_doi=current_doi,current_title=s(meta.get("title")),
        current_citation=text,current_citation_identifier=identifier,
        current_license=s(meta.get("license")),current_modified=s(meta.get("modified")),
        current_deleted=s(meta.get("deleted")),
        current_duplicate_of_dataset_key=s(meta.get("duplicateOfDatasetKey")),
        current_publishing_organization_key=s(meta.get("publishingOrganizationKey")))
    return row

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--zip",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    targets=load_targets(a.zip)
    a.output.mkdir(parents=True,exist_ok=True)
    rows=[]
    # Stream completed requests to CSV: even interrupted jobs preserve a partial receipt.
    with (a.output/"current_registry_citation_candidates.csv").open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=FIELDS)
        writer.writeheader()
        for i,target in enumerate(targets,1):
            row=resolve(target)
            rows.append(row)
            writer.writerow(row)
            f.flush()
            if i%100==0:
                print(f"Registry metadata checked: {i}/{len(targets)}",flush=True)
    exact=[r for r in rows if r["identity_status"]=="exact_uuid_and_doi"]
    missing=[r for r in rows if r["historical_citation_status"]=="no_observed_citation"]
    matched=[r for r in missing if r["identity_status"]=="exact_uuid_and_doi" and r["current_citation"]]
    result={
        "input_artifact":ARTIFACT,"input_zip_sha256":DIGEST,
        "target_dataset_keys":len(targets),"historical_missing_citation_keys":1004,"historical_variant_keys":3,
        "registry_retrieval_counts":dict(collections.Counter(r["retrieval_status"] for r in rows)),
        "identity_counts":dict(collections.Counter(r["identity_status"] for r in rows)),
        "retrieval_failures":dict(collections.Counter(r["reason"] for r in rows if r["retrieval_status"]!="retrieved")),
        "exact_identity_current_citation_candidates_for_missing_keys":len(matched),
        "missing_keys_without_exact_identity_current_citation":len(missing)-len(matched),
        "historical_missing_rows_covered_by_current_candidates_not_backfilled":sum(r["historical_missing_rows"] for r in matched),
        "exact_identity_current_license_counts":dict(collections.Counter(r["current_license"] or "(missing)" for r in exact)),
        "exact_identity_deleted_keys":sum(bool(r["current_deleted"]) for r in exact),
        "exact_identity_duplicate_keys":sum(bool(r["current_duplicate_of_dataset_key"]) for r in exact),
        "unrequested_previously_resolved_keys":1956,
        "all_targets_attempted":len(rows)==len(targets),"historical_citations_modified":False,
        "original_historical_citation_identity_certified":False,
        "historical_record_licenses_certified":False,"article_b_record_level_attribution_certified":False,
        "rights_cleared":False,"new_biological_fits":0,"submitted":False}
    (a.output/"registry_gap_receipt.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print("GBIF_REGISTRY_GAPS "+json.dumps(result,sort_keys=True),flush=True)
    # A finished census can contain genuine 404 or incomplete metadata, retained
    # rather than calling all citations recovered. Fail on incomplete execution only.
    assert result["all_targets_attempted"]
if __name__=="__main__":
    main()
