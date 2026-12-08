#!/usr/bin/env python3
"""Verify pinned campaign ZIP and reconcile public citation metadata without refetch."""
import argparse
import collections
import csv
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
from uuid import UUID
import zipfile

from audit_gbif_campaign_metadata_20261208 import FIELDS, load_dois, KEY_RE

ARTIFACT=16166483077
DIGEST="77d7e4eed4af2097023529e7e22d69d57b299a1ecaa26b78f879fc319ae46b8f"
ROSTER_DIGEST="691e22200e89a0941b2de0ad00f9bd477bfaa340f855618413c58b08c621ebb8"
EXPECTED={"requested_downloads":103,"retrieved_downloads":103,"failed_downloads":0,
          "download_dataset_pairs":12365,"distinct_dataset_keys":2963,
          "missing_dataset_citation_rows":5129,"missing_dataset_doi_rows":0,
          "download_record_count_mismatches":0,
          "dataset_contribution_records_sum_not_deduplicated":120388699,
          "gbif_reported_download_records_sum_not_deduplicated":120388699}
def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def read_zip(raw):
    assert sha(raw)==DIGEST, "outer artifact digest mismatch"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        names=[n for n in z.namelist() if not n.endswith("/")]
        assert len(names)==len(set(names))
        assert all(not PurePosixPath(n).is_absolute() and ".." not in PurePosixPath(n).parts for n in names)
        assert set(names)=={"audit_receipt.json","download_dataset_citations.csv"}
        return {n:z.read(n) for n in names}

def reconcile(rows):
    # Citation candidates are separate from the original download metadata.
    # Never silently overwrite a missing or variant historical citation.
    groups=collections.defaultdict(list)
    for row in rows:
        groups[row["dataset_key"]].append(row)
    inventory=[]
    recoverable=0
    for key, group in sorted(groups.items()):
        dois=sorted({r["dataset_doi"] for r in group})
        citations=sorted({r["dataset_citation"].strip() for r in group if r["dataset_citation"].strip()})
        titles=sorted({r["dataset_title"].strip() for r in group if r["dataset_title"].strip()})
        missing=sum(not r["dataset_citation"].strip() for r in group)
        if len(dois)!=1:
            status="doi_variant_review"
        elif len(citations)==1:
            status="unique_observed_citation_candidate"
            recoverable+=missing
        elif len(citations)>1:
            status="multiple_observed_citations_review"
        else:
            status="no_observed_citation"
        inventory.append({
            "dataset_key":key,"observed_dois":json.dumps(dois,ensure_ascii=False),
            "observed_titles":json.dumps(titles,ensure_ascii=False),
            "observed_citation_variants":len(citations),
            "observed_citations":json.dumps(citations,ensure_ascii=False),
            "download_count":len(group),"missing_citation_rows":missing,
            "campaign_records_not_deduplicated":sum(int(r["number_records"]) for r in group),
            "citation_candidate_status":status})
    return inventory,recoverable

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--zip",type=Path,required=True)
    p.add_argument("--roster",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    assert sha(a.roster.read_bytes())==ROSTER_DIGEST
    dois=set(load_dois(a.roster))
    files=read_zip(a.zip.read_bytes())
    receipt=json.loads(files["audit_receipt.json"])
    assert receipt["roster_sha256"]==ROSTER_DIGEST
    for k,v in EXPECTED.items():
        assert receipt[k]==v,k
    assert receipt["campaign_metadata_complete"] is True
    for k in ("article_b_record_level_attribution_certified","historical_record_licenses_certified","rights_cleared","submitted"):
        assert receipt[k] is False,k
    reader=csv.DictReader(io.StringIO(files["download_dataset_citations.csv"].decode("utf-8"),newline=""))
    assert tuple(reader.fieldnames)==FIELDS
    rows=list(reader)
    assert len(rows)==EXPECTED["download_dataset_pairs"]
    assert {r["download_doi"] for r in rows}<=dois, "unrequested DOI in CSV"
    assert len({(r["download_doi"],r["dataset_key"]) for r in rows})==len(rows)
    assert len({r["dataset_key"] for r in rows})==EXPECTED["distinct_dataset_keys"]
    assert sum(not r["dataset_citation"] for r in rows)==5129
    assert all(r["dataset_doi"] and KEY_RE.fullmatch(r["download_key"]) and str(UUID(r["dataset_key"]))==r["dataset_key"] for r in rows)
    assert all(r["number_records"].isdigit() for r in rows)
    grouped=collections.defaultdict(list)
    for r in rows:
        grouped[r["download_doi"]].append(r)
    receipts=receipt["download_receipts"]
    assert len(receipts)==103 and {r["download_doi"] for r in receipts}==dois
    assert len({r["download_key"] for r in receipts})==103
    zero_downloads=[x for x in receipts if x["dataset_rows"]==0]
    assert all(x["dataset_record_sum"]==x["gbif_reported_records"]==0 for x in zero_downloads), "nonzero records without dataset rows"
    assert {r["download_doi"] for r in rows}=={x["download_doi"] for x in receipts if x["dataset_rows"]>0}, "CSV DOI set differs from nonempty receipt set"
    for x in receipts:
        g=grouped[x["download_doi"]]
        assert x["status"]=="retrieved" and x["record_count_matches"] is True
        assert {r["download_key"] for r in g}==({x["download_key"]} if g else set())
        assert len(g)==x["dataset_rows"]
        assert sum(int(r["number_records"]) for r in g)==x["dataset_record_sum"]==x["gbif_reported_records"]
        assert sum(not r["dataset_citation"] for r in g)==x["missing_dataset_citation"]
        assert sum(not r["dataset_doi"] for r in g)==x["missing_dataset_doi"]
    total=sum(int(r["number_records"]) for r in rows)
    assert total==120388699
    inventory,recoverable=reconcile(rows)
    status=collections.Counter(r["citation_candidate_status"] for r in inventory)
    missing_status=collections.Counter()
    for r in inventory:
        missing_status[r["citation_candidate_status"]]+=r["missing_citation_rows"]
    assert sum(status.values())==2963
    whitespace_only=sum(bool(r["dataset_citation"]) and not r["dataset_citation"].strip() for r in rows)
    assert sum(missing_status.values())==5129+whitespace_only
    assert recoverable==missing_status["unique_observed_citation_candidate"]
    a.output.mkdir(parents=True,exist_ok=True)
    with (a.output/"dataset_citation_candidate_inventory.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(inventory[0]))
        w.writeheader()
        w.writerows(inventory)
    result={"artifact_id":ARTIFACT,"zip_sha256":DIGEST,"zip_crc_pass":True,
            "roster_sha256":ROSTER_DIGEST,"member_sha256":{k:sha(v) for k,v in files.items()},
            "verified_downloads":103,"zero_record_downloads":len(zero_downloads),
            "verified_download_dataset_pairs":12365,
            "verified_dataset_keys":2963,"verified_campaign_record_sum":total,
            "dataset_status_counts":dict(status),"missing_rows_by_status":dict(missing_status),
            "whitespace_only_citations":whitespace_only,
            "missing_rows_with_unique_cross_download_citation_candidate":recoverable,
            "original_download_citations_modified":False,
            "new_registry_requests":0,"original_historical_citation_identity_certified":False,
            "article_b_record_level_attribution_certified":False,"rights_cleared":False,
            "new_biological_fits":0,"submitted":False}
    (a.output/"readback_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print("GBIF_CAMPAIGN_READBACK "+json.dumps(result,sort_keys=True))

if __name__=="__main__":
    main()
