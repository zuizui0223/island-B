#!/usr/bin/env python3
"""Audit PUBLIC GBIF acquisition metadata; never retrieve occurrence records."""
import argparse
import csv
import hashlib
import json
import re
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from uuid import UUID

API = "https://api.gbif.org/v1/occurrence/download/"
DOI_RE = re.compile(r"10\.15468/dl\.[a-z0-9]+")
KEY_RE = re.compile(r"\d{7}-\d{15}")
PAGE_SIZE = 300
FIELDS = ("download_doi", "download_key", "dataset_key", "dataset_doi",
          "dataset_title", "dataset_citation", "number_records",
          "publishing_country_code")

class AuditError(Exception):
    pass

def require(condition, code):
    if not condition:
        raise AuditError(code)

def nonnegative(value):
    return type(value) is int and value >= 0

def load_dois(path):
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    dois = [r["gbif_download_doi"].strip() for r in rows]
    require(len(dois) == len(set(dois)) == 103, "doi_roster_not_103_unique")
    require(all(DOI_RE.fullmatch(x) for x in dois), "invalid_doi")
    require(all(r["doi_url"] == "https://doi.org/" + d for r,d in zip(rows,dois)),
            "doi_url_mismatch")
    return sorted(dois)

def request_json(url):
    require(url.startswith(API), "unexpected_endpoint")
    for attempt in range(4):
        time.sleep(0.35)
        try:
            req = urllib.request.Request(url, headers={"Accept":"application/json",
                "User-Agent":"island-B-public-citation-metadata-audit/1.0"})
            with urllib.request.urlopen(req, timeout=35) as f:
                require(f.geturl().startswith(API), "unexpected_redirect")
                return json.load(f)
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == 3:
                raise AuditError("http_" + str(exc.code)) from None
            retry = exc.headers.get("Retry-After", "")
            time.sleep(min(60, int(retry)) if retry.isdigit() else 2**(attempt+1))
        except (urllib.error.URLError, TimeoutError, OSError, ValueError):
            if attempt == 3:
                raise AuditError("network_or_json_failure") from None
            time.sleep(2**(attempt+1))

def field(record, key):
    value = record.get(key)
    require(value is None or isinstance(value, str), "unexpected_" + key + "_type")
    return value or ""

def read_download(doi, get=request_json):
    meta = get(API + doi)
    require(isinstance(meta, dict), "download_not_object")
    require(meta.get("doi") == doi, "doi_identity_mismatch")
    key = meta.get("key")
    require(isinstance(key, str) and KEY_RE.fullmatch(key), "invalid_download_key")
    require(meta.get("status") == "SUCCEEDED", "download_not_succeeded")
    total = meta.get("totalRecords")
    require(nonnegative(total), "invalid_total_records")
    expected = meta.get("numberDatasets")
    require(expected is None or nonnegative(expected), "invalid_number_datasets")
    rows, seen, offset, reported_count = [], set(), 0, None
    for _ in range(1000):
        page = get(API + key + "/datasets?limit=" + str(PAGE_SIZE) + "&offset=" + str(offset))
        require(isinstance(page, dict), "dataset_page_not_object")
        require(page.get("offset") == offset, "pagination_offset_mismatch")
        count = page.get("count")
        if count is not None:
            require(nonnegative(count), "invalid_page_count")
            require(reported_count is None or count == reported_count, "page_count_changed")
            reported_count = count
        records = page.get("results")
        require(isinstance(records, list), "invalid_page_results")
        end = page.get("endOfRecords")
        require(type(end) is bool, "missing_pagination_end")
        for item in records:
            require(isinstance(item, dict), "invalid_dataset_row")
            require(item.get("downloadKey") == key, "dataset_download_key_mismatch")
            raw_key = item.get("datasetKey")
            try:
                dataset_key = str(UUID(raw_key))
            except (ValueError, TypeError, AttributeError):
                raise AuditError("invalid_dataset_key") from None
            require(dataset_key not in seen, "duplicate_dataset_in_download")
            seen.add(dataset_key)
            n = item.get("numberRecords")
            require(nonnegative(n), "invalid_dataset_record_count")
            rows.append(dict(zip(FIELDS, (doi, key, dataset_key, field(item,"datasetDOI"),
                field(item,"datasetTitle"), field(item,"datasetCitation"), n,
                field(item,"publishingCountryCode")))))
        offset += len(records)
        if end:
            break
        require(len(records) > 0, "nonadvancing_pagination")
    else:
        raise AuditError("pagination_limit")
    require(reported_count is None or len(rows) == reported_count, "page_count_mismatch")
    require(expected is None or len(rows) == expected, "download_dataset_count_mismatch")
    record_sum = sum(r["number_records"] for r in rows)
    return rows, {"download_doi":doi, "download_key":key, "status":"retrieved",
        "gbif_reported_records":total, "dataset_rows":len(rows),
        "dataset_record_sum":record_sum, "record_count_matches":record_sum == total,
        "missing_dataset_doi":sum(not r["dataset_doi"] for r in rows),
        "missing_dataset_citation":sum(not r["dataset_citation"] for r in rows)}

def run(roster, out, get=request_json):
    dois = load_dois(roster)
    out.mkdir(parents=True, exist_ok=True)
    rows, receipts = [], []
    keys = set()
    for doi in dois:
        try:
            batch, receipt = read_download(doi, get)
            require(receipt["download_key"] not in keys, "duplicate_download_key")
            keys.add(receipt["download_key"])
            rows.extend(batch)
            receipts.append(receipt)
        except AuditError as exc:
            receipts.append({"download_doi":doi, "status":"failed", "reason":str(exc)})
    rows.sort(key=lambda r:(r["download_doi"],r["dataset_key"]))
    # Only an explicit allowlist is written; no response bodies, queries, contact
    # details of download requesters, occurrence identifiers or biological rows.
    with (out/"download_dataset_citations.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    ok = [r for r in receipts if r["status"] == "retrieved"]
    mismatches = sum(not r["record_count_matches"] for r in ok)
    report = {
        "audit_scope":"public acquisition-campaign metadata; not Article B retained-record attribution",
        "retrieved_utc":datetime.now(timezone.utc).isoformat(),
        "roster_sha256":hashlib.sha256(roster.read_bytes()).hexdigest(),
        "requested_downloads":len(dois), "retrieved_downloads":len(ok),
        "failed_downloads":len(dois)-len(ok), "download_dataset_pairs":len(rows),
        "distinct_dataset_keys":len({r["dataset_key"] for r in rows}),
        "missing_dataset_doi_rows":sum(not r["dataset_doi"] for r in rows),
        "missing_dataset_citation_rows":sum(not r["dataset_citation"] for r in rows),
        "download_record_count_mismatches":mismatches,
        "gbif_reported_download_records_sum_not_deduplicated":sum(r["gbif_reported_records"] for r in ok),
        "dataset_contribution_records_sum_not_deduplicated":sum(r["number_records"] for r in rows),
        "historical_collection_source_rows_reference":120388699,
        "historical_collection_retained_rows_reference":112532433,
        "article_b_focal_incidence_pairs_reference":81635,
        "all_downloads_retrieved":len(ok)==len(dois),
        "campaign_metadata_complete":len(ok)==len(dois) and mismatches==0,
        "article_b_record_level_attribution_certified":False,
        "historical_record_licenses_certified":False,
        "new_biological_fits":0, "rights_cleared":False,
        "submitted":False, "download_receipts":receipts}
    (out/"audit_receipt.json").write_text(json.dumps(report, indent=2)+"\n",encoding="utf-8")
    return report

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--roster", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    result = run(args.roster,args.output)
    print(json.dumps({k:v for k,v in result.items() if k!="download_receipts"}, sort_keys=True))
    if not result["campaign_metadata_complete"]:
        raise SystemExit(1)

if __name__ == "__main__":
    main()
