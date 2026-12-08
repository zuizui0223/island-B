import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path

MODULE=Path(__file__).resolve().parent/"audit_gbif_campaign_metadata_20261208.py"
spec=importlib.util.spec_from_file_location("gbif_campaign",MODULE)
a=importlib.util.module_from_spec(spec)
spec.loader.exec_module(a)
D="10.15468/dl.test"
K="0000001-123456789012345"
U="12345678-1234-1234-1234-123456789abc"
V="12345678-1234-1234-1234-123456789abd"

def stub(duplicate=False, wrong_doi=False, wrong_total=False, missing_end=False):
    def get(url):
        if url==a.API+D:
            return {"doi":D if not wrong_doi else "bad", "key":K,"status":"SUCCEEDED",
                    "totalRecords":4 if wrong_total else 3, "numberDatasets":2,
                    "request":{"notificationAddresses":["do-not-output@example.invalid"]}}
        n=int(url.rsplit("=",1)[1])
        row={"datasetKey":U if n==0 or duplicate else V,"downloadKey":K,
             "numberRecords":1+n,"datasetDOI":"10.1234/example",
             "datasetTitle":"test","datasetCitation":"test citation",
             "publishingCountryCode":"JP"}
        page={"offset":n,"count":2,"results":[row]}
        if not missing_end:
            page["endOfRecords"]=n==1
        return page
    return get

class Tests(unittest.TestCase):
    def test_paginated_and_allowlist(self):
        rows, receipt=a.read_download(D,stub())
        self.assertEqual(len(rows),2)
        self.assertTrue(receipt["record_count_matches"])
        self.assertEqual(set(rows[0]),set(a.FIELDS))
        self.assertEqual(receipt["dataset_record_sum"],3)
    def test_duplicate(self):
        with self.assertRaisesRegex(a.AuditError,"duplicate_dataset"):
            a.read_download(D,stub(duplicate=True))
    def test_identity(self):
        with self.assertRaisesRegex(a.AuditError,"doi_identity"):
            a.read_download(D,stub(wrong_doi=True))
    def test_count_mismatch_retained(self):
        _, receipt=a.read_download(D,stub(wrong_total=True))
        self.assertFalse(receipt["record_count_matches"])
    def test_paging_contract(self):
        with self.assertRaisesRegex(a.AuditError,"missing_pagination_end"):
            a.read_download(D,stub(missing_end=True))
    def test_bad_roster(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/"r.csv"
            p.write_text("gbif_download_doi,doi_url\n"+D+",https://doi.org/"+D+"\n")
            with self.assertRaisesRegex(a.AuditError,"roster"):
                a.load_dois(p)

if __name__=="__main__":
    unittest.main()
