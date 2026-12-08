import importlib.util
import unittest
from pathlib import Path

p=Path(__file__).with_name("audit_gbif_registry_citation_gaps_20261208.py")
spec=importlib.util.spec_from_file_location("registry",p)
a=importlib.util.module_from_spec(spec)
spec.loader.exec_module(a)
K="12345678-1234-1234-1234-123456789abc"
D="10.15468/example"
TARGET=(K,D,"no_observed_citation",5)
class Tests(unittest.TestCase):
    def test_exact(self):
        row=a.resolve(TARGET,lambda _:{"key":K,"doi":"https://doi.org/"+D,
           "citation":{"text":"Example citation","identifier":"example"},"license":"CC_BY_4_0",
           "contacts":[{"email":"not-output@example.invalid"}]})
        self.assertEqual(row["identity_status"],"exact_uuid_and_doi")
        self.assertEqual(row["current_citation"],"Example citation")
        self.assertEqual(row["current_license"],"CC_BY_4_0")
        self.assertEqual(set(row),set(a.FIELDS))
        self.assertNotIn("contacts",row)
    def test_wrong_key(self):
        row=a.resolve(TARGET,lambda _:{"key":"different","doi":D,"citation":"not trusted"})
        self.assertEqual(row["retrieval_status"],"failed")
        self.assertEqual(row["current_citation"],"")
    def test_doi_disagreement(self):
        row=a.resolve(TARGET,lambda _:{"key":K,"doi":"10.15468/other","citation":{"text":"Other"}})
        self.assertEqual(row["identity_status"],"current_doi_disagreement")
    def test_missing_citation_and_license(self):
        row=a.resolve(TARGET,lambda _:{"key":K,"doi":D})
        self.assertEqual(row["identity_status"],"exact_uuid_and_doi")
        self.assertEqual(row["current_citation"],"")
        self.assertEqual(row["current_license"],"")
    def test_deleted(self):
        row=a.resolve(TARGET,lambda _:{"key":K,"doi":D,"deleted":"2025-01-01T00:00:00Z"})
        self.assertTrue(row["current_deleted"])
    def test_http_error_retained(self):
        def unavailable(_):
            raise a.LookupError("http_404")
        row=a.resolve(TARGET,unavailable)
        self.assertEqual(row["reason"],"http_404")
        self.assertEqual(row["historical_missing_rows"],5)
    def test_doi_normalization(self):
        self.assertEqual(a.normalize_doi("https://doi.org/10.15468/ABC"),"10.15468/abc")
        self.assertEqual(a.normalize_doi(None),"")
if __name__=="__main__":
    unittest.main()
