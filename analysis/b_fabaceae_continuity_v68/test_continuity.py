import unittest
from continuity import continuity, coverage
class ContinuityTests(unittest.TestCase):
    def test_equal_range_different_gaps(self):
        a=continuity([0,.25,.5,.75,1])
        b=continuity([0,0,.1,.9,1])
        self.assertEqual(a["span"],b["span"])
        self.assertEqual(a["n"],b["n"])
        self.assertEqual(a["components"],1)
        self.assertEqual(b["components"],2)
        self.assertGreater(b["normalized_gap"],a["normalized_gap"])
    def test_loss_and_singleton(self):
        self.assertEqual(coverage([0,.5,1],[]),{"coverage":0.,"complete_loss":True})
        self.assertAlmostEqual(coverage([0,.5,1],[0,1])["coverage"],2/3)
        self.assertIsNone(continuity([1])["max_gap"])
        self.assertIsNone(continuity([1,1])["normalized_gap"])
        self.assertEqual(continuity([])["components"],0)
    def test_invalid(self):
        with self.assertRaises(ValueError): continuity([float("nan")])
        with self.assertRaises(ValueError): coverage([],[])
if __name__=="__main__":unittest.main()
