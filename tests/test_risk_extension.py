import unittest
import numpy as np
from src.risk_reference import PeakReference
from src.risk_analysis import risk_run

class RiskExtensionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref=PeakReference()

    def test_reference_bounds(self):
        p,status=self.ref.peaks("rampascent","ankle",5.2)
        self.assertGreater(len(p),0)
        self.assertEqual(status,"interpolation")
        self.assertEqual(self.ref.peaks("rampascent","ankle",30,True)[0],{})

    def test_load_and_bound(self):
        a=self.ref.route("T","S1",mode="N")
        b=self.ref.route("T","S1",mode="P")
        self.assertGreaterEqual(b["demand_peak_median"],a["demand_peak_median"])
        self.assertLessEqual(b["optimistic_exceed"],b["demand_exceed"])
        self.assertAlmostEqual(b["coverage"],1.)

    def test_depletion_and_mismatch(self):
        a=risk_run(self.ref,"T","S1",mass=1,soc=.05,phase=0)
        self.assertEqual(a["depletion"],1)
        self.assertEqual(a["mismatch_Wh"],0)
        self.assertGreater(a["passive_penalty"],0)
        b=risk_run(self.ref,"T","S1",phase=.15)
        self.assertGreater(b["mismatch_Wh"],0)

if __name__=="__main__":
    unittest.main()
