import unittest
import numpy as np
from src.biomechanics import GaitReference,assist_basis,power_coefficients,amplitude,safe_interval
from src.coupled_model import simulate_coupled
from src.model import simulate

class CoupledTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.ref=GaitReference()
    def test_reference(self):
        c,status=self.ref.segment("ramp",5.,0.)
        self.assertEqual(status,"boundary")
        self.assertEqual(c.shape,(3,2,100))
        self.assertIsNone(self.ref.segment("ramp",30.,0.)[0])
    def test_power(self):
        c,_=self.ref.segment("ramp",8.,0.)
        b=assist_basis(c,"ramp")
        p,n=power_coefficients(b,c[:,1])
        A=amplitude(26,b,c[:,1],30)
        self.assertGreater(p,0)
        self.assertLess(n,1e-10)
        self.assertLessEqual(A*p,26+1e-9)
        self.assertLessEqual(np.max(abs(A*b)),30+1e-9)
    def test_interval(self):
        d=np.array([[130.,-130.],[0,0]])
        b=np.array([[1.,-1.],[0,0]])
        self.assertEqual(safe_interval(d,b,120,30),(10.,30.))
        self.assertIsNone(safe_interval(d,np.zeros_like(b),120,30))
    def test_no_device(self):
        a=simulate("T","S1","N")
        b=simulate_coupled(self.ref,"T","S1","N")
        self.assertEqual(a["event"],b["event"])
        self.assertAlmostEqual(a["human_Wh"],b["human_Wh"],places=3)
        self.assertEqual(b["used_Wh"],0)
    def test_energy(self):
        x=simulate_coupled(self.ref,"T","S1","D",phase=.085)
        self.assertAlmostEqual(x["used_Wh"],x["positive_Wh"]/.625+5*x["minutes"]/60,places=5)
        self.assertGreaterEqual(x["negative_Wh"],0)
    def test_initial_depletion(self):
        x=simulate_coupled(self.ref,"T","S1",soc=0)
        self.assertEqual(x["event"],"depletion")
        self.assertEqual(x["distance"],0)

if __name__=="__main__": unittest.main()
