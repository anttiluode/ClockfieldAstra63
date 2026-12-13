import unittest
from packets import *
from pathlib import Path

class PacketTests(unittest.TestCase):
    def test_reflection_and_flat(self):
        flat,(t,a,b)=run(0,24,.025)
        np.testing.assert_allclose(a,b,atol=2e-12)
        _,(_,a,b)=run(.5,24,.025)
        _,(_,c,d)=run(.5,24,.025,w=-1)
        np.testing.assert_allclose(a,d,atol=2e-12)
        np.testing.assert_allclose(b,c,atol=2e-12)

    def test_native_interference(self):
        row,(t,a,b)=run(1/3,36,.025)
        w=abs(t-pi)<.40
        self.assertLess(np.sum(abs(a[w]+b[w])**2)/np.sum(abs(a[w])**2+abs(b[w])**2),.02)
        self.assertGreater(row['peak'],.8)

    def test_saved_nonlinear(self):
        with Path(__file__).with_name('nonlinear.csv').open() as f:
            data=list(csv.DictReader(f))
        self.assertEqual(len(data),13)
        for row in data:
            if float(row['eps'])==.0001:
                self.assertLess(abs(float(row['error_deg'])),3)
                if float(row['kappa'])==1/3:
                    self.assertLess(float(row['pair_power']),.01)
