import unittest,csv
from readout import band,np,Path

class SpectrumChecks(unittest.TestCase):
    def test_band_order(self):
        t=np.arange(1024)*2*np.pi/1024
        for i,k in enumerate([0,36,72,108]):
            self.assertAlmostEqual(band(t,np.cos(k*t),36)[i],1.)
    def test_recorded_cases(self):
        with Path(__file__).with_name('spectrum.csv').open() as f:
            data=list(csv.DictReader(f))
        cases=[r for r in data if r['signal']=='pair' and r['K']=='36' and r['eps']=='0.005']
        self.assertEqual(len(cases),8)
        for r in cases:
            if r['mask']=='0':
                self.assertGreater(float(r['low']),.95)
                self.assertLess(float(r['second']),.01)
            if r['mask']=='3':
                self.assertLess(float(r['pair_ratio']),.01)
