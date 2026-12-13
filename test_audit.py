import unittest
from transport import *
from experiment import gain_boundary,contour

class Audit(unittest.TestCase):
    def setUp(self):
        self.r,self.u=sample(original.seed(),18)
    def test_sphere_derivatives(self):
        z=self.u*np.sqrt(.5)
        def sphere(w):
            return np.stack((2*w.real,2*w.imag,1-abs(w)**2),-1)/(1+abs(w)**2)[...,None]
        h=1e-5
        for k,d in enumerate([1,1j]):
            col=(sphere(z+h*d)-sphere(z-h*d))/(2*h)
            np.testing.assert_allclose(col*((1+abs(z)**2)/2)[...,None],frames(z)[...,k],atol=1e-9)
        for A,B in zip(polar_links(self.u),links(self.u,q=2)):
            np.testing.assert_allclose(A,B,atol=1e-12)
    def test_core_fixed(self):
        v=gain_boundary(self.u,self.r,.6)
        np.testing.assert_array_equal(v[self.r<=4],self.u[self.r<=4])
        self.assertAlmostEqual(contour(v),1)
    def test_gauge_and_sign(self):
        r,u=self.r,self.u
        g=np.exp(1j*np.random.default_rng(42).normal(size=u.shape))
        for q,idx in [(0,0),(1,0),(2,1),(-2,-1)]:
            x,y=links(u,q=q)
            G=(x*g[:,:-1]*g[:,1:].conj(),y*g[:-1]*g[1:].conj())
            self.assertEqual(measure(r,G),idx)
            self.assertEqual(measure(r,(x,y),dense=True),idx)
            np.testing.assert_allclose(flux(G),flux((x,y)),atol=1e-12)
    def test_saved_grid(self):
        import csv
        with open('disk.csv') as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),24)
        for row in rows:
            self.assertEqual(row['aps'],row['wall'])
            self.assertLess(abs(float(row['square_flux'])-float(row['continuum_flux'])),.001)
