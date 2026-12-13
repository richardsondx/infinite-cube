import unittest
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from gaussian_observation import audit, crossing


class GaussianObservationTests(unittest.TestCase):
    def test_no_information(self):
        r = audit([0,0,0], [[1,0],[0,1],[0,0]],1.,1.)
        self.assertAlmostEqual(r['ordinary_hit'],2*ndtr(-1))
        self.assertAlmostEqual(r['worst_square_hit'],2*ndtr(-1))
        np.testing.assert_allclose(r['retained_spectrum'],1-2*ndtr(-1))

    def test_binary_posterior(self):
        # For a fair sign observed for unit time the posterior mean is tanh(y).
        r = audit([-1.,1.],[[-1.],[1.]],1.,2.)
        def density(y):
            return np.exp(-.5*(y*y+1))*(1-np.exp(-4*(2-y)))/np.cosh(y)/np.sqrt(2*np.pi)
        self.assertAlmostEqual(r['min_retained'],quad(density,-15,2)[0])
        self.assertAlmostEqual(r['ordinary_hit'],r['worst_square_hit'])

    def test_rare_signal(self):
        r = audit([0,6],[[0],[1]],1.,3.,[999,1],order=160)
        self.assertLess(r['ordinary_hit'],.004)
        self.assertGreater(r['worst_square_hit'],.99)
        self.assertLess(r['min_retained'],.01)

    def test_congruence(self):
        x=np.arange(-2.,3.)
        f=np.stack([x,x*x],axis=1)
        a=audit(x,f,1.,3.)
        b=audit(x,f@[[2,1],[1,-3]]+5,1.,3.)
        for k in ['worst_square_hit','min_retained']:
            self.assertAlmostEqual(a[k],b[k])
        self.assertTrue(np.all(np.diff(crossing(x,1.,3.))>0))

    def test_refusal(self):
        for x,f in [([1,1],[[1],[1]]),([1,np.nan],[[0],[1]]),([1,2],[[1]])]:
            with self.assertRaises(ValueError):
                audit(x,f,1.,2.)
