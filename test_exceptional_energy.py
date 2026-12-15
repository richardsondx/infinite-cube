import unittest
from itertools import product
import numpy as np
from exceptional_energy import forms, compare


class ExceptionalTests(unittest.TestCase):
    def test_independent_redraw(self):
        x,a,b = np.array(list(product([-1.,1.],repeat=3))).T
        g,q,d = forms(x[:,None],(x+1)/2,np.stack([a,b],axis=1)[:,None,:,None],[1])
        np.testing.assert_allclose(g,d)
        self.assertAlmostEqual(compare(g,q,d,.1)['min_K'],.4)
        self.assertEqual(compare(g,q,d,.6)['min_K'],0)

    def test_hidden_combination(self):
        g = np.eye(2)
        d = np.array([[1.,-.99],[-.99,1.]])
        r = compare(g,.6*g,d,.1)
        self.assertAlmostEqual(r['min_K'],50.)
        np.testing.assert_allclose(r['coefficients'],[1.,1.])
        self.assertAlmostEqual(r['mode_energy'],.01)

    def test_refuse(self):
        with self.assertRaises(ValueError):
            forms([[1],[2]],[0,2],np.ones((2,1,2,1)),[1])
        g = np.eye(2)
        for d in [0*g, -g]:
            with self.assertRaises(ValueError):
                compare(g,g,d,.1)
        with self.assertRaises(ValueError):
            compare(g,2*g,g,.1)
