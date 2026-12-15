import unittest
import numpy as np
from scipy.linalg import expm
from layer_escape import calibrate, event, measure


class EscapeTests(unittest.TestCase):
    def test_wrap_and_persistence(self):
        y=np.array([1.,-1.,0.,2.])
        np.testing.assert_array_equal(event(y,1.,2,'all',1.),[False,False,False,True])
        np.testing.assert_array_equal(event(y,1.,2,'mean',0.),[True,False,False,True])

    def test_paired_and_empty(self):
        x=np.zeros((4,1,3,4))
        x[:,:,0,0]=x[:,:,1,0]=2
        r=measure(x,1.,1,'all',0.)
        self.assertEqual(r['pivot_exit'],.5)
        self.assertEqual(r['half_exit_proxy'],.25)
        self.assertNotIn('pivot_exit',measure(x,3.,1,'all',0.))
        with self.assertRaises(ValueError):
            calibrate(np.zeros_like(x))

    def test_form_order_noncommuting(self):
        for angle in (.1,.7,1.2):
            v=np.array([np.cos(angle),np.sin(angle)])
            q=np.diag([1.,0.])
            h=q+3*np.outer(v,v)
            self.assertGreater(np.linalg.eigvalsh(np.eye(2)-expm(-h)-q/2).min(),-1e-12)

    def test_product_resampling(self):
        # Haar-independent binary sites. The event requires both positive.
        p=np.ones((2,2))/2
        k=np.eye(2)-p
        h=np.kron(k,np.eye(2))+np.kron(np.eye(2),k)
        escape=1-expm(-h)[0,0]
        self.assertAlmostEqual(escape,1-((1+np.exp(-1))/2)**2)
        self.assertGreater(escape,(1-.25)/2)
