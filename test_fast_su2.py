import os
import shutil
import unittest
import numpy as np
from fast_su2 import FastSU2
from su2_heatbath import SU2Heatbath, su2
from collective_study import square_fields, modes


@unittest.skipUnless(shutil.which(os.environ.get("CXX","c++")), "optional C++ compiler unavailable")
class TestFastSU2(unittest.TestCase):
    def test_fixed_and_random_fields_agree_with_numpy(self):
        shape=(8,4,4,6)
        for hot in (False,True):
            a=FastSU2(shape,2.2,123,hot=hot)
            b=SU2Heatbath("SU2",shape,2.2,321)
            q=a.quaternions().reshape(-1,4)
            np.testing.assert_allclose(np.sum(q*q,axis=1),1,atol=1e-14)
            b.links[:]=su2(q).reshape(b.links.shape)
            self.assertAlmostEqual(a.score(),6*b.volume*b.measurements()["mean_plaquette_retr_over_n"],places=9)
            for width in (1,2,3):
                ref=modes(square_fields(b.links,width),[(0,0,0)],width)[:,0].real
                np.testing.assert_allclose(a.zero_modes(width),ref,atol=1e-13)

    def test_weighted_anisotropic_staples_agree(self):
        shape=(4,4,4,6)
        opts=dict(beta_temporal=5.,beta_spatial=.27)
        a=FastSU2(shape,2.,786,True,**opts)
        b=SU2Heatbath("SU2",shape,2.,42,**opts)
        b.links[:]=su2(a.quaternions().reshape(-1,4)).reshape(b.links.shape)
        for direction in range(4):
            c=su2(a.staple_quaternions(direction).reshape(-1,4))
            np.testing.assert_allclose(c.reshape(*shape,2,2),b.staple(direction,weighted=True),atol=1e-13)

    def test_seed_and_swaps(self):
        shape=(4,4,4,4)
        a=FastSU2(shape,2.3,123,True)
        b=FastSU2(shape,2.3,123,True)
        a.sweep(3)
        b.sweep(3)
        np.testing.assert_array_equal(a.quaternions(),b.quaternions())
        c=FastSU2(shape,1.7,999,False)
        previous=a.quaternions()
        a.swap(c)
        self.assertEqual(a.score(),6*a.volume)
        np.testing.assert_array_equal(previous,c.quaternions())
        np.testing.assert_allclose(np.sum(c.quaternions()**2,axis=-1),1,atol=1e-14)

    def test_beta_zero_is_haar_and_does_not_depend_on_previous_state(self):
        shape=(16,8,8,8)
        a=FastSU2(shape,0,120)
        b=FastSU2(shape,0,120)
        q=np.empty((*shape,4,4))
        q[...] = (0,1,0,0)
        b.set_quaternions(q)
        a.sweep()
        b.sweep()
        np.testing.assert_array_equal(a.quaternions(),b.quaternions())
        q=a.quaternions().reshape(-1,4)
        np.testing.assert_allclose(q.mean(axis=0),0,atol=.012)
        np.testing.assert_allclose((q*q).mean(axis=0),.25,atol=.012)
        self.assertLess(abs(a.score()/(6*a.volume)),.012)
