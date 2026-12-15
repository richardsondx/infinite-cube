import unittest
import numpy as np
from exterior_memory import neighbors, summarize, statistics


class SlabTests(unittest.TestCase):
    def test_no_overlap(self):
        for n,w in [(4,1),(8,2),(8,4),(12,4)]:
            slab=np.arange(n//w)[None,None,:]
            indices=neighbors(slab,w)[0,0]
            for i, pair in enumerate(indices):
                for j in pair:
                    t=j*w+(w-1)//2
                    self.assertFalse(i*w<=t<(i+1)*w)
                    self.assertFalse(i*w<=(t+1)%n<(i+1)*w)

    def test_frozen(self):
        x=np.random.default_rng(4).normal(size=(8,5,4,1))
        r=summarize(np.repeat(x,7,axis=3),0.,2)['validation']
        np.testing.assert_allclose(r['depth_scores'],1)
        np.testing.assert_allclose(r['partner_hit'],1)

    def test_independent_redraw(self):
        # Cartesian product of three independent signs.
        x,a,b=np.array(np.unravel_index(np.arange(8),(2,2,2)))*2.-1
        z=np.stack([x,a,a,a,b,b,b],axis=1)[None,None,:,:]
        r=statistics(z,np.zeros(2),0.,1)
        np.testing.assert_allclose(r['depth_scores'],0.)
        np.testing.assert_allclose(r['partner_hit'],.5)
        self.assertEqual(statistics(z,np.zeros(2),2.,1)['partner_hit'],[None]*3)

    def test_refusal(self):
        with self.assertRaises(ValueError):
            summarize(np.ones((8,2,4,7)),1,1)
