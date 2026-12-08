import unittest
import numpy as np
from wilson4d import Wilson4D

class Translation(unittest.TestCase):
    def test_action_and_plaquettes_across_periodic_seams(self):
        for group in ('SU2','SU3'):
            w=Wilson4D(group=group,shape=(4,4,4,4),beta=3,seed=109,hot=True)
            base=w.links.copy()
            ref=w.measurements()
            plaq={(i,j):w.plaquette(i,j) for i in range(4) for j in range(i+1,4)}
            for off in ((0,3,0,0),(0,3,2,0),(0,3,2,1)):
                w.links=np.roll(base,off,axis=(0,1,2,3))
                for (i,j),v in plaq.items():
                    np.testing.assert_allclose(w.plaquette(i,j),np.roll(v,off,axis=(0,1,2,3)),atol=2e-14,rtol=0)
                for k,v in w.measurements().items():
                    self.assertAlmostEqual(v,ref[k],places=10)
if __name__=='__main__':
    unittest.main()
