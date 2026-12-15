import unittest
import numpy as np
from interface_variance import features, geometry, masked_sweep, paired_matrix
from su2_heatbath import SU2Heatbath
from wilson4d import haar_su


class InterfaceVariance(unittest.TestCase):
    def test_geometry_and_gauge_invariance(self):
        shape=(2,4,2,2)
        words, owners, masks=geometry(shape,(2,2,2,2),1)
        self.assertEqual(owners,[(0,0,0,0),(0,1,0,0)])
        self.assertEqual(len({p for p,_ in words[0]} & {p for p,_ in words[1]}),1)
        lat=SU2Heatbath("SU2",shape,beta=2,seed=11,hot=True)
        gauges=haar_su(lat.rng,lat.volume,2).reshape(*shape,2,2)
        np.testing.assert_allclose(features(lat.links,words),features(lat.transformed(gauges),words),atol=1e-13)
        old=lat.links.copy()
        masked_sweep(lat,masks[0])
        np.testing.assert_array_equal(lat.links[~masks[0]],old[~masks[0]])
        self.assertFalse(np.allclose(lat.links[masks[0]],old[masks[0]]))

    def test_zero_coupling_pair_reproducible_psd_and_pins(self):
        shape=(2,4,2,2)
        words,_,masks=geometry(shape,(2,2,2,2),1)
        lat=SU2Heatbath("SU2",shape,beta=0,seed=10,hot=True)
        inner=SU2Heatbath("SU2",shape,beta=0,seed=13)
        old=lat.links.copy()
        a=paired_matrix(inner,old,masks[0],words,3,[5,6])
        b=paired_matrix(inner,old,masks[0],words,3,[5,6])
        np.testing.assert_array_equal(a,b)
        np.testing.assert_array_equal(inner.links[~masks[0]],old[~masks[0]])
        self.assertGreaterEqual(np.min(np.linalg.eigvalsh(a)),-1e-14)

    def test_reject_wrapping_and_duplicate_marks(self):
        for width, extra in ((1,True),(2,False)):
            with self.assertRaises(ValueError):
                geometry((2,4,2,2),(2,2,2,2),width,extra)

    def test_omitted_state_cross_term_can_defeat_two_passing_pieces(self):
        from interface_gram import combine
        packet={"rigorous":True,"error_provenance":"exact toy",
                "coverage_reference":"two-coordinate control", "coarse_lower":"1/5",
                "omitted_lower":"1/5", "cross_upper":"3/20"}
        self.assertEqual(combine(packet,"1/10")["status"],"inconclusive")
        packet["cross_upper"]="1/10"
        self.assertEqual(combine(packet,"1/10")["status"],"conditional_pass")
        del packet["coverage_reference"]
        self.assertEqual(combine(packet,"1/10")["status"],"uncertified")
