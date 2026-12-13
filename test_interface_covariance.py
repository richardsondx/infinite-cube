import unittest
import numpy as np
from interface_covariance import transform, outer, minimum, pool, ratios


class InterfaceTests(unittest.TestCase):
    def test_hidden_uniform(self):
        g = np.broadcast_to(np.eye(3),(4,4,4,3,3)).copy()
        d = g.copy()
        d[0,0,0] -= .98/3
        self.assertGreater(d[0,0,0].diagonal().min(), .6)
        k,a,r = minimum(g,d)
        self.assertEqual(k,(0,0,0))
        np.testing.assert_allclose(a,[1,1,1])
        self.assertAlmostEqual(r,.02)

    def test_translations_against_dense(self):
        from scipy.linalg import eigvalsh
        rng = np.random.default_rng(417)
        x,h = rng.normal(size=(2,40,3,3,3,3))
        x += .8
        def dense(z):
            return np.concatenate([np.roll(z,k,axis=(1,2,3)).reshape(40,-1)
                                   for k in np.ndindex(3,3,3)])
        X,H = dense(x),dense(h)
        X -= X.mean(axis=0)
        target = eigvalsh(H.T@H/2, X.T@X)[0]
        y = transform(x)
        d = outer(transform(h)).mean(axis=0)/2
        chain = outer(y).mean(axis=0),np.stack([d,d]),y[:,0,0,0].mean(axis=0).real
        g,cost = pool([chain])
        k,a,score = minimum(g,cost[1])
        self.assertAlmostEqual(target,score)
        np.testing.assert_allclose(ratios([chain],k,a),score)
        # Direct Fourier coefficient of the recovered complex orientation.
        projected = np.sum(y[(slice(None),)+k]*a.conj(),axis=1)
        if not any(k):
            projected -= projected.mean()
        err = transform(h)[(slice(None),)+k] @ a.conj()
        self.assertAlmostEqual(np.linalg.norm(err)**2/(2*np.linalg.norm(projected)**2),score)

    def test_refuse_singular_and_invalid(self):
        g = np.broadcast_to(np.eye(3),(2,2,2,3,3)).copy()
        for bad in [0*g, np.full_like(g,np.nan)]:
            with self.assertRaises(ValueError):
                minimum(bad,g)
        with self.assertRaises(ValueError):
            minimum(g,-g)
