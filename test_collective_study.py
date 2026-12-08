import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

from collective_study import (
    audit_fixed, center, direction, incidence_symbol, modes, raw_pairs, regression, square_fields
)
from wilson4d import haar_su


class CollectiveStudy(unittest.TestCase):
    def test_cross_terms_and_incidence_controls(self):
        x=regression()
        self.assertEqual(x["collective_q"],"9/10")
        self.assertEqual(x["k0_gap_curvature"][0],"-71/840")
        self.assertEqual(np.linalg.matrix_rank(incidence_symbol([0,0,0])),3)
        self.assertEqual(np.linalg.matrix_rank(incidence_symbol([np.pi,0,0])),2)
        self.assertTrue(np.allclose(incidence_symbol([np.pi]*3),0))
        gt=np.array([[.5,.4],[.4,.5]])
        score,vec,r=direction(np.eye(2),gt)
        self.assertAlmostEqual(score,.9)
        self.assertTrue(np.allclose(vec,[1/np.sqrt(2)]*2))
        self.assertEqual(r["resolved_rank"],2)

    def test_fft_strides_sign_centers_and_translation(self):
        L=(4,6,8)
        x=np.arange(4)[None,:,None,None]; y=np.arange(6)[None,None,:,None]
        wave=np.broadcast_to(np.exp(2j*np.pi*(x/4+2*y/6)),(2,*L))
        f=np.repeat(wave[...,None],3,axis=4)
        v=modes(f,[(1,2,0),(-1,-2,0),(0,0,0)],2)
        self.assertTrue(np.allclose(abs(v[:,0]),np.sqrt(np.prod(L))))
        self.assertTrue(np.allclose(v[:,1:],0))
        self.assertAlmostEqual(v[0,0,0]/v[0,0,2],np.exp(-2j*np.pi/4))
        b=modes(np.roll(f,1,axis=1),[(1,2,0)],2)
        self.assertTrue(np.allclose(b,v[:,:1]*np.exp(-2j*np.pi/4)))
        self.assertTrue(np.allclose(raw_pairs(b,[0,1]),raw_pairs(v[:,:1],[0,1])))

    def test_physical_loops_gauge_invariant(self):
        rng=np.random.default_rng(21)
        shape=(2,4,4,4)
        u=haar_su(rng,4*np.prod(shape),2).reshape(*shape,4,2,2)
        g=haar_su(rng,np.prod(shape),2).reshape(*shape,2,2)
        v=u.copy()
        for a in range(4):
            v[...,a,:,:]=g@u[...,a,:,:]@np.roll(g,-1,axis=a).swapaxes(-1,-2).conj()
        for width in (1,2):
            self.assertTrue(np.allclose(square_fields(u,width),square_fields(v,width)))

    def test_ensemble_centering_preserves_zero_momentum_variation(self):
        m=np.array([[[x,2*x,-x]] for x in (-2,-1,1,2)],complex)
        raw=np.stack([raw_pairs(np.broadcast_to(r,(4,*r.shape)),[0,1]) for r in m])
        self.assertGreater(center(m,raw)[0,0,0,0].real,0)
        ans=audit_fixed(m,raw,0,np.array([1,0,0]),.75,None,["hot","hot","cold","cold"])
        self.assertTrue(ans["verdict"].startswith("ungraded"))
        self.assertIsNotNone(ans["initialization_split"]["relative_to_reference_rms"])

    def test_cli_measures_complex_full_grams_and_filter(self):
        cwd=Path(__file__).parent
        o=subprocess.check_output([sys.executable,"infinite_cube.py","collective-study",
          "--tau","1/2","--ledger-depth","1","--momentum","0","0","0",
          "--momentum","1","0","0"],cwd=cwd,text=True)
        d=json.loads(o)
        self.assertEqual(d["kind"],"empirical-collective-wilson")
        self.assertEqual(d["physical_lags"],["0","1/2","1","3/2"])
        self.assertEqual(np.shape(d["modes"][1]["holdout_gram"]["imag"]),(4,3,3))
        self.assertIn("cubic_zero_momentum",d["modes"][0])
        self.assertNotIn("cubic_zero_momentum",d["modes"][1])
        self.assertEqual(len(d["frozen_training_winner"]["holdout"]["vacuum_filter_empirical_moments"]),2)
