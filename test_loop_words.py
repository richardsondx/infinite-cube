import json
import subprocess
import sys
import unittest

import numpy as np

from loop_words import (LoopWord, enumerate_words, evaluate_family,
                        evaluate_word, family_bounds, inverse_path, translated_path)
from wilson4d import Wilson4D, dagger, haar_su, moved


class LoopWordsTests(unittest.TestCase):
    xy = (2, 3, -2, -3)
    yz = (3, 4, -3, -4)

    def test_structure_nested_budget_identity_and_products(self):
        self.assertEqual(enumerate_words(0), (LoopWord(),))
        base = enumerate_words(1)
        more = enumerate_words(3)
        self.assertEqual(more[:len(base)], base)
        self.assertEqual(enumerate_words(3, 12), more[:12])
        self.assertEqual(len({w.id for w in more}), len(more))
        self.assertIn(LoopWord((self.xy, self.yz)), more)
        self.assertIn(LoopWord((self.xy+self.yz,)), more)
        self.assertIn(LoopWord((translated_path((4,), self.xy),)), more)
        self.assertEqual(LoopWord((self.xy,self.yz)).id, LoopWord((self.yz,self.xy)).id)
        self.assertEqual(family_bounds(base), ((0,-1,-1,-1),(0,1,1,1)))
        self.assertEqual(base[0].to_dict()["factors"], [])

    def test_spacetime_and_geometry_guards(self):
        self.assertNotIn(LoopWord(((1,2,-1,-2),)), enumerate_words(1))
        self.assertIn(LoopWord(((1,2,-1,-2),)), enumerate_words(1,spatial_only=False))
        links = Wilson4D().links
        word = LoopWord((self.xy,))
        self.assertEqual(evaluate_word(links, word), 1)
        self.assertEqual(evaluate_word(links, LoopWord()), 1)
        with self.assertRaisesRegex(ValueError, "periodic seam"):
            evaluate_word(links, word, (0,3,0,0))
        self.assertEqual(evaluate_word(links, word, (0,3,0,0), True), 1)
        with self.assertRaisesRegex(ValueError, "valid"):
            evaluate_word(links, word, (0,-1,0,0), True)
        with self.assertRaisesRegex(ValueError,"unbounded"):
            LoopWord(((2,2,2,2),))
        with self.assertRaisesRegex(ValueError,"directions"):
            LoopWord(((0,),))
        with self.assertRaises(ValueError):
            enumerate_words(2,0)

    def test_reference_plaquettes_translated_roots_and_concatenation(self):
        for group in ("SU2", "SU3"):
            sim=Wilson4D(group=group,seed=546,hot=True)
            root=(0,1,1,1)
            xy,yz = LoopWord((self.xy,)),LoopWord((self.yz,))
            product = LoopWord((self.xy,self.yz))
            concat = LoopWord((self.xy + self.yz,))
            placed = LoopWord((translated_path((4,),self.xy),))
            xp = sim.plaquette(1,2)[root]
            yp = sim.plaquette(2,3)[root]
            vals = evaluate_family(sim.links,(xy,yz,product,concat,placed,LoopWord((inverse_path(self.xy),))),root)
            np.testing.assert_allclose(vals,[np.trace(xp)/sim.n,np.trace(yp)/sim.n,
                  np.trace(xp)*np.trace(yp)/sim.n**2,np.trace(xp@yp)/sim.n,
                  np.trace(sim.plaquette(1,2)[0,1,1,2])/sim.n,np.trace(xp).conj()/sim.n],atol=1e-12)

    def test_gauge_invariance_su2_su3(self):
        closed = [self.xy, self.yz, self.xy+self.yz, translated_path((4,), self.xy)]
        words = enumerate_words(1) + tuple(LoopWord((p,)) for p in closed) + (LoopWord(tuple(closed)),)
        for group in ("SU2", "SU3"):
            sim=Wilson4D(group=group,seed=531,hot=True)
            g=haar_su(sim.rng,sim.volume,sim.n).reshape(*sim.shape,sim.n,sim.n)
            prime=sim.links.copy()
            for mu in range(4):
                prime[...,mu,:,:] = g @ sim.links[...,mu,:,:] @ dagger(moved(g,mu))
            for origin,wrap in (((0,1,1,1),False),((0,0,0,0),True)):
                np.testing.assert_allclose(evaluate_family(sim.links,words,origin,wrap),
                                           evaluate_family(prime,words,origin,wrap),atol=1e-12,rtol=1e-12)

    def test_cli(self):
        raw=subprocess.check_output([sys.executable,"loop_words.py","--level","2","--count","5"],text=True)
        out=json.loads(raw)
        self.assertEqual(out["count"],5)
        self.assertEqual([w["id"] for w in out["words"]],[w.id for w in enumerate_words(2,5)])


if __name__ == "__main__":
    unittest.main()
