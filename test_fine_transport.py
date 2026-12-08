from argparse import Namespace
import importlib.util
import io
from pathlib import Path
import contextlib
import tempfile
import unittest
from unittest.mock import patch

import numpy as np


def load_runner():
    p=Path(__file__).parent/"research/fine-transport/run.py"
    sp=importlib.util.spec_from_file_location("fine_transport_runner",p)
    m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
    return m


class FineTransportTests(unittest.TestCase):
    def test_geometry_reaches_pilot_and_each_holdout(self):
        m=load_runner()
        trace=[]
        def stub(out,name,ladder,seed,n,burn,keep,thin,pc,jobs,*,phase,shape):
            trace.append((phase,shape,seed))
            return {"name":name,"ladder":ladder,"observed_wall_mean":0.0,"shape":shape,
                    "all_replica_roundtrips":[1],"swap_acceptance":[0.5],
                    "diagnostic_gate":"pass","holdout":{"ratio":.04},
                    "ratio_jackknife_se":.01,"program_site_sweeps":1}
        with tempfile.TemporaryDirectory() as d,                patch("fast_su2.build_backend"),patch.object(m,"one_batch",side_effect=stub),                contextlib.redirect_stdout(io.StringIO()):
            a=Namespace(out=Path(d)/"test",period_double=True,spatial_sites=10,
                        ladder="narrow",pilot_burn=4,pilot_keep=8,burn=4,keep=8,chains=4,thin=1,jobs=1)
            m.go(a)
        self.assertEqual([t[0] for t in trace],["pilot","holdout","holdout"])
        self.assertEqual([t[1] for t in trace],[(32,10,10,10)]*3)
        self.assertEqual(len({t[2] for t in trace}),3)

    def test_fail_closed_skips_second_holdout_when_requested(self):
        m=load_runner()
        trace=[]
        def stub(out,name,ladder,seed,n,burn,keep,thin,pc,jobs,*,phase,shape):
            trace.append(name)
            return {"name":name,"ladder":ladder,"observed_wall_mean":0.0,"shape":shape,
                    "all_replica_roundtrips":[0],"swap_acceptance":[0.2],
                    "diagnostic_gate":"ungraded","program_site_sweeps":1}
        with tempfile.TemporaryDirectory() as d, patch("fast_su2.build_backend"), \
                patch.object(m,"one_batch",side_effect=stub),contextlib.redirect_stdout(io.StringIO()):
            a=Namespace(out=Path(d)/"test",period_double=False,spatial_sites=8,
                        ladder="narrow",pilot_burn=4,pilot_keep=8,burn=4,keep=8,chains=4,thin=1,jobs=1,
                        stop_on_failed_holdout=True)
            m.go(a)
        self.assertEqual(trace,["pilot-narrow","holdout-A"])

    def test_raw_swap_uses_correct_wilson_action(self):
        m=load_runner()
        beta0,beta1=2.43,2.46
        s0,s1=500.,900.
        exact=(beta0*s1+beta1*s0)-(beta0*s0+beta1*s1)
        self.assertAlmostEqual(m.swap_log(beta0,beta1,s0,s1),exact)
        self.assertLess(exact,0)

    def test_rhat_detects_large_chain_separation(self):
        m=load_runner();r=np.random.default_rng(47)
        a=r.normal(size=(4,512))
        self.assertLess(m.rhat_split(a),1.05)
        a[0]+=3
        self.assertGreater(m.rhat_split(a),1.05)
