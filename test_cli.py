import json
from pathlib import Path
import tempfile
import unittest
import subprocess
import sys
from infinite_cube import plan,campaign,moment_bridge,geometry
class CLI(unittest.TestCase):
    def test_seeds_cap_and_resume(self):
        m={'seed': 47, 'grid': {'group': ['SU2','SU3'], 'beta':[1,2]}}
        self.assertEqual(len(plan(m)),4)
        self.assertEqual(len({p['seed'] for p in plan(m).values()}),4)
        with self.assertRaises(ValueError):plan({**m,'max_jobs':3})
        with tempfile.TemporaryDirectory() as p:
            f=lambda **kwargs:kwargs
            a=campaign(m,p,2,runner=f,version='a')
            self.assertEqual((a['ok'],a['not_run']),(2,2))
            b=campaign(m,p,runner=f,version='a')
            self.assertEqual((b['ok'],b['skipped']),(2,2))
            c=campaign(m,p,runner=f,version='a')
            self.assertEqual((c['ok'],c['skipped']),(0,4))
            self.assertEqual(campaign(m,p,runner=f,version='b')['ok'],4)
            self.assertEqual(len(Path(c['ledger']).read_text().splitlines()),8)
    def test_failed_case_retained_and_retried(self):
        m={'cases':[{'tag':42}]}
        def fail(**kw):raise OSError('expected')
        with tempfile.TemporaryDirectory() as p:
            self.assertEqual(campaign(m,p,runner=fail,version='1')['failed'],1)
            a=campaign(m,p,runner=lambda **kw:kw,version='1')
            s=[json.loads(i)['status'] for i in Path(a['ledger']).read_text().splitlines()]
            self.assertEqual(s,['failed','ok'])
    def test_bridge(self):
        r=moment_bridge(1,.5,.25,4)
        self.assertAlmostEqual(r['defect_lower_formula'],2/3)
        self.assertEqual(moment_bridge(1,.5,.125,1)['status'],'ungraded')
    def test_microscopic_lags_are_separate_from_physical_lags(self):
        from wilson_study import run_study
        a=run_study(shape=(16,2,2,2),spacing=.125,tau=.5,prefilter=.125,chains=4,sweeps=3,burn=1)
        self.assertEqual(a['lag_sites'],4)
        self.assertEqual(a['microscopic_innovation']['lag_sites'],[0,2,4])
        self.assertEqual(a['microscopic_innovation']['lags_physical'],[0,.25,.5])
        self.assertFalse(a['microscopic_innovation']['certificate'])
    def test_cli_roundtrip_geometry(self):
        s=subprocess.check_output([sys.executable,'infinite_cube.py','geometry',str(10**100),'0','1'],text=True)
        v=json.loads(s);self.assertEqual(v['lattice_vertex'][0],str(10**100))
        self.assertEqual(v['plot'][0],1)
if __name__=='__main__':unittest.main()
