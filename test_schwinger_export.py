"""Standard-library tests, including reflected scalar queries."""
from fractions import Fraction as F
import json
from pathlib import Path
import unittest
from schwinger_export import export, cdf

class ExportTests(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(Path(__file__).with_name('schwinger_cells.json').read_text())
        self.word = self.data['prefix'][0]

    def test_cdf(self):
        self.assertEqual(cdf(0), (0,0))
        self.assertEqual(cdf(1), (F(1,2),F(1,2)))
        l,h = cdf(F(1,2))
        self.assertLess(h-l,F(1,10**15))
        self.assertEqual(cdf(2),(1-h,1-l))

    def test_exponential_energy(self):
        a = export(self.data)
        self.word.pop('tail')
        b = export(self.data)
        self.assertNotEqual(a['input_sha256'],b['input_sha256'])
        for n, (x,y) in enumerate(zip(a['prefix'][0]['C'],b['prefix'][0]['C'])):
            l,h = map(F,x)
            L,H = map(F,y)
            self.assertTrue(L <= l <= F(1,n+1) <= h <= H)
            self.assertLess(h-l,F(1,20))
        self.assertGreater(F(b['prefix'][0]['tail_mass_upper_lags_1_onward'][-1]),0)

    def test_sign_changing_values(self):
        # Gamma(2,1) energies yield D(t)=(1-t²)/(1+t²)² in real part.
        self.word['cells']=[[0,1,0,1],[1,2,'-1/8',0]]
        self.word['tail']=['-1/8',0]
        for n,x in enumerate(export(self.data)['prefix'][0]['C']):
            l,h=map(F,x)
            self.assertTrue(l<=F(1,(1+n)**2)<=h)

    def test_null(self):
        self.word.update(norm_squared=[0,0],cells=[[0,1,0,0]],tail=[0,0])
        self.assertEqual(export(self.data)['prefix'][0]['C'],[['0','0']]*6)

    def test_rejections(self):
        for obj,key,x in [(self.word['context'],'tau','2'),(self.data,'kind','empirical'),
                          (self.data,'coverage','points'),(self.word,'norm_squared',[0.1,1]),
                          (self.word,'norm_squared',[2,2]),(self.word,'i',2),
                          (self.word,'cells',[[0,1,0,1],[2,3,0,1]]),
                          (self.word,'tail',[-1,'-1/2'])]:
            old=obj[key]
            obj[key]=x
            with self.assertRaises(ValueError):
                export(self.data)
            obj[key]=old

    def test_reflected(self):
        from schwinger_export import reflected, native
        self.data['observable']='reflected-scalar-word'
        self.word['insertions']=[['A','B','1/2',[0,0,0]]]
        plan=reflected(self.data,True)['prefix'][0]['queries']
        self.assertEqual([r[1] for r in plan[2]],['-1/2','5/2'])
        self.word.update(queries=plan,values=[[str(F(1,2**(i+1)))]*2 for i in range(6)])
        row=native(reflected(self.data))['levels'][0]['rows'][0]
        self.assertEqual(row[0],['1/192']*2)
        self.word['queries'][0][0][1]='0'
        with self.assertRaises(ValueError):
            reflected(self.data)

    def test_cli(self):
        import subprocess
        import sys
        import tempfile
        script = Path(__file__).with_name('infinite_cube.py')
        with tempfile.TemporaryDirectory() as folder:
            data = Path(folder)/'control.json'
            data.write_text(json.dumps(self.data))
            cmd = [sys.executable, str(script), 'schwinger-export', str(data)]
            report = json.loads(subprocess.check_output(cmd))
            bins = json.loads(subprocess.check_output(cmd+['--bins']))
            self.assertEqual(report['input_sha256'], bins['input_sha256'])
            self.assertEqual(bins['levels'][0]['degree'],4)
            for invalid in ({},dict(self.data,cut='1/0')):
                data.write_text(json.dumps(invalid))
                res = subprocess.run(cmd, capture_output=True, text=True)
                self.assertEqual(res.returncode,2)
                self.assertNotIn('Traceback',res.stderr)


if __name__=='__main__':
    unittest.main()
