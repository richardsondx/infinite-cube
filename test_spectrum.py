import unittest
import tempfile
import numpy as np
from scipy.linalg import eigh
from spectrum import model,spectrum,cube,packet_energy,write_batches

class Calibrations(unittest.TestCase):
    def test_electric_exact(self):
        for g, gap in [('SU2',3),('SU3',16/3)]:
            np.testing.assert_allclose(spectrum(g,4,1,0)['gap'],[gap,gap],atol=1e-13)

    def test_fusion_and_magnetic_positivity(self):
        for g in ['SU2','SU3']:
            rr,H,e,B=model(g,5,1,1)
            self.assertGreaterEqual(eigh(B,eigvals_only=True)[0],-1e-12)
            self.assertAlmostEqual(H[0,0],1)
            expected=[-.5] if g=='SU2' else [-1/6,-1/6]
            np.testing.assert_allclose(H[0,1:1+len(expected)],expected)

    def test_low_and_high_cut_calibration(self):
        for g in ['SU2','SU3']:
            for mag in [.5,2,8]:
                out=spectrum(g,3,1,mag)
                _,H,_,_=model(g,12,1,mag)
                known=eigh(H,subset_by_index=[0,1],eigvals_only=True)
                for value,key in [(known[0],'ground'),(known[1],'excited'),(known[1]-known[0],'gap')]:
                    lo,hi=out[key]
                    self.assertLessEqual(lo,value+1e-9)
                    self.assertLessEqual(value,hi+1e-9)

    def test_boundary_is_chart_and_free_calibration(self):
        np.testing.assert_allclose(cube([-1,0,1]),[-.5,0,.5])
        for u in ([1,0,0],[1,1,0],[1,1,1]):
            np.testing.assert_allclose(cube(np.array(u)*100000000),u,atol=1e-8)
        self.assertLess(packet_energy(1024,0),.006)
        self.assertGreaterEqual(packet_energy(1024,.25),.25)
        self.assertLess(packet_energy(1024,.25),.251)
        # Translate a finite-support sine packet and explicitly compute differences.
        L=8
        f=lambda i,j,k: np.prod(np.sin(np.pi*np.array([i,j,k])/(L+1))) if all(1<=s<=L for s in (i,j,k)) else 0.
        sample=np.array([[[f(i,j,k) for k in range(L+2)] for j in range(L+2)] for i in range(L+2)])
        verts=np.asarray(np.nonzero(sample)).T
        for off in ([0,0,0],[1000,0,0],[1000,1000,0],[1000,1000,1000]):
            state={tuple(v+off):sample[tuple(v)] for v in verts}
            D=0
            for axis in np.eye(3,dtype=int):
                edges=set(state)|{tuple(np.array(x)-axis) for x in state}
                D+=sum((state.get(tuple(np.array(x)+axis),0)-state.get(x,0))**2 for x in edges)
            self.assertAlmostEqual(np.sqrt(D/np.sum(sample**2)),packet_energy(L,0),places=12)

    def test_cli_batch_engine(self):
        with tempfile.TemporaryDirectory() as d:
            r=write_batches(d,47)
            self.assertEqual(r['gauge_states'],2048)
            self.assertEqual(r['plaquette_configs'],128)
            self.assertEqual(r['infinite_grid_controls'],108)
if __name__=='__main__':
    unittest.main()
