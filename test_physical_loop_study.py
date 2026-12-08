import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from physical_loop_study import adjacent_refinement_checks, audit_direction, plan_study, run_study

HERE=Path(__file__).parent
SMOKE=HERE/"examples/physical-loop-smoke.json"


class PhysicalLoopStudy(unittest.TestCase):
    def setUp(self):
        self.cfg=json.loads(SMOKE.read_text())

    def test_matched_shapes_paths_products_times(self):
        plan,jobs=plan_study(self.cfg)
        self.assertEqual(plan["physical_lags"],["0","0","1"])
        self.assertEqual([p["time_lags_sites"] for p in plan["grids"]],[[0,0,1],[0,0,2]])
        self.assertEqual([p["geometry"]["xy"]["sides_cells"] for p in plan["grids"]],[[1,1],[2,2]])
        self.assertEqual([j["family"][0].total_steps for j in jobs],[4,8])
        self.assertEqual([j["family"][2].total_steps for j in jobs],[8,16])
        self.assertEqual(jobs[0]["family_names"],jobs[1]["family_names"])
        self.assertNotEqual(jobs[0]["seed"],jobs[1]["seed"])

    def test_offsets_and_prefilter(self):
        self.cfg["physical_extents"]=["8","4","4","4"]
        self.cfg["origin"]=["1","0","0"]
        self.cfg["loops"]["xy"]["offset"]=["0","1","0"]
        self.cfg["prefilter"]="1"
        p,j=plan_study(self.cfg)
        self.assertEqual(p["physical_lags"],["0","2","3"])
        self.assertEqual([g["origin_cells"] for g in p["grids"]],[[1,0,0],[2,0,0]])
        self.assertEqual([x["family"][0].total_steps for x in j],[6,12])

    def test_refuses_rounding_wrapping_and_invalid_refinement(self):
        for key,value,msg in (("tau","3/2","exact multiple"),("prefilter","1/2","prefilter"),
                              ("origin",[1,0,0],"wrapping")):
            c=copy.deepcopy(self.cfg)
            c[key]=value
            with self.assertRaisesRegex(ValueError,msg):
                plan_study(c)
        with self.assertRaisesRegex(ValueError,"coarse-to-fine"):
            plan_study(dict(self.cfg,grids=self.cfg["grids"][::-1]))
        for sides,msg in ((["1/2","1"],"exact multiple"),(["2","1"],"wrapping")):
            c=copy.deepcopy(self.cfg)
            c["loops"]["xy"]["sides"]=sides
            with self.assertRaisesRegex(ValueError,msg):
                plan_study(c)

    def test_directional_settings(self):
        c=copy.deepcopy(self.cfg)
        c["grids"][1]={"spacing_temporal":1,"spacing_spatial":"1/2",
                       "beta_temporal":"5/2","beta_spatial":"1/2"}
        p,j=plan_study(c)
        self.assertEqual(p["grids"][1]["time_lags_sites"],[0,0,1])
        self.assertEqual(j[1]["shape"],(4,4,4,4))
        self.assertEqual(j[1]["beta_temporal"],2.5)

    @staticmethod
    def record(i,d,lag):
        return {"raw_mean":[0,0],"seed":i,
                "raw_lag_matrices":[[[d,0],[0,d]],[[d,0],[0,d]],[[lag,0],[0,0.4]]]}

    def test_resolved_unresolved_and_independent_refinement(self):
        records=[self.record(i,1,.95+.01*i) for i in range(4)]
        a=audit_direction(records,np.array([1,0]),.75,2)
        self.assertIn("violation",a["status"])
        b=audit_direction([self.record(i,(-1)**i,.1) for i in range(4)],np.array([1,0]),.75,2)
        self.assertIsNone(b["holdout_ratio"])
        self.assertEqual(b["status"],"inconclusive")
        cmp=adjacent_refinement_checks([a,a,b],2)
        self.assertAlmostEqual(cmp[0]["ratio_change"],0)
        self.assertIsNone(cmp[1]["sensitivity_range"])

    def test_chooses_only_training_outputs_then_freezes(self):
        opts=[{"coefficients":[1,0],"train_max_generalized_rayleigh":.9},
              {"coefficients":[0,1],"train_max_generalized_rayleigh":.8}]
        p,_=plan_study(self.cfg)
        def synthetic(sign):
            return [dict(word_labels=["real:a","real:b"],time_lags_sites=g["time_lags_sites"],
                         chain_records=[self.record(100*j+k,1,.4+sign*k*.01)
                                        for k in range(8)],heldout_witness=w)
                    for j,(w,g) in enumerate(zip(opts,p["grids"]))]
        with patch("physical_loop_study.run_word_study",side_effect=synthetic(1)):
            a=run_study(self.cfg)["frozen_common_direction"]
        with patch("physical_loop_study.run_word_study",side_effect=synthetic(-1)):
            b=run_study(self.cfg)["frozen_common_direction"]
        self.assertEqual(a["coefficients"],b["coefficients"])
        self.assertEqual(a["source_grid"],0)
        self.assertNotEqual(a["by_grid"][1]["holdout_ratio"],b["by_grid"][1]["holdout_ratio"])
        self.assertEqual(a["by_grid"][1]["holdout_seed_ids"],[104,105,106,107])

    def test_cli_real_two_grid_run(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)/"out.json"
            returned=subprocess.check_output([sys.executable,"infinite_cube.py","physical-loop-study",
                                               str(SMOKE),"--out",str(out)],cwd=HERE,text=True)
            r=json.loads(returned)
            self.assertEqual(json.loads(out.read_text()),r)
            self.assertEqual(len(r["feature_labels"]),3)
            self.assertEqual(np.shape(r["grids"][0]["Gtau"]),(3,3))
            self.assertEqual(np.shape(r["grids"][1]["holdout_Gtau"]),(3,3))
            self.assertIsNotNone(r["frozen_common_direction"])
            self.assertIn("No coverage guarantee",r["uncertainty"])
            self.assertNotEqual(r["grids"][0]["chain_records"][0]["seed"],
                                r["grids"][1]["chain_records"][0]["seed"])
