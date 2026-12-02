import copy
import json
import random
import subprocess
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

import bridge

ROOT=Path(__file__).resolve().parents[1]


def load(name):
    return json.loads((ROOT/"examples"/(name+".json")).read_text())


class Pipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base=load("dimension_to_forecast")
        cls.result=bridge.run(cls.base)

    def test_end_to_end(self):
        a=self.result
        self.assertEqual(a["support"]["status"],"conditional_bound")
        self.assertFalse(a["support"]["true_dimension_certified"])
        self.assertLessEqual(Q(a["support"]["hausdorff_upper"]),Q(1,8))
        self.assertEqual(a["dimension"]["dimension_proposal"],1)
        self.assertEqual(a["recovery"]["state"],["1","0"])
        self.assertEqual(a["recovery"]["endpoint"],1)
        self.assertEqual(a["recovery"]["predictions"][0]["absolute_epoch"],2)
        self.assertEqual(a["recovery"]["predictions"][2]["radius_linf"],"109/2500")
        self.assertEqual(a["recovery"]["first_withheld_lead"],4)

    def test_same_count_different_outcomes(self):
        fail=bridge.run(load("same_count_abstain"))
        ok=bridge.run(load("quarter_repeat_pass"))
        self.assertEqual(fail["dimension"],ok["dimension"])
        self.assertEqual(fail["support"],ok["support"])
        self.assertEqual(fail["recovery"]["reason"],"no_positive_mask_separation")
        self.assertEqual(ok["recovery"]["state"],["4/5","-3/5"])
        self.assertEqual(ok["recovery"]["first_withheld_lead"],6)
        self.assertEqual({x["minimum_scalar_count"] for x in ok["design"]},{2})
        self.assertFalse(ok["design"][0]["meets_heuristic_count"])
        self.assertGreater(Q(ok["design"][0]["worst_mask_c_lower"]),0)

    def test_all_erased(self):
        self.assertEqual(bridge.run({"linear_model":self.base["linear_model"],
                         "window":[{"indices":[],"values":[]}]})["recovery"]["reason"],
                         "all_observations_erased")

    def test_empty_epoch_inside_window(self):
        cfg=copy.deepcopy(self.base["linear_model"])
        cfg["step_matrix"]=[[2,0],[0,3]]
        w=[{"indices":[0],"values":[1]},{"indices":[],"values":[]},{"indices":[1],"values":[9]}]
        self.assertEqual(bridge.reconstruct(cfg,w)["state"],["4","9"])

    def test_reject_bad_input(self):
        cfg=self.base["linear_model"]
        for w in [[{"indices":[0,0],"values":[1,1]}],
                  [{"indices":[],"values":[1]}], [{"indices":[0],"values":[0.1]}]]:
            with self.assertRaises(ValueError):
                bridge.reconstruct(cfg,w)
        with self.assertRaises(ValueError):
            bridge.setup(dict(cfg,step_matrix=[[1,2],[2,4]]))

    def test_missing_bounds(self):
        req=copy.deepcopy(self.base)
        req["circle_support"].pop("fill_radius")
        req["linear_model"].pop("observation_noise_l2")
        r=bridge.run(req)
        self.assertEqual(r["support"]["reason"],"no_external_latent_fill_radius")
        self.assertEqual(r["dimension"]["status"],"diagnostic")
        self.assertEqual(r["recovery"]["reason"],"missing_observation_noise_l2")
        c={k:v for k,v in self.base["linear_model"].items() if k!="step_error_linf"}
        self.assertEqual(bridge.reconstruct(c,self.base["window"])["forecast_status"],"abstain")

    def test_supplied_noise_and_model_bounds(self):
        cfg=copy.deepcopy(self.base["linear_model"])
        cfg.update(observation_noise_l2="1/100",terminal_map_error_l2=0,
                   step_error_linf="1/100",horizon=4,tolerance_linf=2)
        w=copy.deepcopy(self.base["window"])
        w[0]["values"]=["61/100"]
        w[1]["values"]=["0"]
        r=bridge.reconstruct(cfg,w)
        true=[Q(1),Q(0)]
        err2=sum((Q(z)-t)**2 for z,t in zip(r["state"],true))
        self.assertLessEqual(err2,Q(r["state_l2_upper"])**2)
        A=bridge.matrix(cfg["step_matrix"])
        for pred in r["predictions"]:
            true=[z+Q(1,100) for z in bridge.matvec(A,true)]
            self.assertLessEqual(max(abs(Q(z)-t) for z,t in zip(pred["center"],true)),
                                 Q(pred["radius_linf"]))

    def test_gaussian_budget_arithmetic(self):
        rng=random.Random(61)
        data=[[[str(Q(round(rng.gauss(0,.01)*10**6),10**6)) for _ in range(2)]
                for _ in range(4)] for _ in range(32)]
        x,y=bridge.group_means(data)
        cfg={"noise_model":"iid_isotropic_gaussian","recording_l2_bound":"1/1000000",
             "variance_tail_exponent":6,"max_noise_tail_exponent":14}
        a,risk,kind=bridge.means_and_noise(x,y,cfg)
        self.assertGreater(a,0)
        self.assertEqual(risk,Q(1,64)+Q(64,2**14))
        self.assertEqual(kind,"conditional_gaussian_repeats")
        self.assertGreater(bridge.means_and_noise(x,y,dict(cfg,recording_l2_bound="1/10"))[0],a)

    def test_repeats_without_support_model(self):
        d=bridge.run({"repeats":self.base["repeats"]})
        self.assertEqual(d["dimension"]["dimension_proposal"],1)
        self.assertEqual(d["support"]["status"],"abstain")
        self.assertEqual(d["recovery"]["reason"],"no_state_map_or_step_model")

    def test_cli(self):
        p=subprocess.run([sys.executable,"bridge.py","examples/dimension_to_forecast.json"],
                         cwd=ROOT,check=True,text=True,capture_output=True)
        self.assertEqual(json.loads(p.stdout),self.result)


if __name__=="__main__":
    unittest.main()
