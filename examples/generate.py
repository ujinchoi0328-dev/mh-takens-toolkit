"""Deterministic exact fixtures, independent of any unpublished data."""
import json
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent


def encode(v):
    return str(v) if isinstance(v,Q) else v


def circle(k):
    points = set()
    for i in range(k+1):
        t = Q(i,k)
        x,y = (1-t*t)/(1+t*t),2*t/(1+t*t)
        points.update(((x,y),(-y,x),(-x,-y),(y,-x)))
    return sorted(points)


def common():
    return {"repeats":[[list(z),list(z)] for z in circle(64)],
            "radii":["1/4","1/2","3/4"],
            "circle_support":{"mean_noise_bound":0,"fill_radius":"1/64",
                              "fill_failure_bound":0,"circle_net_steps":16,
                              "max_hausdorff_radius":"1/8"}}


def write_fixtures(dest=HERE):
    for name,second,mode in (("dimension_to_forecast",1,"regular"),("same_count_abstain",1,"quarter"),
                             ("quarter_repeat_pass",0,"quarter")):
        req=common()
        if mode=="regular":
            A=[["3/5","4/5"],["-4/5","3/5"]]
            val=0
        else:
            A=[[0,1],[-1,0]]
            val="-3/5" if second else "4/5"
        req["window"]=[{"indices":[0],"values":["3/5"]},
                       {"indices":[second],"values":[val]},
                       {"indices":[],"values":[]}]
        req["linear_model"]={"step_matrix":A,"sensor_matrix":[[1,0],[0,1]],
                             "observation_noise_l2":0,"terminal_map_error_l2":0,
                             "step_error_linf":"1/100","tolerance_linf":"1/20","horizon":8}
        req["design_bank"]=[{"name":"same", "masks":[[[0],[0]],[[1],[1]]]},
                            {"name":"switched", "masks":[[[0],[1]],[[1],[0]]]}]
        (dest/f"{name}.json").write_text(json.dumps(req,default=encode,separators=(",",":"))+"\n")


if __name__=="__main__":
    write_fixtures()
