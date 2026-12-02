"""Conservative MH → masked delay reconstruction reference, Python 3.10+."""
import argparse
import json
import math
import statistics
from fractions import Fraction as Q
from pathlib import Path


def rational(x):
    if type(x) not in (int, str, Q):
        raise ValueError("Exact quantities must be JSON integers or rational strings")
    return Q(x)


def nonnegative(x):
    q = rational(x)
    if q < 0:
        raise ValueError("Bounds must be nonnegative")
    return q


def dim_proposal(points, radii, min_neighbors=12):
    """Two-scale small-ball slope; no confidence or consistency is asserted here."""
    if not points:
        return {"status": "abstain", "reason": "no_dimension_sample"}
    p = [tuple(float(rational(v)) for v in x) for x in points]
    q = len(p[0])
    rs = [float(nonnegative(r)) for r in radii]
    if (not q or any(len(x) != q for x in p) or len(rs) < 2 or rs[0] <= 0
            or any(a >= b for a, b in zip(rs, rs[1:])) or type(min_neighbors) is not int
            or min_neighbors < 1 or not all(math.isfinite(r) for r in rs)):
        raise ValueError("Invalid dimensions or radius protocol")
    anchor_ids = range(0, len(p), max(1, math.ceil(len(p) / 64)))
    by_scale = [[] for _ in rs[1:]]
    for i in anchor_ids:
        ds = [math.dist(p[i], x) for j, x in enumerate(p) if i != j]
        ns = [sum(d <= r for d in ds) for r in rs]
        for idx, (a, b) in enumerate(zip(ns, ns[1:])):
            if min_neighbors <= a < b:
                by_scale[idx].append(math.log(b / a) / math.log(rs[idx+1] / rs[idx]))
    med = [statistics.median(s) if len(s) >= 5 else None for s in by_scale]
    out = {"scale_medians": med, "eligible_anchors": list(map(len, by_scale))}
    if None in med:
        return dict(out, status="abstain", reason="insufficient_multiscale_neighbors")
    proposed = [min(q, max(1, round(m))) for m in med]
    if len(set(proposed)) != 1:
        return dict(out, status="abstain", reason="scale_disagreement")
    return dict(out, status="diagnostic", dimension_proposal=proposed[0],
                design_count_heuristic=2*proposed[0]+1)


def sqrt_up(x, bits=32):
    if x < 0:
        raise ValueError("Negative radicand")
    scale = 1 << bits
    num = x.numerator*scale**2
    lo = math.isqrt(num//x.denominator)
    return Q(lo if lo*lo*x.denominator == num else lo+1, scale)


def group_means(data):
    if not data:
        return [], []
    k = len(data[0])
    if k < 1 or any(len(g) != k for g in data):
        raise ValueError("Repeat counts must be common and positive")
    q = len(data[0][0])
    if not q or any(len(row) != q for g in data for row in g):
        raise ValueError("Measurement vectors must have common positive dimension")
    x = [[[rational(v) for v in row] for row in g] for g in data]
    return x, [tuple(sum(row[j] for row in g)/k for j in range(q)) for g in x]


def means_and_noise(x, y, cfg):
    n, k = len(x), len(x[0])
    if len(y[0]) != 2:
        raise ValueError("Circle verifier expects two observation coordinates")
    if "mean_noise_bound" in cfg:
        return nonnegative(cfg["mean_noise_bound"]), Q(0), "supplied_deterministic_mean_bound"
    if cfg.get("noise_model") != "iid_isotropic_gaussian" or k < 2:
        return None, None, "no_valid_noise_contract"
    if "recording_l2_bound" not in cfg:
        return None, None, "missing_recording_bound"
    rho = nonnegative(cfg["recording_l2_bound"])
    m, b = cfg["variance_tail_exponent"], cfg["max_noise_tail_exponent"]
    if any(type(z) is not int or not 1 <= z <= 256 for z in (m, b)):
        raise ValueError("Gaussian tail exponents must be integers in [1,256]")
    nu = 2*n*(k-1)
    denom = nu-2*sqrt_up(Q(nu*m))
    risk = Q(1, 2**m)+Q(2*n, 2**b)
    if denom <= 0 or risk >= 1:
        return None, None, "insufficient_calibration_budget"
    residual = sum((row[j]-mu[j])**2 for g,mu in zip(x,y) for row in g for j in range(2))
    error = rho*sqrt_up(Q(n*k))
    U = (sqrt_up(residual)+error)**2/denom
    return sqrt_up(4*b*U/k)+rho, risk, "conditional_gaussian_repeats"


def nearer_bound(point, choices):
    # Drop square root until the best squared distance is found.
    return sqrt_up(min(sum((x-y)**2 for x,y in zip(point,row)) for row in choices))


def support_witness(data, cfg):
    """Fixed unit-circle witness in observation space; never implies true support is a circle."""
    x,y=group_means(data)
    if not cfg or not x:
        return {"status":"abstain", "reason":"no_circle_certificate_inputs"}, y
    a,risk,source = means_and_noise(x,y,cfg)
    if a is None:
        return {"status":"abstain","reason":source}, y
    if "fill_radius" not in cfg:
        return {"status":"abstain","reason":"no_external_latent_fill_radius"}, y
    h = nonnegative(cfg["fill_radius"])
    if "fill_failure_bound" not in cfg:
        return {"status":"abstain","reason":"no_external_fill_failure_budget"}, y
    risk += nonnegative(cfg["fill_failure_bound"])
    if risk >= 1:
        return {"status":"abstain","reason":"total_failure_budget_vacuous"}, y
    k = cfg.get("circle_net_steps", 16)
    if type(k) is not int or not 1 <= k <= 256:
        raise ValueError("circle_net_steps must be an integer in [1,256]")
    net = set()
    for i in range(k+1):
        t=Q(i,k)
        u,v=(1-t*t)/(1+t*t),2*t/(1+t*t)
        net.update(((u,v),(-v,u),(-u,-v),(v,-u)))
    forward = max(nearer_bound(z,net) for z in y)
    reverse = max(nearer_bound(z,y) for z in net)+Q(1,k)
    radius = h+a+max(forward,reverse)
    limit = nonnegative(cfg["max_hausdorff_radius"])
    return {"status":"conditional_bound" if radius <= limit else "abstain",
            "reason":None if radius <= limit else "hausdorff_tolerance_exceeded",
            "target":"observation_support_to_fixed_unit_circle", "noise_contract":source,
            "noise_upper":str(a), "latent_fill_upper":str(h),
            "observed_to_witness_upper":str(forward), "witness_to_observed_upper":str(reverse),
            "hausdorff_upper":str(radius), "failure_budget_upper":str(risk),
            "witness_dimension":1, "true_dimension_certified":False}, y


def matvec(a,x):
    return [sum(v*w for v,w in zip(row,x)) for row in a]


def transpose(a):
    return list(zip(*a))


def matmul(a,b):
    return [matvec(transpose(b),row) for row in a]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def solve(a,b):
    """Exact Gauss-Jordan solve; inputs are square and b is one vector."""
    n=len(b)
    rows=[list(row)+[v] for row,v in zip(a,b)]
    for j in range(n):
        p=next((i for i in range(j,n) if rows[i][j]),None)
        if p is None:
            return None
        rows[j],rows[p]=rows[p],rows[j]
        z=rows[j][j]
        rows[j]=[v/z for v in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                z=rows[i][j]
                rows[i]=[a-z*b for a,b in zip(rows[i],rows[j])]
    return [r[-1] for r in rows]


def gram_pd_minus(g,c2):
    """Exact positive-definiteness test via symmetric Schur pivots."""
    d=len(g)
    w=[[g[i][j]-(c2 if i==j else 0) for j in range(d)] for i in range(d)]
    for j in range(d):
        p=w[j][j]
        if p<=0:
            return False
        for i in range(j+1,d):
            for k in range(j+1,d):
                w[i][k]-=w[i][j]*w[j][k]/p
    return True


def lower_separation(B,d):
    if len(B)<d:
        return Q(0)
    bt=transpose(B)
    gram=[[dot(u,v) for v in bt] for u in bt]
    if not gram_pd_minus(gram,Q(0)):
        return Q(0)
    lo,hi=Q(0),min(sum(map(abs,v)) for v in bt)
    for _ in range(32):
        m=(lo+hi)/2
        if gram_pd_minus(gram,m*m):
            lo=m
        else:
            hi=m
    return lo


def matrix(a,w=None):
    a=[[rational(v) for v in row] for row in a]
    if not a or not a[0] or any(len(row)!=len(a[0]) for row in a):
        raise ValueError("Matrix must be rectangular and nonempty")
    if w is not None and any(len(row)!=w for row in a):
        raise ValueError("Matrix state dimension mismatch")
    return a


def setup(cfg):
    A=matrix(cfg["step_matrix"])
    d=len(A)
    if any(len(row)!=d for row in A) or d>16:
        raise ValueError("Expected a square step matrix in state dimension 1..16")
    H=matrix(cfg["sensor_matrix"],d)
    inv=transpose([solve(A,[Q(i==j) for i in range(d)]) or []
                   for j in range(d)])
    if not inv:
        raise ValueError("Nominal step matrix must be invertible")
    return A,H,inv,d


def observation_rows(mask,H,inv,d):
    l=len(mask)
    ih=[[Q(i==j) for j in range(d)] for i in range(d)]
    tables=[ih]
    for _ in range(l-1):
        tables.append(matmul(tables[-1],inv))
    out=[]
    for t,ids in enumerate(mask):
        if len(set(ids))!=len(ids) or any(type(i) is not int or not 0<=i<len(H) for i in ids):
            raise ValueError("Mask entries must be distinct and valid zero-based sensor indices")
        out.extend(matmul([H[i] for i in ids],tables[l-1-t]))
    return out


def design(cfg,bank,proposal):
    if not bank:
        return []
    _,H,inv,d=setup(cfg)
    out=[]
    for spec in bank:
        fn=spec["masks"]
        if not fn or any(not m or not m[-1] for m in fn):
            raise ValueError("Every prospective mask schedule must end in a reading")
        c=min(lower_separation(observation_rows(m,H,inv,d),d) for m in fn)
        count=min(sum(map(len,m)) for m in fn)
        hint=proposal.get("design_count_heuristic")
        out.append({"name":spec["name"],"worst_mask_c_lower":str(c),
                    "minimum_scalar_count":count,"meets_heuristic_count":None if hint is None else count>=hint})
    return sorted(out,key=lambda r:rational(r["worst_mask_c_lower"]),reverse=True)


def reconstruct(cfg,window):
    if any(len(row["indices"])!=len(row["values"]) for row in window):
        raise ValueError("Indices and values must have equal lengths")
    valid=[t for t,m in enumerate(window) if m["indices"]]
    if not valid:
        return {"status":"abstain","reason":"all_observations_erased","predictions":[]}
    A,H,inv,d=setup(cfg)
    end=valid[-1]
    ys=[rational(v) for row in window for v in row["values"]]
    B=observation_rows([r["indices"] for r in window[:end+1]],H,inv,d)
    c=lower_separation(B,d)
    if not c:
        return {"status":"abstain","reason":"no_positive_mask_separation","endpoint":end,"predictions":[]}
    for name in ("observation_noise_l2","terminal_map_error_l2"):
        if name not in cfg:
            return {"status":"abstain","reason":"missing_"+name,"endpoint":end,"predictions":[]}
    eta,beta=[nonnegative(cfg[name]) for name in ("observation_noise_l2","terminal_map_error_l2")]
    bt=transpose(B)
    state=solve([[dot(u,v) for v in bt] for u in bt],matvec(bt,ys))
    res=sqrt_up(sum((a-b)**2 for a,b in zip(matvec(B,state),ys)))
    radius=(res+eta+beta)/c
    out={"status":"conditional_bound","endpoint":end,"c_lower":str(c),
         "state":[str(v) for v in state],"state_l2_upper":str(radius),"predictions":[]}
    if "step_error_linf" not in cfg or "tolerance_linf" not in cfg:
        return dict(out,forecast_status="abstain",forecast_reason="missing_forecast_bounds")
    step_error,tol=map(nonnegative,(cfg["step_error_linf"],cfg["tolerance_linf"]))
    l=max(sum(map(abs,row)) for row in A)
    horizon=cfg.get("horizon",0)
    if type(horizon) is not int or not 0<=horizon<=128:
        raise ValueError("horizon must be an integer in [0,128]")
    for t in range(1,horizon+1):
        radius=l*radius+step_error
        if radius>tol:
            return dict(out,forecast_status="abstain_after_prefix",
                        first_withheld_lead=t, first_withheld_bound=str(radius))
        state=matvec(A,state)
        out["predictions"].append({"lead":t,"absolute_epoch":end+t,
                                   "center":[str(v) for v in state],"radius_linf":str(radius)})
    return dict(out,forecast_status="conditional_bound" if horizon else "not_requested")


def run(req):
    support,y=support_witness(req.get("repeats",[]),req.get("circle_support"))
    points=req.get("dimension_points",y)
    dim=dim_proposal(points,req.get("radii",["1/4","1/2","3/4"]),req.get("min_neighbors",12))
    cfg=req.get("linear_model")
    if cfg is None:
        design_results=[]
        recovery={"status":"abstain","reason":"no_state_map_or_step_model","predictions":[]}
    else:
        design_results=design(cfg,req.get("design_bank",[]),dim)
        recovery=reconstruct(cfg,req.get("window",[]))
    return {"support":support,"dimension":dim,"design":design_results,"recovery":recovery,
            "assumptions_not_verified_from_data":True}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("request",type=Path)
    cli.add_argument("--output",type=Path)
    args=cli.parse_args()
    try:
        out=json.dumps(run(json.loads(args.request.read_text(encoding="utf-8"))),
                       ensure_ascii=False,indent=2,allow_nan=False)+"\n"
        if args.output:
            args.output.write_text(out,encoding="utf-8")
        else:
            print(out,end="")
    except (ValueError,KeyError,IndexError,TypeError,ArithmeticError) as e:
        cli.exit(2,f"Invalid request: {e}\n")


if __name__=="__main__":
    main()
