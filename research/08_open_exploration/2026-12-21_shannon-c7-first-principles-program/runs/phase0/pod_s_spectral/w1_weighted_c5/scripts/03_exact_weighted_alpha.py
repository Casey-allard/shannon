"""03_exact_weighted_alpha.py -- exact weighted independence numbers of
P*^m = C5[q]^{boxtimes m}, q=(359,19,8,8,348), for m=1,2,3.

The weighted independence number of the blow-up C5[q]^m is
  alpha_w(m) = max { sum_{x in S} prod_t q_{x_t} : S independent in C5^{boxtimes m} }.
m=1 and m=2 are enumerated exhaustively; m=3 is solved by HiGHS MILP
(scipy.optimize.milp) and the returned witness is re-checked in exact Python
integer arithmetic.  The MILP dual bound is recorded.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import itertools
import json
import os

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
Q = [359, 19, 8, 8, 348]


def adjacent(a, b):
    if a == b:
        return False
    for x, y in zip(a, b):
        d = (x - y) % 5
        if d not in (0, 1, 4):
            return False
    return True


def vertices(m):
    return list(itertools.product(range(5), repeat=m))


def weights(m, q=Q):
    return [int(np.prod([q[x] for x in v])) for v in vertices(m)]


def weight_set(S, m, q=Q):
    vs = {tuple(v) for v in S}
    # recompute from scratch to avoid trusting caller weights
    return sum(int(np.prod([q[x] for x in tuple(v)])) for v in S)


def independent(S):
    S = [tuple(v) for v in S]
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if adjacent(S[i], S[j]):
                return False
    return True


def exact_m1(q=Q):
    # independent sets of C5: all subsets of size <=2 with no adjacent pair
    V = list(range(5))
    best = (0, ())
    for r in range(0, 3):
        for S in itertools.combinations(V, r):
            ok = all((a - b) % 5 not in (1, 4) for a, b in itertools.combinations(S, 2))
            if ok:
                w = sum(q[i] for i in S)
                if w > best[0]:
                    best = (w, S)
    return best


def exact_m2(q=Q):
    V = vertices(2)
    W = weights(2, q)
    best = (0, ())
    # alpha(C5^2)=5: enumerate independent sets of size <=5 recursively
    n = len(V)
    maxsize = 5

    def rec(start, chosen, forbidden):
        nonlocal best
        w = sum(W[i] for i in chosen)
        if w > best[0]:
            best = (w, tuple(V[i] for i in chosen))
        if len(chosen) == maxsize:
            return
        for i in range(start, n):
            if forbidden[i]:
                continue
            # choose i, forbid its neighbours among later vertices
            nf = forbidden[:]
            for j in range(i + 1, n):
                if adjacent(V[i], V[j]):
                    nf[j] = True
            rec(i + 1, chosen + [i], nf)

    rec(0, [], [False] * n)
    return best


def milp_m(m, q=Q, time_limit=None):
    V = vertices(m)
    n = len(V)
    W = np.array(weights(m, q), dtype=float)
    rows = []
    cols = []
    data = []
    rhs = []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if adjacent(V[i], V[j]):
                rows += [r, r]
                cols += [i, j]
                data += [1.0, 1.0]
                rhs.append(1.0)
                r += 1
    A = lil_matrix((r, n))
    for rr, cc, dd in zip(rows, cols, data):
        A[rr, cc] = dd
    A = A.tocsr()
    cons = LinearConstraint(A, -np.inf, np.array(rhs))
    integrality = np.ones(n)
    bounds = Bounds(0, 1)
    res = milp(c=-W, integrality=integrality, bounds=bounds, constraints=cons,
               options={"time_limit": time_limit, "mip_rel_gap": 0.0} if time_limit else {"mip_rel_gap": 0.0})
    S = [V[i] for i in range(n) if res.x is not None and res.x[i] > 0.5]
    return {
        "status": int(res.status),
        "message": res.message,
        "objective": None if res.fun is None else float(-res.fun),
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(-res.mip_dual_bound),
        "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "S": S,
    }


def main():
    out = {}
    w1, s1 = exact_m1()
    out["m1"] = {"alpha_w": w1, "witness": s1, "exhaustive": True}
    print("m=1 exact:", out["m1"])

    w2, s2 = exact_m2()
    assert independent(s2) and weight_set(s2, 2) == w2
    out["m2"] = {"alpha_w": w2, "witness": s2, "exhaustive": True,
                 "witness_verified": True}
    print("m=2 exact:", w2, "witness verified; root=", w2 ** 0.5)

    for m in [2, 3]:
        r = milp_m(m)
        S = r.pop("S")
        ok = independent(S)
        exact_w = weight_set(S, m) if ok else None
        r.update({"m": m, "witness": S, "witness_independent": ok,
                  "witness_weight_exact": exact_w,
                  "witness_size": len(S)})
        out[f"milp_m{m}"] = r
        print(f"m={m} MILP status={r['status']} obj={r['objective']} dual_bound={r['mip_dual_bound']} "
              f"gap={r['mip_gap']} exact_witness_weight={exact_w} size={len(S)}")

    out["q"] = Q
    out["|q|"] = sum(Q)
    out["q_normalized"] = [x / sum(Q) for x in Q]
    theta = 367.588557738870
    out["theta_w"] = theta
    alpha = {1: out["m1"]["alpha_w"], 2: out["m2"]["alpha_w"],
             3: out["milp_m3"]["witness_weight_exact"] or out["milp_m3"]["objective"]}
    out["rates"] = {}
    for m, a in alpha.items():
        rate = a ** (1.0 / m)                 # per 5-letter block
        rate_c7 = a ** (1.0 / (5.0 * m))      # per C7 coordinate
        out["rates"][str(m)] = {
            "alpha_w": a,
            "rate_per_block": rate,
            "rate_per_C7_coordinate": rate_c7,
            "share_rate_over_theta_w": rate / theta,
            "share_mass_over_theta_w_pow_m": a / (theta ** m),
        }
    # C23 threshold 367.549380 per 5-letter block -> root (367.549380)^(1/5)
    c23_5 = 3.2588407547461085 ** 5
    out["thresholds"] = {
        "C23_root": 3.2588407547461085,
        "C23_fifth_power": c23_5,
        "theta_fifth_power": theta,
        "needed_share_for_C23": c23_5 / theta,
        "alpha3_rate_share_over_theta_w": alpha[3] ** (1.0 / 3) / theta,
        "alpha3_rate_per_block": alpha[3] ** (1.0 / 3),
        "alpha3_mass_share_over_theta_w_pow_3": alpha[3] / (theta ** 3),
    }
    print("summary:", json.dumps(out["rates"], indent=1))
    print("thresholds:", out["thresholds"])

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "03_exact_weighted_alpha.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", os.path.join(OUT, "03_exact_weighted_alpha.json"))


if __name__ == "__main__":
    main()
