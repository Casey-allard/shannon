#!/usr/bin/env python3
"""Exact determination of alpha(C7 boxtimes C7) = max independent set in Z7^2.

Two independent exact methods:
  1. Exhaustive dynamic program over the 7 layers of the first coordinate.
     A code in Z7^2 is a tuple (S_0,...,S_6) of subsets of Z7 such that each
     S_i is independent in C7 and consecutive layers (cyclically) are
     cross-independent: no a in S_i, b in S_{i+1} with cyclic |a-b| <= 1.
     All 29 independent subsets of C7 are enumerated; the DP is exact integer.
  2. SciPy/HiGHS MILP on the 49-vertex conflict graph (binary variables,
     x_u + x_v <= 1 on every conflicting pair), exact optimality gap 0.
Both the optimal value and an explicit optimal witness are recorded and
independently checked by direct cyclic coordinate comparison.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d2_exact.py
"""
from pathlib import Path
import itertools
import json
import time

AGENT_DIR = Path(__file__).resolve().parent
D = 2


def cyc_conflict(a, b, d):
    """True iff a != b and every coordinate differs by <= 1 mod 7."""
    if a == b:
        return False
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(d))


def direct_independent(points, d):
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            if cyc_conflict(points[i], points[j], d):
                return False, (list(points[i]), list(points[j]))
    return True, None


def independent_subsets_of_C7():
    out = []
    for mask in range(1 << 7):
        S = [i for i in range(7) if mask >> i & 1]
        ok = True
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                if min((S[i] - S[j]) % 7, (S[j] - S[i]) % 7) <= 1:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(tuple(S))
    return out


def compatible(A, B):
    """Cross-independent: no a in A, b in B with cyclic distance <= 1."""
    for a in A:
        for b in B:
            if min((a - b) % 7, (b - a) % 7) <= 1:
                return False
    return True


def dp_exact():
    states = independent_subsets_of_C7()
    assert len(states) == 29
    compat = [[compatible(states[i], states[j]) for j in range(len(states))]
              for i in range(len(states))]
    n = len(states)
    best_val = -1
    best_chain = None
    # fix S_0 = s0 and run exact DP for S_1..S_6 with S_6 compatible with S_0
    for s0 in range(n):
        # dp[state] = (max size, predecessor chain list)
        dp = {s0: (len(states[s0]), [s0])}
        for layer in range(1, 7):
            ndp = {}
            for j in range(n):
                cand = None
                for i, (val, chain) in dp.items():
                    if compat[i][j]:
                        nv = val + len(states[j])
                        if cand is None or nv > cand[0]:
                            cand = (nv, chain + [j])
                if cand is not None:
                    ndp[j] = cand
            dp = ndp
        for j, (val, chain) in dp.items():
            if not compat[j][s0]:
                continue
            if val > best_val:
                best_val = val
                best_chain = chain
    pts = []
    for layer, si in enumerate(best_chain):
        for a in states[si]:
            pts.append((layer, a))
    pts = sorted(pts)
    return best_val, pts, len(states)


def milp_exact(time_limit=120.0):
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix

    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    rows = []
    cols = []
    vals = []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if cyc_conflict(verts[i], verts[j], 2):
                rows += [r, r]
                cols += [i, j]
                vals += [1.0, 1.0]
                r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, n)).tocsr()
    c = -np.ones(n)
    t0 = time.time()
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.ones(r)),
               options={"mip_rel_gap": 0.0, "time_limit": time_limit})
    dt = time.time() - t0
    x = np.rint(res.x).astype(int).tolist() if res.x is not None else None
    pts = [verts[i] for i in range(n) if x is not None and x[i] == 1]
    return {
        "status": int(res.status), "message": str(res.message),
        "fun": float(res.fun) if res.fun is not None else None,
        "M": int(round(-res.fun)) if res.fun is not None else None,
        "n_vertices": n, "n_conflict_edges": r,
        "seconds": round(dt, 4),
        "points": pts,
        "mip_gap": float(res.mip_gap) if getattr(res, "mip_gap", None) is not None else None,
        "mip_node_count": int(res.mip_node_count) if getattr(res, "mip_node_count", None) is not None else None,
    }


def main():
    t0 = time.time()
    dp_val, dp_pts, n_states = dp_exact()
    dp_ok, dp_pair = direct_independent(dp_pts, 2)
    print("DP exact alpha(C7^2) =", dp_val, "n_states", n_states,
          "witness", len(dp_pts), "independent", dp_ok)
    milp = milp_exact()
    print("MILP:", {k: milp[k] for k in ("status", "message", "M", "seconds", "mip_gap")})
    milp_ok, milp_pair = direct_independent(milp["points"], 2)
    print("MILP witness size", len(milp["points"]), "independent", milp_ok)
    agree = (dp_val == milp["M"])
    print("DP == MILP:", agree)

    result = {
        "agent": "qd-p3-w16", "pod": "pod3_lower_bound",
        "question": "Is alpha(C7 boxtimes C7) equal to 10 or 11?",
        "answer": {"alpha_C7_squared": dp_val, "is_10": dp_val == 10, "is_11": dp_val == 11,
                   "methods_agree": agree},
        "dp": {"M": dp_val, "witness_points": [list(p) for p in dp_pts],
               "independent_subsets_C7_count": n_states,
               "witness_independent": dp_ok, "witness_conflict": dp_pair,
               "proof": "exact exhaustive DP over 29 independent C7 layer subsets x 7 cyclic layers"},
        "milp": {**{k: v for k, v in milp.items() if k != "points"},
                 "witness_points": [list(p) for p in milp["points"]],
                 "witness_independent": milp_ok, "witness_conflict": milp_pair},
        "seconds_total": round(time.time() - t0, 3),
    }
    (AGENT_DIR / "d2_exact_results.json").write_text(json.dumps(result, indent=1) + "\n")
    # Save canonical witness JSON in campaign discrete_z7 format (informational).
    wit = {
        "witness_id": "qd-p3-w16-d2-M%d-exact-v1" % dp_val,
        "kind": "discrete_z7",
        "d": 2,
        "claimed_M": dp_val,
        "points": [list(p) for p in dp_pts],
        "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w16",
                   "method": "exact exhaustive DP over C7 layers; cross-checked by HiGHS MILP (optimum 10)"},
        "notes": "Optimal maximum independent set of C7 boxtimes C7; alpha = 10, so 11 is impossible.",
    }
    (AGENT_DIR / "witness_d2_M10.json").write_text(json.dumps(wit, indent=1) + "\n")
    print("wrote d2_exact_results.json and witness_d2_M10.json")


if __name__ == "__main__":
    main()
