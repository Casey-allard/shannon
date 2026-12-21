"""01_lambda_c5.py -- Marton's fixed-type theta entropy lambda(C5,P).

Conventions (checked empirically against the record):
  * natural logarithm everywhere;
  * C5 vertices 0..4, edges (i,i+1 mod 5);
  * P a probability vector on V(C5);
  * lambda(C5,P) = min over orthonormal representations (u_i,c) of C5
        (u_i unit, u_i . u_j = 0 whenever i,j are NONADJACENT, c unit)
        of  sum_i P_i log(1/<u_i,c>^2)
    = H_{TH(C5)}(P) = H(P) - max_{x in TH(C5)^{edge-zero}} sum_i P_i log x_i
    where the H22-001 theta-body SDP uses the 6x6 matrix Y with
        Y >= 0, Y_00 = 1, Y_{i+1,i+1} = Y_{0,i+1} = x_i,
        Y_{i+1,j+1} = 0 for graph edges.
We evaluate BOTH zero patterns to detect the C5-vs-complement convention
(C5 is self-complementary through sigma: i -> 2i mod 5).

Only numpy + cvxpy (CLARABEL, SCS) are used.  The log terms are handled with
CVXPY's exponential cone; H(P) is computed directly in float64.
"""
import json
import math
import os
import sys
import warnings

import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")

EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
NONEDGES = [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]


def entropy(P):
    return -sum(p * math.log(p) for p in P if p > 0.0)


def lambda_sdp(P, zero_pairs, solver="CLARABEL", **kw):
    """H(P) + max sum P_i log x_i over the theta-body spectrahedron."""
    P = np.asarray(P, dtype=float)
    Y = cp.Variable((6, 6), symmetric=True)
    x = cp.Variable(5)
    cons = [Y >> 0, Y[0, 0] == 1]
    for i in range(5):
        cons += [Y[i + 1, i + 1] == x[i], Y[0, i + 1] == x[i]]
    for (i, j) in zero_pairs:
        cons += [Y[i + 1, j + 1] == 0, Y[j + 1, i + 1] == 0]
    obj = cp.Maximize(cp.sum([P[i] * cp.log(x[i]) for i in range(5)]))
    prob = cp.Problem(obj, cons)
    opts = dict(kw)
    if solver == "CLARABEL":
        opts.setdefault("tol_gap_abs", 1e-12)
        opts.setdefault("tol_gap_rel", 1e-12)
        opts.setdefault("tol_feas", 1e-12)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=solver, **opts)
    status = prob.status
    val = None if x.value is None else float(np.dot(P, np.log(np.maximum(x.value, 1e-300))))
    return {
        "status": status,
        "value": None if val is None else entropy(P) + val,
        "H": entropy(P),
        "x": None if x.value is None else [float(v) for v in x.value],
        "dual_value": None if prob.value is None else float(prob.value),
    }


def main():
    # q / |q| for q=(359,19,8,8,348) is NOT the theta-optimal type:
    # q/742 = (0.48383,0.02561,0.01078,0.01078,0.46900).
    # The recorded theta-optimal type of Step-19/W-01 is the gradient
    # p* = sqrt(q)*(X sqrt(q))/theta_w of the weighted-theta SDP.
    Pstar_qnorm = [359 / 742, 19 / 742, 8 / 742, 8 / 742, 348 / 742]
    Pstar = [0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087]
    U = [0.2] * 5
    P2 = [2 / 7, 1 / 7, 1 / 7, 1 / 7, 2 / 7]
    # sigma = i -> 2i mod 5 image of Pstar (useful for the splitting identity)
    sig = [0, 2, 4, 1, 3]
    Pstar_sig = [Pstar[sig[i]] for i in range(5)]  # pushforward: (sigma_* P)_j = P_{sigma^{-1} j}

    cases = {"U": U, "P2": P2, "Pstar_qnorm": Pstar_qnorm, "Pstar_theta_optimal": Pstar}
    out = {"convention_check": {}, "results": {}}
    for name, P in cases.items():
        out["convention_check"][name] = {
            "zero_on_edges_(H22_theta_body)": {
                s: lambda_sdp(P, EDGES, s) for s in ["CLARABEL", "SCS"]
            },
            "zero_on_nonedges_(complement_convention)": {
                s: lambda_sdp(P, NONEDGES, s) for s in ["CLARABEL", "SCS"]
            },
        }
        # report concise summary
        rec = out["convention_check"][name]
        print(f"== {name}: H(P)={entropy(P):.15f}, P={P}")
        for pattern in rec:
            for s, r in rec[pattern].items():
                print(f"   {pattern:42s} {s:9s} status={r['status']:12s} lambda={r['value']}")

    # Record values for the canonical convention (zero on nonedges = W-01's
    # orthonormal representation of C5 where nonadjacent vectors are orthogonal).
    for name, P in cases.items():
        rec = out["convention_check"][name]
        ev = rec["zero_on_nonedges_(complement_convention)"]["CLARABEL"]
        e2 = rec["zero_on_edges_(H22_theta_body)"]["CLARABEL"]
        out["results"][name] = {
            "P": P,
            "H": entropy(P),
            "lambda_min_orth_rep_nonadjacent_zero": ev["value"],
            "lambda_H22_edge_zero": e2["value"],
            "lambda": ev["value"],
        }
    out["record_anchors"] = {
        "lambda_Pstar_record": 0.141752247105,
        "lambda_U_record": 0.5 * math.log(5.0),
        "H_Pstar_record": 0.7460183049,
    }
    out["splitting_identity_check"] = {}
    for name, P in cases.items():
        l1 = out["results"][name]["lambda_min_orth_rep_nonadjacent_zero"]
        Psig = [P[sig[i]] for i in range(5)]  # (sigma_* P)_j = P_{sigma^{-1} j}, sigma^{-1}=sigma
        l2 = lambda_sdp(Psig, NONEDGES, "CLARABEL")["value"]
        # canonical (edge-zero) values and the sigma-relabeled canonical value
        e1 = out["results"][name]["lambda_H22_edge_zero"]
        e2 = lambda_sdp([P[sig[i]] for i in range(5)], EDGES, "CLARABEL")["value"]
        out["splitting_identity_check"][name] = {
            "edge_zero_lambda(P)+edge_zero_lambda(sigma_*P)-H(P)": None if (e1 is None or e2 is None) else e1 + e2 - entropy(P),
            "edge_zero_lambda(sigma_*P)": e2,
            "nonadjacent_zero(P)+edge_zero(sigma_*P)-H(P)": None if (l1 is None or l2 is None) else l1 + l2 - entropy(P),
            "nonadjacent_zero_lambda(sigma_*P)": l2,
        }

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "01_lambda_c5.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("\nSummary:")
    for name in cases:
        print(f"  {name}: lambda(nonadjacent-zero)={out['results'][name]['lambda_min_orth_rep_nonadjacent_zero']:.12f}"
              f"  lambda(edge-zero)={out['results'][name]['lambda_H22_edge_zero']:.12f}")
    print("  splitting checks:", out["splitting_identity_check"])
    print("wrote", os.path.join(OUT, "01_lambda_c5.json"))


if __name__ == "__main__":
    main()
