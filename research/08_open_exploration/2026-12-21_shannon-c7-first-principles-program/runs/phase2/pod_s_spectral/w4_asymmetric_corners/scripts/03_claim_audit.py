#!/usr/bin/env python3
"""Phase 2 / w4: audit of set-level rigidity claims and single-graph corner counterexample.

1. Kbar2 forcing: C1 + C3 force C(Kbar_m)=simplex {x>=0: sum x<=1}.
2. Single-graph counterexample to the set-level claim "max geo=1/sqrt5 forces
   C(C5)=TH(C5)": for x=(0.8,0.4,0,0,0.4) outside TH(C5) but with x^{otimes 2}
   in C_theta(C5^2), check numerically that conv(TH(C5) union {x}) still has
   max geo <= 1/sqrt5 (so it is a strictly larger convex corner with the same
   C5 value 1/max geo = sqrt5).  This is a statement about single convex corners,
   not a C1-C4 functor.
"""
from __future__ import annotations
import json, math, pathlib
import cvxpy as cp
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "03_claim_audit.json"
TH5 = math.sqrt(5.0)


def cycle(n):
    A = np.zeros((n, n), dtype=int); idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1; A[idx, (idx - 1) % n] = 1
    return A


def max_geo_conv_point(C5, x, solver):
    """maximize (1/5) sum log((1-t)y + t x), y in TH(C5), t in [0,1]."""
    n = 5
    t = cp.Variable()
    lam = cp.Variable()
    F = cp.Variable((n, n), symmetric=True)
    z = cp.Variable(n, nonneg=True)
    cons = [F >> 0, cp.diag(F) == z,
            cp.bmat([[cp.reshape(lam, (1, 1), order="C"), cp.reshape(z, (1, n), order="C")],
                     [cp.reshape(z, (n, 1), order="C"), F]]) >> 0,
            t >= 0, lam >= 0, t + lam == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if C5[i, j]:
                cons.append(F[i, j] == 0)
    a = z + t * x
    # a is affine (z in lam*TH, t=1-lam), log(a_i) is concave: DCP
    prob = cp.Problem(cp.Maximize(cp.sum(cp.log(a)) / n), cons)
    try:
        prob.solve(solver=solver, verbose=False)
        return {"status": prob.status, "max_log_geo": float(prob.value),
                "max_geo": math.exp(float(prob.value)),
                "t": float(t.value) if t.value is not None else None}
    except Exception as ex:
        return {"status": "error", "error": str(ex)}


def main():
    C5 = cycle(5)
    # TH(C5) alone
    x0 = np.full(5, 1.0 / math.sqrt(5.0))
    # put x0 on boundary; max geo of conv(TH∪{x}) below
    x = np.array([0.8, 0.4, 0.0, 0.0, 0.4])
    out = {
        "Kbar2_forcing": {
            "proof": "C(Kbar_m)=C(K1+t...+tK1)=C(K1)(+)...(+)(C(K1))=conv([0,1]e_i)=(simplex sum<=1) by C1 and C3.",
            "consequence": "Every valid corner functor has C(Kbar_m)=simplex, max geo=1/m, f(Kbar_m)=m.",
            "witnesses_killing_C_lambda": "for lambda>1/2, (lambda,lambda) in C_lambda(Kbar2) has sum>1 and is outside the forced simplex",
        },
        "single_graph_set_rigidity_counterexample": {
            "x": x.tolist(),
            "x_outside_TH_C5": "CLARABEL and SCS both infeasible (phase2 script 02)",
            "x_tensor_x_in_Ctheta_C5sq": "CLARABEL and SCS both optimal (phase2 script 02)",
            "conv_corner_max_geo": {},
            "claimed_conclusion": "If max_geo(conv(TH(C5) union {x})) <= 1/sqrt5 + tol, then the convex corner A=conv(TH(C5) union {x}) is strictly larger than TH(C5) (hence also strictly larger than TH(C5bar) since C5 self-complementary) but has the same C5 value sqrt5.",
        },
        "claim_d_audit": {
            "statement": "any corner satisfying C1-C4 with C(C5) tight must equal TH on C5",
            "what_is_proved": "Kbar2 forcing: C(Kbar2)=simplex for every C1-C4 functor. Kbar2 kills all wrong-side/asymmetric enlargements tested (C_lambda lambda>1/2, VP(G), TH(G), abdication/antiblocker) with exact witnesses.",
            "what_is_refuted": "At the level of a single convex corner on C5, tightness of max geo does NOT force equality with TH(C5): see explicit larger corner above (numerical feasibility).",
            "what_is_open": "Whether any C1-C4 corner functor has C(C5) strictly larger than TH(C5) while f(C5)=sqrt5; tensor-root D_2^A(C5) is strictly larger and has C1,C4,C2-left, but C2-right/C3 are unresolved, so it is not a counterexample yet.",
        },
    }
    for solver in ("CLARABEL", "SCS"):
        out["single_graph_set_rigidity_counterexample"]["conv_corner_max_geo"][solver] = max_geo_conv_point(C5, x, solver)
    m = out["single_graph_set_rigidity_counterexample"]["conv_corner_max_geo"]
    good = all(v.get("max_geo", 99) <= 1 / math.sqrt(5) + 1e-6 for v in m.values())
    out["single_graph_set_rigidity_counterexample"]["same_C5_value"] = bool(good)
    out["single_graph_set_rigidity_counterexample"]["bound_1_over_sqrt5"] = 1 / math.sqrt(5)
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
