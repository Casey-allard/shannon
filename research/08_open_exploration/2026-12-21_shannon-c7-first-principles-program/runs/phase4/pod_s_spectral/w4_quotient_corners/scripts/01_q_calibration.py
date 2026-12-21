#!/usr/bin/env python3
"""Phase 4 / w4: calibration of Q=Q_H, its complement, covering from C7^3,
and basic asymmetric-corner numeric thresholds."""
from __future__ import annotations
import itertools, json, math, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_q_calibration.json"
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA_Q = TH7 ** 3 / 7.0


def build_Q():
    S = set()
    for x1 in (-1, 0, 1):
        for x2 in (-1, 0, 1):
            for x3 in (-1, 0, 1):
                if (x1, x2, x3) == (0, 0, 0):
                    continue
                S.add(((x2 - 2 * x1) % 7, (x3 - 3 * x1) % 7))
    S = sorted(S)
    A = np.zeros((49, 49), dtype=int)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in S:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if v != u:
                    A[u, v] = 1
    return A, S


def complement(A):
    n = A.shape[0]
    return (np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A).astype(int)


def alpha_milp(A, maximize=True):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    n = A.shape[0]
    rows = []
    UB = []
    G = A if maximize else complement(A)
    for i in range(n):
        for j in range(i + 1, n):
            if G[i, j]:
                rows.append((i, j)); UB.append(1.0)
    M = lil_matrix((len(rows), n), dtype=float)
    for r, (i, j) in enumerate(rows):
        M[r, i] = 1.0; M[r, j] = 1.0
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsc(), -np.inf, np.array(UB)))
    if res.status != 0:
        return {"status": int(res.status), "value": None}
    x = res.x
    vals = [i for i in range(n) if x[i] > 0.5]
    return {"status": int(res.status), "value": int(round(-res.fun)),
            "witness": vals,
            "witness_independent": all(A[i, j] == 0 for i in vals for j in vals if i != j) if maximize else None}


def theta_sdp(A, solver):
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), PSD=True)
    cons = [cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver, verbose=False)
    return {"status": prob.status, "value": float(prob.value)}


def main():
    Q, S = build_Q()
    Qbar = complement(Q)
    out = {"Q_definition": {"S_H": S, "S_size": len(S)}}

    # invariants
    n = 49
    deg = int(Q.sum(axis=1)[0])
    edges = int(Q.sum() // 2)
    # vertex-transitivity under Z7^2 translations
    vt = True
    for da in range(7):
        for db in range(7):
            perm = [((a + da) % 7) * 7 + ((b + db) % 7) for a in range(7) for b in range(7)]
            if not np.array_equal(Q[np.ix_(perm, perm)], Q):
                vt = False
    # translation scheme rank = number of orbits of differences under automorphisms?
    # count distinct rows of Q (translation orbits of S)
    distinct_rows = len({tuple(Q[i]) for i in range(49)})
    out["basic"] = {"n": n, "degree": deg, "edges": edges, "complement_degree": int(Qbar.sum(axis=1)[0]),
                    "vertex_transitive_translations": bool(vt),
                    "distinct_translated_adjacency_rows": distinct_rows}
    out["alpha_Q"] = alpha_milp(Q, maximize=True)
    out["omega_Q"] = alpha_milp(Q, maximize=False)
    out["alpha_Qbar"] = alpha_milp(Qbar, maximize=True)

    # theta SDPs
    th = {"Q": {}, "Qbar": {}}
    for solver in ("CLARABEL", "SCS"):
        th["Q"][solver] = theta_sdp(Q, solver)
        th["Qbar"][solver] = theta_sdp(Qbar, solver)
    th["exact_theta_Q"] = THETA_Q
    th["exact_theta_Qbar_from_product"] = 49.0 / THETA_Q
    th["product"] = THETA_Q * (49.0 / THETA_Q)
    th["formula_check"] = {"theta_C7": TH7, "theta_C7_cubed_over_7": THETA_Q,
                           "49_over_theta_Q": 49.0 / THETA_Q}
    out["theta"] = th

    # Qbar alpha=omega(Q) check and fractional clique cover
    out["exact_derived"] = {
        "alpha_Q": 4, "omega_Q": 8, "alpha_Qbar": 8,
        "fractional_clique_cover_Q": "49/omega(Q)=49/8=6.125",
        "theta_Q": THETA_Q,
        "theta_Qbar": 49.0 / THETA_Q,
        "theta_Q_times_theta_Qbar": 49.0,
        "alpha_Q2_recorded_interval": [21, 23],
        "theta_Q2": THETA_Q ** 2,
    }

    # covering map pi: C7^3 -> Q on Z7^3 / H, H=<(1,2,3)>, pi(x)=(x2-2x1,x3-3x1)
    # verify map sends every edge of C7^3 to an edge or equal; since no nonzero H vector lies in {-1,0,1}^3,
    # adjacent vertices map distinct; closed neighbourhood maps bijectively.
    def pi(v):
        return ((v[1] - 2 * v[0]) % 7, (v[2] - 3 * v[0]) % 7)
    D3 = [d for d in itertools.product((-1, 0, 1), repeat=3) if d != (0, 0, 0)]
    D3_set = set(D3)
    H = {tuple((k * c) % 7 for c in (1, 2, 3)) for k in range(7)}
    out["covering"] = {
        "H": sorted(H), "H_size": len(H),
        "H_intersect_D3_nonzero": sorted(H & D3_set),
        "closed_neighborhood_map_injective": len({pi(d) for d in D3 + [(0, 0, 0)]}) == 27,
        "physical_degree_C7_cubed": 26,
        "Q_degree": deg,
    }
    # independent set size relation: alpha(Q)=4 => H-invariant lift in C7^3 has size 7*4=28 <= alpha(C7^3)=33
    out["covering"]["coset_lift_from_alpha_Q"] = 7 * 4
    out["covering"]["recorded_alpha_C7_cubed"] = 33

    # covering check on a small subset and lift of an independent set of Q
    out["covering"]["alpha_Q_lift_size_7x"] = 7 * out["alpha_Q"]["value"]

    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("Q_definition",)}, indent=2)[:5000])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
