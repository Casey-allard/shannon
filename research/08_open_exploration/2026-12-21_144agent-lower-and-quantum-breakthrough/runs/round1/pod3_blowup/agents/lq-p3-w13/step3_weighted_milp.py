#!/usr/bin/env python3
"""Step 3a: exact weighted independent-set optimisation on C5 x C7^d
with the baseR5 catalyst weights w_{tau(x)}, for d=1,2,3 (MILP, HiGHS).

Lift theorem (fiber_self_compl_quad_lift, Stage21Records.lean lines 663-704):
for any independent set U in C5 x C7^d and any independent set V in C5 x C7^k
(with V_y the fiber of V at y) and any anti-automorphism tau of C5 (i.e.
psi(x)=tau^{-1}(x) is an isomorphism C5 -> complement C5),
    sum_x |U_x| * |V_{tau(x)}| <= alpha(C7^{d+k}),
realised by the explicit independent set  S = union_x U_x x V_{tau(x)}  in C7^{d+k}.

Here V = baseR5Fibers, k=5, weights w = [359, 8, 341, 26, 8] (parsed from
ShannonC7/TandonDataLower.lean in parse_baseR5.py).
"""
import itertools
import json
import os
import sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
import c5lib

HERE = os.path.dirname(os.path.abspath(__file__))

# baseR5 fiber sizes: 0=B(359), 1=H(8), 2=A u N(341), 3=D(26), 4=V(8)
W_BASE = {0: 359, 1: 8, 2: 341, 3: 26, 4: 8}


def solve_weighted(d, tau, time_limit=None, verbose=False):
    """exact max of sum weight[x] over independent sets in C5 x C7^d."""
    weight = [W_BASE[tau[x]] for x in range(5)]
    verts = []
    for x in range(5):
        for v in itertools.product(range(7), repeat=d):
            verts.append((x, v))
    n = len(verts)
    idx = {p: i for i, p in enumerate(verts)}
    # conflict edges
    rows = []
    dl_nonzero = [dl for dl in itertools.product((-1, 0, 1), repeat=d) if any(dl)]
    dl_all = list(itertools.product((-1, 0, 1), repeat=d))
    for i, (x, u) in enumerate(verts):
        # same fiber
        for dl in dl_nonzero:
            v = tuple((u[t] + dl[t]) % 7 for t in range(d))
            j = idx[(x, v)]
            if j > i:
                rows.append((i, j))
        for y in ((x + 1) % 5, (x - 1) % 5):
            for dl in dl_all:
                v = tuple((u[t] + dl[t]) % 7 for t in range(d))
                j = idx[(y, v)]
                if j > i:
                    rows.append((i, j))
    rows = sorted(set(rows))
    A = lil_matrix((len(rows), n), dtype=float)
    for r, (i, j) in enumerate(rows):
        A[r, i] = 1.0
        A[r, j] = 1.0
    c = -np.array([weight[x] for (x, v) in verts], dtype=float)
    opts = {"mip_rel_gap": 0.0, "presolve": True}
    if time_limit is not None:
        opts["time_limit"] = float(time_limit)
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(csr_matrix(A), -np.inf, 1.0), options=opts)
    sel = [verts[i] for i in range(n) if res.x is not None and res.x[i] > 0.5]
    val = int(sum(weight[x] for (x, v) in sel))
    F = {x: [] for x in range(5)}
    for (x, v) in sel:
        F[x].append(v)
    return {
        "d": d, "n_vertices": n, "n_edges": len(rows),
        "tau": [tau[x] for x in range(5)],
        "weights_on_U_fibers": weight,
        "status": int(res.status), "success": bool(res.success),
        "message": str(res.message),
        "objective": val,
        "mip_gap": float(res.mip_gap) if getattr(res, "mip_gap", None) is not None else None,
        "fiber_sizes": [len(F[x]) for x in range(5)],
        "F": {str(x): [list(map(int, p)) for p in F[x]] for x in range(5)},
    }


def main():
    with open(os.path.join(HERE, "baseR5_fibers.json")) as f:
        bR = json.load(f)
    assert bR["fiber_sizes"] == {"0": 359, "1": 8, "2": 341, "3": 26, "4": 8}

    out = {"catalyst": "baseR5Fibers from ShannonC7/TandonDataLower.lean", "weights_w": W_BASE,
           "tau_equivalence": "all tau(x)=c*x+b mod 5 with c in {2,3} are related by D5 relabeling of the C5 factor, hence have equal optimum",
           "results": {}}

    # d = 1,2: all 10 anti-automorphisms (verify equivalence)
    for d in (1, 2):
        vals = {}
        best = None
        for c in (2, 3):
            for b in range(5):
                tau = c5lib.tau_affine(c, b)
                assert c5lib.is_anti_automorphism_c5(tau)
                r = solve_weighted(d, tau)
                assert r["success"], r
                key = f"c{c}_b{b}"
                # drop the bulky F for non-canonical ones; keep sizes/objective
                vals[key] = {k: v for k, v in r.items() if k != "F"}
                if tau == c5lib.tau_affine(2, 0):
                    best = r
        out["results"][f"d{d}"] = {"all_tau": vals, "canonical_tau_2x": best}
        uniq = sorted(set(v["objective"] for v in vals.values()))
        print(f"d={d}: objectives over 10 tau = {uniq}; canonical {best['objective']}, fibers {best['fiber_sizes']}")

    # d = 3: canonical tau=2x (all tau equivalent)
    r3 = solve_weighted(3, c5lib.tau_affine(2, 0))
    out["results"]["d3"] = {"canonical_tau_2x": r3}
    print(f"d=3: status {r3['status']} success {r3['success']} objective {r3['objective']} "
          f"fibers {r3['fiber_sizes']} gap {r3.get('mip_gap')}")

    with open(os.path.join(HERE, "results_step3_weighted_milp.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote results_step3_weighted_milp.json")


if __name__ == "__main__":
    main()
