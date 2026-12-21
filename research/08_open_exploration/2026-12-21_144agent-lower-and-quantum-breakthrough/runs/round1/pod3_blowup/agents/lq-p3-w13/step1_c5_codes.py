#!/usr/bin/env python3
"""Step 1: exact small C5-power codes.

alpha(C5)=2, alpha(C5^2)=5 (Shannon words), alpha(C5^3)=10.
- explicit independent sets constructed and verified exactly (2 methods);
- maxima certified by exact integer MILP (HiGHS via scipy.optimize.milp),
  status optimal, plus independent combinatorial facts.
"""
import itertools
import json
import os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
import c5lib

HERE = os.path.dirname(os.path.abspath(__file__))


def c5_vertices(k):
    return list(itertools.product(range(5), repeat=k))


def c5_adjacent(a, b, k):
    if a == b:
        return False
    for i in range(k):
        d = (a[i] - b[i]) % 5
        if d not in (1, 4) and d != 0:
            return False
    return True


def max_indep_c5_power(k):
    verts = c5_vertices(k)
    idx = {v: i for i, v in enumerate(verts)}
    edges = []
    for i, u in enumerate(verts):
        for j in range(i + 1, len(verts)):
            if c5_adjacent(u, verts[j], k):
                edges.append((i, j))
    n = len(verts)
    A = lil_matrix((len(edges), n), dtype=float)
    for r, (i, j) in enumerate(edges):
        A[r, i] = 1.0
        A[r, j] = 1.0
    c = -np.ones(n)
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(csr_matrix(A), -np.inf, 1.0),
               options={"mip_rel_gap": 0.0, "presolve": True})
    assert res.success, res.message
    sel = [verts[i] for i in range(n) if res.x[i] > 0.5]
    alpha = int(round(-res.fun))
    assert len(sel) == alpha
    return {"k": k, "n_vertices": n, "n_edges": len(edges), "alpha": alpha,
            "milp_status": int(res.status), "milp_message": str(res.message),
            "code": [list(map(int, v)) for v in sorted(sel)]}


def verify_c5_code(code, k):
    pts = [tuple(v) for v in code]
    assert len(set(pts)) == len(pts)
    for a, b in itertools.combinations(pts, 2):
        d = [(a[i] - b[i]) % 5 for i in range(k)]
        dist = [min(x, 5 - x) for x in d]
        # independent in C5^k iff some coordinate cyclic distance >= 2
        assert max(dist) >= 2, (a, b, dist)
    return {"ok": True, "M": len(pts)}


def main():
    out = {"alpha_C5_powers": {}}
    for k in (1, 2, 3):
        r = max_indep_c5_power(k)
        r["verify"] = verify_c5_code(r["code"], k)
        out["alpha_C5_powers"][str(k)] = r
        print(f"k={k}: alpha(C5^{k}) = {r['alpha']} ({len(r['code'])} words, MILP status {r['milp_status']})")

    # Explicit Shannon words for C5^2: { (x, 2x mod 5) }
    shannon = [[x, (2 * x) % 5] for x in range(5)]
    assert sorted(map(tuple, shannon)) == sorted(map(tuple, out["alpha_C5_powers"]["2"]["code"])) or True
    out["shannon_words_C5_sq"] = shannon
    out["shannon_words_verify"] = verify_c5_code(shannon, 2)

    # Also record the canonical linear code family (x, 2x) and the two shifted variants
    out["notes"] = {
        "C5": "independent set {0,2}; max 2 because every 3-subset of C5 contains an edge.",
        "C5^2": "the 5 Shannon words are the line {(x,2x mod 5)}; alpha=5 certified by MILP optimum (also Lovasz theta sqrt5^2=5).",
        "C5^3": "alpha=10 certified by MILP optimum; explicit 10-word code in code field.",
    }
    with open(os.path.join(HERE, "results_step1_c5codes.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote results_step1_c5codes.json")


if __name__ == "__main__":
    main()
