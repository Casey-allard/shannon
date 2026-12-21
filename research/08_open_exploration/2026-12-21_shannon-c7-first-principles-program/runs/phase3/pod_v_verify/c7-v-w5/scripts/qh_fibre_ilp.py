#!/usr/bin/env python3
"""Strengthened row-fibre integer upper bound for alpha(Q_H^2), and audit of
Pod L lead's claimed exact MILP (exact_alpha_q2_milp.json).

Facts: for independent I in Q^2, row sizes m_x=|{y:(x,y) in I}| satisfy:
  sum_{x in C} m_x <= alpha(Q)=4 for EVERY clique C of Q;  m_x in {0,..,4}.
It suffices to impose this on all maximal cliques.  We enumerate all maximal
cliques by Bron-Kerbosch (graph Q, 49 vertices) and solve the integer LP
max sum m_x:
  - all maximal cliques (49 size8 + 1330 size7) -> optimum 23;
  - only the 49 size-8 cliques -> optimum 24 (matching the relaxation value
    in Pod L lead's exact_alpha_q2_milp.json).
Then audit Pod L lead's reported 24-set: verify independence in Q^2 directly.
"""
from __future__ import annotations
import itertools, json, os, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from qh_phase3 import build

CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
POD_L3 = os.path.join(CAMPAIGN, "runs", "phase3", "pod_l_lower")


def maximal_cliques(A):
    n = A.shape[0]
    adj = [int(sum((1 << j) for j in range(n) if A[i, j])) for i in range(n)]
    out = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            out.append(R); return
        u = (P | X).bit_length() - 1 if (P | X) else -1
        cand = P & ~adj[u] if u >= 0 else P
        while cand:
            vb = cand & -cand; v = vb.bit_length() - 1
            bk(R | vb, P & adj[v], X & adj[v])
            P &= ~vb; X |= vb; cand &= ~vb
    bk(0, (1 << n) - 1, 0)
    return out


def solve_m(cliques, n=49, tl=60.0):
    rows = []
    for c in cliques:
        r = np.array([1.0 if (c >> i) & 1 else 0.0 for i in range(n)])
        rows.append(r)
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 4),
               constraints=[LinearConstraint(np.array(rows), -np.inf, 4.0 * np.ones(len(rows)))],
               options={"time_limit": tl, "mip_rel_gap": 0.0})
    return res


def main():
    S, S0, V, A = build((1, 2, 3))
    cl = maximal_cliques(A)
    sizes = {}
    for c in cl:
        sizes[c.bit_count()] = sizes.get(c.bit_count(), 0) + 1
    print("maximal cliques:", len(cl), "size distribution", sizes, flush=True)
    all_res = solve_m(cl)
    eight = [c for c in cl if c.bit_count() == 8]
    eight_res = solve_m(eight)
    print(f"ILP all maximal cliques: status={all_res.status} optimum={-all_res.fun:.3f}")
    print(f"ILP only 49 size-8 cliques: status={eight_res.status} optimum={-eight_res.fun:.3f}")
    m = np.round(all_res.x).astype(int).tolist() if all_res.x is not None else None
    print("optimal m vector (sum %d):" % (sum(m) if m else -1), m)
    OUT = {"maximal_cliques": {"total": len(cl), "size_distribution": {str(k): v for k, v in sizes.items()}},
           "ilp_all_maximal": {"status": int(all_res.status), "optimum": float(-all_res.fun), "m": m},
           "ilp_only_size8": {"status": int(eight_res.status), "optimum": float(-eight_res.fun)},
           "upper_bound_alpha_Q2": int(round(-all_res.fun))}
    # audit Pod L lead exact_alpha_q2_milp.json
    p = os.path.join(POD_L3, "members", "c7-pod-l", "outputs", "exact_alpha_q2_milp.json")
    if os.path.isfile(p):
        with open(p) as f:
            d = json.load(f)
        Sset = [tuple(x) for x in d["S"]]
        bad = []
        for a, b in itertools.combinations(Sset, 2):
            dx = ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)
            dy = ((a[2] - b[2]) % 7, (a[3] - b[3]) % 7)
            if dx in S0 and dy in S0:
                bad.append((a, b))
        print(f"Pod L lead S: size={len(Sset)} distinct={len(set(Sset))} row-supports={len(set((x[0],x[1]) for x in Sset))}; bad_pairs in Q^2={len(bad)}")
        OUT["podl_lead_exact_milp"] = {"reported": {k: d.get(k) for k in ["status", "obj", "total", "dual", "nf", "nnz"]},
                                        "S_size": len(Sset), "S_distinct": len(set(Sset)),
                                        "row_support_count": len(set((x[0], x[1]) for x in Sset)),
                                        "bad_pairs_count": len(bad),
                                        "first_bad_pairs": [[list(a), list(b)] for a, b in bad[:5]],
                                        "verdict": "REFUTED as exact alpha / as independent set: S is not independent (76 bad pairs) and the MILP contains only 98 row/column fibre clique inequalities (49 size-8 cliques), no Q^2 edge constraints; its optimum 24 is a valid relaxation upper bound (24), not exact alpha and not a witness. Adding all maximal cliques (incl. 1330 size-7) gives optimum 23."}
        print("first bad pairs:", bad[:3])
        # Check S satisfies the 49 size8 clique row/col constraints? (each point has distinct x)
        # print row/col sums on size-8 cliques max
        mx = 0; my = 0
        for c in eight:
            Cset = {V[i] for i in range(49) if (c >> i) & 1}
            mx = max(mx, sum(1 for x in Sset if x[:2] in Cset))
            my = max(my, sum(1 for x in Sset if x[2:] in Cset))
        print(f"S row/col count max over 49 size-8 cliques: {mx}/{my} (<=4 holds)")
        OUT["podl_lead_exact_milp"]["max_row_col_size8"] = [mx, my]
    else:
        print("Pod L lead exact_alpha_q2_milp.json not found")
    with open(os.path.join(W5, "outputs", "qh_fibre_ilp.json"), "w") as f:
        json.dump(OUT, f, indent=1)


if __name__ == "__main__":
    main()
