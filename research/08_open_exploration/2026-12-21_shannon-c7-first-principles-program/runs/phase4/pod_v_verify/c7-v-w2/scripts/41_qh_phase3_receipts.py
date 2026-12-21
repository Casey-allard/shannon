#!/usr/bin/env python3
"""Phase-3 independent receipts for Q_H / Q_H^2:
  * Q construction for B=(1,2,3); edges 637 degree 26.
  * explicit 8-clique C; translation coverage exactly omega=8 per vertex.
  * alpha(Q)=4 exact MILP.
  * row-fibre upper bound alpha(Q^2) <= floor(n*alpha(Q)/omega(Q)) = floor(49*4/8)=24.5 -> 24;
    double-counting proof checked elementwise (translates of C).
  * verify Pod L phase-2 20-set (q2_ils.json).
  * verify w1 phase-3 C++ ILS 21-set witness (set_Gprime are local allowed indices;
    mapped through q2_meta['allowed']; plus 0), and check local-vs-global interpretation.
"""
from __future__ import annotations

import importlib.util
import itertools
import json
import os
import sys

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE) + "/outputs"
os.makedirs(OUT, exist_ok=True)
spec = importlib.util.spec_from_file_location("q", os.path.join(HERE, "40_qh_verify.py"))
q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(q)

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
P2 = os.path.join(ROOT, "runs/phase2/pod_l_lower/members/c7-l-w1/outputs")
P3 = os.path.join(ROOT, "runs/phase3/pod_l_lower/members/c7-l-w1")


def check_clique(A, C):
    return all(A[i, j] for i, j in itertools.combinations(C, 2))


def main():
    rec = {}
    A = q.build_Q((1, 2, 3))
    rec["Q"] = {"B": [1, 2, 3], "edges": int(A.sum() // 2), "degree": int(A.sum(axis=1)[0])}
    # explicit 8-clique from w3 and my independent found clique
    Cw3 = [q.idx_of(x) for x in [(0, 4), (0, 5), (1, 0), (1, 1), (2, 0), (2, 1), (6, 4), (6, 5)]]
    rec["clique_w3"] = {"vertices": Cw3, "valid": check_clique(A, Cw3), "size": len(Cw3)}
    # brute-ish greedy max clique (49 vertices) to get omega independently
    adj = [set(int(j) for j in np.nonzero(A[i])[0]) for i in range(49)]
    best = [[]]

    def expand(clique, cands):
        if len(clique) > len(best[0]):
            best[0] = clique[:]
        cands = set(cands)
        while cands:
            if len(clique) + len(cands) <= len(best[0]):
                return
            v = max(cands, key=lambda x: len(adj[x] & cands))
            cands.remove(v)
            expand(clique + [v], cands & adj[v])

    expand([], set(range(49)))
    rec["clique_independent_search"] = {"max_clique_size": len(best[0]), "clique": best[0]}
    # alpha(Q) MILP
    E = [(i, j) for i in range(49) for j in range(i + 1, 49) if A[i, j]]
    M = lil_matrix((len(E), 49))
    for r, (i, j) in enumerate(E):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(c=-np.ones(49), integrality=np.ones(49), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), -np.inf * np.ones(len(E)), np.ones(len(E))),
               options={"mip_rel_gap": 0.0})
    rec["alpha_Q"] = {"value": int(round(-res.fun)), "status": int(res.status)}
    # coverage of translates of Cw3
    verts = [(a, b) for a in range(7) for b in range(7)]
    cov = [0] * 49
    for t in range(49):
        for v in Cw3:
            w = ((verts[v][0] + verts[t][0]) % 7, (verts[v][1] + verts[t][1]) % 7)
            cov[q.idx_of(w)] += 1
    rec["clique_coverage"] = {"min": min(cov), "max": max(cov), "sum": sum(cov),
                              "bound": 49 * rec["alpha_Q"]["value"] / max(cov),
                              "floor": int(49 * rec["alpha_Q"]["value"] // max(cov))}
    rec["fiber_bound_alpha_Q2_upper"] = int(49 * rec["alpha_Q"]["value"] // max(cov))
    # phase2 20-set
    d20 = json.load(open(os.path.join(P2, "q2_ils.json")))
    code20 = [(q.idx_of(pt[0]), q.idx_of(pt[1])) for pt in d20["points"]]
    r20 = q.verify_code(A, code20, 2)
    rec["phase2_20set"] = r20
    rec["phase2_20set_projection_sizes"] = [len(set(c[0] for c in code20)), len(set(c[1] for c in code20))]
    # w1 21-set
    meta = json.load(open(os.path.join(P3, "outputs/q2_meta.json")))
    allowed = meta["allowed"]
    res21 = json.load(open(os.path.join(P3, "outputs/q2_ils_cpp.json")))
    S = res21["set_Gprime"]
    orig = [allowed[i] for i in S]
    code21 = [(0, 0)] + [(v // 49, v % 49) for v in orig]
    rec["w1_21set"] = {"raw_report": res21, "n_allowed": len(allowed), "set_size": len(code21),
                       "verify_with_0": q.verify_code(A, code21, 2),
                       "local_index_interpretation": "S entries index q2_meta['allowed'] (original Q^2 vertex = a*49+b); plus origin (0,0)"}
    # confirm wrong interpretation fails (to document)
    code21wrong = [(0, 0)] + [(v // 49, v % 49) for v in S]
    rec["w1_21set_local_vs_global_check"] = q.verify_code(A, code21wrong, 2)
    rec["bounds_final_known_to_me"] = {"alpha_Q2_lower": 21, "alpha_Q2_upper": 24}
    with open(os.path.join(OUT, "41_qh_phase3_receipts.json"), "w") as f:
        json.dump(rec, f, indent=1)
    print(json.dumps(rec, indent=1)[:4000])


if __name__ == "__main__":
    main()
