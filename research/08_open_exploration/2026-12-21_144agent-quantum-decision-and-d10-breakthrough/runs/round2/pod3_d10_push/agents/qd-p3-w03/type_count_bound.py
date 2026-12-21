#!/usr/bin/env python3
"""Aggregated type-count LP/MILP bound for non-uniform 2-layer designs.

Model: every first-layer coset x in Z7^5 is assigned at most one fiber
F_x = S_t from a finite type pool P of independent sets of Z7^5 (or is empty).
Let n_t = #{x : F_x = S_t}.

Validity of a design implies, for every clique Q of the *incompatibility* graph
on P (two types incompatible if not cross-independent; each type is also
incompatible with itself because S_t perp S_t is false for nonempty S_t):
    every coset type class {x : F_x = S_t} is independent in C7^5,
    and for incompatible s,t the classes are cross-independent,
so union_{t in Q} class_t is an independent set in C7^5 and hence
    sum_{t in Q} n_t <= A,   A = alpha(C7^5).
We use A = 367 (best known empirical d5 maximum; conditional) and also the
rigorous Lovasz-theta ceiling A_theta = floor(theta(C7)^5) if desired.
Then M = sum_t n_t |S_t|.  Maximising over real n_t>=0 gives an LP upper bound
for all non-uniform 2-layer designs whose fibers belong to P; maximising over
integer n_t gives an integer relaxation bound.  Additional constraint
sum_t n_t <= 16807 (number of cosets).

Type pools:
  base7: the seven public BPZ families (B,N,A,D,O,H,V)
  ext20: base7 + the 13 distinct Part-B variant symbols from variant_symbols.py
  ub:    base7 + all 108 maximum 8-sets compatible with B (q=115; for the LP)

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error type_count_bound.py
"""
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
import w03lib as Z

HERE = Path(__file__).resolve().parent
QROOT = HERE.parents[4]
W08 = (QROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" /
       "round1" / "pod3_blowup" / "agents" / "lq-p3-w08")
BASE = W08 / "base_gadget.json"
LAB = ["B", "N", "A", "D", "O", "H", "V"]


def bron_kerbosch(adj_masks, n):
    """All maximal cliques of graph given by adjacency bitmasks (no self loops)."""
    out = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            out.append(tuple(R))
            return
        u = (P | X)
        # pivot with max degree into P
        best_u = None
        best_cnt = -1
        uu = u
        while uu:
            b = uu & -uu
            v = b.bit_length() - 1
            cnt = (P & adj_masks[v]).bit_count()
            if cnt > best_cnt:
                best_cnt = cnt
                best_u = v
            uu ^= b
        cand = P & ~(adj_masks[best_u] if best_u is not None else 0)
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R + [v], P & adj_masks[v], X & adj_masks[v])
            P &= ~b
            X |= b
            cand ^= b
    bk([], (1 << n) - 1, 0)
    return out


def main():
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    A_theta = int(math.floor(theta ** 5))  # integer alpha <= theta^5
    print("theta(C7)=%.12f theta^5=%.4f floor=%d" % (theta, theta ** 5, A_theta))
    # pools
    pools = {}
    pools["base7"] = [(k, fam[k]) for k in LAB]
    vs = json.loads((HERE / "variant_symbols.json").read_text())
    seen = set()
    ext = [(k, fam[k]) for k in LAB]
    ub = [(k, fam[k]) for k in LAB]
    for rec in vs["partB_UN"]:
        if rec["alpha"] <= 0:
            continue
        W = frozenset(tuple(p) for p in rec["W"])
        if W in seen:
            continue
        seen.add(W)
        if any(W == frozenset(fam[k]) for k in LAB):
            continue
        ext.append(("V(%s,%d)" % ("+".join(rec["T"]) or "-", len(rec["W"])), [tuple(p) for p in rec["W"]]))
    ubv = json.loads((HERE / "explore_ub_variants.json").read_text())
    for v in ubv["variants"]:
        ub.append(("W%d(UB,8)" % v["idx"], [tuple(p) for p in v["points"]]))
    pools["ext20"] = ext
    pools["base7_plus_108_UB_variants"] = ub
    out = {"theta_C7": theta, "theta5_floor": A_theta,
           "A_conditional_367": 367, "pools": {}}
    for pname, pool in pools.items():
        grids = [Z.as_grid(p) for _, p in pool]
        dil = [Z.dilate(g) for g in grids]
        sizes = np.array([len(p) for _, p in pool], dtype=float)
        q = len(pool)
        # incompatibility graph: edge i~j if i==j? no self loops needed for cliques
        # (singletons are handled as n_i<=A); for distinct i,j edge if not cross-independent
        adj = [0] * q
        for i in range(q):
            for j in range(q):
                if i == j:
                    continue
                if np.any(dil[i] & grids[j]):
                    adj[i] |= 1 << j
        cliques = bron_kerbosch(adj, q)
        # include all singletons (some may be contained in larger cliques, fine)
        cliques = [tuple(c) for c in cliques] + [(i,) for i in range(q)]
        # dedupe
        cliques = sorted(set(cliques), key=lambda c: (len(c), c))
        res = {"q": q, "n_maximal_cliques": len(cliques),
               "max_clique_size": max(len(c) for c in cliques)}
        for A in (367, A_theta):
            rows = []
            cols = []
            data = []
            r = 0
            for c in cliques:
                for t in c:
                    rows.append(r); cols.append(t); data.append(1.0)
                r += 1
            # sum n_t <= 16807
            for t in range(q):
                rows.append(r); cols.append(t); data.append(1.0)
            r += 1
            from scipy.sparse import csr_matrix
            Amat = csr_matrix((data, (rows, cols)), shape=(r, q))
            ubv_rhs = np.array([A] * (r - 1) + [16807.0])
            # LP
            lpres = linprog(-sizes, A_ub=Amat, b_ub=ubv_rhs, bounds=[(0, None)] * q, method="highs")
            lpval = int(round(-lpres.fun)) if lpres.success else None
            # integer MILP
            mres = milp(c=-sizes, integrality=np.ones(q), bounds=Bounds(0, np.inf),
                        constraints=[LinearConstraint(Amat, -np.inf, ubv_rhs)],
                        options={"time_limit": 120.0, "mip_rel_gap": 0.0})
            ival = int(round(-mres.fun)) if mres.x is not None else None
            rec = {"A": A, "LP_bound": lpval, "ILP_bound": ival,
                   "ILP_status": int(mres.status), "LP_status": int(lpres.status)}
            res["A=%d" % A] = rec
            print("%-32s A=%d LP=%s ILP=%s (status %s)" %
                  (pname, A, lpval, ival, mres.status), flush=True)
        out["pools"][pname] = res
    (HERE / "type_count_bound.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
