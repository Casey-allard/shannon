#!/usr/bin/env python3
"""Systematic variant inner symbols beyond the seven public BPZ families.

Part A (U_B): enumerate ALL independent subsets of the 16-point compatibility
complement U_B = Z7^5 \\ N(F_B); classify them by the exact signature of base
families they are cross-independent with; record the maximum size for each
signature (candidate new symbols compatible with up to 6 base families).

Part B (U_N): U_N = Z7^5 \\ N(F_N) has 104 points, alpha=45.  For every subset T
of the other base families ({A,D,O,H,V,B}) compute the largest independent set
W subset U_N that is cross-independent with every family in T (i.e. W subset
the exact allowed intersection).  These are candidate symbols compatible with
N and T, with exact MILP optima.

Outputs variant_symbols.json (candidate point sets + signatures).

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error variant_symbols.py
"""
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
import w03lib as Z

HERE = Path(__file__).resolve().parent
QROOT = HERE.parents[4]
W08 = (QROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" /
       "round1" / "pod3_blowup" / "agents" / "lq-p3-w08")
BASE = W08 / "base_gadget.json"
LAB = ["B", "N", "A", "D", "O", "H", "V"]


def max_independent_set(points):
    n = len(points)
    if n == 0:
        return [], 0, -1
    rows = []
    cols = []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if not Z.compat_points([points[i]], [points[j]]):
                rows += [r, r]
                cols += [i, j]
                r += 1
    if r:
        A = csr_matrix((np.ones(2 * r), (rows, cols)), shape=(r, n))
        cons = [LinearConstraint(A, -np.inf, np.ones(r))]
    else:
        cons = []
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons, options={"time_limit": 120.0, "mip_rel_gap": 0.0})
    sel = [i for i in range(n) if res.x is not None and res.x[i] > 0.5]
    return [points[i] for i in sel], len(sel), int(res.status)


def main():
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    grids = {k: Z.as_grid(fam[k]) for k in LAB}
    compmask = {k: ~Z.dilate(grids[k]) for k in LAB}  # points compatible with F_k
    out = {}

    # ---------------- Part A: all independent subsets of U_B ----------------
    UB = Z.points_of(compmask["B"])
    n = len(UB)
    nb = [0] * n
    for i in range(n):
        for j in range(n):
            if i != j and not Z.compat_points([UB[i]], [UB[j]]):
                nb[i] |= 1 << j
    allsets = []

    def rec(cands, chosen):
        if not cands:
            allsets.append(tuple(chosen))
            return
        v = (cands & -cands).bit_length() - 1
        rec(cands & ~(1 << v), chosen)
        rec((cands & ~(1 << v)) & ~nb[v], chosen + [v])
    rec((1 << n) - 1, [])
    # for each independent set compute signature over other six families
    by_sig = {}
    for r in allsets:
        W = [UB[i] for i in r]
        if not W:
            sig = tuple()
            key = ""
        else:
            gW = Z.as_grid(W)
            dW = Z.dilate(gW)
            sig = tuple(k for k in ["N", "A", "D", "O", "H", "V"]
                        if not np.any(dW & grids[k]))
            key = "".join(sig)
        cur = by_sig.get(key)
        if cur is None or len(W) > cur["max_size"]:
            by_sig[key] = {"signature": key, "max_size": len(W), "W": [list(p) for p in W],
                           "count_optimal_sets": 1}
        elif len(W) == cur["max_size"]:
            cur["count_optimal_sets"] += 1
    print("Part A: U_B independent sets", len(allsets), "; signatures:", len(by_sig))
    for key, v in sorted(by_sig.items(), key=lambda kv: (-kv[1]["max_size"], kv[0])):
        print("  sig B+%-8s max_size %2d  count %d" % (key, v["max_size"], v["count_optimal_sets"]))
    out["partA_UB"] = {"n_points": n, "n_indep_sets": len(allsets),
                       "signature_best": by_sig}

    # ---------------- Part B: U_N constrained alpha for each T subset ------
    UN = Z.points_of(compmask["N"])
    other = ["A", "D", "O", "H", "V"]
    partB = []
    cache = {}
    for r in range(len(other) + 1):
        for T in itertools.combinations(other, r):
            allowed = compmask["N"].copy()
            for t in T:
                allowed &= compmask[t]
            pts = Z.points_of(allowed & compmask["N"])
            key = "".join(T)
            ck = ("un", key)
            if ck in cache:
                best, size, status = cache[ck]
            else:
                best, size, status = max_independent_set(pts)
                cache[ck] = (best, size, status)
            rec = {"T": list(T), "allowed_points": len(pts), "alpha": int(size),
                   "milp_status": (int(status) if not isinstance(status, str) else status),
                   "W": [list(p) for p in best],
                   "M_with_N_block": int(322 * size)}
            partB.append(rec)
            print("Part B: T=%-12s allowed=%3d alpha=%2d status=%d" %
                  ("+".join(T) or "-", len(pts), size, status))
    out["partB_UN"] = partB
    (HERE / "variant_symbols.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
