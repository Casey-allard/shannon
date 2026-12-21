#!/usr/bin/env python3
"""Outer-code family for partition Z7^10 = Z7^4 (outer) x Z7^6 (inner):
outer support S4 = 218-point d4-gadget pool union in Z7^4; inner packs in
Z7^6 are (union of d4 signature atoms) x D2, where D2 is the exact d=2 M=10
code (10 points in Z7^2).  Binary y[p,i] for outer p in S4, d4 atom i (6
atoms): objective max sum |atom_i|*10*y[p,i]; constraints internal atom
conflicts and cross conflicts on every confusable outer pair in S4.

The canonical pure-product family value is 108*108*10=116640; with the d6
M=1120 seed as a fixed inner pack on an independent outer code of size108 the
value is 108*1120=120960 (reference, not d4-derived).

Run (pinned, bounded):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u outer_milp_4plus6.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

import z7lib

AGENT_DIR = Path(__file__).resolve().parent
R1 = AGENT_DIR.parents[4] / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w22"
OFFS4 = list(itertools.product((-1, 0, 1), repeat=4))


def strict_conf(A, B, offs, d):
    Bs = set(B)
    for a in A:
        for e in offs:
            if tuple((a[k] + e[k]) % 7 for k in range(d)) in Bs:
                return True
    return False


def main():
    I4 = z7lib.load_points(R1 / "d4_M108_seed.txt", 4)
    pairs, _, _ = z7lib.private_pairs(I4, 4)
    state = [0, 1, 0, 0, 0, 1]; translate = [0, 0, 1, 0]
    sel = [i for i in range(len(pairs)) if state[i] > 0]
    R = [pairs[i][0] for i in sel]; Q = [pairs[i][1] for i in sel]
    PH = [(pairs[i][0] if state[i] == 1 else pairs[i][1]) for i in sel]
    PV = [(pairs[i][1] if state[i] == 1 else pairs[i][0]) for i in sel]
    X = z7lib.translate(I4, translate, 4)
    def nset(pts):
        out = set()
        for p in pts:
            for e in OFFS4:
                out.add(tuple((p[k] + e[k]) % 7 for k in range(4)))
        return out
    NPH, NPV = nset(PH), nset(PV)
    X0 = [x for x in X if x not in NPH and x not in NPV]
    XH = [x for x in X if x in NPH]; XV = [x for x in X if x in NPV]
    B = [x for x in I4 if x not in set(R)]
    comps = {"B": B, "R": R, "PH": PH, "PV": PV, "X0": X0, "XH": XH, "XV": XV, "X": X, "I": I4}
    names = list(comps.keys())
    S4 = sorted(set().union(*[set(v) for v in comps.values()]))
    amap = {}
    for pt in S4:
        sig = tuple(pt in set(comps[n]) for n in names)
        amap.setdefault(sig, []).append(pt)
    atoms = [amap[s] for s in sorted(amap)]
    m = len(atoms); asizes = [len(a) for a in atoms]
    conf = [[False] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            conf[i][j] = conf[j][i] = strict_conf(atoms[i], atoms[j], OFFS4, 4)
    intpairs = [(i, j) for i in range(m) for j in range(i + 1, m) if conf[i][j]]
    cross = [(i, j) for i in range(m) for j in range(m) if conf[i][j]]
    idx = {p: i for i, p in enumerate(S4)}
    edges = []
    for i, a in enumerate(S4):
        for e in OFFS4:
            if all(x == 0 for x in e):
                continue
            q = tuple((a[k] + e[k]) % 7 for k in range(4))
            j = idx.get(q)
            if j is not None and i < j:
                edges.append((i, j))
    nO = len(S4); nvar = nO * m
    rows, cols, data, ub = [], [], [], []
    r = 0
    for p in range(nO):
        for (i, j) in intpairs:
            rows += [r, r]; cols += [p * m + i, p * m + j]; data += [1.0, 1.0]; ub.append(1.0); r += 1
    for (p, q) in edges:
        for (i, j) in cross:
            rows += [r, r]; cols += [p * m + i, q * m + j]; data += [1.0, 1.0]; ub.append(1.0); r += 1
    A = csr_matrix((np.array(data), (np.array(rows), np.array(cols))), shape=(r, nvar))
    c = -np.tile(np.array(asizes, dtype=float), nO) * 10.0
    t0 = time.time()
    lp = linprog(c, A_ub=A, b_ub=np.array(ub, dtype=float), bounds=(0, 1), method="highs")
    lp_sec = time.time() - t0
    print(f"4+6 atoms {m} sizes {asizes}; outer support {nO}; edges {len(edges)}; "
          f"internal {len(intpairs)} cross {len(cross)}; vars {nvar} rows {r}", flush=True)
    print("LP status", lp.status, "upper", None if lp.fun is None else -lp.fun, "seconds", round(lp_sec, 2), flush=True)
    t0 = time.time()
    res = milp(c=c, constraints=LinearConstraint(A, -np.inf * np.ones(r), np.array(ub)),
               integrality=np.ones(nvar, dtype=int), bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               options={"time_limit": 90.0, "mip_rel_gap": 0.0, "disp": False})
    elapsed = time.time() - t0
    print("MILP status", res.status, res.message, "fun", None if res.fun is None else -res.fun,
          "dual", None if getattr(res, "mip_dual_bound", None) is None else -res.mip_dual_bound,
          "elapsed", round(elapsed, 2), flush=True)
    out = {
        "family": "4+6: outer Z7^4 support S4=218 d4-gadget pool points x inner Z7^6 packs=(union of 6 d4 atoms) x D2(M10)",
        "d4_pool_union": len(S4), "atoms": m, "atom_sizes": asizes,
        "outer_edges": len(edges), "nvar": nvar, "nconstraints": r,
        "lp_status": int(lp.status), "lp_upper_bound": None if lp.fun is None else float(-lp.fun),
        "lp_seconds": round(lp_sec, 2),
        "milp_status": int(res.status), "milp_message": str(res.message),
        "milp_incumbent": None if res.fun is None else float(-res.fun),
        "milp_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(-res.mip_dual_bound),
        "milp_seconds": round(elapsed, 2),
        "explicit_feasible_d4_outer_x_I4xD2": 108 * 108 * 10,
        "explicit_feasible_d6_M1120_seed_x_108_outer": 108 * 1120,
        "known_best_d10": 134753, "improvement": False,
        "note": "No d10 >134753 found. LP/MILP bounds for the restricted atom family; MILP time-limited 90s under load.",
    }
    (AGENT_DIR / "outer_milp_4plus6_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print("wrote outer_milp_4plus6_results.json")


if __name__ == "__main__":
    main()
