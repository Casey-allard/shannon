#!/usr/bin/env python3
"""LP-relaxation upper bounds and explicit feasible values for the two
outer-code MILP families (5+5 canonical-pool atoms; 4+4+2 d4-atom products).

LP relaxation is solved exactly by HiGHS linprog; the MILPs themselves were
time-limited under heavy machine load (see *_results.json).  Also records a
few explicit feasible assignments for calibration.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u outer_lp_bounds.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

import z7lib

AGENT_DIR = Path(__file__).resolve().parent
BASE = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w09/base_data.json")
R1 = AGENT_DIR.parents[4] / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w22"
NAMES = ["B5", "R5_centers", "PH5", "PV5", "X05", "XH5", "XV5", "X5", "canonical_PS_I5"]
OFFS5 = list(itertools.product((-1, 0, 1), repeat=5))
OFFS4 = list(itertools.product((-1, 0, 1), repeat=4))


def strict_conf_set(A, B, offs, d):
    Bs = set(B)
    for a in A:
        for e in offs:
            if tuple((a[k] + e[k]) % 7 for k in range(d)) in Bs:
                return True
    return False


def internal_indep(A, offs, d):
    As = set(A)
    for a in A:
        for e in offs:
            if all(x == 0 for x in e):
                continue
            if tuple((a[k] + e[k]) % 7 for k in range(d)) in As:
                return False
    return True


def solve_lp(c, rows, cols, data, ub, r, nvar):
    A = csr_matrix((np.array(data, dtype=float), (np.array(rows), np.array(cols))), shape=(r, nvar))
    t0 = time.time()
    res = linprog(c, A_ub=A, b_ub=np.array(ub, dtype=float), bounds=(0, 1), method="highs")
    return {"status": int(res.status), "message": str(res.message), "lp_value": None if res.fun is None else float(-res.fun),
            "x": res.x, "seconds": round(time.time() - t0, 2)}


def build_5plus5():
    base = json.loads(BASE.read_text())
    comp = {k: [tuple(x) for x in base[k]] for k in NAMES}
    Sall = sorted(set().union(*[set(v) for v in comp.values()]))
    idx = {p: i for i, p in enumerate(Sall)}
    amap = {}
    for pt in Sall:
        sig = tuple(pt in set(comp[n]) for n in NAMES)
        amap.setdefault(sig, []).append(pt)
    atoms = [amap[s] for s in sorted(amap)]
    m = len(atoms); sizes = [len(a) for a in atoms]
    conf = [[False] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            conf[i][j] = conf[j][i] = strict_conf_set(atoms[i], atoms[j], OFFS5, 5)
    int_pairs = [(i, j) for i in range(m) for j in range(i + 1, m) if conf[i][j]]
    cross = [(i, j) for i in range(m) for j in range(m) if conf[i][j]]
    Sset = set(Sall); edges = []
    for i, a in enumerate(Sall):
        for e in OFFS5:
            if all(x == 0 for x in e):
                continue
            q = tuple((a[k] + e[k]) % 7 for k in range(5))
            j = idx.get(q)
            if j is not None and i < j:
                edges.append((i, j))
    nO = len(Sall); nvar = nO * m
    rows, cols, data, ub = [], [], [], []
    r = 0
    for p in range(nO):
        for (i, j) in int_pairs:
            rows += [r, r]; cols += [p * m + i, p * m + j]; data += [1.0, 1.0]; ub.append(1.0); r += 1
    for (p, q) in edges:
        for (i, j) in cross:
            rows += [r, r]; cols += [p * m + i, q * m + j]; data += [1.0, 1.0]; ub.append(1.0); r += 1
    c = -np.tile(np.array(sizes, dtype=float), nO)
    lp = solve_lp(c, rows, cols, data, ub, r, nvar)
    return {"family": "5+5 outer support S_all(710) x inner packs=unions of 9 canonical atoms",
            "nvar": nvar, "nconstraints": r, "atom_sizes": sizes,
            "outer_edges": len(edges), "internal_conf_pairs": len(int_pairs), "cross_conf_pairs": len(cross),
            "lp_status": lp["status"], "lp_message": lp["message"], "lp_upper_bound": lp["lp_value"],
            "lp_seconds": lp["seconds"],
            "known_feasible_canonical_Gao": 134753,
            "known_feasible_pure_I5xI5": 367 * 367,
            "feasible_lower_bound": 134753,
            "baseline_best": 134753,
            "improvement": False,
            "note": "LP upper bound is exact relaxation of the atom-pack MILP family; MILP optimum unresolved at 1200s wall time limit under load."}


def build_4plus4plus2():
    I4 = z7lib.load_points(R1 / "d4_M108_seed.txt", 4)
    pairs, _, _ = z7lib.private_pairs(I4, 4)
    state = [0, 1, 0, 0, 0, 1]; translate = [0, 0, 1, 0]
    sel = [i for i in range(len(pairs)) if state[i] > 0]
    R = [pairs[i][0] for i in sel]; Q = [pairs[i][1] for i in sel]
    PH = [(pairs[i][0] if state[i] == 1 else pairs[i][1]) for i in sel]
    PV = [(pairs[i][1] if state[i] == 1 else pairs[i][0]) for i in sel]
    X = z7lib.translate(I4, translate, 4)
    offs = list(itertools.product((-1, 0, 1), repeat=4))
    def nset(pts):
        out = set()
        for p in pts:
            for e in offs:
                out.add(tuple((p[k] + e[k]) % 7 for k in range(4)))
        return out
    NPH, NPV = nset(PH), nset(PV); Z = NPH & NPV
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
            conf[i][j] = conf[j][i] = strict_conf_set(atoms[i], atoms[j], OFFS4, 4)
    patoms = [(i, j) for i in range(m) for j in range(m)]
    pm = len(patoms)
    pw = np.array([asizes[i] * asizes[j] for (i, j) in patoms], dtype=float)
    intpairs = []
    for a in range(pm):
        i, j = patoms[a]
        for b in range(a + 1, pm):
            k, l = patoms[b]
            if conf[i][k] and conf[j][l]:
                intpairs.append((a, b))
    cross = []
    for a in range(pm):
        i, j = patoms[a]
        for b in range(pm):
            k, l = patoms[b]
            if conf[i][k] and conf[j][l]:
                cross.append((a, b))
    outer = list(itertools.product(range(7), repeat=2)); oidx = {p: i for i, p in enumerate(outer)}
    edges = []
    for i, a in enumerate(outer):
        for e in itertools.product((-1, 0, 1), repeat=2):
            if e == (0, 0):
                continue
            q = ((a[0] + e[0]) % 7, (a[1] + e[1]) % 7); j = oidx[q]
            if i < j:
                edges.append((i, j))
    nO = 49; nvar = nO * pm
    rows, cols, data, ub = [], [], [], []
    r = 0
    for p in range(nO):
        for (a, b) in intpairs:
            rows += [r, r]; cols += [p * pm + a, p * pm + b]; data += [1.0, 1.0]; ub.append(1.0); r += 1
    for (p, q) in edges:
        for (a, b) in cross:
            rows += [r, r]; cols += [p * pm + a, q * pm + b]; data += [1.0, 1.0]; ub.append(1.0); r += 1
    c = -np.tile(pw, nO)
    lp = solve_lp(c, rows, cols, data, ub, r, nvar)
    return {"family": "4+4+2: outer Z7^2 (49 pts) x inner Z7^4xZ7^4 packs = unions of d4-gadget atom product atoms",
            "d4_pool_union": len(S4), "d4_atom_sizes": asizes, "product_atoms": pm,
            "nvar": nvar, "nconstraints": r,
            "lp_status": lp["status"], "lp_message": lp["message"], "lp_upper_bound": lp["lp_value"],
            "lp_seconds": lp["seconds"],
            "explicit_feasible_pure_product": 10 * 108 * 108,
            "explicit_feasible_note": "outer d2 M10 code x I4 x I4 => 10*11664=116640 (I4xI4 is a union of product atoms in the family)",
            "known_best_d10": 134753, "improvement": False,
            "note": "LP upper bound is exact relaxation of the d4-atom product-pack MILP family; MILP time-limited with weak incumbent (dual bound 145200 at 300s wall)."}


def main():
    out = {"5plus5": build_5plus5(), "4plus4plus2": build_4plus4plus2()}
    (AGENT_DIR / "outer_lp_bounds_results.json").write_text(json.dumps(out, indent=1) + "\n")
    for k, v in out.items():
        print(k, "LP upper", v["lp_upper_bound"], "status", v["lp_status"], "vars", v["nvar"],
              "rows", v["nconstraints"], "seconds", v["lp_seconds"])


if __name__ == "__main__":
    main()
