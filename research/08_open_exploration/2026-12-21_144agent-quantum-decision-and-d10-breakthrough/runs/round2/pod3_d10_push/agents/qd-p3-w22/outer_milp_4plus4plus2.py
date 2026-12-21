#!/usr/bin/env python3
"""Outer-code MILP for partition Z7^10 = Z7^2 (outer) x Z7^4 (inner block 1)
x Z7^4 (inner block 2), with mixed inner packs built from the d=4 M=108
Gao-gadget component pool.

Pool components in Z7^4: B, R, PH, PV, X0, XH, XV, X, I of the d=4 gadget
(state [0,1,0,0,0,1], translate [0,0,1,0]); their union splits into signature
atoms.  Inner atoms in Z7^8 are Cartesian products atom_i x atom_j (each is
an independent product).  Binary y[p,(i,j)] = outer point p in Z7^2 carries
inner product atom (i,j).  Constraints:
  (1) within an outer point, no two chosen product atoms conflict in Z7^8
      (conflict(i,j;k,l) = conf4(i,k) AND conf4(j,l));
  (2) across a confusable outer pair p~q, no chosen product atoms conflict
      (including the same product atom).
Objective max sum |atom_i||atom_j| y[p,(i,j)] = total code size in Z7^10.

Exact maximum over this family (outer support all of Z7^2, inner packs any
unions of d4-atom product atoms).  Recorded in outer_milp_4plus4plus2_results.json.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u outer_milp_4plus4plus2.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

import z7lib

AGENT_DIR = Path(__file__).resolve().parent
R1 = AGENT_DIR.parents[4] / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w22"
D4SEED = R1 / "d4_M108_seed.txt"
D = 4
OFFS4 = list(itertools.product((-1, 0, 1), repeat=D))


def nset(points, d):
    out = set()
    offs = list(itertools.product((-1, 0, 1), repeat=d))
    for p in points:
        for e in offs:
            out.add(tuple((p[i] + e[i]) % 7 for i in range(d)))
    return out


def build_d4_components():
    I = z7lib.load_points(D4SEED, D)
    pairs, _, _ = z7lib.private_pairs(I, D)
    state = [0, 1, 0, 0, 0, 1]
    translate = [0, 0, 1, 0]
    sel = [i for i in range(len(pairs)) if state[i] > 0]
    R = [pairs[i][0] for i in sel]
    Q = [pairs[i][1] for i in sel]
    PH = [(pairs[i][0] if state[i] == 1 else pairs[i][1]) for i in sel]
    PV = [(pairs[i][1] if state[i] == 1 else pairs[i][0]) for i in sel]
    X = z7lib.translate(I, translate, D)
    assert len(set(X)) == 108
    NPH, NPV = nset(PH, D), nset(PV, D)
    Z = NPH & NPV
    assert not (set(X) & Z)
    X0 = [x for x in X if x not in NPH and x not in NPV]
    XH = [x for x in X if x in NPH]
    XV = [x for x in X if x in NPV]
    B = [x for x in I if x not in set(R)]
    comps = {"B": B, "R": R, "PH": PH, "PV": PV, "X0": X0, "XH": XH, "XV": XV, "X": X, "I": I}
    return comps, {"PH": PH, "PV": PV, "X0": X0, "XH": XH, "XV": XV, "B": B,
                   "profile": [len(I), len(sel), len(X), len(X0), len(XH), len(XV)]}


def conflict_strict4(A, B):
    Bs = set(B)
    for a in A:
        for e in OFFS4:
            if tuple((a[k] + e[k]) % 7 for k in range(D)) in Bs:
                return True
    return False


def independent_internal4(A):
    As = set(A)
    for a in A:
        for e in OFFS4:
            if all(x == 0 for x in e):
                continue
            if tuple((a[k] + e[k]) % 7 for k in range(D)) in As:
                return False
    return True


def main():
    comps, ginfo = build_d4_components()
    print("d4 gadget profile", ginfo["profile"], "sizes", {k: len(v) for k, v in comps.items()})
    names = list(comps.keys())
    S4 = sorted(set().union(*[set(v) for v in comps.values()]))
    atoms_map = {}
    for pt in S4:
        sig = tuple(pt in set(comps[n]) for n in names)
        atoms_map.setdefault(sig, []).append(pt)
    sigs = sorted(atoms_map.keys())
    atoms = [atoms_map[s] for s in sigs]
    m = len(atoms)
    asizes = [len(a) for a in atoms]
    assert all(independent_internal4(a) for a in atoms)
    print("d4 pool union", len(S4), "atoms", m, "sizes", asizes)
    conf4 = [[False] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            v = conflict_strict4(atoms[i], atoms[j])
            conf4[i][j] = conf4[j][i] = v
    # product atoms (i,j)
    patoms = [(i, j) for i in range(m) for j in range(m)]
    pm = len(patoms)
    pweight = np.array([asizes[i] * asizes[j] for (i, j) in patoms], dtype=float)
    # internal conflict between distinct product atoms
    int_pairs = []
    for a in range(pm):
        i, j = patoms[a]
        for b in range(a + 1, pm):
            k, l = patoms[b]
            if conf4[i][k] and conf4[j][l]:
                int_pairs.append((a, b))
    # cross conflict for outer edge: all ordered pairs including same
    cross_pairs = []
    for a in range(pm):
        i, j = patoms[a]
        for b in range(pm):
            k, l = patoms[b]
            if conf4[i][k] and conf4[j][l]:
                cross_pairs.append((a, b))
    # outer Z7^2
    outer = list(itertools.product(range(7), repeat=2))
    oidx = {p: i for i, p in enumerate(outer)}
    edges = []
    for i, a in enumerate(outer):
        for e in itertools.product((-1, 0, 1), repeat=2):
            if e == (0, 0):
                continue
            q = ((a[0] + e[0]) % 7, (a[1] + e[1]) % 7)
            j = oidx[q]
            if i < j:
                edges.append((i, j))
    nO = len(outer)
    nvar = nO * pm
    print(f"product atoms {pm} weights max {pweight.max()}; internal_conf {len(int_pairs)}; "
          f"cross_conf {len(cross_pairs)}; outer edges {len(edges)}; vars {nvar}", flush=True)
    rows, cols, data, ub = [], [], [], []
    r = 0
    for p in range(nO):
        for (a, b) in int_pairs:
            rows.extend((r, r)); cols.extend((p * pm + a, p * pm + b)); data.extend((1.0, 1.0)); ub.append(1.0); r += 1
    for (p, q) in edges:
        for (a, b) in cross_pairs:
            rows.extend((r, r)); cols.extend((p * pm + a, q * pm + b)); data.extend((1.0, 1.0)); ub.append(1.0); r += 1
    A = csr_matrix((np.array(data), (np.array(rows), np.array(cols))), shape=(r, nvar))
    print("constraints", r, "nnz", A.nnz, flush=True)
    c = -np.tile(pweight, nO)
    t0 = time.time()
    res = milp(c=c, constraints=LinearConstraint(A, -np.inf * np.ones(r), np.array(ub)),
               integrality=np.ones(nvar, dtype=int), bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               options={"time_limit": 300.0, "mip_rel_gap": 0.0, "disp": False})
    elapsed = time.time() - t0
    print("MILP status", res.status, res.message, "fun", None if res.fun is None else -res.fun,
          "elapsed", round(elapsed, 2), flush=True)
    out = {
        "family": "Z7^2 outer x (Z7^4 x Z7^4 inner), inner packs = unions of d4-gadget atom product atoms",
        "d4_pool_union": len(S4), "d4_atom_sizes": asizes, "product_atoms": pm,
        "nvar": nvar, "nconstraints": r, "milp_status": int(res.status),
        "milp_message": str(res.message), "seconds": round(elapsed, 2),
        "objective": None if res.fun is None else float(-res.fun),
        "dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(-res.mip_dual_bound),
        "d4_gadget_profile": ginfo["profile"],
    }
    if res.x is not None:
        y = np.rint(res.x).astype(int).reshape(nO, pm)
        val = int(sum(int(y[p, a]) * int(pweight[a]) for p in range(nO) for a in range(pm)))
        # exact logical verification
        for p in range(nO):
            chosen = [a for a in range(pm) if y[p, a]]
            for x in range(len(chosen)):
                for yy in range(x + 1, len(chosen)):
                    i, j = patoms[chosen[x]]; k, l = patoms[chosen[yy]]
                    assert not (conf4[i][k] and conf4[j][l])
        for (p, q) in edges:
            cp = [a for a in range(pm) if y[p, a]]
            cq = [a for a in range(pm) if y[q, a]]
            for a in cp:
                i, j = patoms[a]
                for b in cq:
                    k, l = patoms[b]
                    assert not (conf4[i][k] and conf4[j][l])
        out["decoded_objective"] = val
        out["baseline_best_134753_delta"] = val - 134753
        # materialize
        pts = []
        for p in range(nO):
            for a in range(pm):
                if y[p, a]:
                    i, j = patoms[a]
                    for x in atoms[i]:
                        for z in atoms[j]:
                            pts.append(tuple(outer[p]) + tuple(x) + tuple(z))
        assert len(pts) == val == len(set(pts)), (len(pts), len(set(pts)), val)
        out["materialized_points"] = len(pts)
        if val > 134753:
            wpath = AGENT_DIR / f"witness_d10_M{val}_outer4plus4plus2.json"
            sha = z7lib.write_witness(
                wpath, f"qd-p3-w22-outer4plus4plus2-d10-M{val}-v1", 10, pts,
                source={"pod": "pod3_lower_bound", "agent": "qd-p3-w22",
                        "method": "outer-code MILP on Z7^2 x (Z7^4 x Z7^4) with d4-gadget atom product packs"},
                notes="Exact MILP optimum over outer support Z7^2 and inner packs = unions of d4-gadget atom product atoms.",
                representation="materialized_outer_code_4plus4plus2_atom_packs",
            )
            out["witness_file"] = wpath.name
            out["witness_sha256"] = sha
            print("IMPROVED WITNESS", wpath.name, "M", val, "sha", sha)
        else:
            print("no improvement over 134753; best objective", val)
        out["assignment_counts"] = {int(a): int(y[:, a].sum()) for a in range(pm)}
    (AGENT_DIR / "outer_milp_4plus4plus2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print("wrote outer_milp_4plus4plus2_results.json")


if __name__ == "__main__":
    main()
