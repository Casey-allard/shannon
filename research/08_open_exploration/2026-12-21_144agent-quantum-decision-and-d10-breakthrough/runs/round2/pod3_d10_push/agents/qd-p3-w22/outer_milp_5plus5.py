#!/usr/bin/env python3
"""Two-layer 5+5 outer-code MILP with mixed inner packs from the canonical
Polak-Schrijver / Gao pools.

Outer space: S_all = union of the 9 canonical pool components in Z7^5
(B5, R5_centers, PH5, PV5, X05, XH5, XV5, X5, canonical_PS_I5), |S_all|=710.
The pool points split into 9 signature atoms (size 19,26,290,3,5,5,3,327,32).
Inner pack at each outer point p in S_all is any internally independent union
of atoms; the atom-level cross-confusability matrix is exact.  Binary variable
y[p,i] = outer point p's inner fiber contains atom i.  Exact MILP constraints:
  (1) for every p and conflicting atom pair i<j: y[p,i]+y[p,j]<=1 (internal);
  (2) for every outer-confusable pair p~p' and every (i,j) with i~j
      (including i=j): y[p,i]+y[p',j]<=1 (cross-fiber independence).
Objective max sum_{p,i} |atom_i| y[p,i] = total code size.

This is an exact maximum over the family {outer support subset S_all, inner
packs = unions of the 9 canonical atoms}; the canonical Gao product M=134753
is one feasible assignment.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u outer_milp_5plus5.py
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
BASE = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w09/base_data.json")
NAMES = ["B5", "R5_centers", "PH5", "PV5", "X05", "XH5", "XV5", "X5", "canonical_PS_I5"]
OFFS5 = list(itertools.product((-1, 0, 1), repeat=5))
OFFS4 = list(itertools.product((-1, 0, 1), repeat=4))


def conflict_strict(A, B):
    Bs = set(B)
    for a in A:
        for e in OFFS5:
            if tuple((a[k] + e[k]) % 7 for k in range(5)) in Bs:
                return True
    return False


def independent_internal(A):
    As = set(A)
    for a in A:
        for e in OFFS5:
            if all(x == 0 for x in e):
                continue
            if tuple((a[k] + e[k]) % 7 for k in range(5)) in As:
                return False
    return True


def main():
    base = json.loads(BASE.read_text())
    comp = {k: [tuple(x) for x in base[k]] for k in NAMES}
    Sall = sorted(set().union(*[set(v) for v in comp.values()]))
    idx = {p: i for i, p in enumerate(Sall)}
    atoms_map = {}
    for pt in Sall:
        sig = tuple(pt in set(comp[n]) for n in NAMES)
        atoms_map.setdefault(sig, []).append(pt)
    sigs = sorted(atoms_map.keys())
    atoms = [atoms_map[s] for s in sigs]
    m = len(atoms)
    sizes = [len(a) for a in atoms]
    assert sum(sizes) == len(Sall) == 710 and m == 9
    assert all(independent_internal(a) for a in atoms)
    conf = [[False] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            v = conflict_strict(atoms[i], atoms[j])
            conf[i][j] = conf[j][i] = v
    internal_pairs = [(i, j) for i in range(m) for j in range(i + 1, m) if conf[i][j]]
    cross_pairs = [(i, j) for i in range(m) for j in range(m) if conf[i][j]]
    # outer confusable edges
    Sset = set(Sall)
    edges = []
    for i, a in enumerate(Sall):
        for e in OFFS5:
            if all(x == 0 for x in e):
                continue
            q = tuple((a[k] + e[k]) % 7 for k in range(5))
            j = idx.get(q)
            if j is not None and i < j:
                edges.append((i, j))
    print(f"atoms {m} sizes {sizes}; internal_conf_pairs {len(internal_pairs)}; "
          f"cross_conf_pairs {len(cross_pairs)}; outer_edges {len(edges)}")
    n_outer = len(Sall)
    nvar = n_outer * m
    # variable index p*m + i
    rows, cols, data, ub = [], [], [], []
    r = 0
    # (1) internal atom conflicts per outer point
    for p in range(n_outer):
        for (i, j) in internal_pairs:
            rows.extend((r, r)); cols.extend((p * m + i, p * m + j)); data.extend((1.0, 1.0)); ub.append(1.0); r += 1
    # (2) outer edge cross constraints
    for (p, q) in edges:
        for (i, j) in cross_pairs:
            rows.extend((r, r)); cols.extend((p * m + i, q * m + j)); data.extend((1.0, 1.0)); ub.append(1.0); r += 1
    A = csr_matrix((np.array(data), (np.array(rows), np.array(cols))), shape=(r, nvar))
    print("MILP variables", nvar, "constraints", r, "nnz", A.nnz, flush=True)
    c = -np.tile(np.array(sizes, dtype=float), n_outer)
    t0 = time.time()
    res = milp(c=c, constraints=LinearConstraint(A, -np.inf * np.ones(r), np.array(ub)),
               integrality=np.ones(nvar, dtype=int), bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               options={"time_limit": 1200.0, "mip_rel_gap": 0.0, "disp": False})
    elapsed = time.time() - t0
    print("status", res.status, res.message, "elapsed", round(elapsed, 2),
          "fun", -res.fun if res.fun is not None else None, "bound", getattr(res, "mip_dual_bound", None), flush=True)
    out = {
        "family": "two-layer 5+5, outer support S_all=union of 9 canonical PS/Gao components (710 pts), inner packs = unions of 9 signature atoms",
        "outer_edges": len(edges), "atom_sizes": sizes,
        "internal_conf_pairs": internal_pairs, "cross_conf_pairs": cross_pairs,
        "nvar": nvar, "nconstraints": r,
        "milp_status": int(res.status), "milp_message": str(res.message),
        "seconds": round(elapsed, 2),
        "objective_upper_or_optimum": None if res.fun is None else float(-res.fun),
        "dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(-res.mip_dual_bound),
    }
    if res.x is not None:
        y = np.rint(res.x).astype(int).reshape(n_outer, m)
        assert np.all((y == 0) | (y == 1))
        val = int(sum(sizes[i] * int(y[p, i]) for p in range(n_outer) for i in range(m)))
        # verify constraints exactly in integer logic
        for p in range(n_outer):
            chosen = [i for i in range(m) if y[p, i]]
            for a in range(len(chosen)):
                for b in range(a + 1, len(chosen)):
                    assert not conf[chosen[a]][chosen[b]]
        for (p, q) in edges:
            cp = [i for i in range(m) if y[p, i]]
            cq = [j for j in range(m) if y[q, j]]
            for i in cp:
                for j in cq:
                    assert not conf[i][j]
        out["decoded_objective"] = val
        out["best_below_or_above_134753"] = val - 134753
        # materialize full d=10 witness
        pts = []
        for p in range(n_outer):
            for i in range(m):
                if y[p, i]:
                    for z in atoms[i]:
                        pts.append(tuple(Sall[p]) + z)
        out["materialized_points"] = len(pts)
        out["unique_points"] = len(set(pts))
        assert len(pts) == val == len(set(pts))
        if val > 134753:
            wpath = AGENT_DIR / f"witness_d10_M{val}_outer5plus5_atoms.json"
            sha = z7lib.write_witness(
                wpath, f"qd-p3-w22-outer5plus5-atoms-d10-M{val}-v1", 10, pts,
                source={"pod": "pod3_lower_bound", "agent": "qd-p3-w22",
                        "method": "two-layer 5+5 outer-code MILP over canonical PS/Gao pool atoms"},
                notes="Exact MILP optimum over outer support S_all=710 canonical-pool points and inner packs = unions of 9 signature atoms.",
                representation="materialized_outer_code_5plus5_atom_packs",
            )
            out["witness_file"] = wpath.name
            out["witness_sha256"] = sha
            print("IMPROVED WITNESS", wpath.name, "M", val, "sha", sha)
        else:
            print("no improvement over 134753; best objective", val)
        out["assignment_counts"] = {int(i): int(y[:, i].sum()) for i in range(m)}
        out["selected_atoms_per_outer_count"] = {str(k): int(v) for k, v in
                                                  zip(*np.unique(y.sum(axis=1), return_counts=True))}
    (AGENT_DIR / "outer_milp_5plus5_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print("wrote outer_milp_5plus5_results.json")


if __name__ == "__main__":
    main()
