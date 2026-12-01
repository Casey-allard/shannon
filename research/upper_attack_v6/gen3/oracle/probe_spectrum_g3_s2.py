#!/usr/bin/env python3
"""
Gen 3 Phase B — Probe G3-S2 for `@theorist-spectrum`:
Exact F_2 CP-SAT decision for the Weakly-Fitting Minrank Conjecture on Petersen-10 (P_10):
  alpha(P_10) = theta(P_10) = 4 < 5 = minrk_{F_2}(P_10).
Tests wsr_{F_2}^{(3)}(P_10) <= 4 across ALL 4 splits: (4,0,0), (3,1,0), (2,2,0), (2,1,1),
using exact GL_{m1}(F_2) x S_4 symmetry breaking on a maximum independent set I of size 4!
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model


def build_petersen10() -> Tuple[np.ndarray, List[Tuple[int, int]]]:
    """
    Build Petersen-10 = Kneser graph KG(5, 2) ordered so vertices {0, 1, 2, 3}
    form the star maximum independent set I = {{0,1}, {0,2}, {0,3}, {0,4}}!
    """
    verts = [(0, 1), (0, 2), (0, 3), (0, 4)] + [
        (i, j) for i in range(1, 5) for j in range(i + 1, 5)
    ]
    assert len(verts) == 10
    A = np.zeros((10, 10), dtype=np.int64)
    for u in range(10):
        for v in range(u + 1, 10):
            if set(verts[u]).isdisjoint(verts[v]):
                A[u, v] = A[v, u] = 1
    # Verify 3-regular, 15 edges, {0,1,2,3} independent
    assert np.all(np.sum(A, axis=1) == 3)
    assert np.sum(A[:4, :4]) == 0
    return A, verts


def weak_forb_mask_3(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    ne = (A == 0)
    indep = ne[:, :, None] & ne[:, None, :] & ne[None, :, :]
    idx = np.arange(n)
    indep[idx, idx, idx] = False
    return indep


def solve_wsr3_f2_petersen(
    A: np.ndarray,
    split: Tuple[int, int, int],
    max_time_s: float = 20.0,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    n = A.shape[0]
    m1, m2, m3 = split
    assert m1 + m2 + m3 == 4
    forb = weak_forb_mask_3(A)

    model = cp_model.CpModel()
    a_v = [[model.NewBoolVar(f"a_{r}_{u}") for u in range(n)] for r in range(m1)]
    M_v = [[[model.NewBoolVar(f"M_{r}_{v}_{w}") for w in range(n)] for v in range(n)] for r in range(m1)]
    b_v = [[model.NewBoolVar(f"b_{r}_{v}") for v in range(n)] for r in range(m2)]
    N_v = [[[model.NewBoolVar(f"N_{r}_{u}_{w}") for w in range(n)] for u in range(n)] for r in range(m2)]
    c_v = [[model.NewBoolVar(f"c_{r}_{w}") for w in range(n)] for r in range(m3)]
    P_v = [[[model.NewBoolVar(f"P_{r}_{u}_{v}") for v in range(n)] for u in range(n)] for r in range(m3)]

    # Exact symmetry breaking on independent set I = {0, 1, 2, 3}:
    # Since sr(T|_{I^3}) = sr(I_4) = 4 = m1 + m2 + m3:
    # 1. {a_r|_I} must be linearly independent over F_2 (else sr(I_4) <= 3, impossible!).
    #    Via GL_{m1}(F_2) on mode-1 summands + S_4 <= Aut(P_10) on I = {0,1,2,3},
    #    WLOG a_r(u) == delta_{r, u} for all 0 <= r < m1, 0 <= u < m1!
    for r in range(m1):
        for u in range(m1):
            model.Add(a_v[r][u] == (1 if r == u else 0))

    # 2. Mode-2 vectors {b_r|_I} must also be linearly independent over F_2!
    #    Via GL_{m2}(F_2), we can put [b_r|_I] in RREF!
    #    - For m2 == 1: b_0|_I != 0.
    #    - For m2 == 2: b_0|_I != 0, b_1|_I != 0, b_0|_I != b_1|_I, and lex(b_0|_I) < lex(b_1|_I).
    if m2 >= 1:
        for r in range(m2):
            model.Add(sum(b_v[r][u] for u in range(4)) >= 1)
    if m2 == 2:
        # Lex order on 4-bit integer val(b_r|_I) in 1..15:
        val0 = 8 * b_v[0][0] + 4 * b_v[0][1] + 2 * b_v[0][2] + b_v[0][3]
        val1 = 8 * b_v[1][0] + 4 * b_v[1][1] + 2 * b_v[1][2] + b_v[1][3]
        model.Add(val0 < val1)
    if m3 >= 1:
        for r in range(m3):
            model.Add(sum(c_v[r][u] for u in range(4)) >= 1)

    # 3. Extra exact symmetry breaking when m1 == 4 (minrk_{F_2} check):
    #    T_{u,v,w} = sum_{r=0}^3 a_r(u) M_r(v, w) -> fixing v=w=u gives M_u(u,u)=1, M_r(u,u)=0 for r!=u on I!
    #    (Already implied by T|_{I^3} == I_4 constraints below!)

    def add_and(x, y, name: str):
        z = model.NewBoolVar(name)
        model.AddBoolAnd([x, y]).OnlyEnforceIf(z)
        model.AddBoolOr([x.Not(), y.Not()]).OnlyEnforceIf(z.Not())
        return z

    # Constrained triples: diagonal (rhs=1) + weakly-fitting forbidden triples (rhs=0)
    triples = [(u, u, u, 1) for u in range(n)]
    for u, v, w in np.argwhere(forb):
        triples.append((int(u), int(v), int(w), 0))

    for idx_t, (u, v, w, rhs) in enumerate(triples):
        prods = []
        for r in range(m1):
            prods.append(add_and(a_v[r][u], M_v[r][v][w], f"p1_{idx_t}_{r}"))
        for r in range(m2):
            prods.append(add_and(b_v[r][v], N_v[r][u][w], f"p2_{idx_t}_{r}"))
        for r in range(m3):
            prods.append(add_and(c_v[r][w], P_v[r][u][v], f"p3_{idx_t}_{r}"))
        # Parity mod 2 == rhs: sum(prods) - 2*k == rhs
        k_var = model.NewIntVar(0, len(prods) // 2, f"k_{idx_t}")
        model.Add(sum(prods) - 2 * k_var == rhs)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = float(max_time_s)
    st = solver.Solve(model)
    dt = time.perf_counter() - t0
    st_name = solver.StatusName(st)

    res: Dict[str, Any] = {
        "split": list(split),
        "n_triples": len(triples),
        "status": st_name,
        "elapsed_s": dt,
        "branches": int(solver.NumBranches()),
        "conflicts": int(solver.NumConflicts()),
    }

    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        # Reconstruct exact F_2 tensor and independently verify weakly-fitting conditions!
        T = np.zeros((n, n, n), dtype=np.int64)
        a_sol = [[solver.Value(a_v[r][u]) for u in range(n)] for r in range(m1)]
        M_sol = [[[solver.Value(M_v[r][v][w]) for w in range(n)] for v in range(n)] for r in range(m1)]
        b_sol = [[solver.Value(b_v[r][v]) for v in range(n)] for r in range(m2)]
        N_sol = [[[solver.Value(N_v[r][u][w]) for w in range(n)] for u in range(n)] for r in range(m2)]
        c_sol = [[solver.Value(c_v[r][w]) for w in range(n)] for r in range(m3)]
        P_sol = [[[solver.Value(P_v[r][u][v]) for v in range(n)] for u in range(n)] for r in range(m3)]
        for r in range(m1):
            T ^= np.einsum("u,vw->uvw", np.array(a_sol[r]), np.array(M_sol[r]))
        for r in range(m2):
            T ^= np.einsum("v,uw->uvw", np.array(b_sol[r]), np.array(N_sol[r]))
        for r in range(m3):
            T ^= np.einsum("w,uv->uvw", np.array(c_sol[r]), np.array(P_sol[r]))
        T %= 2
        diag_ok = all(int(T[u, u, u]) == 1 for u in range(n))
        forb_ok = int(np.sum(T[forb])) == 0
        assert diag_ok and forb_ok, f"SAT witness failed verification! diag={diag_ok}, forb={forb_ok}"
        res["verified_exact_witness"] = True
        res["a_sol"] = a_sol
        res["b_sol"] = b_sol
        res["c_sol"] = c_sol
        print(f"  !!! P_10 split {split}: SAT (VERIFIED EXACT COUNTEREXAMPLE!) in {dt:.2f}s !!!")
    else:
        print(f"  P_10 split {split}: {st_name} in {dt:.2f}s (branches={res['branches']}, conflicts={res['conflicts']})")

    return res


def main() -> None:
    t0 = time.perf_counter()
    A, verts = build_petersen10()
    forb = weak_forb_mask_3(A)
    print(f"=== Probe G3-S2: Petersen-10 wsr_{{F_2}}^{{(3)}}(P_10) <= 4 (forb triples={int(np.sum(forb))}) ===")

    # Quick sanity check: verify minrk_{F_2}(P_10) > 4 via split (4,0,0), then test (3,1,0), (2,2,0), (2,1,1)!
    splits = [(4, 0, 0), (3, 1, 0), (2, 2, 0), (2, 1, 1)]
    results = []
    for sp in splits:
        results.append(solve_wsr3_f2_petersen(A, sp, max_time_s=18.0))

    out = {
        "graph": "Petersen-10 (KG(5,2))",
        "alpha": 4,
        "minrk_F2": 5,
        "elapsed_s": time.perf_counter() - t0,
        "splits": results,
    }
    out_path = Path(__file__).with_name("probe_spectrum_g3_s2_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved G3-S2 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
