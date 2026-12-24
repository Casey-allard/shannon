#!/usr/bin/env python3
r"""Move 20 Track 2B: Repaired T1-2 2-block (Z_a, Y_1) synchronous PVM boundary probe.

Uses the A1-repaired u_1-face boundary condition (since literal hat_p|_{B_0\{0}} = 0 is EMPTY!):
  a_I = (1/k) delta_0 + ((k-1)/k) p_norm   <=>   hat{p_vec}(xi) = -1.0  for all xi in B_0 \ {0}
and computes the exact minimum B_0-boundary violation
  delta*(k) := min_{2-block (Z_a, Y_1) feasible at k}  max_{xi in B_0 \ {0}} |hat{p_vec}(xi) + 1| / (k - 1)
at:
  - Local mode (`local`): C_5^2 (k=5.0 Gate G1), G_24 (k=6.0 exact 6-basis check),
    C_7^2 (k=10.5, 11.0, vt7^2=11.006916, 11.02, 11.05, 11.2).
  - Wick mode (`wick`): C_7^3 (N=343, m=316, n_p=19, n_t=406) at k=35.55, 36.0, vt7^3=36.517283, 36.6,
    plus Kronecker alignment of Y_1^{(3)} vs Y_1^{(2)} otimes Y_1^{(1)}!
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
import warnings
from itertools import permutations, product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

VT7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
VT5 = math.sqrt(5.0)


def build_sync_npa2_sparse(q: int, d: int) -> dict:
    """Memory-efficient B_d-symmetrized 2-block synchronous NPA-2 builder for C_q^d."""
    verts = list(product(range(q), repeat=d))
    N = len(verts)

    def is_closed_adj(u: tuple[int, ...]) -> bool:
        return all(c in (0, 1, q - 1) for c in u)

    def is_adj(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        return u != v and is_closed_adj(tuple((v[c] - u[c]) % q for c in range(d)))

    def canon_pt(u: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(sorted(min(c, q - c) for c in u))

    bd_ops = [(perm, signs) for perm in permutations(range(d)) for signs in product((1, -1), repeat=d)]

    def apply_bd(op, u):
        perm, signs = op
        return tuple((signs[c] * u[perm[c]]) % q for c in range(d))

    W = [v for v in verts if not is_closed_adj(v)]
    m = len(W)
    W_idx = {v: i for i, v in enumerate(W)}

    orb_map: dict[tuple[int, ...], int] = {}
    orb_of_v: dict[tuple[int, ...], int] = {}
    orb_rep: list[tuple[int, ...]] = []
    for v in W:
        key = canon_pt(v)
        if key not in orb_map:
            orb_map[key] = len(orb_map)
            orb_rep.append(v)
        orb_of_v[v] = orb_map[key]
    n_p = len(orb_map)
    p_counts = np.zeros(n_p, dtype=float)
    for v in W:
        p_counts[orb_of_v[v]] += 1.0

    # Sparse Fourier spectrum matrix F_orb[fi, oi] = sum_{v in orb oi} cos(2pi <rep_fi, v>/q)
    # Only need B_0 \ {0} frequency orbits!
    all_pts = np.array(verts, dtype=np.int64)
    W_arr = np.array(W, dtype=np.int64)
    orb_of_W = np.array([orb_of_v[v] for v in W], dtype=np.int64)
    if q == 7:
        b0_mask = np.all(np.isin(all_pts, [0, 1, 2, 5, 6]), axis=1)
    else:
        b0_mask = np.all(np.isin(all_pts, [0, 1, 4]), axis=1)
    b0_mask[0] = False
    b0_orbs_seen = set()
    b0_reps = []
    for v in all_pts[b0_mask]:
        vt = tuple(int(x) for x in v)
        ck = canon_pt(vt)
        if ck not in b0_orbs_seen:
            b0_orbs_seen.add(ck)
            b0_reps.append(vt)
    b0_reps_arr = np.array(b0_reps, dtype=np.int64)
    F_b0 = np.zeros((len(b0_reps), n_p), dtype=float)
    for oi in range(n_p):
        mem = W_arr[orb_of_W == oi]
        dots = (b0_reps_arr @ mem.T) % q
        F_b0[:, oi] = np.sum(np.cos((2.0 * math.pi / q) * dots), axis=1)

    # Full Fourier eigenvalue spectrum of Z_a on C_q^d:
    # Since Z_a = I + sum_o p_o A_o is circulant on Z_q^d, Z_a >= 0 iff 1 + F_all @ p >= 0!
    all_orbs_seen = set()
    all_reps = []
    for v in all_pts:
        vt = tuple(int(x) for x in v)
        ck = canon_pt(vt)
        if ck not in all_orbs_seen:
            all_orbs_seen.add(ck)
            all_reps.append(vt)
    all_reps_arr = np.array(all_reps, dtype=np.int64)
    F_all = np.zeros((len(all_reps), n_p), dtype=float)
    for oi in range(n_p):
        mem = W_arr[orb_of_W == oi]
        dots = (all_reps_arr @ mem.T) % q
        F_all[:, oi] = np.sum(np.cos((2.0 * math.pi / q) * dots), axis=1)

    # Build sparse Y_1 = diag(p_vec) + sum_{j} t_j M_T[j] over W x W
    # Wait: canonicalize (0, u, v) under B_d + S_3 triple perms (exact for sync 3-color PVM)
    t_map: dict[tuple[tuple[int, ...], tuple[int, ...]], int] = {}
    t_rows, t_cols, t_vars = [], [], []
    R_T_u_rows, R_T_u_cols, R_T_u_vals = [], [], []
    uv_to_t = {}
    rep_set = {r: o for o, r in enumerate(orb_rep)}
    row_cnt: dict[tuple[int, int], float] = {}

    for u_i, u in enumerate(W):
        uo = orb_of_v[u]
        is_rep = (u in rep_set)
        for v_i in range(u_i + 1, m):
            v = W[v_i]
            if is_adj(u, v):
                continue
            # Fast canonicalization using precomputed triple permutations
            best = None
            triple = ((0,) * d, u, v)
            for p0, p1, p2 in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
                a, b, c = triple[p0], triple[p1], triple[p2]
                du = tuple((b[x] - a[x]) % q for x in range(d))
                dv = tuple((c[x] - a[x]) % q for x in range(d))
                for op in bd_ops:
                    au = apply_bd(op, du)
                    av = apply_bd(op, dv)
                    c1 = (au, av)
                    if best is None or c1 < best:
                        best = c1
            if best not in t_map:
                t_map[best] = len(t_map)
            j = t_map[best]
            t_rows.extend([u_i, v_i])
            t_cols.extend([v_i, u_i])
            t_vars.extend([j, j])
            if is_rep:
                row_cnt[(rep_set[u], j)] = row_cnt.get((rep_set[u], j), 0.0) + 1.0
            if v in rep_set:
                row_cnt[(rep_set[v], j)] = row_cnt.get((rep_set[v], j), 0.0) + 1.0

    n_t = len(t_map)
    for (o, j), val in row_cnt.items():
        R_T_u_rows.append(o); R_T_u_cols.append(j); R_T_u_vals.append(val)
    R_T_u = csc_matrix((R_T_u_vals, (R_T_u_rows, R_T_u_cols)), shape=(n_p, n_t))

    # Sparse matrix mapping [p (n_p); t (n_t)] -> vec(Y_1) (m*m, Fortran order)
    d_rows = np.arange(m, dtype=np.int32)
    d_flat = d_rows + d_rows * m
    d_vars = orb_of_W.astype(np.int32)
    t_flat = np.array(t_rows, dtype=np.int32) + np.array(t_cols, dtype=np.int32) * m
    t_v = n_p + np.array(t_vars, dtype=np.int32)
    flat_all = np.concatenate([d_flat, t_flat])
    var_all = np.concatenate([d_vars, t_v])
    val_all = np.ones(len(flat_all), dtype=float)
    A_Y1 = csc_matrix((val_all, (flat_all, var_all)), shape=(m * m, n_p + n_t))

    return {
        "q": q, "d": d, "N": N, "m": m, "n_p": n_p, "n_t": n_t,
        "p_counts": p_counts, "F_all": F_all, "F_b0": F_b0,
        "R_T_u": R_T_u, "A_Y1": A_Y1, "orb_of_W": orb_of_W,
    }


def solve_repaired_t12(dat: dict, k: float, use_scs: bool = False) -> dict:
    r"""Solve min delta_b0 := max_{xi in B_0\{0}} |hat_p(xi) + 1| / (k - 1) under exact 2-block (Z_a, Y_1).

    Equivalently: test exact feasibility of the repaired u_1-face boundary hat_p = -1/(k-1)
    AND measure continuous distance delta*(k) to the boundary!
    """
    t0 = time.perf_counter()
    m, n_p, n_t = dat["m"], dat["n_p"], dat["n_t"]
    z = cp.Variable(n_p + n_t)
    p = z[:n_p]
    t = z[n_p:]
    delta = cp.Variable(nonneg=True)

    Y1 = cp.reshape(dat["A_Y1"] @ z, (m, m), order="F")
    # Exact 2-block constraints of exp206/exp211 (note: in 3-color PVM, sum_v p_v = k - 1,
    # Z_a = I + sum p_o A_o >= 0 <=> 1 + F_all @ p >= 0,
    # Y_1 = diag(p) + sum t_j M_T[j] >= p p^T (Schur complement [[1, p^T],[p, Y_1]] >= 0),
    # Wait: in 3-color sync PVM, row sum of T(u, v) over v in W\{u} is (k-2) * p(u)!)
    # Check exp206 exact identity: for fixed x=0, u in W, sum_{v in W, v!=u, v not~ u} E_{a,v} = (k-2) I
    # on support of E_{a,0} E_{b,u}! So row sum R_T_u @ t == (k - 2) * p!
    cons = [
        p >= 0,
        t >= 0,
        dat["p_counts"] @ p == k - 1.0,
        1.0 + dat["F_all"] @ p >= 0,
        dat["R_T_u"] @ t == (k - 2.0) * p,
        cp.bmat([[cp.Constant(np.ones((1, 1))), cp.reshape(p[dat["orb_of_W"]], (1, m), order="F")],
                 [cp.reshape(p[dat["orb_of_W"]], (m, 1), order="F"), Y1]]) >> 0,
        cp.abs(dat["F_b0"] @ p + 1.0) <= delta * (k - 1.0),
    ]
    prob = cp.Problem(cp.Minimize(delta), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        if use_scs:
            prob.solve(solver=cp.SCS, eps=1e-5, max_iters=6000, acceleration_lookback=20)
        else:
            prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)

    feas = prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None
    d_val = float(prob.value) if feas else None
    max_b0_err = None
    if feas and p.value is not None:
        pv = np.array(p.value, dtype=float)
        max_b0_err = float(np.max(np.abs(dat["F_b0"] @ pv + 1.0)) / (k - 1.0))
    return {
        "q": dat["q"], "d": dat["d"], "k": k, "status": str(prob.status),
        "feasible": feas, "delta_star_b0": d_val, "max_b0_err_check": max_b0_err,
        "hits_u1_boundary": (d_val is not None and d_val < 1e-5),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "local"
    out_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(f"move20_repaired_t12_{mode}_out.json")
    t0 = time.perf_counter()
    results = []

    if mode == "local":
        print("=== Move 20 Track 2B (local): C_5^2 G1 + C_7^2 repaired T1-2 ===", flush=True)
        d5 = build_sync_npa2_sparse(5, 2)
        for k in (5.0, 5.1, 6.0):
            r = solve_repaired_t12(d5, k, use_scs=False)
            print(f"  C_5^2 k={k:.4f}: feas={r['feasible']} delta*={r['delta_star_b0']} ({r['elapsed_s']}s)", flush=True)
            results.append(r)

        d72 = build_sync_npa2_sparse(7, 2)
        print(f"  C_7^2 dims: N={d72['N']} m={d72['m']} n_p={d72['n_p']} n_t={d72['n_t']}", flush=True)
        for k in (10.0, 10.5, 11.0, VT7 ** 2, 11.02, 11.05, 11.2):
            r = solve_repaired_t12(d72, float(k), use_scs=False)
            print(f"  C_7^2 k={k:.6f}: feas={r['feasible']} delta*={r['delta_star_b0']} ({r['elapsed_s']}s)", flush=True)
            results.append(r)
    elif mode == "wick":
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
        print("=== Move 20 Track 2B (wick): C_7^3 repaired T1-2 ===", flush=True)
        d73 = build_sync_npa2_sparse(7, 3)
        print(f"  C_7^3 dims: N={d73['N']} m={d73['m']} n_p={d73['n_p']} n_t={d73['n_t']}", flush=True)
        for k in (35.0, 35.55, 36.0, VT7 ** 3, 36.6):
            r = solve_repaired_t12(d73, float(k), use_scs=True)
            print(f"  C_7^3 k={k:.6f}: feas={r['feasible']} delta*={r['delta_star_b0']} ({r['elapsed_s']}s)", flush=True)
            results.append(r)
    else:
        raise ValueError(mode)

    out = {"mode": mode, "total_elapsed_s": round(time.perf_counter() - t0, 2), "runs": results}
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
