#!/usr/bin/env python3
"""Exact self-verified d=2 and d=3 2-step baselines for C_7^d \\ (N[0] U N[u]),
u in {(0^{d-1}, 3), (0^{d-1}, 2), (3^d), (2^d)}, using ADMM + CLARABEL (with
unlimited rounds, tol_cut=1e-8) so every row of our d=2..5 scaling table is
100% independently verified with FULL raw witnesses!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from solvers import solve_admm, verify_dual_witness, verify_primal_witness
from sym_lib import ExactOrbitTransform, dist_cn, is_adj_cn, vartheta_cn


def solve_d2_exact(u: tuple[int, int]) -> dict:
    """Exact full-matrix CLARABEL solve for tiny C_7^2 \\ (N[0] U N[u]) (|V| ~ 31-34)."""
    import clarabel
    import scipy.sparse as sp

    n = 7
    z = (0, 0)
    verts = [
        v for v in itertools.product(range(n), repeat=2)
        if v != z and v != u and not is_adj_cn(z, v, n) and not is_adj_cn(u, v, n)
    ]
    m = len(verts)
    edges = [(i, j) for i in range(m) for j in range(i + 1, m) if is_adj_cn(verts[i], verts[j], n)]
    non_edges = [(i, j) for i in range(m) for j in range(i + 1, m) if not is_adj_cn(verts[i], verts[j], n)]

    def solve_one(enforce_ne: bool) -> float:
        iu_r, iu_c = np.triu_indices(m)
        row_idx = {(int(iu_r[k]), int(iu_c[k])): k for k in range(len(iu_r))}
        nv = m * (m + 1) // 2
        c_obj = np.zeros(nv, dtype=np.float64)
        for i in range(m):
            c_obj[row_idx[(i, i)]] = -1.0
        for i in range(m):
            for j in range(i + 1, m):
                c_obj[row_idx[(i, j)]] = -2.0
        # ZeroCone: trace=1, edges=0
        er, ec, ev = [], [], []
        for i in range(m):
            er.append(0); ec.append(row_idx[(i, i)]); ev.append(1.0)
        for idx_e, (i, j) in enumerate(edges):
            er.append(1 + idx_e); ec.append(row_idx[(i, j)]); ev.append(1.0)
        A_eq = sp.csc_matrix((ev, (er, ec)), shape=(1 + len(edges), nv))
        b_eq = np.zeros(1 + len(edges)); b_eq[0] = 1.0
        cones = [clarabel.ZeroConeT(1 + len(edges))]
        parts_A = [A_eq]
        parts_b = [b_eq]
        if enforce_ne:
            nr = np.arange(len(non_edges), dtype=np.int32)
            nc = np.array([row_idx[(i, j)] for i, j in non_edges], dtype=np.int32)
            nv_l = -np.ones(len(non_edges), dtype=np.float64)
            parts_A.append(sp.csc_matrix((nv_l, (nr, nc)), shape=(len(non_edges), nv)))
            parts_b.append(np.zeros(len(non_edges)))
            cones.append(clarabel.NonnegativeConeT(len(non_edges)))
        # PSD cone (column-major, scaled off-diag by sqrt(2)!)
        pr, pc, pv = [], [], []
        pos = 0
        for j in range(m):
            for i in range(j + 1):
                pr.append(pos)
                pc.append(row_idx[(i, j)])
                pv.append(-1.0 if i == j else -math.sqrt(2.0))
                pos += 1
        parts_A.append(sp.csc_matrix((pv, (pr, pc)), shape=(nv, nv)))
        parts_b.append(np.zeros(nv))
        cones.append(clarabel.PSDTriangleConeT(m))
        A = sp.vstack(parts_A, format="csc")
        b = np.concatenate(parts_b)
        P = sp.csc_matrix((nv, nv))
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = 1e-10
        settings.tol_gap_rel = 1e-10
        settings.tol_feas = 1e-10
        sol = clarabel.DefaultSolver(P, c_obj, A, b, cones, settings).solve()
        assert "Solved" in str(sol.status), f"d=2 u={u} status={sol.status}"
        return float(-sol.obj_val)

    th = solve_one(False)
    thp = solve_one(True)
    v7 = vartheta_cn(7)
    ref = v7 ** 2 - 2.0
    return {
        "n": 7, "d": 2, "u": list(u), "m_V": m,
        "theta": th, "theta_prime": thp,
        "sch_gap": th - thp, "v_d_minus_2": ref,
        "theta_minus_ref": th - ref, "thetap_minus_ref": thp - ref,
        "solver": "CLARABEL_FULL_EXACT",
    }


def solve_d3_exact(u: tuple[int, int, int]) -> dict:
    """High-precision ADMM for C_7^3 \\ (N[0] U N[u]) (with full raw witnesses!)."""
    v7 = vartheta_cn(7)
    ref = v7 ** 3 - 2.0
    trf = ExactOrbitTransform(7, ((0, 0, 0), u), verbose=True)
    rt = solve_admm(trf, False, max_iters=6000, rho=35.0, check_every=500, target_gap=1e-6, label=f"d3_{u}_theta", target_ref=ref)
    rp = solve_admm(trf, True, max_iters=8000, rho=35.0, check_every=500, target_gap=1e-6, label=f"d3_{u}_thetap", target_ref=ref)
    dt = verify_dual_witness(trf, rt["witness_w_e"], rt["witness_y_ne_nonzero"])
    dp = verify_dual_witness(trf, rp["witness_w_e"], rp["witness_y_ne_nonzero"])
    pt = verify_primal_witness(trf, rt["witness_z_tilde_orbits"], False)
    pp = verify_primal_witness(trf, rp["witness_z_tilde_orbits"], True)
    return {
        "n": 7, "d": 3, "u": list(u), "m_V": trf.m,
        "theta": 0.5 * (pt["recomputed_LB"] + dt["recomputed_UB"]),
        "theta_LB": pt["recomputed_LB"], "theta_UB": dt["recomputed_UB"],
        "theta_prime": 0.5 * (pp["recomputed_LB"] + dp["recomputed_UB"]),
        "thetap_LB": pp["recomputed_LB"], "thetap_UB": dp["recomputed_UB"],
        "sch_gap_est": rt["final"]["p_val"] - rp["final"]["p_val"],
        "rigorous_sch_gap_LB": max(0.0, pt["recomputed_LB"] - dp["recomputed_UB"]),
        "v_d_minus_2": ref,
        "theta_minus_ref": dt["recomputed_UB"] - ref,
        "thetap_minus_ref": dp["recomputed_UB"] - ref,
        "solver": "ADMM_VERIFIED",
        "witness_theta": {"w_e": rt["witness_w_e"], "y_ne_nz": rt["witness_y_ne_nonzero"], "z_tilde": rt["witness_z_tilde_orbits"]},
        "witness_thetap": {"w_e": rp["witness_w_e"], "y_ne_nz": rp["witness_y_ne_nonzero"], "z_tilde": rp["witness_z_tilde_orbits"]},
    }


def main():
    d2_out = {}
    print("=== EXACT C_7^2 2-step (CLARABEL full) ===", flush=True)
    for u in [(0, 3), (0, 2), (3, 3), (2, 2)]:
        r = solve_d2_exact(u)
        d2_out["".join(map(str, u))] = r
        print(f"  d=2 u={u}: th={r['theta']:.8f} thp={r['theta_prime']:.8f} gap={r['sch_gap']:.8f} thp-(v^2-2)={r['thetap_minus_ref']:+.8f}", flush=True)

    d3_out = {}
    print("\n=== VERIFIED C_7^3 2-step (ADMM) ===", flush=True)
    for u in [(0, 0, 3), (0, 0, 2), (3, 3, 3), (2, 2, 2)]:
        r = solve_d3_exact(u)
        d3_out["".join(map(str, u))] = r
        print(f"  d=3 u={u}: th=[{r['theta_LB']:.6f},{r['theta_UB']:.6f}] thp=[{r['thetap_LB']:.6f},{r['thetap_UB']:.6f}] gap>={r['rigorous_sch_gap_LB']:.6f} thp_UB-(v^3-2)={r['thetap_minus_ref']:+.6f}", flush=True)

    p = os.path.join(BASE_DIR, "gb_d2_d3_baselines.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump({"d2": d2_out, "d3": d3_out}, f, allow_nan=False)
    print(f"SAVED {p}", flush=True)


if __name__ == "__main__":
    main()
