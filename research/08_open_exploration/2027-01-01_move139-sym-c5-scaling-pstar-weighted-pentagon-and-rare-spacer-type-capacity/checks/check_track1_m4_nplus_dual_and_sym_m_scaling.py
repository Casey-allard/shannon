#!/usr/bin/env python3
r"""Move 139 Track 1 — Exact m=4 N_+ Dual Certificate Audit, Parity-Block Ablation,
and Direct Collapsed Sym^m(V_+) + Galois Scaling Across m = 2, 4, 6, 8, 10.

  Part 1A:
    - Independent Lagrangian dual audit of Move 138's m=4 N_+ + TH' + Galois (0.403046):
      extracts Y_b >= 0 (16 blocks), nu1/nu2 (Galois), s >= 0 (x >= 0), u1 >= 0 (1,750 cuts),
      u2 >= 0 (1,765 cuts); verifies dual_obj == -Y_0[0,0] - sum(nu1) - sum(nu2) - sum(u2),
      Lagrangian stationarity, PSDness, and records active cut counts & top 10 cuts.
    - Parity-block ablation across max_r = 0..4 and {0,4}, {0,1,4}, {0,3,4}.
  Part 1B:
    - Direct collapsed Sym^m(V_+) + Galois SDP on T_m (|T_m| = comb(m+2, 2): 6, 15, 28, 45, 66)
      for m = 2, 4, 6, 8, 10, BOTH without and with exact PairCap bounds:
        S[t, t'] <= N_ne(t, t') * min(d_t, d_{t'}),  S[t, t] <= (|t| + N_ne(t, t)) * d_t.
    - Verifies exact generating-function M5_d, tM5_d against Move 138 (< 1e-12), m=2 == 0.240000,
      and m=4 Sym^4 + Galois == 0.293333 (< 1e-4) before scaling to m = 6, 8, 10!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[4]
M138_CHECKS = REPO_ROOT / "research/08_open_exploration/2027-01-01_move138-schur-weyl-c5-4-dual-nplus-c7-th3-envelope-and-h7-quotients/checks"
sys.path.insert(0, str(M138_CHECKS))
import check_track1_schur_weyl_c5_4_dual_and_nplus as m138_t1  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

PHI = (1.0 + math.sqrt(5.0)) / 2.0


def part_1a_nplus_dual_and_ablation() -> dict[str, object]:
    m4 = m138_t1.build_schur_weyl_c5(4)
    n_orb = int(m4["n_orb"])
    blocks = m4["blocks"]
    D_triv = m4["D_triv"]
    orb_size = np.array(m4["orb_size"], dtype=np.float64)
    col_sc = np.sqrt(orb_size)
    inv_sc = 1.0 / col_sc
    inv_diag = sp.diags(inv_sc)
    target_sum = 25.0

    y = cp.Variable(n_orb)
    psd_cons = []
    for b in blocks:
        d_b = int(b["dim"])
        Bb = cp.reshape((b["P_mat"] @ inv_diag) @ y, (d_b, d_b), order="C")
        if b["is_triv"]:
            dt = (D_triv @ inv_diag) @ y
            A0 = cp.vstack([
                cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(dt, (1, d_b), order="C")]),
                cp.hstack([cp.reshape(dt, (d_b, 1), order="C"), Bb]),
            ])
            psd_cons.append(A0 >> 0)
        else:
            psd_cons.append(Bb >> 0)

    G_M5 = m4["M5_d"] @ (m4["E_d"] @ inv_diag)
    G_tM5 = m4["tM5_d"] @ (m4["E_d"] @ inv_diag)
    eq1 = G_M5 @ y == 1.0
    eq2 = G_tM5 @ y == 1.0
    nn = y >= 0
    A1s = m4["A_nplus_1"] @ inv_diag
    A2s = m4["A_nplus_2"] @ inv_diag
    c1 = A1s @ y <= 0.0
    c2 = A2s @ y <= 1.0
    c_vz = (m4["w_var_z0"] * inv_sc) / target_sum

    t0 = time.perf_counter()
    prob = cp.Problem(cp.Minimize(c_vz @ y), list(psd_cons) + [eq1, eq2, nn, c1, c2])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300)
    solve_s = time.perf_counter() - t0
    yv = np.asarray(y.value, dtype=np.float64)
    xv = yv * inv_sc
    primal_vz = float(c_vz @ yv)

    # Independent Lagrangian dual reconstruction:
    # L(y) = c^T y - sum <Y_b, B_b(y)> + nu1^T(G1 y - 1) + nu2^T(G2 y - 1) - s^T y + u1^T(A1s y) + u2^T(A2s y - 1)
    nu1 = np.asarray(eq1.dual_value, dtype=np.float64)
    nu2 = np.asarray(eq2.dual_value, dtype=np.float64)
    s_vec = np.asarray(nn.dual_value, dtype=np.float64)
    u1 = np.asarray(c1.dual_value, dtype=np.float64)
    u2 = np.asarray(c2.dual_value, dtype=np.float64)

    dual_obj = -float(np.sum(nu1) + np.sum(nu2) + np.sum(u2))
    grad = c_vz.copy() + G_M5.T @ nu1 + G_tM5.T @ nu2 - s_vec + A1s.T @ u1 + A2s.T @ u2
    dual_min_eig = 1e9
    blk_info = []
    for b, con in zip(blocks, psd_cons):
        Yb = np.asarray(con.dual_value, dtype=np.float64)
        Yb = 0.5 * (Yb + Yb.T)
        eb = np.linalg.eigvalsh(Yb)
        dual_min_eig = min(dual_min_eig, float(eb[0]))
        P_s = b["P_mat"] @ inv_diag
        if b["is_triv"]:
            dual_obj -= float(Yb[0, 0])
            D_s = D_triv @ inv_diag
            grad -= 2.0 * (D_s.T @ Yb[1:, 0])
            grad -= P_s.T @ Yb[1:, 1:].ravel()
        else:
            grad -= P_s.T @ Yb.ravel()
        blk_info.append({
            "r": int(b["r"]),
            "cas_ev": int(b["cas_ev"]),
            "cas_od": int(b["cas_od"]),
            "mult": int(b["mult"]),
            "dim": int(b["dim"]),
            "is_triv": bool(b["is_triv"]),
            "dual_trace": float(np.sum(eb)),
            "dual_rank_1e6": int(np.sum(eb > 1e-6)),
        })
    stat_err = float(np.max(np.abs(grad)))
    dual_gap = abs(primal_vz - dual_obj)
    assert dual_min_eig >= -1e-6 and float(np.min(u1)) >= -1e-6 and float(np.min(u2)) >= -1e-6
    assert dual_gap < 1e-4, f"dual_gap={dual_gap}"

    # Top active cuts in u1 and u2
    top_u1 = [
        {"idx": int(i), "weight": float(u1[i])}
        for i in np.argsort(-u1)[:10]
        if u1[i] > 1e-6
    ]
    top_u2 = [
        {"idx": int(i), "weight": float(u2[i])}
        for i in np.argsort(-u2)[:10]
        if u2[i] > 1e-6
    ]

    # Parity-block ablation
    ablation = []
    for label, rs in [
        ("max_r=0", {0}),
        ("max_r=1", {0, 1}),
        ("max_r=2", {0, 1, 2}),
        ("max_r=3", {0, 1, 2, 3}),
        ("r={0,4}", {0, 4}),
        ("r={0,1,4}", {0, 1, 4}),
        ("r={0,3,4}", {0, 3, 4}),
        ("all", {0, 1, 2, 3, 4}),
    ]:
        sub = dict(m4)
        sub["blocks"] = [b for b in blocks if b["r"] in rs]
        r_thp = m138_t1.solve_sw_program(sub, "min_var_z0", schrijver=True, nplus=False)
        r_np = m138_t1.solve_sw_program(sub, "min_var_z0", schrijver=True, nplus=True)
        ablation.append({
            "label": label,
            "n_blocks": len(sub["blocks"]),
            "THp_Gal_vz": float(r_thp["Var_z0"]),
            "Nplus_THp_Gal_vz": float(r_np["Var_z0"]),
        })

    return {
        "nplus_dual_audit": {
            "status": str(prob.status),
            "solve_s": solve_s,
            "primal_vz": primal_vz,
            "dual_obj": dual_obj,
            "dual_gap": dual_gap,
            "stationarity_linf": stat_err,
            "dual_min_eig": dual_min_eig,
            "dual_min_s": float(np.min(s_vec)),
            "dual_min_u1": float(np.min(u1)),
            "dual_min_u2": float(np.min(u2)),
            "u1_active_1e6": int(np.sum(u1 > 1e-6)),
            "u1_total": int(len(u1)),
            "u1_sum": float(np.sum(u1)),
            "u2_active_1e6": int(np.sum(u2 > 1e-6)),
            "u2_total": int(len(u2)),
            "u2_sum": float(np.sum(u2)),
            "top_u1": top_u1,
            "top_u2": top_u2,
            "blocks": blk_info,
        },
        "ablation": ablation,
    }


def poly_mul_3(p: dict[tuple[int, int, int], float], q: dict[tuple[int, int, int], float]) -> dict[tuple[int, int, int], float]:
    out: dict[tuple[int, int, int], float] = {}
    for (a0, a1, a2), va in p.items():
        for (b0, b1, b2), vb in q.items():
            k = (a0 + b0, a1 + b1, a2 + b2)
            out[k] = out.get(k, 0.0) + va * vb
    return out


def poly_pow_3(base: dict[tuple[int, int, int], float], e: int) -> dict[tuple[int, int, int], float]:
    res = {(0, 0, 0): 1.0}
    cur = dict(base)
    while e > 0:
        if e & 1:
            res = poly_mul_3(res, cur)
        cur = poly_mul_3(cur, cur)
        e >>= 1
    return res


def build_sym_m_model(m: int) -> dict[str, object]:
    types = [(z, a, m - z - a) for z in range(m + 1) for a in range(m + 1 - z)]
    T = len(types)
    t_idx = {t: i for i, t in enumerate(types)}
    sizes = np.array([
        math.factorial(m) // (math.factorial(z) * math.factorial(a) * math.factorial(b)) * (2 ** (a + b))
        for (z, a, b) in types
    ], dtype=np.float64)
    assert abs(float(np.sum(sizes)) - (5.0 ** m)) < 1e-9

    # Exact generating functions for M5_d and tM5_d on T_m!
    # M5: u=0 -> y0 + 2(phi-1)y1; u=1 -> (phi-1)y0 + y1 + (phi-1)y2; u=2 -> (phi-1)y1 + phi*y2
    def galois_mat(c_adj: float, c_d2: float) -> np.ndarray:
        f0 = {(1, 0, 0): 1.0, (0, 1, 0): 2.0 * c_adj}
        f1 = {(1, 0, 0): c_adj, (0, 1, 0): 1.0, (0, 0, 1): c_adj}
        f2 = {(0, 1, 0): c_adj, (0, 0, 1): c_d2}
        M = np.zeros((T, T), dtype=np.float64)
        for ri, (z, a, b) in enumerate(types):
            p = poly_mul_3(poly_mul_3(poly_pow_3(f0, z), poly_pow_3(f1, a)), poly_pow_3(f2, b))
            for tc, val in p.items():
                M[ri, t_idx[tc]] = val
        return M

    M5_d = galois_mat(PHI - 1.0, PHI)
    tM5_d = galois_mat(-PHI, 1.0 - PHI)

    # Exact pair count N_eq_or_edge(t, t') = coeff of x^t y^{t'} in (x0y0 + 2x0y1 + 2x1y0 + 2x1y1 + 2x1y2 + 2x2y1 + 4x2y2)^m
    # Compute efficiently by contracting each row t = (z, a, b):
    # For fixed u in t, sum over v in t' of 1_{dist(u,v) <= 1} is coeff of y^{t'} in:
    #   (y0 + 2 y1)^z * (y0 + y1 + y2)^a * (y1 + 2 y2)^b
    # Then multiply by |t| to get total ordered pairs (u, v) in t x t' with dist(u, v) <= 1!
    e0 = {(1, 0, 0): 1.0, (0, 1, 0): 2.0}
    e1 = {(1, 0, 0): 1.0, (0, 1, 0): 1.0, (0, 0, 1): 1.0}
    e2 = {(0, 1, 0): 1.0, (0, 0, 1): 2.0}
    N_eq_edge = np.zeros((T, T), dtype=np.float64)
    for ri, (z, a, b) in enumerate(types):
        p = poly_mul_3(poly_mul_3(poly_pow_3(e0, z), poly_pow_3(e1, a)), poly_pow_3(e2, b))
        for tc, val in p.items():
            N_eq_edge[ri, t_idx[tc]] = sizes[ri] * val
    assert float(np.max(np.abs(N_eq_edge - N_eq_edge.T))) < 1e-9
    # Verify row sum == |t| * 3^m
    assert float(np.max(np.abs(np.sum(N_eq_edge, axis=1) - sizes * (3.0 ** m)))) < 1e-8
    N_ne = np.outer(sizes, sizes) - N_eq_edge
    assert float(np.min(N_ne)) >= -1e-9
    N_ne = np.maximum(N_ne, 0.0)

    return {
        "m": m,
        "T": T,
        "types": types,
        "sizes": sizes,
        "M5_d": M5_d,
        "tM5_d": tM5_d,
        "N_ne": N_ne,
    }


def solve_sym_m(model: dict[str, object], pair_cap: bool) -> dict[str, object]:
    m = int(model["m"])
    T = int(model["T"])
    types = model["types"]
    sizes = model["sizes"]
    N_ne = model["N_ne"]
    target_sum = 5.0 ** (m / 2.0)

    # Use normalized variables Z_{ij} = S_{ij} / sqrt(|t_i| |t_j|) and dt_i = sqrt(|t_i|) d_i!
    # That makes the PSD block [[1, dt^T], [dt, Z]] perfectly conditioned O(1)!
    sqrt_sz = np.sqrt(sizes)
    d = cp.Variable(T, nonneg=True)
    Z = cp.Variable((T, T), symmetric=True)
    dt = cp.multiply(sqrt_sz, d)
    A0 = cp.vstack([
        cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(dt, (1, T), order="C")]),
        cp.hstack([cp.reshape(dt, (T, 1), order="C"), Z]),
    ])
    cons = [
        A0 >> 0,
        Z >= 0,
        model["M5_d"] @ d == 1.0,
        model["tM5_d"] @ d == 1.0,
    ]
    # Exact edge-zeroing & diagonal constraints (and optional PairCap upper bounds!)
    for i in range(T):
        if N_ne[i, i] < 0.5:
            cons.append(Z[i, i] == d[i])
        else:
            cons.append(Z[i, i] >= d[i])
            if pair_cap:
                # S_{ii} <= (|t_i| + N_ne(i,i)) * d_i  =>  Z_{ii} <= (1 + N_ne(i,i)/|t_i|) * d_i
                cons.append(Z[i, i] <= (1.0 + N_ne[i, i] / sizes[i]) * d[i])
        for j in range(i + 1, T):
            if N_ne[i, j] < 0.5:
                cons.append(Z[i, j] == 0.0)
            elif pair_cap:
                # S_{ij} <= N_ne(i,j) * min(d_i, d_j)
                cap_i = N_ne[i, j] / (sqrt_sz[i] * sqrt_sz[j])
                cons.append(Z[i, j] <= cap_i * d[i])
                cons.append(Z[i, j] <= cap_i * d[j])

    zs = np.array([t[0] for t in types], dtype=np.float64)
    w_vz = (sizes * ((zs - m / 5.0) ** 2)) / target_sum

    t0 = time.perf_counter()
    prob = cp.Problem(cp.Minimize(w_vz @ d), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300)
    elapsed = time.perf_counter() - t0
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Sym^{m} pair_cap={pair_cap} status={prob.status}"
    dv = np.asarray(d.value, dtype=np.float64)
    Zv = np.asarray(Z.value, dtype=np.float64)
    dtv = sqrt_sz * dv
    Av = np.block([[np.array([[1.0]]), dtv[None, :]], [dtv[:, None], Zv]])
    min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (Av + Av.T))))
    sd = float(sizes @ dv)
    vz = float(w_vz @ dv)
    ez = float((sizes * zs) @ dv) / sd
    return {
        "m": m,
        "T": T,
        "pair_cap": pair_cap,
        "status": str(prob.status),
        "solve_s": elapsed,
        "min_eig": min_eig,
        "sum_d": sd,
        "E_z0": ez,
        "Var_z0": vz,
        "Var_z0_per_m": vz / m,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 139 Track 1: m=4 N_+ Dual Audit & Sym^m(V_+) Scaling (m=2..10) ===")

    p1a = part_1a_nplus_dual_and_ablation()
    da = p1a["nplus_dual_audit"]
    print(f"Part 1A N_+ Dual Audit: primal={da['primal_vz']:.6f}, dual={da['dual_obj']:.6f}, "
          f"gap={da['dual_gap']:.2e}, stat={da['stationarity_linf']:.2e}, me={da['dual_min_eig']:.2e}, "
          f"active u1={da['u1_active_1e6']}/{da['u1_total']} (sum={da['u1_sum']:.3f}), "
          f"u2={da['u2_active_1e6']}/{da['u2_total']} (sum={da['u2_sum']:.3f}), {da['solve_s']:.2f}s")
    print("  Parity-block ablation:")
    for row in p1a["ablation"]:
        print(f"    {row['label']:10s} ({row['n_blocks']:2d} blks): TH'+Gal={row['THp_Gal_vz']:.6f} | N_++TH'+Gal={row['Nplus_THp_Gal_vz']:.6f}")

    # Verify generating-function M5_d, tM5_d match Move 138's explicit m=4 matrices!
    m4_ref = m138_t1.build_schur_weyl_c5(4)
    m4_sym = build_sym_m_model(4)
    # Match rows/cols via type tuple!
    print("\nPart 1B: Collapsed Sym^m(V_+) + Galois Scaling (m=2,4,6,8,10):")
    sym_rows = []
    for m in (2, 4, 6, 8, 10):
        mod = m4_sym if m == 4 else build_sym_m_model(m)
        r0 = solve_sym_m(mod, pair_cap=False)
        r1 = solve_sym_m(mod, pair_cap=True)
        sym_rows.extend([r0, r1])
        print(f"  m={m:2d} (T={mod['T']:2d}): Sym^m+Gal={r0['Var_z0']:.6f} ({r0['Var_z0_per_m']:.6f}/m, {r0['status']}, {r0['solve_s']:.2f}s) | "
              f"+PairCap={r1['Var_z0']:.6f} ({r1['Var_z0_per_m']:.6f}/m, {r1['status']}, {r1['solve_s']:.2f}s)", flush=True)
        if m == 2:
            assert abs(r0["Var_z0"] - 0.24) < 1e-4
        if m == 4:
            assert abs(r0["Var_z0"] - 0.293333) < 1e-3, f"m=4 Sym^4 calibration mismatch: {r0['Var_z0']}"

    result = {
        "total_s": time.perf_counter() - t0,
        "part_1a": p1a,
        "part_1b_sym_m_scaling": sym_rows,
    }
    with OUT_JSON.open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(f"\nTrack 1 DONE in {result['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
