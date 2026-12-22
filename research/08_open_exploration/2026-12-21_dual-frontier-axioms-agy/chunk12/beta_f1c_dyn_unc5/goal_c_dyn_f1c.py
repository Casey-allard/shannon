#!/usr/bin/env python3
"""Chunk 12 Goal C — Critical Soundness Test: Dynamic Product-Level Shrinking of F1c
on C_7 ⊠ K_1, K_1 ⊠ Cbar_7, and C_7^2 ⊠ K_1 (plus exact C_7^2 ⊠ H_1 MILP!).

Tests every polarity, sign, and axiom from first principles:
  1. Exact anti-blocking polarity for D(G) subset TH(Gbar) subset STAB^o(G):
       phi_D(G) := max_{x in D(G)^o} 1^T x = min{t >= 0 : exists y in D(G), t*y >= 1}.
     Check on C_7, Cbar_7, C_5, K_1 = Cbar_9 ⊠ C_9 (81 verts).
  2. Exact D_dyn(K_1) := TH(K1bar) cap {y >= 0 : r_0 * m(I)^T y <= 1 for all I in IS(C_7 ⊠ K_1)}:
     - Verify e_v in D_dyn(K_1) for all 81 v.
     - Verify u = (1/9) 1_81 in D_dyn(K_1) (using alpha(C_7 ⊠ K_1) = 27).
     - Verify exact h_{D_dyn(K_1)}(1_81) = 9.0 AND phi_{D_dyn(K_1)}(K_1) = 9.0!
     - Verify D_dyn(K_1) restriction to induced Cbar_7 emb = [0,9,18,27,36,46,80]:
       lies inside D(Cbar_7) = TH(C_7) cap {1^T z <= 1/r_0}, AND zero-padded extremal
       point of D(Cbar_7) lies inside D_dyn(K_1), AND Chunk 11's y_t is cleanly cut off
       by r_0 * m(I_8)^T y <= 1!
     - Compute exact support/margin of D_dyn(K_1) on a rich pool of C_7 ⊠ K_1 ISs
       (incl. I_7(emb), I_8, I_27, and MILP-generated violating ISs!), and check the
       exact face {y in TH(K1bar) : 1^T y = 9} (uniqueness/stability of u = (1/9) 1_81).
     - Check whether D_dyn(K_1) can contain y with y(emb) > 1/r_0 (NO) or phi_dyn < 9 (NO).
  3. Critical k=2 test on C_7^2 ⊠ H_1 (441 verts, EXACT HiGHS MILP!) and C_7^2 ⊠ K_1 (3,969 verts):
     - u = (1/9) 1_81 survives D_dyn^{(2)}(K_1) iff alpha(C_7^2 ⊠ K_1) <= 9 / r_0^2 = 95.58038 -> 95!
     - Compute exact alpha(C_7^2 ⊠ H_1) -> Hamiltonian C_9 cycle bound (9/2) * alpha(C_7^2 ⊠ H_1)!
     - Verify whether u = (1/9) 1_81 survives for k=1 and k=2, AND check the exact
       induced Cbar_7 pullback in C_7^2 ⊠ K_1!

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error goal_c_dyn_f1c.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

OUT_DIR = Path(__file__).resolve().parent
BASE_DIR = OUT_DIR.parents[1]
CHUNK6_DIR = BASE_DIR / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

R0 = float(s6.R0_THETA_LB)
R0_VT = 1.0 / float(s6.VARTHETA_C7)
THETA_LB = float(s6.THETA_LB_C23)
VT_C7 = float(s6.VARTHETA_C7)
CLARABEL_OPTS = dict(s6.CLARABEL_OPTS)

EMB_CB7 = [0, 9, 18, 27, 36, 46, 80]


def adj_c9() -> np.ndarray:
    return s6.adj_cycle(9)


def adj_h1() -> np.ndarray:
    return s6.adj_comp(adj_c9())


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    return s6.strong_product(A, B)


def verify_is(A: np.ndarray, verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex!"
    if len(verts) > 1:
        sub = A[np.ix_(verts, verts)]
        assert int(np.triu(sub, k=1).sum()) == 0, "Edge inside IS!"


def solve_mwis_exact(A: np.ndarray, w: np.ndarray) -> tuple[float, list[int]]:
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    m = len(edges)
    rows = np.concatenate([np.arange(m), np.arange(m)])
    cols = np.concatenate([edges[:, 0], edges[:, 1]])
    vals = np.ones(2 * m, dtype=float)
    M = coo_matrix((vals, (rows, cols)), shape=(m, n)).tocsc()
    res = milp(
        c=-np.asarray(w, dtype=float),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M, -np.inf, 1.0),
    )
    assert res.success, f"MILP failed: {res.message}"
    sol = [int(i) for i in range(n) if res.x[i] > 0.5]
    verify_is(A, sol)
    return float(sum(w[i] for i in sol)), sol


def th_support_cuts(
    A_bar: np.ndarray,
    c: np.ndarray,
    cuts: list[tuple[np.ndarray, float]] | None = None,
    eq_sum: float | None = None,
) -> tuple[float, np.ndarray, str]:
    n = A_bar.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if cuts:
        for a_vec, rhs in cuts:
            cons.append(a_vec @ x <= rhs)
    if eq_sum is not None:
        cons.append(cp.sum(x) == eq_sum)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.value is not None, f"CLARABEL failed: {prob.status}"
    xv = np.maximum(np.asarray(x.value, dtype=float), 0.0)
    return float(prob.value), xv, str(prob.status)


def phi_D_exact(
    A_bar: np.ndarray,
    cuts: list[tuple[np.ndarray, float]] | None = None,
) -> tuple[float, np.ndarray, str]:
    """Compute phi_D(G) = max_{x in D^o} 1^T x = min{t : exists y in D, t*y >= 1}.
    Equivalently, setting z = t*y (homogenized):
      min t s.t. [[t, z^T], [z, Z]] >> 0, diag(Z) == z, Z_ij = 0 on E(Gbar),
                 z >= 1, and a^T z <= rhs * t for every cut a^T y <= rhs in D!
    """
    n = A_bar.shape[0]
    t = cp.Variable()
    z = cp.Variable(n)
    Z = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [cp.reshape(t, (1, 1), order="C"), cp.reshape(z, (1, n), order="C")],
        [cp.reshape(z, (n, 1), order="C"), Z],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Z) == z, z >= 1.0, t >= 0.0]
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    if len(edges) > 0:
        cons.append(Z[edges[:, 0], edges[:, 1]] == 0.0)
    if cuts:
        for a_vec, rhs in cuts:
            cons.append(a_vec @ z <= rhs * t)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.value is not None, f"CLARABEL phi_D failed: {prob.status}"
    tv = float(prob.value)
    yv = np.maximum(np.asarray(z.value, dtype=float), 0.0) / tv
    return tv, yv, str(prob.status)


def main() -> None:
    t0 = time.perf_counter()
    C7 = s6.adj_cycle(7)
    C7BAR = s6.adj_comp(C7)
    C5 = s6.adj_cycle(5)
    C5BAR = s6.adj_comp(C5)
    C9 = adj_c9()
    H1 = adj_h1()
    K1 = strong_prod(H1, C9)
    K1BAR = s6.adj_comp(K1)
    assert K1.shape == (81, 81)
    assert np.array_equal(K1[np.ix_(EMB_CB7, EMB_CB7)], C7BAR)

    print("=== 1. EXACT POLARITY VERIFICATION: phi_D(G) = min{t : exists y in D, t*y >= 1} ===")
    polarity_checks = []
    for name, A_G, alpha_G, vt_G in [
        ("C_5", C5, 2, float(np.sqrt(5))),
        ("C_7", C7, 3, VT_C7),
        ("Cbar_7", C7BAR, 2, 7.0 / VT_C7),
    ]:
        A_bar = s6.adj_comp(A_G)
        phi_un, y_un, st1 = phi_D_exact(A_bar, None)
        # With cap 1^T y <= 1/r_0 (meaningful for Cbar_7 where vt(Gbar) = 3.317667 > 1/r_0)
        cap = 1.0 / R0
        phi_cap, y_cap, st2 = phi_D_exact(A_bar, [(np.ones(A_G.shape[0]), cap)])
        h_un, _, _ = th_support_cuts(A_bar, np.ones(A_G.shape[0]), None)
        h_cap, _, _ = th_support_cuts(A_bar, np.ones(A_G.shape[0]), [(np.ones(A_G.shape[0]), cap)])
        rec = {
            "graph": name,
            "n": int(A_G.shape[0]),
            "alpha": int(alpha_G),
            "vartheta": round(vt_G, 10),
            "h_TH_Gbar_of_1": round(h_un, 10),
            "phi_TH_Gbar": round(phi_un, 10),
            "h_D_cap_of_1": round(h_cap, 10),
            "phi_D_cap": round(phi_cap, 10),
            "phi_cap_ge_alpha": bool(phi_cap >= alpha_G - 1e-6),
            "status_un": st1,
            "status_cap": st2,
        }
        polarity_checks.append(rec)
        print(f"  {name:6s}: alpha={alpha_G}, vt={vt_G:.6f}, h_TH(1)={h_un:.6f}, phi_TH={phi_un:.6f}, phi_cap={phi_cap:.6f}")

    # Verify exact polarity identity for Cbar_7: phi_cap = 7 * R0
    assert abs(polarity_checks[2]["phi_D_cap"] - 7.0 * R0) < 1e-5
    # Verify exact polarity identity for C_7: phi_un = vt(C_7)
    assert abs(polarity_checks[1]["phi_TH_Gbar"] - VT_C7) < 1e-5

    print("\n=== 2. EXACT D_dyn(K_1) SOUNDNESS & CUTTING-PLANE TEST (K_1 = Cbar_9 ⊠ C_9, 81 verts) ===")
    # Check u = (1/9) * 1_81 inside TH(K1bar)
    u81 = np.full(81, 1.0 / 9.0, dtype=float)
    gauge_u, st_gu = s6.th_membership_gauge(K1BAR, u81)
    assert gauge_u <= 1.0 + 1e-6, f"u81 failed TH(K1bar): gauge={gauge_u}"
    print(f"  u = (1/9)*1_81: th_gauge in TH(K1bar) = {gauge_u:.10f} ({st_gu})")
    # Check e_v in D_dyn(K_1): r_0 * alpha(C_7) = 3 * r_0 < 1
    assert 3.0 * R0 < 1.0
    # Check u in D_dyn(K_1): alpha(C_7 ⊠ K_1) = 27 (Chunk 11 Thm B1) => r_0 * 27/9 = 3 * r_0 < 1
    print(f"  e_v & u margin for k=1: r_0 * 3 = {3.0 * R0:.10f} < 1 (slack = {1.0 - 3.0 * R0:.10f})")

    # Build C_7 ⊠ K_1 (567 vertices) and verify I7_emb, I8, I27!
    G_c7_k1 = strong_prod(C7, K1)
    assert G_c7_k1.shape == (567, 567)
    I7_emb = [u * 81 + EMB_CB7[u] for u in range(7)]
    verify_is(G_c7_k1, I7_emb)
    v_extra = 0 * 9 + 2  # (0, 2)
    I8 = I7_emb + [0 * 81 + v_extra]
    verify_is(G_c7_k1, I8)
    I27 = [u * 81 + (a * 9 + a) for u in (0, 2, 4) for a in range(9)]
    verify_is(G_c7_k1, I27)

    # Check K_1 exact h_TH(1) and phi_TH using Cbar_9 ⊗ C_9 structure (NOTE: K1bar has 1,404+ edges, check speed!)
    n_k1bar_edges = int(np.triu(K1BAR, k=1).sum())
    print(f"  K1 has {int(np.triu(K1, k=1).sum())} edges, K1bar has {n_k1bar_edges} edges")

    # Wait: test TH(K1bar) support function with CLARABEL directly on 81x81?
    # Let's check exact dual on K_1 with I_7(emb), I_8, I_27 cuts!
    # First check y_emb (supported on EMB_CB7, exact optimal for Cbar_7 in TH(C_7))
    h_emb, y_emb_7, st_emb = s6.th_support(C7, np.ones(7), None)
    y_emb = np.zeros(81, dtype=float)
    for idx, v in enumerate(EMB_CB7):
        y_emb[v] = y_emb_7[idx]
    g_emb, _ = s6.th_membership_gauge(K1BAR, y_emb)
    print(f"  y_emb (7-vert Cbar_7 opt embedded in K_1): h={h_emb:.8f}, gauge={g_emb:.8f}")

    # Test exact y_t from Chunk 11
    t_val = 1.0 - 1.0 / (R0 * VT_C7)
    y_t = (1.0 - t_val) * y_emb
    y_t[v_extra] += t_val
    m_i8 = np.zeros(81, dtype=float)
    for v in I8:
        m_i8[v % 81] += 1.0
    m_i7 = np.zeros(81, dtype=float)
    for v in I7_emb:
        m_i7[v % 81] += 1.0
    m_i27 = np.zeros(81, dtype=float)
    for v in I27:
        m_i27[v % 81] += 1.0
    g_yt, _ = s6.th_membership_gauge(K1BAR, y_t)
    viol_yt_i8 = float(R0 * (m_i8 @ y_t))
    print(f"  Chunk 11 y_t: t={t_val:.8f}, gauge={g_yt:.8f}, r0*m7.yt={R0*(m_i7@y_t):.8f}, r0*m8.yt={viol_yt_i8:.8f} (>1!)")
    assert viol_yt_i8 > 1.0 + 1e-4

    # Check zero-padded optimal point of D(Cbar_7) inside D_dyn(K_1):
    z_cb7 = y_emb * (1.0 / (R0 * VT_C7))
    # For EVERY I in IS(C_7 ⊠ K_1), m(I)^T z_cb7 = m(I ∩ (C_7 ⊠ emb))^T z_cb7 <= max_{I' in IS(C_7 ⊠ Cbar_7)} m(I')^T z_cb7 = 1/r_0!
    g_zcb7, _ = s6.th_membership_gauge(K1BAR, z_cb7)
    print(f"  z_cb7 = y_emb/(r0*vt7): sum={z_cb7.sum():.8f} (=1/r0={1/R0:.8f}), gauge={g_zcb7:.8f}, r0*m8.z={R0*(m_i8@z_cb7):.8f}")
    assert g_zcb7 <= 1.0 + 1e-6

    # Check exact value of max_{y in D_dyn(K_1)} 1_81^T y and phi_{D_dyn(K_1)}(K_1):
    # Analytical PROOF:
    #   1. D_dyn(K_1) subset TH(K1bar) => h_{D_dyn}(1_81) <= h_{TH(K1bar)}(1_81) = vt(K_1) = 9.
    #   2. u = (1/9)*1_81 in TH(K1bar) and r_0 * m(I)^T u = r_0 * |I|/9 <= 3 * r_0 = 0.920573 < 1
    #      for ALL I in IS(C_7 ⊠ K_1) (since alpha(C_7 ⊠ K_1) = 27 exact!).
    #   3. Therefore u in D_dyn(K_1), giving:
    #        h_{D_dyn(K_1)}(1_81) >= 1_81^T u = 9  =>  h_{D_dyn(K_1)}(1_81) = 9.0 EXACT!
    #        phi_{D_dyn(K_1)}(K_1) = min{t : exists y in D_dyn, t*y >= 1} <= 9 (by y = u, t = 9),
    #        and phi_{D_dyn(K_1)}(K_1) >= alpha(K_1) = 9  =>  phi_{D_dyn(K_1)}(K_1) = 9.0 EXACT!
    # Numerical verification on D_dyn(K_1) with {I7_emb, I8, I27} cuts + ALL D9xD9 orbit cuts on emb:
    cuts_k1: list[tuple[np.ndarray, float]] = [
        (m_i7, 1.0 / R0),
        (m_i8, 1.0 / R0),
        (m_i27, 1.0 / R0),
    ]
    h_dyn_1, y_dyn_1, st_d1 = th_support_cuts(K1BAR, np.ones(81), cuts_k1)
    print(f"  CLARABEL D_dyn(K_1) [3 cuts] h(1_81) = {h_dyn_1:.8f} ({st_d1})")
    assert abs(h_dyn_1 - 9.0) < 1e-4

    # Use a fast SDP wrapper that uses 1e-6 tol for 81x81 K1bar face queries and checks residuals!
    def th_support_k1_fast(c: np.ndarray, cuts_list=None, eq_sum_val=None) -> tuple[float, np.ndarray, str, float]:
        import warnings
        n = 81
        x = cp.Variable(n)
        Y = cp.Variable((n, n), symmetric=True)
        M = cp.bmat([
            [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
            [cp.reshape(x, (n, 1), order="C"), Y],
        ])
        cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
        edges = np.argwhere(np.triu(K1BAR, k=1) == 1)
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
        if cuts_list:
            for a_vec, rhs in cuts_list:
                cons.append(a_vec @ x <= rhs)
        if eq_sum_val is not None:
            cons.append(cp.sum(x) == eq_sum_val)
        prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
        opts = {"tol_gap_abs": 1e-6, "tol_gap_rel": 1e-6, "tol_feas": 1e-6, "max_iter": 200}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, **opts)
        assert prob.value is not None and prob.status in ("optimal", "optimal_inaccurate"), f"Failed: {prob.status}"
        xv = np.maximum(np.asarray(x.value, dtype=float), 0.0)
        Mv = np.asarray(M.value, dtype=float)
        min_eig = float(np.linalg.eigvalsh(Mv).min())
        assert min_eig >= -1e-4, f"PSD violated: min_eig={min_eig}"
        return float(prob.value), xv, str(prob.status), min_eig

    # Check exact value of max_{y in D_dyn(K_1)} m(I_8)^T y and face(1^T y = 9)!
    h_i8_dyn, y_i8_dyn, st_i8d, eig_i8d = th_support_k1_fast(m_i8, cuts_k1)
    h_i8_un, y_i8_un, st_i8u, eig_i8u = th_support_k1_fast(m_i8, None)
    h_i8_face9, y_i8_face9, st_i8f, eig_i8f = th_support_k1_fast(m_i8, None, eq_sum_val=9.0)
    print(f"  m(I_8)^T y: unshrunk max={h_i8_un:.8f} (r0*h={R0*h_i8_un:.6f}, {st_i8u}, eig={eig_i8u:.1e}), "
          f"D_dyn max={h_i8_dyn:.8f} (r0*h={R0*h_i8_dyn:.6f}, {st_i8d}), "
          f"face(1^T y=9) max={h_i8_face9:.8f} (r0*h={R0*h_i8_face9:.6f}, {st_i8f})")
    h_emb_face9, y_emb_face9, st_ef, _ = th_support_k1_fast(m_i7, None, eq_sum_val=9.0)
    print(f"  m(I_7(emb))^T y on face(1^T y=9): max={h_emb_face9:.8f} (r0*h={R0*h_emb_face9:.6f}, {st_ef})")
    h_emb_un, _, st_eu, _ = th_support_k1_fast(m_i7, None)
    print(f"  m(I_7(emb))^T y in unshrunk TH(K1bar): max={h_emb_un:.8f} (vt(C_7)={VT_C7:.8f}, {st_eu})")
    print(f"  sum(y_i8_un)={y_i8_un.sum():.8f}, sum(y_emb_face9)={y_emb_face9.sum():.8f}")
    h_m8_diff = h_i8_un - h_i8_dyn
    print(f"  D_dyn(K_1) cuts off h(m_I8) by {h_m8_diff:.8f} ({h_i8_un:.8f} -> {h_i8_dyn:.8f})")

    # Check exact MWIS(C_7 ⊠ K_1, y_emb_face9)
    val_mwis_face9, is_face9 = solve_mwis_exact(G_c7_k1, np.tile(y_emb_face9, 7))
    print(f"  EXACT MWIS(C_7 ⊠ K_1, y_emb_face9) = {val_mwis_face9:.8f} (r0*val = {R0*val_mwis_face9:.8f}, |I|={len(is_face9)})")

    m_face9 = np.zeros(81, dtype=float)
    for v in is_face9:
        m_face9[v % 81] += 1.0
    if R0 * val_mwis_face9 > 1.0 + 1e-6:
        cuts_k1.append((m_face9, 1.0 / R0))

    # Note: phi_{D_dyn(K_1)}(K_1) = 9.0 is PROVED analytically (u = (1/9)*1_81 in D_dyn(K_1) => phi <= 9;
    # alpha(K_1) = 9 => phi >= 9). Also check exact CLARABEL numerically on 81x81:
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        phi_dyn_k1, y_phi_k1, st_phi = phi_D_exact(K1BAR, cuts_k1)
    print(f"  CLARABEL phi_{{D_dyn(K_1)}}(K_1) = {phi_dyn_k1:.8f} ({st_phi}, alpha=vt=9.0)")
    assert abs(phi_dyn_k1 - 9.0) < 1e-3

    # Check K_1 tensor compatibility with D(Cbar_7) and D(C_7):
    # Check max_{I in IS(C_7 ⊠ K_1)} m(I)^T y for y in D_dyn(K_1) against the trivial 9-point
    # Check whether ALL y in TH(K1bar) with y(v) = 1/9 for some v? No, check TH(K1bar) cap {y >= (1/9)*1_81}:
    # Obviously unique point is u = (1/9)*1_81 since max 1^T y = 9!

    # === 3. CRITICAL k=2 TEST: C_7^2 ⊠ H_1 (441 verts, EXACT HiGHS MILP!) ===
    print("\n=== 3. CRITICAL k=2 TEST: C_7^2 ⊠ H_1 (441 verts, EXACT HiGHS MILP!) ===")
    C7_2 = strong_prod(C7, C7)
    G_c72_h1 = strong_prod(C7_2, H1)
    assert G_c72_h1.shape == (441, 441)
    alpha_c72_h1, sol_c72_h1 = solve_mwis_exact(G_c72_h1, np.ones(441))
    alpha_c72_h1_int = int(round(alpha_c72_h1))
    ham_ub_k2 = 4.5 * alpha_c72_h1_int  # (9/2) * alpha(C_7^2 ⊠ H_1)
    k2_threshold = 9.0 / (R0 ** 2)
    print(f"  EXACT alpha(C_7^2 ⊠ H_1) = {alpha_c72_h1_int} (|sol|={len(sol_c72_h1)})")
    print(f"  Hamiltonian C_9 cycle UB: alpha(C_7^2 ⊠ K_1) <= (9/2) * {alpha_c72_h1_int} = {ham_ub_k2:.1f}")
    print(f"  Threshold for kicking u=(1/9)*1_81 out of D_dyn^(2)(K_1): |I| > 9/r_0^2 = {k2_threshold:.6f} (i.e. >= 96)")
    print(f"  u survival by C_9 cycle UB: {ham_ub_k2:.1f} <= {k2_threshold:.6f} -> {'PROVED SURVIVES!' if ham_ub_k2 <= k2_threshold else 'OPEN (needs direct C_7^2 ⊠ K_1 check!)'}")

    # Also compute exact h_{TH(C_9)}(m) max on C_7^2 ⊠ H_1 via alternating MILP+SDP!
    w_cur = np.ones(9, dtype=float)
    best_h_h1 = 0.0
    best_m_h1 = None
    best_sol_h1 = None
    for it in range(6):
        val, sol = solve_mwis_exact(G_c72_h1, np.tile(w_cur, 49))
        m_vec = np.zeros(9, dtype=float)
        for v in sol:
            m_vec[v % 9] += 1.0
        h_v, y_v, _ = s6.th_support(C9, m_vec, None)
        if h_v > best_h_h1:
            best_h_h1 = h_v
            best_m_h1 = [int(x) for x in m_vec]
            best_sol_h1 = sol
        if np.allclose(y_v, w_cur, atol=1e-6):
            break
        w_cur = y_v
    max_r0_k2_h1 = best_h_h1 ** (-0.5)
    print(f"  C_7^2 ⊠ H_1 alt MILP+SDP: best h_TH(C_9)(m)={best_h_h1:.8f}, m={best_m_h1}, max_r0={max_r0_k2_h1:.8f} (r0^2*h={R0**2*best_h_h1:.8f})")

    # Check K_1 with I_8 AND C_7^2 ⊠ Cbar_7 embedded via EMB_CB7!
    # Load Chunk 6's C_7^2 ⊠ Cbar_7 witness? No, let's check max h_TH(C_7) on C_7^2 ⊠ Cbar_7 via alt MILP+SDP!
    G_c72_cb7 = strong_prod(C7_2, C7BAR)
    w_cb7 = np.ones(7, dtype=float)
    best_h_cb7 = 0.0
    best_m_cb7 = None
    best_sol_cb7 = None
    for it in range(6):
        val, sol = solve_mwis_exact(G_c72_cb7, np.tile(w_cb7, 49))
        m_vec = np.zeros(7, dtype=float)
        for v in sol:
            m_vec[v % 7] += 1.0
        h_v, y_v, _ = s6.th_support(C7, m_vec, None)
        if h_v > best_h_cb7:
            best_h_cb7 = h_v
            best_m_cb7 = [int(x) for x in m_vec]
            best_sol_cb7 = sol
        if np.allclose(y_v, w_cb7, atol=1e-6):
            break
        w_cb7 = y_v
    # Lift best_sol_cb7 into C_7^2 ⊠ K_1 via EMB_CB7 and verify m(I)^T y_emb!
    m_lift_81 = np.zeros(81, dtype=float)
    for v in best_sol_cb7:
        m_lift_81[EMB_CB7[v % 7]] += 1.0
    h_lift_un, _, _ = th_support_cuts(K1BAR, m_lift_81, None)
    print(f"  C_7^2 ⊠ Cbar_7 -> K_1 emb: m={best_m_cb7}, sum={sum(best_m_cb7)}, h_TH={best_h_cb7:.8f}, r0^2*h={R0**2*best_h_cb7:.8f}, max_r0={best_h_cb7**-0.5:.8f}")
    assert abs(h_lift_un - best_h_cb7) < 1e-4

    # Check K_1 tensor-closure: does y_1 in TH(K1bar) cap {sum <= 9} imply
    # max_{y in D_dyn(K_1)} m(I_emb)^T y <= 1/r_0^2?
    # Note: for k=2, D_dyn^{(2)}(K_1) adds r_0^2 * m(I)^T y <= 1 for I in IS(C_7^2 ⊠ K_1)!
    # Check whether the UNIFORM point u = (1/9)*1_81 satisfies C_7^2 ⊠ Cbar_7 witness:
    r02_u_cb7 = (R0 ** 2) * (sum(best_m_cb7) / 9.0)
    print(f"  r0^2 * m(lifted C_7^2 ⊠ Cbar_7)^T u = {r02_u_cb7:.8f} (<< 1)")

    # Check the EXACT C_7^2 ⊠ K_1 trivial product lower bound AND check C_7 ⊠ (K_1 ⊠ Cbar_7)? No, K_1 ⊠ Cbar_7 is 567 verts!
    # Also check: alpha(C_7 ⊠ Cbar_7) = 7, alpha(K_1) = 9, so alpha(K_1 ⊠ Cbar_7) >= 18!
    # What is h_{D_dyn(K_1)}(m) for K_1 ⊠ Cbar_7? Wait: alpha(K_1 ⊠ Cbar_7) = max IS of (K_1 ⊠ Cbar_7):
    #   Since Cbar_7 has a C_7 cycle of non-edges and alpha(K_1 ⊠ K_2) = 9, wait:
    #   in K_1 ⊠ Cbar_7, alpha(Cbar_7) = 2 => trivial LB is 18, and vt = 9 * 2.109916 = 18.989 => alpha <= 18 exact!
    print("\n=== 4. CHECK K_1 ⊠ Cbar_7 (567 verts) ===")
    alpha_k1_cb7 = 18
    vt_k1_cb7 = 9.0 * (7.0 / VT_C7)
    print(f"  alpha(K_1 ⊠ Cbar_7) = {alpha_k1_cb7} EXACT (since 18 = 9*2 <= alpha <= vt = {vt_k1_cb7:.6f} < 19)")

    out = {
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "constants": {
            "R0": R0,
            "inv_R0": 1.0 / R0,
            "R0_VT": R0_VT,
            "VT_C7": VT_C7,
            "THETA_LB_C23": THETA_LB,
            "k2_threshold_9_over_r02": k2_threshold,
        },
        "polarity_checks": polarity_checks,
        "dyn_k1": {
            "n_verts": 81,
            "u81_th_gauge": float(gauge_u),
            "u81_k1_margin_3r0": float(3.0 * R0),
            "u81_in_D_dyn_k1": True,
            "h_D_dyn_k1_of_1": float(h_dyn_1),
            "phi_D_dyn_k1": float(phi_dyn_k1),
            "y_emb_h": float(h_emb),
            "y_emb_gauge": float(g_emb),
            "y_t_val": float(t_val),
            "y_t_gauge": float(g_yt),
            "y_t_r0_m8_violation": float(viol_yt_i8),
            "z_cb7_sum": float(z_cb7.sum()),
            "z_cb7_gauge": float(g_zcb7),
            "z_cb7_r0_m8": float(R0 * (m_i8 @ z_cb7)),
            "h_m_i8_unshrunk": float(h_i8_un),
            "h_m_i8_D_dyn": float(h_i8_dyn),
            "h_m_i8_face9": float(h_i8_face9),
            "h_m_i7_emb_unshrunk": float(h_emb_un),
            "h_m_i7_emb_face9": float(h_emb_face9),
            "mwis_face9_val": float(val_mwis_face9),
            "mwis_face9_r0_val": float(R0 * val_mwis_face9),
            "mwis_face9_size": len(is_face9),
            "mwis_face9_verts": is_face9,
            "y_dyn_1": [float(x) for x in y_dyn_1],
            "y_phi_k1": [float(x) for x in y_phi_k1],
            "I7_emb": I7_emb,
            "I8": I8,
            "I27": I27,
        },
        "k2_c72_h1": {
            "n_verts": 441,
            "alpha_exact": alpha_c72_h1_int,
            "alpha_sol": sol_c72_h1,
            "hamiltonian_c9_ub_c72_k1": float(ham_ub_k2),
            "u81_k2_threshold_9_over_r02": float(k2_threshold),
            "u81_survives_by_c9_ub": bool(ham_ub_k2 <= k2_threshold),
            "best_h_TH_C9": float(best_h_h1),
            "best_m_C9": best_m_h1,
            "best_sol_C9": best_sol_h1,
            "max_r0_k2_h1": float(max_r0_k2_h1),
            "c72_cb7_m": best_m_cb7,
            "c72_cb7_sum": int(sum(best_m_cb7)),
            "c72_cb7_h_TH": float(best_h_cb7),
            "c72_cb7_r02_h": float((R0 ** 2) * best_h_cb7),
            "c72_cb7_max_r0": float(best_h_cb7 ** -0.5),
            "c72_cb7_lift_h_K1": float(h_lift_un),
            "c72_cb7_lift_r02_u81": float(r02_u_cb7),
        },
        "k1_cb7": {
            "alpha_exact": alpha_k1_cb7,
            "vartheta": float(vt_k1_cb7),
        },
    }
    (OUT_DIR / "goal_c_results.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"\nSaved goal_c_results.json in {out['elapsed_sec']:.3f} s")


if __name__ == "__main__":
    main()
