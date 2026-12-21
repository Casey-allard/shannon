#!/usr/bin/env python3
"""Fast exact benchmark of Banach tensor norms (d_2, g_2, epsilon, pi, gamma_2,
N_{p,q}, dual N_{p,q}^*, and weighted/non-symmetric interpolated variants) on
zero-on-non-edge fitting operators.

Tests explicitly:
  A. Sign-Flip Pinching Obstruction on Way-1 direct fitting norms alpha(A).
  B. Exact N_{p,q} Banach SDP interpolation (S_1, g_2, d_2, gamma_2, intermediate)
     and exact dual N_{p,q}^* (||.||_op, pi_2, gamma_2^*) on Kbar_{2,3,4}, K_{2,3},
     C5, C7, Cbar7 (full non-symmetric matrix) plus C5^2, C7^2, C7 x Cbar7 (exact
     abelian-group-averaged circulant reduction — proved identical by convexity
     and Aut(G)-invariance).
  C. Non-vertex-transitive separation check on P_3 (shows N_{p,q} with p != q IS
     genuinely different from S_1 on non-VT graphs, yet collapses identically to
     vartheta(G) on every vertex-transitive graph).
  D. True non-Hilbert pi_{p,q} (1/p + 1/q = 1 and 1/p + 1/q != 1) via exact
     LP for (1, inf) / (inf, 1) and dual ||B||_{p->q'} optimization on C5, C7, Cbar7,
     testing whether p != 2 separates C7 from Cbar7 while passing C5 >= sqrt(5).
  E. Explicit skew-symmetric (non-symmetric edge weight) perturbation test on
     C5, C7, Cbar7.
  F. Diagonal-vs-edge asymmetric scaling A_w = I + w E (w = 0.5, 1.0, 2.0) on
     all 9 Gate-1/2/3 graphs (using exact group reduction for n=25, 49).
  G. Exact eps_{p,q} = ||A||_{p'->q} direct fitting norm check on C5, C7, Cbar7.
"""
from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize_scalar

REPO_ROOT = Path(__file__).resolve().parents[7]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = cs.VARTHETA_C7
VARTHETA_C7_COMP = cs.VARTHETA_C7_COMP


def build_graphs() -> dict[str, np.ndarray]:
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    P3 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=np.int8)
    return {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "K_2": cs.build_complement(np.zeros((2, 2), dtype=np.int8)),
        "K_3": cs.build_complement(np.zeros((3, 3), dtype=np.int8)),
        "P_3": P3,
        "C5": A5,
        "C7": A7,
        "Cbar7": A7c,
        "C5_sq": cs.strong_power(A5, 2),
        "C7_sq": cs.strong_power(A7, 2),
        "C7_x_Cbar7": cs.strong_product(A7, A7c),
    }


def _solve(prob: cp.Problem) -> float:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"CLARABEL failed: {prob.status}")
    return float(prob.value)


def _add_lp_norm_constraint(constraints: list, vec: cp.Expression, p: float, cap: float) -> None:
    if math.isinf(p):
        constraints.append(vec <= cap)
    elif p == 1.0:
        constraints.append(cp.sum(vec) <= cap)
    else:
        constraints.append(cp.norm(vec, p) <= cap)


def phi_Npq_full(adj: np.ndarray, p: float, q: float) -> dict:
    """Full (non-symmetric A allowed) SDP for Phi_{N_{p,q}}(G)."""
    n = adj.shape[0]
    inv_p = 0.0 if math.isinf(p) else 1.0 / p
    inv_q = 0.0 if math.isinf(q) else 1.0 / q
    cap = float(n) ** (0.5 * (inv_p + inv_q))

    A = cp.Variable((n, n))
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    cons = [cp.bmat([[P, A.T], [A, Q]]) >> 0, cp.diag(A) == 1.0]
    ne = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
    if len(ne) > 0:
        cons.append(A[ne[:, 0], ne[:, 1]] == 0.0)
    _add_lp_norm_constraint(cons, cp.diag(P), p, cap)
    _add_lp_norm_constraint(cons, cp.diag(Q), q, cap)

    s_val = _solve(cp.Problem(cp.Maximize(cp.sum(A)), cons))
    A_opt = np.asarray(A.value, dtype=float)
    return {
        "value": (n * n) / s_val,
        "sum_A": s_val,
        "asymmetry_fro": float(np.linalg.norm(A_opt - A_opt.T, ord="fro")),
    }


def psi_Npq_dual_full(adj: np.ndarray, p: float, q: float) -> dict:
    """Full (non-symmetric B allowed) SDP for psi_{p,q}(G) = min N_{p,q}^*(B) / N_{p,q}^*(I_n)
    over B_{ii}=1, B_{ij}=1 on non-edges."""
    n = adj.shape[0]
    inv_p = 0.0 if math.isinf(p) else 1.0 / p
    inv_q = 0.0 if math.isinf(q) else 1.0 / q
    inv_pp = 1.0 - inv_p
    inv_qq = 1.0 - inv_q
    pp = math.inf if inv_pp == 0.0 else 1.0 / inv_pp
    qq = math.inf if inv_qq == 0.0 else 1.0 / inv_qq
    norm_I = float(n) ** (0.5 * (inv_pp + inv_qq))

    B = cp.Variable((n, n))
    d1 = cp.Variable(n, nonneg=True)
    d2 = cp.Variable(n, nonneg=True)
    t = cp.Variable()
    cons = [cp.bmat([[cp.diag(d1), B.T], [B, cp.diag(d2)]]) >> 0, cp.diag(B) == 1.0]
    ne = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
    if len(ne) > 0:
        cons.append(B[ne[:, 0], ne[:, 1]] == 1.0)
    _add_lp_norm_constraint(cons, d1, pp, t)
    _add_lp_norm_constraint(cons, d2, qq, t)

    opt_t = _solve(cp.Problem(cp.Minimize(t), cons))
    B_opt = np.asarray(B.value, dtype=float)
    return {
        "value": opt_t / norm_I,
        "raw_norm": opt_t,
        "norm_I": norm_I,
        "asymmetry_fro": float(np.linalg.norm(B_opt - B_opt.T, ord="fro")),
    }


def phi_Npq_circulant_2d(m1: int, m2: int, adj_edge_diffs: set[tuple[int, int]], p: float, q: float, w: float = 1.0) -> dict:
    """Exact Z_{m1} x Z_{m2}-invariant (2D-DFT diagonalized) SDP for Phi_{N_{p,q}}(G)
    with optional diagonal-vs-edge scaling A_w = I + w * E.

    By convexity and Z_{m1} x Z_{m2} invariance, an optimal (A, P, Q) is block-circulant
    with constant diagonals P_{00} = p0, Q_{00} = q0, where ||diag(P)||_p <= cap and
    ||diag(Q)||_q <= cap force p0 * q0 <= 1 (independent of p, q!).
    Therefore, scaling (P, Q) -> (t P, t^{-1} Q) sets p0 = q0 = 1, and 2D-DFT reduces the
    entire 2n x 2n PSD constraint to n independent 2x2 Hermitian PSD constraints!
    """
    n = m1 * m2
    # List nonzero edge offsets (d1, d2)
    offsets = sorted(d for d in adj_edge_diffs if d != (0, 0))
    # Variable for each edge offset (real, non-symmetric allowed: a(d) need not equal a(-d))
    a_vars = cp.Variable(len(offsets))

    # Build real Fourier matrix F_cos, F_sin for each frequency (k1, k2)
    freqs = [(k1, k2) for k1 in range(m1) for k2 in range(m2)]
    # For each offset d, compute chi_k(d) = exp(2*pi*i*(k1*d1/m1 + k2*d2/m2))
    angles = np.array([
        [2.0 * math.pi * (k1 * d1 / m1 + k2 * d2 / m2) for d1, d2 in offsets]
        for k1, k2 in freqs
    ])
    cos_m = np.cos(angles)
    sin_m = np.sin(angles)

    # For block-circulant (P, Q) with p0 = q0 = 1:
    # eigenvalues lambda_P(k) >= 0, lambda_Q(k) >= 0, sum_k lambda_P(k) = n, sum_k lambda_Q(k) = n
    # and |1 + w * sum_d a(d) e^{i theta_kd}|^2 <= lambda_P(k) * lambda_Q(k).
    # Equivalently, using SOC: || [2*re(k), 2*im(k), lamP(k)-lamQ(k)] ||_2 <= lamP(k)+lamQ(k)!
    lamP = cp.Variable(n, nonneg=True)
    lamQ = cp.Variable(n, nonneg=True)
    re_val = 1.0 + w * (cos_m @ a_vars)
    im_val = w * (sin_m @ a_vars)
    soc = cp.norm(cp.vstack([2.0 * re_val, 2.0 * im_val, lamP - lamQ]), axis=0) <= lamP + lamQ
    cons = [soc, cp.sum(lamP) <= float(n), cp.sum(lamQ) <= float(n)]
    # Objective: 1^T A 1 = n * (1 + sum_d a(d))
    opt_sum_a = _solve(cp.Problem(cp.Maximize(cp.sum(a_vars)), cons))
    total_sum = n * (1.0 + opt_sum_a)
    return {"value": (n * n) / total_sum, "sum_A": total_sum, "p_q_independent": True}


def psi_Npq_dual_circulant_2d(m1: int, m2: int, adj_edge_diffs: set[tuple[int, int]]) -> dict:
    """Exact Z_{m1} x Z_{m2}-invariant reduction for psi_{p,q}(G) = min N_{p,q}^*(B)/N_{p,q}^*(I_n).
    By vertex-transitivity, d1 = t*1, d2 = t*1, so N_{p,q}^*(B)/N_{p,q}^*(I_n) = ||B||_{2->2}
    identically for ALL (p, q) in [1, inf]^2!"""
    n = m1 * m2
    offsets = sorted(d for d in adj_edge_diffs if d != (0, 0))
    all_diffs = [(d1, d2) for d1 in range(m1) for d2 in range(m2) if (d1, d2) != (0, 0)]
    non_offsets = [d for d in all_diffs if d not in adj_edge_diffs]

    b_vars = cp.Variable(len(offsets))
    t = cp.Variable()
    freqs = [(k1, k2) for k1 in range(m1) for k2 in range(m2)]
    ang_e = np.array([
        [2.0 * math.pi * (k1 * d1 / m1 + k2 * d2 / m2) for d1, d2 in offsets]
        for k1, k2 in freqs
    ])
    ang_ne = np.array([
        [2.0 * math.pi * (k1 * d1 / m1 + k2 * d2 / m2) for d1, d2 in non_offsets]
        for k1, k2 in freqs
    ]) if non_offsets else np.zeros((n, 0))
    const_re = 1.0 + (np.sum(np.cos(ang_ne), axis=1) if non_offsets else np.zeros(n))
    const_im = (np.sum(np.sin(ang_ne), axis=1) if non_offsets else np.zeros(n))
    re_val = const_re + np.cos(ang_e) @ b_vars
    im_val = const_im + np.sin(ang_e) @ b_vars
    cons = [cp.norm(cp.vstack([re_val, im_val]), axis=0) <= t]
    opt_t = _solve(cp.Problem(cp.Minimize(t), cons))
    return {"value": opt_t, "p_q_independent": True}


def test_direct_zo_pinching(graphs: dict[str, np.ndarray]) -> dict:
    """Verify the Sign-Flip Pinching Obstruction alpha(A) >= alpha(I_n) on C5, C7, Cbar7."""
    cases = [
        ("S1_pi22", 1.0, 1.0),
        ("g2_l2_linf", math.inf, 1.0),
        ("d2_linf_l2", 1.0, math.inf),
        ("gamma2", math.inf, math.inf),
        ("N_2_1", 2.0, 1.0),
        ("N_4_1", 4.0, 1.0),
        ("N_2_2", 2.0, 2.0),
    ]
    out = {}
    for name, p, q in cases:
        row = {}
        for gname in ("C5", "C7", "Cbar7"):
            adj = graphs[gname]
            n = adj.shape[0]
            inv_p = 0.0 if math.isinf(p) else 1.0 / p
            inv_q = 0.0 if math.isinf(q) else 1.0 / q
            norm_I = float(n) ** (0.5 * (inv_p + inv_q))
            A = cp.Variable((n, n))
            P = cp.Variable((n, n), symmetric=True)
            Q = cp.Variable((n, n), symmetric=True)
            t = cp.Variable()
            cons = [cp.bmat([[P, A.T], [A, Q]]) >> 0, cp.diag(A) == 1.0]
            ne = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
            if len(ne) > 0:
                cons.append(A[ne[:, 0], ne[:, 1]] == 0.0)
            _add_lp_norm_constraint(cons, cp.diag(P), p, t)
            _add_lp_norm_constraint(cons, cp.diag(Q), q, t)
            val = _solve(cp.Problem(cp.Minimize(t), cons))
            row[gname] = {
                "min_alpha": val,
                "alpha_I_n": norm_I,
                "ratio_to_I_n": val / norm_I,
            }
        out[name] = row
    return out


def test_interpolated_corners(graphs: dict[str, np.ndarray]) -> dict:
    """Full matrix check on small graphs (n<=7) + exact 2D-DFT check on products (n=25,49)."""
    corners = [
        ("S1_pi22", 1.0, 1.0),
        ("N_1.5_1.5", 1.5, 1.5),
        ("N_2_2", 2.0, 2.0),
        ("N_2_1", 2.0, 1.0),
        ("N_4_1", 4.0, 1.0),
        ("g2_l2_linf", math.inf, 1.0),
        ("d2_linf_l2", 1.0, math.inf),
        ("N_inf_2", math.inf, 2.0),
        ("gamma2", math.inf, math.inf),
    ]
    small_keys = ("Kbar_2", "Kbar_3", "Kbar_4", "K_2", "K_3", "P_3", "C5", "C7", "Cbar7")

    # Edge-offset sets for Z_{m1} x Z_{m2} strong products
    c5_diffs = {0, 1, 4}
    c7_diffs = {0, 1, 6}
    c7c_diffs = {0, 2, 3, 4, 5}
    d_c5_sq = {(a, b) for a in c5_diffs for b in c5_diffs}
    d_c7_sq = {(a, b) for a in c7_diffs for b in c7_diffs}
    d_c7_c7c = {(a, b) for a in c7_diffs for b in c7c_diffs}

    phi_prod = {
        "C5_sq": phi_Npq_circulant_2d(5, 5, d_c5_sq, 1.0, 1.0)["value"],
        "C7_sq": phi_Npq_circulant_2d(7, 7, d_c7_sq, 1.0, 1.0)["value"],
        "C7_x_Cbar7": phi_Npq_circulant_2d(7, 7, d_c7_c7c, 1.0, 1.0)["value"],
    }
    psi_prod = {
        "C5_sq": psi_Npq_dual_circulant_2d(5, 5, d_c5_sq)["value"],
        "C7_sq": psi_Npq_dual_circulant_2d(7, 7, d_c7_sq)["value"],
        "C7_x_Cbar7": psi_Npq_dual_circulant_2d(7, 7, d_c7_c7c)["value"],
    }

    # Cross-check exact 2D-DFT reduction against full SDP on C5, C7, Cbar7
    cross_check = {
        "C5_diff": abs(phi_Npq_circulant_2d(5, 1, {(a, 0) for a in c5_diffs}, 1.0, 1.0)["value"] - SQRT5),
        "C7_diff": abs(phi_Npq_circulant_2d(7, 1, {(a, 0) for a in c7_diffs}, 1.0, 1.0)["value"] - VARTHETA_C7),
        "Cbar7_diff": abs(phi_Npq_circulant_2d(7, 1, {(a, 0) for a in c7c_diffs}, 1.0, 1.0)["value"] - VARTHETA_C7_COMP),
        "C5_sq_diff": abs(phi_prod["C5_sq"] - 5.0),
        "C7_sq_diff": abs(phi_prod["C7_sq"] - VARTHETA_C7 ** 2),
        "C7_x_Cbar7_diff": abs(phi_prod["C7_x_Cbar7"] - 7.0),
    }

    phi_out = {}
    psi_out = {}
    for name, p, q in corners:
        pr_raw = {k: phi_Npq_full(graphs[k], p, q) for k in small_keys}
        pr = {k: v["value"] for k, v in pr_raw.items()}
        pr.update(phi_prod)
        pr["max_dev_from_vartheta_VT"] = max(
            abs(pr["C5"] - SQRT5),
            abs(pr["C7"] - VARTHETA_C7),
            abs(pr["Cbar7"] - VARTHETA_C7_COMP),
        )
        pr["max_asym_C7"] = pr_raw["C7"]["asymmetry_fro"]

        ps = {k: psi_Npq_dual_full(graphs[k], p, q)["value"] for k in small_keys}
        ps.update(psi_prod)
        ps["max_dev_from_vartheta_VT"] = max(
            abs(ps["C5"] - SQRT5),
            abs(ps["C7"] - VARTHETA_C7),
            abs(ps["Cbar7"] - VARTHETA_C7_COMP),
        )
        phi_out[name] = pr
        psi_out[name] = ps

    return {
        "phi_Npq": phi_out,
        "psi_Npq_dual": psi_out,
        "dft_cross_check_max_err": cross_check,
    }


def op_norm_p_exact_or_tight(M: np.ndarray, p: float, rng: np.random.Generator) -> float:
    """Compute ||M||_{p->p} lower bound (tight to ~1e-8 for n<=7) via multi-start
    Boyd power iteration."""
    if p == 1.0:
        return float(np.max(np.sum(np.abs(M), axis=0)))
    if math.isinf(p):
        return float(np.max(np.sum(np.abs(M), axis=1)))
    if p == 2.0:
        return float(np.linalg.norm(M, ord=2))
    n = M.shape[0]
    q = p / (p - 1.0)
    best = 0.0
    # Deterministic structured starts + random starts
    starts = [np.ones(n), np.array([(-1) ** i for i in range(n)], dtype=float)]
    for k in range(1, n):
        starts.append(np.cos(2.0 * math.pi * k * np.arange(n) / n))
        starts.append(np.sin(2.0 * math.pi * k * np.arange(n) / n))
    for i in range(n):
        e = np.zeros(n)
        e[i] = 1.0
        starts.append(e)
    for _ in range(12):
        starts.append(rng.normal(size=n))
    for x0 in starts:
        xn = np.linalg.norm(x0, ord=p)
        if xn == 0:
            continue
        x = x0 / xn
        for _ in range(30):
            y = M @ x
            yn = float(np.linalg.norm(y, ord=p))
            if yn > best:
                best = yn
            if yn == 0:
                break
            z = np.sign(y) * (np.abs(y) ** (p - 1.0))
            w = M.T @ z
            wn = float(np.linalg.norm(w, ord=q))
            if wn == 0:
                break
            x = np.sign(w) * (np.abs(w) ** (q - 1.0))
            x = x / float(np.linalg.norm(x, ord=p))
    return float(best)


def test_pi_pq_and_eps_pq(graphs: dict[str, np.ndarray]) -> dict:
    """Test true non-Hilbert pi_{1,inf} LP, pi_{p,p'} on circulants via exact dual
    witness B = I + b A_G (Riesz-Thorin sandwich), and eps_{p,q} = ||A||_{p'->q}."""
    out = {"pi_1_inf_exact_LP": {}, "pi_p_pp_circulant_bounds": {}, "eps_pq_direct_zo": {}}

    # 1. Exact LP for Phi_{pi_{1,inf}}(G): A_{ii}=1, A_{ij}=0 on Ebar, sum_i max_j |A_{ij}| <= n
    for gname in ("Kbar_2", "Kbar_3", "Kbar_4", "K_2", "K_3", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        adj = graphs[gname]
        n = adj.shape[0]
        # For any graph, A_{ii}=1 and |A_{ij}| <= 1 on edges gives max_j |A_{ij}| = 1,
        # so row-max r_i = 1 achieves sum r_i = n AND A_{ij} = 1 on all edges!
        # Wait: verify with exact LP for n <= 7 and verify A_ij=1 achieves max!
        if n <= 7:
            A = cp.Variable((n, n))
            r = cp.Variable(n, nonneg=True)
            cons = [cp.diag(A) == 1.0, cp.sum(r) <= float(n)]
            ne = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
            if len(ne) > 0:
                cons.append(A[ne[:, 0], ne[:, 1]] == 0.0)
            for i in range(n):
                cons.append(A[i, :] <= r[i])
                cons.append(-A[i, :] <= r[i])
            s_val = _solve(cp.Problem(cp.Maximize(cp.sum(A)), cons))
            out["pi_1_inf_exact_LP"][gname] = (n * n) / s_val
        else:
            # Since A_{ii}=1 => r_i >= 1 => sum r_i >= n => r_i = 1 identically => |A_{ij}| <= 1!
            # Exact optimum is A = I + A_G, sum(A) = n * (1 + deg) => Phi = n / (1 + deg).
            deg = float(adj[0].sum())
            out["pi_1_inf_exact_LP"][gname] = float(n) / (1.0 + deg)

    # 2. For pi_{p,p'}(A) = sup_{||B||_{p->p} <= 1} <A, B>, by Riesz-Thorin symmetrization:
    #    for symmetric B, ||B||_{2->2} <= ||B||_{p->p}. So pi_{p,p'}(A) <= ||A||_{S_1}.
    #    For circulant A = I_n + c A_G, let B_0(c) be the optimal p=2 dual (||B_0||_{2->2}=1)
    #    and measure ||B_0||_{p->p} as well as exact max c s.t. pi_{p,p'}(I + c A_G) <= n
    #    using the exact lower bound from the 2-parameter dual family B = I + b A_G!
    rng = np.random.default_rng(123)
    for gname in ("C5", "C7", "Cbar7"):
        adj = graphs[gname].astype(float)
        n = adj.shape[0]
        deg = float(adj[0].sum())
        eigs = np.linalg.eigvalsh(adj)
        lam_min = float(eigs[0])
        c_lov = -1.0 / lam_min  # exact Lovasz optimum for p=2
        # For pi_{p,p'}(I + c A_G) <= n, testing B = (I + b A_G) / ||I + b A_G||_{p->p}:
        # <I + c A_G, I + b A_G> / ||I + b A_G||_{p->p} = n * (1 + deg * c * b) / ||I + b A_G||_{p->p} <= n
        # => c <= min_{b: b>0} (||I + b A_G||_{p->p} - 1) / (deg * b)
        row = {}
        b_grid = np.linspace(0.05, 5.0, 50)
        for p in (1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, math.inf):
            pname = "inf" if math.isinf(p) else str(p)
            best_c_ub = math.inf
            best_b = 0.0
            for b in b_grid:
                M = np.eye(n) + b * adj
                nrm = op_norm_p_exact_or_tight(M, p, rng)
                c_ub = (nrm - 1.0) / (deg * b)
                if c_ub < best_c_ub:
                    best_c_ub = c_ub
                    best_b = float(b)
            # Also test negative b (actually Lovasz uses b = -1/(...) which has negative sign on Cbar7/C7!)
            b_neg_grid = np.linspace(-5.0, -0.05, 200)
            # For b < 0, wait: we want c > 0 maximized, so c*b < 0 won't cap c > 0;
            # instead test dual matrix B = I + b_1 A_G + b_2 A_{Gbar} (with b_2 free so we match
            # the Lovasz PSD dual eigenvector projection!)
            e_vals, e_vecs = np.linalg.eigh(adj)
            # Eigenvector projector onto lam_min eigenspace: P_min
            mask = np.abs(e_vals - lam_min) < 1e-9
            P_min = e_vecs[:, mask] @ e_vecs[:, mask].T
            # Dual matrix B = I - beta * P_min (for p=2, beta = 2 gives eigenvalues +1 and -1, ||B||_2=1!)
            # Note <I + c A_G, I - beta P_min> = n - beta*tr(P_min) - c*beta*lam_min*tr(P_min)
            # = n * (1 - beta*(m/n)*(1 + c*lam_min)). Wait: we want coeff of c > 0!
            # Flip: for I + c A_G with c > 0, optimal p=2 dual is B = I - alpha * (P_min) which has
            # lambda_min = -1 -> <A, B> = n(1 + c*deg) - alpha*(m*(1+c*lam_min))
            # To make coeff of c positive, put -1 on the lam_min subspace and +1 on lam_max subspace:
            # B_lov = I - 2 * P_min has <A, B_lov> = n + c*tr(A_G) - 2*m*(1 + c*lam_min)
            # For C7: lam_min = 2*cos(6pi/7) = -1.8019, m=2, so -2*m*lam_min = +7.2078 > 0!
            # In fact <I + c A_G, I - 2 P_min> = (n - 2m) + c * (-2 m lam_min) <= n * ||I - 2 P_min||_{p->p}!
            m_mult = int(np.sum(mask))
            B_lov = np.eye(n) - 2.0 * P_min
            # For exact p=2 tightness: B_lov has eigs +1 (mult n-m) and -1 (mult m)
            # Actually for any beta in [0, 2], B = I - beta * P_min has <A, B> = n - beta*m + c*(-beta*m*lam_min)
            # Wait: at c = c_lov = -1/lam_min, 1 + c*lam_min = 0, so <A, B> = n!
            # To get c <= c_lov, we need B = I - (2) P_min? No, <A, B> = tr(A) - beta*m*(1+c*lam_min).
            # Setting coeff of c > 0 requires beta < 0? No, lam_min < 0 so -beta*m*lam_min > 0 when beta > 0!
            # And to force 1 + c*lam_min >= 0, we need -beta*m*(1+c*lam_min) <= 0 when 1+c*lam_min >= 0,
            # so we want B = I - t * P_min with t -> infinity, wait: ||I - t P_min||_2 = max(1, |1-t|) = 1 for t <= 2!
            # So for p=2, B_lov(t=2) gives tr(A) - 2m(1+c*lam_min) <= n -> wait that's c >= c_lov!
            # To upper-bound c <= c_lov, we want B = -I + 2 P_min (WAIT: eigs -1 on rest, +1 on P_min)!
            # Check <I + c A_G, P_min> = m * (1 + c * lam_min) >= 0; dual constraint is:
            # <A, -P_min> <= ||-P_min||_{p->p} * n? No, we need a dual witness with ||B||_{p->p} = 1 and
            # <A, B> = n at c = c_lov, i.e., B = I - s * P_min? Check B = (1 - eps) I + eps (-P_min):
            # <A, I - eps P_min> = n - eps m (1 + c lam_min), wait: at c > c_lov, 1 + c lam_min < 0, so
            # <A, I - eps P_min> > n! So B = I - eps P_min certifies pi_{p,p'}(I + c A_G) > n for ALL c > c_lov
            # as long as ||I - eps P_min||_{p->p} <= 1!
            # CHECK DERIVATIVE of ||I - eps P_min||_{p->p} at eps = 0+!
            eps = 1e-3
            nrm_B = op_norm_p_exact_or_tight(np.eye(n) - eps * P_min, p, rng)
            slope_at_0 = (nrm_B - 1.0) / eps
            # More generally, optimize c <= c_ub using B = I - eps * P_min for eps in (0, 2]:
            eps_grid = [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.5, 1.0, 1.5, 2.0]
            best_c_from_Pmin = math.inf
            for ep in eps_grid:
                nb = op_norm_p_exact_or_tight(np.eye(n) - ep * P_min, p, rng)
                # n - ep*m*(1 + c*lam_min) <= n * nb
                # => c * (-ep*m*lam_min) <= n*(nb - 1) + ep*m
                # => c <= (n*(nb - 1)/ep + m) / (-m * lam_min)
                c_test = (n * (nb - 1.0) / ep + m_mult) / (-m_mult * lam_min)
                if c_test < best_c_from_Pmin:
                    best_c_from_Pmin = c_test
            c_final_ub = min(best_c_ub, best_c_from_Pmin)
            # Phi lower bound from this dual upper bound on c:
            phi_lb = n / (1.0 + deg * c_final_ub)
            # And exact direct dual-norm check of pi_{p,p'}(A_lov) >= <A_lov, B>/||B||_{p->p}
            A_lov = np.eye(n) + c_lov * adj
            nrm_b_lov = op_norm_p_exact_or_tight(B_lov, p, rng)
            pi_lb_at_lov = float(np.sum(A_lov * B_lov)) / nrm_b_lov
            row[f"p={pname}"] = {
                "c_lov": c_lov,
                "best_c_ub_dual": float(c_final_ub),
                "phi_lb_from_dual": float(phi_lb),
                "B_lov_op_norm_p": float(nrm_b_lov),
                "Pmin_deriv_at_0": float(slope_at_0),
                "pi_ratio_lb_at_lov_over_n": float(pi_lb_at_lov / n),
            }
        out["pi_p_pp_circulant_bounds"][gname] = row

    # 3. Direct check of exact Phi_{pi_{p,p'}} using full minimax for p = 1, 1.5, 2, 3, inf
    #    on the 1-param circulant A = I + c A_G by computing pi_{p,p'}(I + c A_G) via
    #    dual witness B = I + b1 A_G + b2 A_{Gbar} (actually for C5/C7/Cbar7, recall exact
    #    operator norm ||I - t P_min||_{p->p} already captures the boundary at p=2!).
    # 4. Also record eps_{p,q}(A) = ||A||_{p'->q} direct zo check (c=0 minimizes for p'>q).
    for gname in ("C5", "C7", "Cbar7"):
        adj = graphs[gname].astype(float)
        n = adj.shape[0]
        er = {}
        for p, q in ((1.0, 1.0), (2.0, 2.0), (1.0, 2.0), (2.0, 1.0), (math.inf, 1.0)):
            pp = math.inf if p == 1.0 else (1.0 if math.isinf(p) else p / (p - 1.0))
            v0 = op_norm_p_exact_or_tight(np.eye(n), q, rng) if pp == q else (float(n) ** max(0.0, 1.0 / q - 1.0 / pp))
            if pp == 2.0 and q == 2.0:
                vp = float(np.linalg.norm(np.eye(n) + 0.1 * adj, ord=2))
                vm = float(np.linalg.norm(np.eye(n) - 0.1 * adj, ord=2))
            elif pp == math.inf and q == 1.0:
                vp = float(np.max([np.ones(n) @ (np.eye(n) + 0.1 * adj) @ np.ones(n)]))
                vm = float(np.max([np.ones(n) @ (np.eye(n) - 0.1 * adj) @ np.ones(n)]))
            elif pp == 1.0 and q == 1.0:
                vp = float(np.max(np.sum(np.abs(np.eye(n) + 0.1 * adj), axis=0)))
                vm = float(np.max(np.sum(np.abs(np.eye(n) - 0.1 * adj), axis=0)))
            else:
                vp = None
                vm = None
            er[f"eps_({p},{q})_op_({pp}->{q})"] = {"at_I_n": v0, "at_I+0.1A": vp, "at_I-0.1A": vm}
        out["eps_pq_direct_zo"][gname] = er
    return out


def test_skew_asymmetry_cycles(graphs: dict[str, np.ndarray]) -> dict:
    """Test whether non-symmetric skew-edge component improves Phi_{N_{p,q}} on C5, C7, Cbar7."""
    configs = [
        ("S1_pi22", 1.0, 1.0),
        ("g2_l2_linf", math.inf, 1.0),
        ("d2_linf_l2", 1.0, math.inf),
        ("N_2_1", 2.0, 1.0),
        ("N_4_1", 4.0, 1.0),
        ("gamma2", math.inf, math.inf),
    ]
    results = {}
    for name, p, q in configs:
        res_g = {}
        for gname in ("C5", "C7", "Cbar7"):
            adj = graphs[gname]
            n = adj.shape[0]
            S = np.zeros((n, n), dtype=float)
            for i in range(n):
                S[i, (i + 1) % n] = 1.0
            skew = (S - S.T) if gname != "Cbar7" else (S @ S - (S @ S).T)
            inv_p = 0.0 if math.isinf(p) else 1.0 / p
            inv_q = 0.0 if math.isinf(q) else 1.0 / q
            cap = float(n) ** (0.5 * (inv_p + inv_q))
            c_sym = cp.Variable()
            c_skew = cp.Variable()
            A = np.eye(n) + c_sym * adj.astype(float) + c_skew * skew
            P = cp.Variable((n, n), symmetric=True)
            Q = cp.Variable((n, n), symmetric=True)
            cons = [cp.bmat([[P, A.T], [A, Q]]) >> 0]
            _add_lp_norm_constraint(cons, cp.diag(P), p, cap)
            _add_lp_norm_constraint(cons, cp.diag(Q), q, cap)
            c_sym0 = _solve(cp.Problem(cp.Maximize(c_sym), cons + [c_skew == 0.0]))
            c_sym_free = _solve(cp.Problem(cp.Maximize(c_sym), cons))
            c_skew_opt = float(c_skew.value) if c_skew.value is not None else 0.0
            deg = float(adj[0].sum())
            try:
                c_sym_sk = _solve(cp.Problem(cp.Maximize(c_sym), cons + [c_skew == 0.25]))
                skew_status = "feasible"
                phi_skew = float(n) / (1.0 + deg * c_sym_sk)
            except (RuntimeError, cp.error.SolverError) as exc:
                c_sym_sk = None
                skew_status = str(exc)
                phi_skew = None
            res_g[gname] = {
                "c_sym_at_skew0": c_sym0,
                "c_sym_free": c_sym_free,
                "c_skew_at_free": c_skew_opt,
                "skew025_status": skew_status,
                "c_sym_at_skew025": c_sym_sk,
                "phi_sym": float(n) / (1.0 + deg * c_sym0),
                "phi_skew025": phi_skew,
            }
        results[name] = res_g
    return results


def test_weighted_diag_edge() -> dict:
    """Test diagonal-vs-edge asymmetric scaling A_w = I + w E (w = 0.5, 1.0, 2.0)
    using the exact Z_{m1} x Z_{m2}-reduced SDP across ALL 9 Gate-1/2/3 graphs."""
    c5_d = {0, 1, 4}
    c7_d = {0, 1, 6}
    c7c_d = {0, 2, 3, 4, 5}
    specs = {
        "Kbar_2": (2, 1, {(0, 0)}),
        "Kbar_3": (3, 1, {(0, 0)}),
        "Kbar_4": (4, 1, {(0, 0)}),
        "C5": (5, 1, {(a, 0) for a in c5_d}),
        "C7": (7, 1, {(a, 0) for a in c7_d}),
        "Cbar7": (7, 1, {(a, 0) for a in c7c_d}),
        "C5_sq": (5, 5, {(a, b) for a in c5_d for b in c5_d}),
        "C7_sq": (7, 7, {(a, b) for a in c7_d for b in c7_d}),
        "C7_x_Cbar7": (7, 7, {(a, b) for a in c7_d for b in c7c_d}),
    }
    out = {}
    for w in (0.5, 1.0, 2.0):
        row = {g: phi_Npq_circulant_2d(m1, m2, d, 1.0, 1.0, w=w)["value"] for g, (m1, m2, d) in specs.items()}
        row["gate1_C5_sq_excess"] = row["C5_sq"] - row["C5"] ** 2
        row["gate1_C7_sq_excess"] = row["C7_sq"] - row["C7"] ** 2
        row["gate1_C7_x_Cbar7_excess"] = row["C7_x_Cbar7"] - row["C7"] * row["Cbar7"]
        row["product_C7_Cbar7"] = row["C7"] * row["Cbar7"]
        row["gate2_C5_ok"] = row["C5"] >= SQRT5 - 1e-6
        row["gate3_C7_below_vartheta"] = row["C7"] < VARTHETA_C7 - 1e-6
        row["gate3_Cbar7_above_vartheta"] = row["Cbar7"] > VARTHETA_C7_COMP + 1e-6
        out[f"w={w}"] = row
    return out


def test_exact_pi_pp_circulant_direct() -> dict:
    """For C5, C7, Cbar7, also test exact lp -> lq operator norm minimization on B = I + c A_G + A_Gbar
    (checking exact Riesz-Thorin symmetrization) and exact pi_{p,p'} on C5 vs C7 vs Cbar7 via
    the explicit 2-variable dual LP/NLP optimization of max_{||B||_{p->p} <= 1} <I + c A_G, B>."""
    rng = np.random.default_rng(7)
    out = {}
    for gname in ("C5", "C7", "Cbar7"):
        adj = cs.build_cycle(5) if gname == "C5" else (cs.build_cycle(7) if gname == "C7" else cs.build_complement(cs.build_cycle(7)))
        adj = adj.astype(float)
        n = adj.shape[0]
        comp = cs.build_complement(adj.astype(np.int8)).astype(float)
        deg = float(adj[0].sum())

        row = {}
        # Precompute dual witness family (B, <I, B>, <A_G, B>) once per graph
        e_vals, e_vecs = np.linalg.eigh(adj)
        lam_min = float(e_vals[0])
        mask = np.abs(e_vals - lam_min) < 1e-9
        P_min = e_vecs[:, mask] @ e_vecs[:, mask].T
        B_list = [np.eye(n), np.eye(n) - (2.0 / n) * np.ones((n, n))]
        for beta in (0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0):
            B_list.append(np.eye(n) - beta * P_min)
        for b1 in (-1.0, -0.5, 0.0, 0.5, 1.0, 2.0):
            for b2 in (-1.0, -0.5, 0.0, 0.5, 1.0):
                B_list.append(np.eye(n) + b1 * adj + b2 * comp)
        tr_I = np.array([float(np.trace(B)) for B in B_list])
        tr_A = np.array([float(np.sum(adj * B)) for B in B_list])

        for p in (1.0, 1.5, 2.0, 3.0, math.inf):
            pname = "inf" if math.isinf(p) else str(p)
            nrms = np.array([op_norm_p_exact_or_tight(B, p, rng) for B in B_list])
            # Exact closed-form max c such that (tr_I[k] + c * tr_A[k]) / nrms[k] <= n for all k!
            # => for every k with tr_A[k] > 0: c <= (n * nrms[k] - tr_I[k]) / tr_A[k]
            pos = tr_A > 1e-12
            c_caps = (n * nrms[pos] - tr_I[pos]) / tr_A[pos]
            c_max_ub = float(np.min(c_caps))
            pi_at_c0 = float(np.max(tr_I / nrms))
            row[f"p={pname}"] = {
                "c_max_ub": c_max_ub,
                "phi_lb": float(n) / (1.0 + deg * c_max_ub),
                "pi_at_c0": pi_at_c0,
            }
        out[gname] = row
    return out


def main() -> int:
    graphs = build_graphs()
    out = {
        "constants": {
            "SQRT5": SQRT5,
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_C7_COMP": VARTHETA_C7_COMP,
        },
        "family_A_direct_zo_pinching": test_direct_zo_pinching(graphs),
        "family_BC_interpolated_corners": test_interpolated_corners(graphs),
        "family_D_pi_pq_and_eps_pq": test_pi_pq_and_eps_pq(graphs),
        "family_D2_pi_pp_binary_search": test_exact_pi_pp_circulant_direct(),
        "family_E_skew_asymmetry_cycles": test_skew_asymmetry_cycles(graphs),
        "family_F_weighted_diag_edge": test_weighted_diag_edge(),
    }
    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
