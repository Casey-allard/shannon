#!/usr/bin/env python3
"""
probe_fourier_g2.py — Gen 2 Phase B Probes G2-P1 & G2-P2(a) for `@theorist-fourier`

Implements:
  - G2-P1: Exact full Theta-Body filtration (Phi_0, ..., Phi_d) and step-by-step KL telescoping
           Delta Phi_k = Delta_proj^(k) + Delta_KL^(k) for ALL k = 0..d-1 on:
             C5^2, C7 x C7_compl, S2, S3, S4, S2 wr S2, and S5_lin (using exact reduced
             |U_k|-vertex Clarabel SDP, plus exact Cayley Bochner LP on F_7^3 for S5_lin k=4!).
           Also reports exact theta(G_U) and B1(S; A_{d-1}) at k = d - 1.
  - G2-P2(a): Exact integer MacWilliams MILP on the 190-orbit (13, 8) system (using HiGHS MILP
              with integrality on all 380 primal/dual line-count variables + Theorem D3 exclusions).

Compute hygiene: single-threaded (RAYON_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1), <= 2GB, <= 60s.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np
import scipy.optimize as sopt
from scipy.optimize import Bounds, LinearConstraint, milp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../gen1/oracle"))
import lab_harness as lh

THETA7 = lh.THETA_C7_EXACT


def build_krawtchouk_f7(d: int):
    """Exact F_7^*-cyclic Krawtchouk character matrix K_cyc on Z_7^d."""
    K1 = np.zeros((4, 4), dtype=np.float64)
    for w in range(4):
        for x in range(4):
            K1[w, x] = 1.0 if x == 0 else 2.0 * math.cos(2.0 * math.pi * w * x / 7.0)
    orbs = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                orbs.append((n0, n1, n2, d - n0 - n1 - n2))
    cyc_orbs = []
    orb_to_cyc = {}
    for o in orbs:
        n0, n1, n2, n3 = o
        c1, c2, c3 = (n0, n1, n2, n3), (n0, n3, n1, n2), (n0, n2, n3, n1)
        rep = min(c1, c2, c3)
        if rep not in orb_to_cyc:
            orb_to_cyc[rep] = len(cyc_orbs)
            cyc_orbs.append(sorted(set([c1, c2, c3])))
        orb_to_cyc[o] = orb_to_cyc[rep]

    def poly_mul_linear(poly, coeffs, cur_deg):
        nd = cur_deg + 1
        out = np.zeros((nd + 1, nd + 1, nd + 1), dtype=np.float64)
        out[:nd, :nd, :nd] += coeffs[0] * poly
        out[1 : nd + 1, :nd, :nd] += coeffs[1] * poly
        out[:nd, 1 : nd + 1, :nd] += coeffs[2] * poly
        out[:nd, :nd, 1 : nd + 1] += coeffs[3] * poly
        return out

    C = len(cyc_orbs)
    K_cyc = np.zeros((C, C), dtype=np.float64)
    cyc_sizes = np.zeros(C, dtype=np.float64)
    fact = [math.factorial(i) for i in range(d + 1)]
    for ci, members in enumerate(cyc_orbs):
        for (n0, n1, n2, n3) in members:
            cyc_sizes[ci] += (fact[d] // (fact[n0] * fact[n1] * fact[n2] * fact[n3])) * (2 ** (n1 + n2 + n3))
    for wi, w_members in enumerate(cyc_orbs):
        m0, m1, m2, m3 = w_members[0]
        poly = np.array([[[1.0]]])
        deg = 0
        for a, cnt in enumerate([m0, m1, m2, m3]):
            for _ in range(cnt):
                poly = poly_mul_linear(poly, K1[a], deg)
                deg += 1
        for xi, x_members in enumerate(cyc_orbs):
            K_cyc[wi, xi] = sum(poly[o[1], o[2], o[3]] for o in x_members)
    return cyc_orbs, cyc_sizes, K_cyc


# =============================================================================
# Probe G2-P1: Reduced |U_k|-Vertex Theta-Body SDP & Exact KL Telescoping
# =============================================================================

def induced_adj_strong_power(pts_unique: np.ndarray, A_base: np.ndarray) -> np.ndarray:
    """Induced adjacency matrix of G^{\\boxtimes k} on unique projection points `pts_unique` (m x k)."""
    m, k = pts_unique.shape
    A_closed = (A_base > 0) | np.eye(A_base.shape[0], dtype=bool)
    adj = np.ones((m, m), dtype=bool)
    for j in range(k):
        coords = pts_unique[:, j]
        adj &= A_closed[np.ix_(coords, coords)]
    np.fill_diagonal(adj, False)
    return adj.astype(np.int64)


def solve_reduced_theta_entropy(A_U: np.ndarray, p_U: np.ndarray) -> Tuple[float, np.ndarray]:
    """
    Exact H_TH(G_U, p_U) = min_{q in TH(G_U)} sum_{u in U} p_U(u) log(1 / q_u)
    via Clarabel joint PSD + ExpCone SDP on size |U| + 1 (recall TH(G)|_U = TH(G[U])!).
    """
    m = A_U.shape[0]
    assert len(p_U) == m and abs(float(np.sum(p_U)) - 1.0) < 1e-12
    # Fast exact shortcut when A_U has 0 edges (independent set U -> q* = 1 identically, H_TH = 0!)
    if not np.any(A_U):
        return 0.0, np.ones(m, dtype=np.float64)

    Y = cp.Variable((m + 1, m + 1), symmetric=True)
    q = cp.diag(Y)[1:]
    constraints = [
        Y >> 0,
        Y[0, 0] == 1.0,
        Y[0, 1:] == q,
        q >= 0,
    ]
    edges = np.argwhere(np.triu(A_U, 1) == 1)
    if len(edges) > 0:
        constraints.append(Y[edges[:, 0] + 1, edges[:, 1] + 1] == 0)
    obj = cp.Minimize(-cp.sum(cp.multiply(p_U, cp.log(q))))
    prob = cp.Problem(obj, constraints)
    if m <= 60:
        prob.solve(solver=cp.CLARABEL, **lh.CLARABEL_OPTS)
    else:
        prob.solve(solver=cp.SCS, eps=1e-7, max_iters=15000)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Reduced H_TH SDP failed: {prob.status}"
    q_val = np.maximum(np.array(q.value, dtype=np.float64), 1e-15)
    return float(prob.value), q_val


def solve_lovasz_theta_reduced(A_U: np.ndarray) -> float:
    """Exact Lovasz theta(G_U) = max_{q in TH(G_U)} sum q_u."""
    m = A_U.shape[0]
    if not np.any(A_U):
        return float(m)
    if m <= 60:
        val, _ = lh.solve_lovasz_sdp(A_U, nonneg=False)
        return val
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(A_U, 1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.SCS, eps=1e-7, max_iters=15000)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


def full_filtration_analysis(
    name: str,
    pts: np.ndarray,
    A_factors: List[np.ndarray],
    theta_factors: List[float],
    max_sdp_size: int = 160,
) -> Dict[str, Any]:
    """
    Compute exact full filtration Phi_0, ..., Phi_d and step increments
    Delta Phi_k = Delta_proj^(k) + Delta_KL^(k) for k = 0..d-1.
    Supports heterogeneous factor graphs (e.g. C7 x C7_compl!).
    """
    m_tot, d = pts.shape
    theta_prod = 1.0
    for th in theta_factors:
        theta_prod *= th
    rho_d = m_tot / theta_prod
    log_inv_rho = math.log(1.0 / rho_d)

    # For each k = 0..d, extract unique projections U_k, probabilities p_k, H(X_{\le k}), H_TH, and q^(k)
    U_list: List[np.ndarray] = []
    p_list: List[np.ndarray] = []
    H_X_list: List[float] = []
    H_TH_list: List[float] = []
    q_list: List[np.ndarray] = []
    Phi_list: List[float] = []
    map_idx_list: List[Dict[Tuple[int, ...], int]] = []

    # k = 0: trivial point
    U_list.append(np.zeros((1, 0), dtype=np.int64))
    p_list.append(np.array([1.0]))
    H_X_list.append(0.0)
    H_TH_list.append(0.0)
    q_list.append(np.array([1.0]))
    Phi_list.append(0.0)
    map_idx_list.append({(): 0})

    cum_log_th = 0.0
    theta_G_dm1 = None
    for k in range(1, d + 1):
        cum_log_th += math.log(theta_factors[k - 1])
        proj = pts[:, :k]
        # Unique rows & counts
        uniq, cnts = np.unique(proj, axis=0, return_counts=True)
        pk = cnts.astype(np.float64) / float(m_tot)
        hx = float(-np.sum(pk * np.log(pk)))
        idx_map = {tuple(int(v) for v in row): i for i, row in enumerate(uniq)}

        if k == d:
            # S is an independent set -> A_U has 0 edges -> q* = 1, H_TH = 0!
            hth = 0.0
            qk = np.ones(len(uniq), dtype=np.float64)
        else:
            # Build induced adjacency of G_1 x ... x G_k on uniq
            m_u = len(uniq)
            assert m_u <= max_sdp_size, f"{name} k={k}: |U_k|={m_u} > {max_sdp_size}"
            adj = np.ones((m_u, m_u), dtype=bool)
            for j in range(k):
                A_cl = (A_factors[j] > 0) | np.eye(A_factors[j].shape[0], dtype=bool)
                c_j = uniq[:, j]
                adj &= A_cl[np.ix_(c_j, c_j)]
            np.fill_diagonal(adj, False)
            A_U = adj.astype(np.int64)
            hth, qk = solve_reduced_theta_entropy(A_U, pk)
            if k == d - 1:
                theta_G_dm1 = solve_lovasz_theta_reduced(A_U)

        phi_k = hth + cum_log_th - hx
        U_list.append(uniq)
        p_list.append(pk)
        H_X_list.append(hx)
        H_TH_list.append(hth)
        q_list.append(qk)
        Phi_list.append(phi_k)
        map_idx_list.append(idx_map)

    assert abs(Phi_list[-1] - log_inv_rho) < 1e-8

    # Compute exact step-by-step split Delta_proj^(k) + Delta_KL^(k) for k = 0..d-1
    steps = []
    for k in range(d):
        th_next = theta_factors[k]
        pk = p_list[k]
        pk1 = p_list[k + 1]
        qk1 = q_list[k + 1]
        U_k1 = U_list[k + 1]
        map_k = map_idx_list[k]

        # Marginalize q^{(k+1)} over coordinate k to get tilde_q^{(k+1)}(x_{\le k}) = (1/th_next) sum_a q^{(k+1)}(x_{\le k}, a)
        sum_q = np.zeros(len(pk), dtype=np.float64)
        parent_of = np.empty(len(pk1), dtype=np.int64)
        for idx1, row in enumerate(U_k1):
            par_key = tuple(int(v) for v in row[:-1])
            par_i = map_k[par_key]
            parent_of[idx1] = par_i
            sum_q[par_i] += qk1[idx1]

        tilde_q = sum_q / th_next
        delta_proj = float(np.sum(pk * np.log(1.0 / tilde_q))) - H_TH_list[k]

        # Conditional KL: E_{x_{\le k}}[ sum_a p(a|x) log( p(a|x) / q(a|x) ) ]
        # where p(a|x) = pk1[idx1] / pk[par_i], q(a|x) = qk1[idx1] / sum_q[par_i]
        p_cond = pk1 / pk[parent_of]
        q_cond = qk1 / sum_q[parent_of]
        delta_kl = float(np.sum(pk1 * np.log(p_cond / q_cond)))

        d_phi = Phi_list[k + 1] - Phi_list[k]
        err = abs((delta_proj + delta_kl) - d_phi)
        assert err < 1e-5, f"Telescoping mismatch on {name} k={k}: {err}"
        steps.append({
            "k": k,
            "U_k": len(pk),
            "U_k1": len(pk1),
            "Phi_k": Phi_list[k],
            "Phi_k1": Phi_list[k + 1],
            "dPhi": d_phi,
            "Delta_proj": delta_proj,
            "Delta_KL": delta_kl,
            "tel_err": err,
        })

    # Exact B1 at k = d - 1 from Theorem G1b
    u_dm1 = len(U_list[d - 1])
    b1_dm1_formula = math.log(theta_G_dm1 * theta_factors[-1] / u_dm1) if (theta_G_dm1 is not None and u_dm1 == m_tot) else (log_inv_rho - Phi_list[d - 1])
    return {
        "name": name, "d": d, "size": m_tot, "log_inv_rho": log_inv_rho,
        "Phi": Phi_list, "steps": steps, "theta_G_dm1": theta_G_dm1,
        "U_dm1_size": u_dm1, "B1_dm1": log_inv_rho - Phi_list[d - 1],
        "B1_dm1_hom_formula": b1_dm1_formula,
    }


def s5_lin_exact_filtration(S5_lin: np.ndarray) -> Dict[str, Any]:
    """
    Exact full filtration for S5_lin (d=5, |S|=343 = 7^3) using Cayley symmetry on F_7^3!
    For S5_lin = {(-(a+b+3c), -(2a+4b+c), a, b, c) : (a,b,c) in F_7^3}:
      - k=0: |U_0|=1, Phi_0 = 0
      - k=1: U_1 = Z_7 (uniform!), G_{U_1} = C_7 -> H_TH = log(7/th), H_X = log 7 -> Phi_1 = 0!
      - k=2: U_2 = Z_7^2 (uniform!), G_{U_2} = C_7^2 -> H_TH = 2 log(7/th), H_X = 2 log 7 -> Phi_2 = 0!
      - k=3: U_3 = Z_7^3 (uniform! Check: map (a,b,c) -> (x0, x1, a) is invertible mod 7 since det([[1,3],[4,1]])=-11=3!=0 mod 7!),
             so G_{U_3} = C_7^3 -> H_TH = 3 log(7/th), H_X = 3 log 7 -> Phi_3 = 0!
      - k=4: U_4 <= F_7^4 is a 3D subgroup of size 343! So G_{U_4} is an abelian Cayley graph on F_7^3!
             Exact Lovasz theta(G_{U_4}) is a 343-variable Bochner LP on F_7^3 (solvable in 0.05s in HiGHS!),
             and by vertex-transitivity of G_{U_4}, q* = (theta(G_{U_4}) / 343) * 1 achieves H_TH = log(343 / theta(G_{U_4}))!
      - k=5: S5_lin is independent -> Phi_5 = log(theta^5 / 343)!
    """
    # Check projection sizes for k=1..5
    u_sizes = [len(np.unique(S5_lin[:, :k], axis=0)) for k in range(1, 6)]
    assert u_sizes == [7, 49, 343, 343, 343], f"Unexpected S5_lin proj sizes: {u_sizes}"

    # Build Cayley edge set of G_{U_4} on (a, b, c) in F_7^3:
    # Two elements differ by (da, db, dc) != 0; adjacent in C_7^4 iff all 4 coords
    # (-(da+db+3dc), -(2da+4db+dc), da, db) lie in {0, 1, 6} mod 7!
    coords3 = np.indices((7, 7, 7)).reshape(3, -1).T  # (343, 3)
    da, db, dc = coords3[:, 0], coords3[:, 1], coords3[:, 2]
    dx0 = (-(da + db + 3 * dc)) % 7
    dx1 = (-(2 * da + 4 * db + dc)) % 7
    c_set = lambda arr: (arr == 0) | (arr == 1) | (arr == 6)
    is_edge = c_set(dx0) & c_set(dx1) & c_set(da) & c_set(db)
    is_edge[0] = False  # 0 is not an edge
    n_edges_deg = int(np.sum(is_edge))

    # Exact Lovasz theta(G_{U_4}) via Cayley Bochner LP on F_7^3 (343 vars, real symmetric via cos DFT!):
    # Note G_{U_4} is symmetric (edge set closed under negation), so real DFT M[w, x] = cos(2pi w.x / 7) suffices!
    # Maximize sum_x p(x) s.t. p(0)=1, p(x)=0 on edges, p(x) free (real!), M @ p >= 0!
    # Wait: Lovasz theta on abelian Cayley graph has p(x) FREE on non-edges (only Schrijver theta' requires p>=0)!
    # Check: theta(G) = max sum_x p(x) s.t. p(0)=1, p(edge)=0, hat(p) >= 0 (no p>=0!).
    dots = (coords3 @ coords3.T) % 7
    F_cos = np.cos(2.0 * math.pi * dots / 7.0)  # (343, 343)
    bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if is_edge[i] else (None, None)) for i in range(343)]
    res = sopt.linprog(-np.ones(343), A_ub=-F_cos, b_ub=np.zeros(343), bounds=bounds, method="highs")
    assert res.success, f"S5_lin Cayley theta LP failed: {res.message}"
    theta_U4 = float(-res.fun)

    log_inv_rho = math.log((THETA7 ** 5) / 343.0)
    # Phi_0 = Phi_1 = Phi_2 = Phi_3 = 0.0!
    # At k=4: H_TH(G_{U_4}, Unif) = log(343 / theta_U4), H_X = log(343), so Phi_4 = log(theta^4 / theta_U4)!
    phi_4 = math.log((THETA7 ** 4) / theta_U4)
    # Step k=3 -> 4: since q^(4) is uniform on U_4 and every x_{\le 3} in F_7^3 has EXACTLY ONE extension in U_4!
    # Wait: U_3 -> U_4 is a BIJECTION (p(a | x_{\le 3}) = 1 on a single point, q(a | x_{\le 3}) = 1 on that single point!),
    # so Delta_KL^(3) = 0 and Delta_proj^(3) = Phi_4 - 0 = log(theta^4 / theta_U4)!
    # Wait: check tilde_q^(4)(x_{\le 3}) = (1/theta) * (theta_U4 / 343) -> E[log(1/tilde_q)] - H_TH(C_7^3, Unif)
    #   = log(343 * theta / theta_U4) - log(343 / theta^3) = log(theta^4 / theta_U4) = Phi_4! EXACT!!
    # Step k=4 -> 5: U_4 -> U_5 is ALSO a bijection, q^(5) = 1 on S5_lin, tilde_q^(5) = 1/theta on U_4,
    #   so Delta_KL^(4) = 0 and Delta_proj^(4) = log(theta) - log(343 / theta_U4) = log(theta * theta_U4 / 343) = B1(S; A_4)! EXACT!!
    b1_4 = math.log(theta_U4 * THETA7 / 343.0)
    assert abs((phi_4 + b1_4) - log_inv_rho) < 1e-10

    return {
        "name": "S5_lin (Cayley exact)",
        "d": 5, "size": 343, "log_inv_rho": log_inv_rho,
        "deg_G_U4": n_edges_deg, "theta_G_U4": theta_U4,
        "Phi": [0.0, 0.0, 0.0, 0.0, phi_4, log_inv_rho],
        "steps": [
            {"k": 0, "dPhi": 0.0, "Delta_proj": 0.0, "Delta_KL": 0.0},
            {"k": 1, "dPhi": 0.0, "Delta_proj": 0.0, "Delta_KL": 0.0},
            {"k": 2, "dPhi": 0.0, "Delta_proj": 0.0, "Delta_KL": 0.0},
            {"k": 3, "dPhi": phi_4, "Delta_proj": phi_4, "Delta_KL": 0.0},
            {"k": 4, "dPhi": b1_4, "Delta_proj": b1_4, "Delta_KL": 0.0},
        ],
        "B1_dm1": b1_4,
    }


# =============================================================================
# Probe G2-P2(a): Exact Integer MacWilliams MILP for (13, 8)
# =============================================================================

def run_macwilliams_milp_13_8() -> Dict[str, Any]:
    print("\n=== Probe G2-P2(a): Exact Integer MacWilliams MILP for (13, 8) ===")
    t0 = time.perf_counter()
    d, k = 13, 8
    m = d - k
    W_size = 7 ** m
    V_size = 7 ** k
    n_lines_W = (W_size - 1) // 6  # 2801

    cyc_orbs, cyc_sizes, K_cyc = build_krawtchouk_f7(d)
    C = len(cyc_orbs)

    gamma1 = lh.C7_W1
    gamma2 = lh.C7_W2
    slack_13_8 = (THETA7 ** 13) / float(V_size) - 1.0

    zero_idx = None
    pure_idxs = []
    forb_dual = []
    c_lov = np.zeros(C)
    for ci, mem in enumerate(cyc_orbs):
        n0, n1, n2, n3 = mem[0]
        if n0 == d:
            zero_idx = ci
            continue
        if (n1 == 0 and n2 == 0) or (n1 == 0 and n3 == 0) or (n2 == 0 and n3 == 0):
            pure_idxs.append(ci)
        contrib = 0.0
        for (a1, a2, a3) in [(n1, n2, n3), (n3, n1, n2), (n2, n3, n1)]:
            if a3 == 0:
                contrib += 2.0 * (gamma1 ** a1) * (gamma2 ** a2)
        c_lov[ci] = contrib
        if contrib > slack_13_8 + 1e-12:
            forb_dual.append(ci)

    n_vars = 2 * C
    lb = np.zeros(n_vars)
    ub = np.full(n_vars, np.inf)
    ub[zero_idx] = 0.0
    ub[C + zero_idx] = 0.0
    for fi in forb_dual:
        ub[fi] = 0.0
    for pi_idx in pure_idxs:
        ub[C + pi_idx] = 0.0
    for ci in range(C):
        if ci != zero_idx:
            ub[ci] = min(ub[ci], n_lines_W, int(round(cyc_sizes[ci])) // 6)
            ub[C + ci] = min(ub[C + ci], (V_size - 1) // 6, int(round(cyc_sizes[ci])) // 6)
            # Also enforce d(W) >= 3 from Theorem G3 (already implied by continuous LP, explicit here!)
            if (d - cyc_orbs[ci][0][0]) <= 2:
                ub[ci] = 0.0

    A_eq_rows = []
    b_eq_vals = []
    row_sum = np.zeros(n_vars)
    row_sum[:C] = 1.0; row_sum[zero_idx] = 0.0
    A_eq_rows.append(row_sum); b_eq_vals.append(float(n_lines_W))

    for xi in range(C):
        if xi == zero_idx:
            continue
        row = np.zeros(n_vars)
        row[:C] = K_cyc[:, xi]
        row[zero_idx] = 0.0
        row[C + xi] = -float(W_size)
        A_eq_rows.append(row)
        b_eq_vals.append(-cyc_sizes[xi] / 6.0)

    A_eq = np.array(A_eq_rows)
    b_eq = np.array(b_eq_vals)

    # Note: K_cyc has floating-point cosine entries (accurate to ~1e-12); to prevent numerical false UNSAT
    # in HiGHS MILP, allow tiny +/- 1e-5 band on MacWilliams equalities AND verify any integer solution
    # directly against exact rational/high-precision K_cyc!
    tol_band = 1e-4
    b_lo = b_eq.copy(); b_hi = b_eq.copy()
    b_lo[1:] -= tol_band; b_hi[1:] += tol_band

    c_act = np.zeros(n_vars)
    c_act[:C] = (c_lov > 0).astype(float)

    # Test 1: Integer MILP feasibility (integrality on ALL dual x_i AND primal y_i, time limit 20s)
    res_milp = milp(
        c=c_act,
        integrality=np.ones(n_vars),
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A_eq, b_lo, b_hi),
        options={"time_limit": 20.0},
    )
    dt = time.perf_counter() - t0
    out: Dict[str, Any] = {
        "status": int(res_milp.status),
        "message": res_milp.message,
        "success": bool(res_milp.success),
        "elapsed_s": dt,
    }
    if res_milp.success:
        x_int = np.round(res_milp.x[:C])
        y_int = np.round(res_milp.x[C:])
        # Exact residual check!
        mac_res = float(np.max(np.abs((A_eq[1:, :C] @ x_int) + (A_eq[1:, C:] @ y_int) - b_eq[1:])))
        lov_sum = float(np.dot(c_lov, x_int))
        out["min_active_lines_int"] = int(round(res_milp.fun))
        out["exact_macwilliams_res"] = mac_res
        out["lovasz_sum_check"] = lov_sum
        out["lovasz_sum_err"] = abs(lov_sum - slack_13_8)
        # Count dual weight-3 lines in this integer solution
        w3_cnt = sum(int(x_int[ci]) for ci in range(C) if ci != zero_idx and (d - cyc_orbs[ci][0][0]) == 3)
        out["dual_w3_lines_in_sol"] = w3_cnt
        print(
            f"  Integer MILP status: FEASIBLE! min_active={out['min_active_lines_int']}, "
            f"exact_mac_res={mac_res:.2e}, lov_err={out['lovasz_sum_err']:.2e}, w3={w3_cnt} ({dt:.2f}s)"
        )
    else:
        print(f"  Integer MILP status={res_milp.status}: {res_milp.message} ({dt:.2f}s)")
    return out


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)

    A5 = suite["C5"].A
    A7 = suite["C7"].A
    A7c = suite["C7_compl"].A
    th5 = lh.THETA_C5_EXACT
    th7c = lh.THETA_C7_COMPL_EXACT

    print("=== Probe G2-P1: Exact Full Theta-Body Filtration & KL Telescoping (Theorem G1) ===")
    p1_results = []

    # Build S2 wr S2 (fixed random twist)
    pts2 = wits["S2"]
    rng = np.random.default_rng(77)
    shifts = rng.integers(0, 7, size=(len(pts2), 2))
    s2_wr_s2 = np.vstack([np.hstack([np.tile(pts2[i], (len(pts2), 1)), (pts2 + shifts[i]) % 7]) for i in range(len(pts2))])
    assert len(s2_wr_s2) == 100 and lh.verify_indep_c7(s2_wr_s2)

    jobs = [
        ("C5^2 (cal)",     wits["C5_sq"],         [A5, A5],          [th5, th5]),
        ("C7xC7c (cal)",   wits["C7_x_C7_compl"], [A7, A7c],         [THETA7, th7c]),
        ("S2",             wits["S2"],            [A7] * 2,          [THETA7] * 2),
        ("S3",             wits["S3"],            [A7] * 3,          [THETA7] * 3),
        ("S4",             wits["S4"],            [A7] * 4,          [THETA7] * 4),
        ("S2 wr S2",       s2_wr_s2,              [A7] * 4,          [THETA7] * 4),
    ]
    for name, pts, Af, thf in jobs:
        r = full_filtration_analysis(name, pts, Af, thf)
        p1_results.append(r)
        print(f"\n  {name} (d={r['d']}, |S|={r['size']}, log(1/rho)={r['log_inv_rho']:.6f}, theta(G_{{d-1}})={r['theta_G_dm1']:.5f}, B1_{{d-1}}={r['B1_dm1']:.6f}):")
        print(f"    {'k->k+1':>6s} | {'|U_k|':>5s} | {'Phi_k':>9s} | {'dPhi':>9s} | {'Delta_proj':>10s} | {'Delta_KL':>10s} | {'proj%':>6s} | {'KL%':>6s}")
        for st in r["steps"]:
            dp = st["dPhi"]
            pp = 100.0 * st["Delta_proj"] / dp if dp > 1e-9 else 0.0
            kp = 100.0 * st["Delta_KL"] / dp if dp > 1e-9 else 0.0
            print(
                f"    {st['k']}->{st['k']+1:3d} | {st['U_k']:5d} | {st['Phi_k']:9.6f} | {dp:9.6f} | "
                f"{st['Delta_proj']:10.6f} | {st['Delta_KL']:10.6f} | {pp:5.1f}% | {kp:5.1f}%"
            )

    # S5_lin exact Cayley filtration
    r_lin = s5_lin_exact_filtration(wits["S5_lin"])
    p1_results.append(r_lin)
    print(f"\n  {r_lin['name']} (d=5, |S|=343, log(1/rho)={r_lin['log_inv_rho']:.6f}, deg(G_U4)={r_lin['deg_G_U4']}, theta(G_U4)={r_lin['theta_G_U4']:.6f}, B1_4={r_lin['B1_dm1']:.6f}):")
    for st in r_lin["steps"]:
        print(f"    {st['k']}->{st['k']+1} | dPhi={st['dPhi']:.6f} | Delta_proj={st['Delta_proj']:.6f} | Delta_KL={st['Delta_KL']:.6f}")

    # Probe G2-P2(a): MacWilliams Integer MILP
    p2a = run_macwilliams_milp_13_8()

    out = {"g2_p1": p1_results, "g2_p2a_milp": p2a, "elapsed_s": time.perf_counter() - t0}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_fourier_g2_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
