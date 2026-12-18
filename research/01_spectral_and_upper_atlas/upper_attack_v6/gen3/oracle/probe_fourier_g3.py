#!/usr/bin/env python3
"""
Gen 3 Phase B — Probe G3-P1:
1. Theorem G6: Exact 2-slice Lovasz-weighted theta_{2c_1}(H_t^{(k)}), 7-slice preservation
   sigma_bar_k, and joint minimax bound across ALL steps k = 0..d-1 on:
   C5^2, C5^4 (product & fiber-twisted), C7 x C7_compl, S3, S4, S5, S5_lin, S2 wr S2.
2. Theorem G7: Coset spectral aliasing margin Lambda_min(H), pure-kernel cosets,
   epsilon*(H, A_U), and exact optimal dual Delta Y* on S5_lin (k=4, all 5 drops).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh


THETA7 = lh.THETA_C7_EXACT
THETA5 = lh.THETA_C5_EXACT
TWO_C1_7 = 1.0 / math.cos(math.pi / 7.0)  # sec(pi/7) = 1.1099162642...
TWO_C1_5 = 1.0 / math.cos(math.pi / 5.0)  # sec(pi/5) = sqrt(5) - 1 = 1.2360679775...


def induced_adj_strong_product(pts: np.ndarray, A_factors: List[np.ndarray]) -> np.ndarray:
    """Induced adjacency of G_0 x ... x G_{k-1} on rows of pts (m x k)."""
    m, k = pts.shape
    if m <= 1:
        return np.zeros((m, m), dtype=np.int64)
    adj = np.ones((m, m), dtype=bool)
    for j in range(k):
        A_cl = (A_factors[j] > 0) | np.eye(A_factors[j].shape[0], dtype=bool)
        c_j = pts[:, j]
        adj &= A_cl[np.ix_(c_j, c_j)]
    np.fill_diagonal(adj, False)
    return adj.astype(np.int64)


def solve_theta_sdp(A: np.ndarray) -> float:
    """Exact Lovasz theta(G) via Clarabel (m<=65) or SCS (m>65)."""
    m = A.shape[0]
    if m == 0:
        return 0.0
    if m == 1:
        return 1.0
    if not np.any(A):
        return float(m)
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) == m * (m - 1) // 2:
        return 1.0

    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    if m <= 60:
        prob.solve(solver=cp.CLARABEL, **lh.CLARABEL_OPTS)
    elif m <= 120:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=5000, verbose=False)
    else:
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=2500, verbose=False)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"theta SDP failed (m={m}): {prob.status}"
    return float(prob.value)


def solve_theta_kappa(A: np.ndarray, nA: int, nB: int, kappa: float) -> float:
    """
    Exact kappa-weighted 2-slice Lovasz number:
      max < [[J_A, kappa J_AB], [kappa J_BA, J_B]], X >  s.t. X >> 0, Tr(X)=1, X|_{E(H)}=0.
    """
    m = nA + nB
    assert A.shape == (m, m)
    if m == 0:
        return 0.0
    if nA == 0:
        return solve_theta_sdp(A)
    if nB == 0:
        return solve_theta_sdp(A)
    if not np.any(A):
        # Closed-form max eigenvalue of [[nA, kappa*sqrt(nA*nB)], [kappa*sqrt(nA*nB), nB]]
        return 0.5 * (nA + nB + math.sqrt((nA - nB) ** 2 + 4.0 * (kappa ** 2) * nA * nB))

    W = np.ones((m, m), dtype=np.float64)
    W[:nA, nA:] = kappa
    W[nA:, :nA] = kappa

    edges = np.argwhere(np.triu(A, 1) == 1)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    if m <= 60:
        prob.solve(solver=cp.CLARABEL, **lh.CLARABEL_OPTS)
    elif m <= 120:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=5000, verbose=False)
    else:
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=2500, verbose=False)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"theta_kappa SDP failed (m={m}): {prob.status}"
    return float(prob.value)


def solve_g6_minimax(sigmas: List[float], taus: List[float], theta_next: float) -> float:
    """
    Exact Theorem G6(3) joint minimax bound over m in Delta_q:
      max_{m in Delta_q} min( 0.5*sum_t (m_t + m_{t+1})*tau_t,
                              (1/theta_next) * (sum_t sqrt(m_t * sigma_t))^2,
                              1 ).
    Note (sum_t sqrt(m_t * sigma_t))^2 = sum_t sigma_t m_t + 2 sum_{t<s} sqrt(sigma_t sigma_s) geo_mean(m_t, m_s),
    which is CONCAVE in m! Solved to 1e-11 via tiny Clarabel SOCP.
    """
    q = len(sigmas)
    m_var = cp.Variable(q, nonneg=True)
    z = cp.Variable()
    lin_2slice = 0.5 * sum((m_var[t] + m_var[(t + 1) % q]) * taus[t] for t in range(q))
    terms_cs = [sigmas[t] * m_var[t] for t in range(q)]
    for t in range(q):
        for s in range(t + 1, q):
            c_ts = 2.0 * math.sqrt(max(0.0, sigmas[t] * sigmas[s]))
            if c_ts > 0:
                terms_cs.append(c_ts * cp.geo_mean(cp.hstack([m_var[t], m_var[s]])))
    cs_bound = sum(terms_cs) / theta_next
    prob = cp.Problem(
        cp.Maximize(z),
        [cp.sum(m_var) == 1.0, z <= lin_2slice, z <= cs_bound, z <= 1.0],
    )
    prob.solve(solver=cp.CLARABEL, **lh.CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(z.value)


def analyze_code_g6(
    name: str,
    S: np.ndarray,
    A_factors: List[np.ndarray],
    theta_factors: List[float],
    two_c1_factors: List[Optional[float]],
    theta_overrides: Optional[Dict[int, float]] = None,
    sym_slice_k: Optional[Dict[int, bool]] = None,
) -> Dict[str, Any]:
    """
    Compute full Theorem G6 profile for k = 0..d-1.
    If two_c1_factors[k] is None (e.g. C7_compl), skip 2-slice bound (only compute 7-slice preservation).
    """
    d = S.shape[1]
    theta_overrides = theta_overrides or {}
    sym_slice_k = sym_slice_k or {}

    U_list = [np.zeros((1, 0), dtype=np.int64)]
    theta_list = [1.0]
    for k in range(1, d + 1):
        Uk = np.unique(S[:, :k], axis=0)
        U_list.append(Uk)
        if k in theta_overrides:
            th_k = theta_overrides[k]
        elif k == d:
            th_k = float(len(Uk))
        else:
            Ak = induced_adj_strong_product(Uk, A_factors[:k])
            th_k = solve_theta_sdp(Ak)
        theta_list.append(th_k)

    steps = []
    for k in range(d):
        q = A_factors[k].shape[0]
        th_k = theta_list[k]
        th_k1 = theta_list[k + 1]
        th_next = theta_factors[k]
        two_c1 = two_c1_factors[k]
        Uk1 = U_list[k + 1]

        # Partition U_{k+1} by coordinate k into V_t^{(k)} (as arrays of shape (n_t, k))
        slices = []
        for t in range(q):
            mask = Uk1[:, k] == t
            slices.append(Uk1[mask, :k])

        # Compute sigma_t = theta(G_{U_k}[V_t]) / theta(G_{U_k})
        sigmas: List[float] = []
        taus: List[float] = []
        is_sym = sym_slice_k.get(k, False)

        for t in range(q):
            if is_sym and t > 0:
                sigmas.append(sigmas[0])
                continue
            Vt = slices[t]
            if len(Vt) == 0:
                th_vt = 0.0
            elif k == 0:
                th_vt = 1.0
            elif k == d - 1:
                # Independent set in G_{U_d} -> every slice V_t is independent in G_{U_{d-1}}!
                th_vt = float(len(Vt))
            elif len(Vt) == len(U_list[k]):
                th_vt = th_k
            else:
                A_vt = induced_adj_strong_product(Vt, A_factors[:k])
                th_vt = solve_theta_sdp(A_vt)
            sigmas.append(th_vt / th_k)

        if two_c1 is not None:
            for t in range(q):
                if is_sym and t > 0:
                    taus.append(taus[0])
                    continue
                Vt = slices[t]
                Vt1 = slices[(t + 1) % q]
                nA, nB = len(Vt), len(Vt1)
                if nA + nB == 0:
                    th_ht = 0.0
                elif k == 0:
                    # H_t has at most 2 vertices (0, t) and (0, t+1), adjacent iff t ~ t+1 in factor 0
                    if nA == 1 and nB == 1:
                        # Adjacent in C_q -> theta_kappa(K_2) = 1.0!
                        th_ht = 1.0
                    else:
                        th_ht = 1.0
                elif k == d - 1:
                    # S is an independent set -> H_t has NO edges!
                    th_ht = 0.5 * (nA + nB + math.sqrt((nA - nB) ** 2 + 4.0 * (two_c1 ** 2) * nA * nB))
                elif nA == len(U_list[k]) and nB == len(U_list[k]):
                    # H_t = G_{U_k} x K_2! For K_2 with kappa, since A and B are adjacent in factor k
                    # and G_{U_k} has closed neighborhood on diagonal, check: if (x,t) ~ (x',t+1) iff x ~_cl x',
                    # then H_t = G_{U_k} \boxtimes K_2! For any G, theta_kappa(G \boxtimes K_2; G, G):
                    # Wait: compute explicitly for small m or verify product identity theta_kappa(G x K2) = theta(G)
                    # whenever kappa <= ... wait: let's check! If x != x' are non-adjacent in G, then (x,t) and (x',t+1)
                    # are ALSO non-adjacent in G \boxtimes K_2! So X can have nonzero entries on (x,t)-(x',t+1) for non-edges!
                    # Let's NOT guess the product formula — compute directly (only happens for k=1,2 where nA<=49)!
                    pts_H = np.vstack([
                        np.hstack([Vt, np.full((nA, 1), t, dtype=np.int64)]),
                        np.hstack([Vt1, np.full((nB, 1), (t + 1) % q, dtype=np.int64)]),
                    ])
                    A_H = induced_adj_strong_product(pts_H, A_factors[: k + 1])
                    th_ht = solve_theta_kappa(A_H, nA, nB, two_c1)
                else:
                    pts_H = np.vstack([
                        np.hstack([Vt, np.full((nA, 1), t, dtype=np.int64)]),
                        np.hstack([Vt1, np.full((nB, 1), (t + 1) % q, dtype=np.int64)]),
                    ])
                    A_H = induced_adj_strong_product(pts_H, A_factors[: k + 1])
                    th_ht = solve_theta_kappa(A_H, nA, nB, two_c1)
                taus.append(th_ht / th_k)

        sigma_bar = float(np.mean(sigmas))
        max_sigma = float(np.max(sigmas))
        exact_ratio = th_k1 / (th_next * th_k)
        th_compl = float(q) / th_next
        b2_bound = th_compl * sigma_bar
        if two_c1 is not None:
            max_tau = float(np.max(taus))
            minimax_val = solve_g6_minimax(sigmas, taus, th_next)
            # Sanity check: exact_ratio <= minimax_val + 1e-4
            if exact_ratio > minimax_val + 1e-3:
                print(f"  [WARN] {name} k={k}: exact_ratio={exact_ratio:.6f} > minimax={minimax_val:.6f}!")
        else:
            max_tau = None
            minimax_val = None

        steps.append({
            "k": k,
            "U_k": len(U_list[k]),
            "U_k1": len(Uk1),
            "theta_k": th_k,
            "theta_k1": th_k1,
            "exact_ratio": exact_ratio,
            "sigma_bar": sigma_bar,
            "max_sigma": max_sigma,
            "b2_7slice_bound": b2_bound,
            "max_tau_2slice": max_tau,
            "g6_minimax": minimax_val,
            "sigmas": [round(x, 6) for x in sigmas],
            "taus": [round(x, 6) for x in taus] if taus else None,
        })

    # Verify telescoping product
    prod_exact = 1.0
    prod_minimax = 1.0
    for st in steps:
        prod_exact *= st["exact_ratio"]
        if st["g6_minimax"] is not None:
            prod_minimax *= st["g6_minimax"]
    rho_true = len(S) / float(np.prod(theta_factors))
    assert abs(prod_exact - rho_true) < 1e-4, f"{name}: prod={prod_exact} vs rho={rho_true}"

    return {
        "name": name,
        "d": d,
        "size": len(S),
        "rho_true": rho_true,
        "prod_g6_minimax": prod_minimax if all(st["g6_minimax"] is not None for st in steps) else None,
        "steps": steps,
    }


def solve_s5_lin_cayley_bochner(S5_lin: np.ndarray, drop_coord: int = 4) -> Dict[str, Any]:
    """
    Theorem G7 exact analysis on S5_lin projected to 4 coords (dropping `drop_coord`).
    Finds exact parity-check generator omega_0 of H = U_4^perp <= F_7^4,
    computes aliased Lovasz eigenvalues Lambda_H(xi) on F_7^4 / H,
    pure-kernel cosets, c(H), epsilon*(H, A_U), and optimal dual Delta Y* from Bochner LP.
    """
    keep = [i for i in range(5) if i != drop_coord]
    U = np.unique(S5_lin[:, keep], axis=0)
    assert len(U) == 343

    # Find nonzero omega_0 in F_7^4 orthogonal to all rows of U
    omega0 = None
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for e in range(7):
                    if (a, b, c, e) == (0, 0, 0, 0):
                        continue
                    v = np.array([a, b, c, e], dtype=np.int64)
                    if np.all((U @ v) % 7 == 0):
                        omega0 = v
                        break
                if omega0 is not None:
                    break
            if omega0 is not None:
                break
        if omega0 is not None:
            break
    assert omega0 is not None
    # Normalize first nonzero coord to 1
    for val in omega0:
        if val != 0:
            inv = pow(int(val), -1, 7)
            omega0 = (omega0 * inv) % 7
            break

    # Lovasz 1D Fourier weights of Phi_1 on Z_7 (sum to 1, Phi_1(0)=1)
    # Phi_1(x) = sum_w w_hat(w) e^{2pi i w x / 7}
    w0 = 1.0 / THETA7
    w1 = lh.C7_W1 / THETA7
    w2 = lh.C7_W2 / THETA7
    w_hat_1d = np.array([w0, w1, w2, 0.0, 0.0, w2, w1], dtype=np.float64)
    assert abs(np.sum(w_hat_1d) - 1.0) < 1e-12

    # Enumerate F_7^4 (2401 vectors) and partition into 343 cosets of H = <omega0>
    grid4 = np.indices((7, 7, 7, 7)).reshape(4, -1).T  # (2401, 4)
    phi4_hat = (
        w_hat_1d[grid4[:, 0]]
        * w_hat_1d[grid4[:, 1]]
        * w_hat_1d[grid4[:, 2]]
        * w_hat_1d[grid4[:, 3]]
    )

    # Canonical coset representative: pick pivot coordinate where omega0[piv] == 1;
    # shift xi -> xi - xi[piv] * omega0 so rep[piv] == 0!
    piv = int(np.where(omega0 == 1)[0][0])
    other = [i for i in range(4) if i != piv]

    # Map each coset rep (3 coords in F_7^3) to index 0..342
    reps3 = np.indices((7, 7, 7)).reshape(3, -1).T  # (343, 3)
    reps4 = np.zeros((343, 4), dtype=np.int64)
    for idx_o, c_idx in enumerate(other):
        reps4[:, c_idx] = reps3[:, idx_o]

    # Compute Lambda_H(xi) = sum_{t=0..6} phi4_hat(xi + t * omega0)
    Lambda_H = np.zeros(343, dtype=np.float64)
    for t in range(7):
        shifted = (reps4 + t * omega0[None, :]) % 7
        vals = (
            w_hat_1d[shifted[:, 0]]
            * w_hat_1d[shifted[:, 1]]
            * w_hat_1d[shifted[:, 2]]
            * w_hat_1d[shifted[:, 3]]
        )
        Lambda_H += vals

    # Check c(H) = (Lambda_H(0) - phi4_hat(0)) / phi4_hat(0)
    phi4_0 = w0 ** 4
    c_H = float((Lambda_H[0] - phi4_0) / phi4_0)
    pure_kernel_mask = Lambda_H < 1e-14
    n_pure_kernel = int(np.sum(pure_kernel_mask))
    lambda_min = float(np.min(Lambda_H))

    # Build Cayley graph G_U on U (343 elements, indexed 0..342 via coordinates `other` since U is a graph over `other`!)
    # Verify projection of U onto `other` is bijective!
    U_other = U[:, other]
    assert len(np.unique(U_other, axis=0)) == 343
    # Sort U so row i corresponds to reps3[i]
    order = U_other[:, 0] * 49 + U_other[:, 1] * 7 + U_other[:, 2]
    U_sorted = np.zeros_like(U)
    U_sorted[order] = U
    # Differences from 0 are just U_sorted itself (since U is a subgroup!)
    # Check 0 in U_sorted
    assert np.all(U_sorted[0] == 0)
    # Edges of G_U: u in U_sorted \ {0} with all 4 coords in {0, 1, 6}
    is_edge = np.all((U_sorted == 0) | (U_sorted == 1) | (U_sorted == 6), axis=1)
    is_edge[0] = False
    deg_U = int(np.sum(is_edge))
    edge_idx = np.where(is_edge)[0]

    # Fourier character matrix F[xi, u] = exp(2pi i (reps4[xi] . U_sorted[u]) / 7)
    # Wait: reps4[xi] . U_sorted[u] = reps3[xi] . U_sorted[u, other] = reps3[xi] . reps3[u]!
    # That's just standard 3D DFT on Z_7^3!
    A_vec = is_edge.astype(np.float64).reshape(7, 7, 7)
    A_hat = np.fft.fftn(A_vec).real.reshape(-1)
    assert abs(A_hat[0] - deg_U) < 1e-10

    # Check A_hat on pure-kernel cosets
    if n_pure_kernel > 0:
        min_A_on_pk = float(np.min(A_hat[pure_kernel_mask]))
        max_A_on_pk = float(np.max(A_hat[pure_kernel_mask]))
    else:
        min_A_on_pk = None
        max_A_on_pk = None

    # Compute epsilon*(H, A_U) from Theorem G7
    neg_mask = A_hat < -1e-12
    if np.any(pure_kernel_mask & neg_mask):
        eps_star_AU = 0.0
        g7_AU_bound = (THETA7 ** 4) / (1.0 + c_H)
    else:
        ratios = (Lambda_H[neg_mask] / 7.0) / (-A_hat[neg_mask])
        eps_star_AU = float(np.min(ratios))
        denom = 1.0 + c_H + ((THETA7 ** 4) / 343.0) * eps_star_AU * deg_U
        g7_AU_bound = (THETA7 ** 4) / denom

    # Now solve the EXACT optimal Cayley dual LP for theta(G_U):
    # Find symmetric Y supported on {0} U E(G_U) with Y(0) = 1, Y_hat(xi) >= 0 for all xi,
    # maximizing Y_hat(0) = sum_{u} Y(u) -> theta(G_U) = 343 / max Y_hat(0)!
    # Pair edges {u, -u} mod 7
    edge_pairs = []
    seen_e = set()
    for ei in edge_idx:
        if ei in seen_e:
            continue
        r = reps3[ei]
        neg_r = (-r) % 7
        neg_ei = int(neg_r[0] * 49 + neg_r[1] * 7 + neg_r[2])
        seen_e.add(ei)
        seen_e.add(neg_ei)
        edge_pairs.append((ei, neg_ei))
    n_pairs = len(edge_pairs)  # deg_U // 2

    # Build cosine matrix C_mat[xi, p] = 2 cos(2pi (reps3[xi] . reps3[ei]) / 7)
    dots = (reps3 @ reps3[[p[0] for p in edge_pairs]].T) % 7
    C_mat = 2.0 * np.cos(2.0 * np.pi * dots / 7.0)
    # Maximize 1 + 2 * sum_p y_p  s.t. 1 + C_mat @ y >= 0  <=>  -C_mat @ y <= 1
    c_obj = -2.0 * np.ones(n_pairs)
    res_lp = linprog(c_obj, A_ub=-C_mat, b_ub=np.ones(343), bounds=(None, None), method="highs")
    assert res_lp.success
    y_opt = res_lp.x
    Y_hat_opt = 1.0 + C_mat @ y_opt
    theta_U_exact = 343.0 / float(Y_hat_opt[0])

    # Decompose Y_opt = M_U + Delta Y*, where M_U = Phi_4|_U (i.e. M_U_hat(xi) = Lambda_H(xi) / 7)
    # Verify M_U_hat(0) == Lambda_H[0] / 7 and M_U(u) == Phi_4(u) on U!
    M_U_hat = Lambda_H / 7.0
    dY_hat_opt = Y_hat_opt - M_U_hat
    # Check dY_opt on non-edges vs edges (by construction Y_opt and M_U are BOTH supported on {0} U E(G_U)!)
    # Check dY_hat_opt on pure-kernel cosets!
    if n_pure_kernel > 0:
        min_dY_on_pk = float(np.min(dY_hat_opt[pure_kernel_mask]))
        max_dY_on_pk = float(np.max(dY_hat_opt[pure_kernel_mask]))
    else:
        min_dY_on_pk = None
        max_dY_on_pk = None

    # Check optimal dual edge values y_opt vs M_U edge values
    c1_val = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    m_edge_vals = []
    for (ei, _) in edge_pairs:
        u4 = U_sorted[ei]
        nz = int(np.sum(u4 != 0))
        m_edge_vals.append(c1_val ** nz)
    m_edge_vals = np.array(m_edge_vals)
    dy_edge = y_opt - m_edge_vals

    # Summarize edge-weight classes by Hamming weight of u4 in {1,2,3,4}
    wt_summary = {}
    for w in [1, 2, 3, 4]:
        idxs = [p for p, (ei, _) in enumerate(edge_pairs) if int(np.sum(U_sorted[ei] != 0)) == w]
        if idxs:
            wt_summary[f"w{w}"] = {
                "count_pairs": len(idxs),
                "M_U_val": round(float(m_edge_vals[idxs[0]]), 6),
                "y_opt_min": round(float(np.min(y_opt[idxs])), 6),
                "y_opt_max": round(float(np.max(y_opt[idxs])), 6),
                "dY_min": round(float(np.min(dy_edge[idxs])), 6),
                "dY_max": round(float(np.max(dy_edge[idxs])), 6),
            }

    return {
        "drop_coord": drop_coord,
        "omega0": [int(v) for v in omega0],
        "deg_U": deg_U,
        "c_H": c_H,
        "Lambda_min": lambda_min,
        "n_pure_kernel_cosets": n_pure_kernel,
        "min_A_hat_on_pk": min_A_on_pk,
        "max_A_hat_on_pk": max_A_on_pk,
        "eps_star_AU": eps_star_AU,
        "g7_AU_bound": g7_AU_bound,
        "theta7_pow4": THETA7 ** 4,
        "theta_U_exact": theta_U_exact,
        "exact_drop_ratio": theta_U_exact / (THETA7 ** 4),
        "dY_hat_0": float(dY_hat_opt[0]),
        "min_dY_hat_on_pk": min_dY_on_pk,
        "max_dY_hat_on_pk": max_dY_on_pk,
        "n_binding_cosets_opt": int(np.sum(Y_hat_opt < 1e-7)),
        "edge_weight_summary": wt_summary,
    }


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)

    A5 = suite["C5"].A
    A7 = suite["C7"].A
    A7c = suite["C7_compl"].A
    th7c = 7.0 / THETA7

    # Construct witnesses
    C5_2 = wits["C5_sq"]
    # Product C5^4
    C5_4_prod = np.array([np.concatenate([u, v]) for u in C5_2 for v in C5_2], dtype=np.int64)
    # Fiber-twisted C5^4: shift inner C5^2 by nonlinear shift t(u) = (u0^2 mod 5, (2*u0 + u1^2) mod 5)
    C5_4_twist = np.array(
        [
            np.concatenate([u, (v + np.array([(u[0] * u[0]) % 5, (2 * u[0] + u[1] * u[1]) % 5])) % 5])
            for u in C5_2
            for v in C5_2
        ],
        dtype=np.int64,
    )
    # Verify C5_4_twist is a valid independent set in C5^4
    assert not np.any(induced_adj_strong_product(C5_4_twist, [A5] * 4)), "C5_4_twist not independent!"

    # S2 wr S2 (twisted!)
    S2 = wits["S2"]
    # Nonlinear twist on inner S2: shift (u0, u1) -> ((u0^2 + 3*u1) % 7, (2*u0 + u1^2) % 7)
    S2_wr_S2 = np.array(
        [
            np.concatenate([u, (v + np.array([(u[0] * u[0] + 3 * u[1]) % 7, (2 * u[0] + u[1] * u[1]) % 7])) % 7])
            for u in S2
            for v in S2
        ],
        dtype=np.int64,
    )
    assert not np.any(induced_adj_strong_product(S2_wr_S2, [A7] * 4)), "S2_wr_S2 not independent!"

    C7xC7c = wits["C7_x_C7_compl"]
    S3 = wits["S3"]
    S4 = wits["S4"]
    S5 = wits["S5"]
    S5_lin = wits["S5_lin"]

    # First run Theorem G7 on S5_lin (all 5 coordinate drops!) — super fast (<0.5s)
    print("=== Probe G3-P1(2): Theorem G7 Coset Spectral Aliasing on S5_lin (k=4, all 5 drops) ===")
    g7_results = []
    for drop_c in range(5):
        r7 = solve_s5_lin_cayley_bochner(S5_lin, drop_coord=drop_c)
        g7_results.append(r7)
        print(
            f"  drop={drop_c} omega0={r7['omega0']}: deg={r7['deg_U']}, c(H)={r7['c_H']:.6f}, "
            f"Lambda_min={r7['Lambda_min']:.3e}, pk_cosets={r7['n_pure_kernel_cosets']}, "
            f"min_A_pk={r7['min_A_hat_on_pk']}, eps*(A_U)={r7['eps_star_AU']:.5f}, "
            f"G7(A_U)={r7['g7_AU_bound']:.4f}, theta_exact={r7['theta_U_exact']:.4f} "
            f"(dY_pk_min={r7['min_dY_hat_on_pk']})"
        )

    th_s5lin_u4 = g7_results[4]["theta_U_exact"]

    # Now run Theorem G6 across all benchmarks!
    print("\n=== Probe G3-P1(1): Theorem G6 2-Slice & 7-Slice Thinning Across All Steps ===")
    g6_all = []

    cases = [
        ("C5^2", C5_2, [A5, A5], [THETA5, THETA5], [TWO_C1_5, TWO_C1_5], None, None),
        ("C5^4_prod", C5_4_prod, [A5] * 4, [THETA5] * 4, [TWO_C1_5] * 4, None, None),
        ("C5^4_twist", C5_4_twist, [A5] * 4, [THETA5] * 4, [TWO_C1_5] * 4, None, None),
        ("C7xC7_compl", C7xC7c, [A7, A7c], [THETA7, th7c], [TWO_C1_7, None], None, None),
        ("S3", S3, [A7] * 3, [THETA7] * 3, [TWO_C1_7] * 3, None, None),
        ("S4", S4, [A7] * 4, [THETA7] * 4, [TWO_C1_7] * 4, None, None),
        (
            "S2_wr_S2_twist",
            S2_wr_S2,
            [A7] * 4,
            [THETA7] * 4,
            [TWO_C1_7] * 4,
            {1: THETA7, 2: 10.0, 3: 10.0 * THETA7, 4: 100.0},
            None,
        ),
        (
            "S5_lin",
            S5_lin,
            [A7] * 5,
            [THETA7] * 5,
            [TWO_C1_7] * 5,
            {1: THETA7, 2: THETA7 ** 2, 3: THETA7 ** 3, 4: th_s5lin_u4, 5: 343.0},
            {0: True, 1: True, 2: True, 3: True, 4: True},
        ),
        (
            "S5",
            S5,
            [A7] * 5,
            [THETA7] * 5,
            [TWO_C1_7] * 5,
            {1: THETA7, 2: THETA7 ** 2, 5: 367.0},
            None,
        ),
    ]

    for (cname, S_pts, Af, thf, c1f, ovr, symk) in cases:
        tc = time.perf_counter()
        res = analyze_code_g6(cname, S_pts, Af, thf, c1f, ovr, symk)
        g6_all.append(res)
        dt = time.perf_counter() - tc
        print(f"\n[{cname}] d={res['d']}, |S|={res['size']}, rho={res['rho_true']:.6f}, prod_G6={res['prod_g6_minimax']} ({dt:.2f}s)")
        for st in res["steps"]:
            t2 = f"{st['max_tau_2slice']:.6f}" if st["max_tau_2slice"] is not None else "   N/A  "
            mm = f"{st['g6_minimax']:.6f}" if st["g6_minimax"] is not None else "   N/A  "
            print(
                f"  k={st['k']}->{st['k']+1} (|U|:{st['U_k']:3d}->{st['U_k1']:3d}): "
                f"exact={st['exact_ratio']:.6f} | sigma_bar={st['sigma_bar']:.6f} "
                f"(b2={st['b2_7slice_bound']:.6f}, max_s={st['max_sigma']:.6f}) | "
                f"max_tau={t2} | G6_minimax={mm}"
            )

    out = {
        "elapsed_s": time.perf_counter() - t0,
        "g7_s5_lin": g7_results,
        "g6_benchmarks": g6_all,
    }
    out_path = Path(__file__).with_name("probe_fourier_g3_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G3-P1 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
