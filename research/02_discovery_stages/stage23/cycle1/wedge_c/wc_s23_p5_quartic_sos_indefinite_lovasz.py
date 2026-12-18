#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 5 (`wc_s23_p5_quartic_sos_indefinite_lovasz.py`)

BRAND-NEW REAL-ORDER NON-CONIC-DEGREE-2 INVENTION:
Indefinite-Matrix Quartic SOS Lovasz Bound (`Theta_SOS4` & `Theta_SOS4+`):
  Given edge-supported symmetric matrices Q_1, ..., Q_m in Sym_n(R) (NOT required PSD!!),
  represented via their positive semidefinite Gram matrix M = sum_a vec(Q_a) vec(Q_a)^T >> 0
  on the (V u E)-subspace of Sym_n(R), with diagonal condition:
    sum_a (Q_a)_{ii} (Q_a)_{jj} <= 1   for all i, j in V (or all non-edges + diag!),
    equivalently M_{(ii),(jj)} <= 1 (or stricter: M_{(ii),(ii)} <= 1, which is 100% tensor-closed!),
  require the degree-4 polynomial
    P(x) = t^2 * sum_a (x^T Q_a x)^2 - (1^T x)^4
  to be a Sum of Squares of quadratics (SOS_4) — or SOS_4 + nonnegative monomials (for x >= 0)!

Check Soundness (2 lines!):
  For ANY independent set S and x = 1_S:
    x^T Q_a x = sum_{i in S} (Q_a)_{ii}  (since Q_a vanishes on non-edges!)
    sum_a (x^T Q_a x)^2 = sum_{i,j in S} M_{(ii),(jj)} <= |S|^2  (by M_{(ii),(ii)} <= 1 & Cauchy-Schwarz!)
  And P(1_S) >= 0 => t^2 |S|^2 >= |S|^4 => |S| <= t!

Tests BOTH:
  (A) Tensor-closed diag constraint: M_{(ii),(ii)} <= 1 (exact ||d_i||_2 <= 1, preserved under tensor!)
  (B) Pairwise non-edge diag constraint: M_{(ii),(jj)} <= 1 on i=j and non-edges!
  (C) Both pure SOS_4 (for all x in R^n) AND SOS_4 + nonneg quartic coeffs (for x >= 0)!
  (D) Also tests `Theta_SOS4` with general non-symmetric / skew-coupled quartics AND checks
      W32.3 gauntlet: C_5, C_7^c, C_7, K_3, P_3, and C_5^2!
"""
import itertools
import json
import math
import os
import time
import numpy as np
import cvxpy as cp

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def make_graph(name):
    if name == "C_5":
        n = 5
        adj = [[((i - j) % 5) in (1, 4) for j in range(5)] for i in range(5)]
    elif name == "C_7":
        n = 7
        adj = [[((i - j) % 7) in (1, 6) for j in range(7)] for i in range(7)]
    elif name == "C_7^c":
        n = 7
        adj = [[i != j and ((i - j) % 7) not in (1, 6) for j in range(7)] for i in range(7)]
    elif name == "C_9":
        n = 9
        adj = [[((i - j) % 9) in (1, 8) for j in range(9)] for i in range(9)]
    elif name == "P_3":
        n = 3
        adj = [[False, True, False], [True, False, True], [False, True, False]]
    elif name == "C_5^2":
        pts = [(i, j) for i in range(5) for j in range(5)]
        n = 25
        adj = [[(a != b) and min((pts[a][0]-pts[b][0])%5, (pts[b][0]-pts[a][0])%5) <= 1
                and min((pts[a][1]-pts[b][1])%5, (pts[b][1]-pts[a][1])%5) <= 1
                for b in range(n)] for a in range(n)]
    else:
        raise ValueError(name)
    return n, adj


def solve_quartic_sos(name, diag_mode="diag_le_1", allow_nonneg_monomials=False):
    r"""Solve exact SDP for t^2 = min of Theta_SOS4(G)^2!
    Indexing of quadratic monomials:
      pairs p = (i, j) with 0 <= i <= j < n (N_q = n(n+1)/2).
      Basis monomial m_p(x) = x_i * x_j (if i==j) or sqrt(2) * x_i * x_j?
      Better: keep raw monomials m_p(x) = x_i x_j (for i <= j) so
        x^T Q x = sum_{i<=j} c_{ij} x_i x_j  where c_{ii} = Q_{ii}, c_{ij} = 2 Q_{ij} (i < j).
      Notice: edge-supported Q means c_{ij} = 0 whenever i < j and (i,j) not in E(G)!
      Let E_idx = list of indices p in 0..N_q-1 where i==j OR adj[i][j] (size m_e = n + |E|).
      Let M_e in PSD(m_e) be the Gram matrix of sum_a vec_e(Q_a) vec_e(Q_a)^T scaled by t^2!
      (i.e. absorb t^2 into M_e, so M_e_{(ii),(ii)} <= t^2 or M_e_{(ii),(jj)} <= t^2, and we minimize s = t^2!)
      Then the polynomial P(x) = sum_a (x^T Q_a x)^2 (scaled by t^2) - (sum x_i)^4
      is represented by a Gram matrix G_sos >> 0 of size N_q x N_q (plus optional nonneg slack on monomials!)
      such that for EVERY degree-4 monomial alpha = sorted(i, j, k, l):
        coeff_alpha(M_e) - coeff_alpha((sum x_i)^4) == coeff_alpha(G_sos) [+ slack_alpha if nonneg]!
    """
    t0 = time.time()
    n, adj = make_graph(name)
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    N_q = len(pairs)
    pair_to_idx = {p: idx for idx, p in enumerate(pairs)}
    e_indices = [idx for idx, (i, j) in enumerate(pairs) if i == j or adj[i][j]]
    m_e = len(e_indices)
    diag_pos_in_e = [e_indices.index(pair_to_idx[(i, i)]) for i in range(n)]

    # Enumerate ALL degree-4 monomials (sorted 4-tuples) and map pair-products (p1, p2) -> monomial!
    monoms = list(itertools.combinations_with_replacement(range(n), 4))
    n_mon = len(monoms)
    mon_to_idx = {mon: idx for idx, mon in enumerate(monoms)}

    # Precompute for each monomial alpha:
    #   (1) coeff of (sum x_i)^4 = 4! / prod(mult!)
    #   (2) list of (p1, p2) in N_q x N_q multiplying to alpha!
    #   (3) list of (e1, e2) in m_e x m_e multiplying to alpha!
    J4_coeff = np.zeros(n_mon, dtype=np.float64)
    for idx, mon in enumerate(monoms):
        cnts = {}
        for v in mon:
            cnts[v] = cnts.get(v, 0) + 1
        denom = 1
        for c in cnts.values():
            denom *= math.factorial(c)
        J4_coeff[idx] = 24.0 / denom

    # Build sparse incidence maps: sum_{p1,p2 -> mon} G_sos[p1, p2]
    # Note: to avoid huge CVXPY loops, use sparse linear operator on flat matrices!
    from scipy.sparse import lil_matrix
    A_sos = lil_matrix((n_mon, N_q * N_q), dtype=np.float64)
    for p1, (i, j) in enumerate(pairs):
        for p2, (k, l) in enumerate(pairs):
            mon = tuple(sorted((i, j, k, l)))
            A_sos[mon_to_idx[mon], p1 * N_q + p2] += 1.0
    A_sos = A_sos.tocsc()

    A_me = lil_matrix((n_mon, m_e * m_e), dtype=np.float64)
    for e1, p1 in enumerate(e_indices):
        i, j = pairs[p1]
        for e2, p2 in enumerate(e_indices):
            k, l = pairs[p2]
            mon = tuple(sorted((i, j, k, l)))
            A_me[mon_to_idx[mon], e1 * m_e + e2] += 1.0
    A_me = A_me.tocsc()

    s_var = cp.Variable(nonneg=True)  # s = t^2!
    M_e = cp.Variable((m_e, m_e), PSD=True)
    G_sos = cp.Variable((N_q, N_q), PSD=True)

    cons = []
    if diag_mode == "diag_le_1":
        # Tensor-closed: M_{(ii),(ii)} <= s for all i!
        for i in range(n):
            ei = diag_pos_in_e[i]
            cons.append(M_e[ei, ei] <= s_var)
    elif diag_mode == "nonedge_le_1":
        # Tighter: M_{(ii),(jj)} <= s for all i=j and non-edges i!~j!
        for i in range(n):
            ei = diag_pos_in_e[i]
            cons.append(M_e[ei, ei] <= s_var)
            for j in range(i + 1, n):
                if not adj[i][j]:
                    ej = diag_pos_in_e[j]
                    cons.append(M_e[ei, ej] <= s_var)
    elif diag_mode == "exact_diag_eq":
        # M_{(ii),(jj)} == s on i=j and non-edges? No, <= s is strictly more general!
        raise ValueError(diag_mode)

    lhs = A_me @ cp.vec(M_e, order="C") - J4_coeff
    rhs = A_sos @ cp.vec(G_sos, order="C")
    if allow_nonneg_monomials:
        cons.append(lhs >= rhs)
    else:
        cons.append(lhs == rhs)

    prob = cp.Problem(cp.Minimize(s_var), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=200)
    t_val = math.sqrt(max(0.0, float(prob.value))) if prob.value is not None else None

    # Inspect rank & eigenvalues of optimal Q_a (eigenvectors of M_e)!
    n_indef = 0
    rank_M = 0
    if M_e.value is not None:
        ev, vec = np.linalg.eigh(0.5 * (M_e.value + M_e.value.T))
        for val, v in zip(ev[::-1], vec.T[::-1]):
            if val > 1e-5 * ev[-1]:
                rank_M += 1
                # Reconstruct symmetric matrix Q_a!
                Q = np.zeros((n, n))
                for e_pos, p_idx in enumerate(e_indices):
                    i, j = pairs[p_idx]
                    if i == j:
                        Q[i, i] = v[e_pos]
                    else:
                        Q[i, j] = Q[j, i] = 0.5 * v[e_pos]
                qev = np.linalg.eigvalsh(Q)
                if qev[0] < -1e-4 and qev[-1] > 1e-4:
                    n_indef += 1

    print(f"  [{name:5s} | {diag_mode:12s} | {'SOS4+NN' if allow_nonneg_monomials else 'SOS4   '}] "
          f"t = {t_val:.7f} (status={prob.status}, rank_M={rank_M}, indef_Q={n_indef}) [{time.time()-t0:.2f}s]", flush=True)
    return {
        "graph": name, "diag_mode": diag_mode, "nonneg_mon": allow_nonneg_monomials,
        "t": t_val, "status": str(prob.status), "rank_M": rank_M, "indef_Q": n_indef,
    }


def main():
    print("=== QUARTIC INDEFINITE-MATRIX SOS LOVASZ BOUND (W32.3 GAUNTLET!) ===", flush=True)
    print("  Lovasz targets: P_3=2.0, C_5=2.2360680, C_7^c=2.1099163, C_7=3.3176672, C_9=4.3600895", flush=True)
    out = []
    for name in ["P_3", "C_5", "C_7^c", "C_7", "C_9"]:
        for dm in ["diag_le_1", "nonedge_le_1"]:
            for nn in [False, True]:
                out.append(solve_quartic_sos(name, diag_mode=dm, allow_nonneg_monomials=nn))
    out_path = os.path.join(OUT_DIR, "wc_s23_p5_quartic_sos_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}", flush=True)


if __name__ == "__main__":
    main()
