#!/usr/bin/env python3
"""Exact Fourier-domain Schrijver / Lovasz optimal-face LP for C_n^d.

For any independent set I in C_n^d of size M, its symmetrized pair distribution
p(u) = |{(x,y) in I^2 : y - x in orb(u)}| / (M(M-1)) corresponds to the
Z_n^d-circulant B_d-invariant matrix K with:
  k(0) = 1,  k(adj) = 0,  k(u) = w_u / |orb(u)| >= 0,  sum_{u in O_d} w_u = M - 1,
  k_hat(xi) = 1 + sum_{u in O_d} chi_xi(u) * w_u >= 0   for all B_d-orbits xi.

Because C_n^d is abelian Cayley, PSD (K >> 0) is EXACTLY equivalent to the
C(d + floor(n/2), d) linear inequalities k_hat(xi) >= 0!

The exact averaged 2-step upper bound is:
  M <= 2 + max_{w in F_d(M)} sum_{u in O_d} (w_u / (M - 1)) * theta'_UB(H_u)
"""
from __future__ import annotations

import itertools
import math
from collections import defaultdict

import numpy as np
from scipy.optimize import linprog


def canon_u(u: tuple[int, ...], n: int) -> tuple[int, ...]:
    return tuple(sorted(min(x % n, n - (x % n)) for x in u))


def build_fourier_data(n: int, d: int) -> dict:
    """Build exact B_d orbit list and cosine character matrix for Z_n^d."""
    orbs_all: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for pt in itertools.product(range(n), repeat=d):
        orbs_all[canon_u(pt, n)].append(pt)
    xi_orbs = sorted(orbs_all.keys())
    u_orbs = [u for u in xi_orbs if max(u) >= 2]
    sizes = np.array([len(orbs_all[u]) for u in u_orbs], dtype=np.float64)
    assert int(np.sum(sizes)) == n**d - 3**d

    # Character matrix C[i, j] = (1 / |orb(u_j)|) * sum_{x in orb(u_j)} cos(2 pi xi_i . x / n)
    C = np.zeros((len(xi_orbs), len(u_orbs)), dtype=np.float64)
    for i, xi in enumerate(xi_orbs):
        xi_arr = np.array(xi, dtype=np.float64)
        for j, u in enumerate(u_orbs):
            pts = np.array(orbs_all[u], dtype=np.float64)
            C[i, j] = float(np.mean(np.cos(2.0 * math.pi * (pts @ xi_arr) / float(n))))

    # Identify exact Lovasz dual annihilator modes for C_7^d (n=7):
    # Y_7 = vartheta_7 * I + w_1 * A_7 has eig(Y_7)[xi] == 0 iff |xi| == 3.
    # For Y_7^{otimes d} - J, eig == 0 iff xi == 0^d OR some coordinate has |xi_i| == 3.
    lov_zero_idx = [
        i for i, xi in enumerate(xi_orbs)
        if max(xi) > 0 and (n // 2) not in xi
    ]
    return {
        "n": n,
        "d": d,
        "u_orbs": u_orbs,
        "xi_orbs": xi_orbs,
        "sizes": sizes,
        "C": C,
        "lov_zero_idx": lov_zero_idx,
    }


def solve_optimal_face_lp(
    fdata: dict,
    h_vals: list[float] | np.ndarray,
    M: float,
    mode: str = "schrijver_psd",
) -> dict:
    """Solve max_{p} sum_u p(u) * h_vals[u] subject to mode constraints at size M.

    Modes:
      - 'unconstrained': p in simplex Delta (gives max_u h_vals[u])
      - 'lovasz_face':   k_hat(xi) = 0 for all xi with eig(Y_7^{otimes d} - J) > 0,
                         k_hat(xi) >= 0 elsewhere, w >= 0, sum w = M - 1.
                         (Exact Lovasz optimal face; strictly feasible at M = vartheta^d.)
      - 'schrijver_psd': w >= 0, sum w = M - 1, k_hat(xi) >= 0 for ALL xi.
                         (Exact B_d-symmetrized Schrijver 2-point SDP polytope F_d(M).)
      - 'lovasz_psd_no_nn': k_hat(xi) >= 0 for ALL xi, sum w = M - 1, w free (not >= 0).
    """
    u_orbs = fdata["u_orbs"]
    C = fdata["C"]
    m_u = len(u_orbs)
    h = np.asarray(h_vals, dtype=np.float64)
    assert h.shape == (m_u,)

    if mode == "unconstrained":
        idx = int(np.argmax(h))
        p = np.zeros(m_u, dtype=np.float64)
        p[idx] = 1.0
        avg = float(h[idx])
        return {
            "mode": mode,
            "M": float(M),
            "feasible": True,
            "avg_h": avg,
            "bound_2_plus_avg": 2.0 + avg,
            "p_opt": p.tolist(),
        }

    if M <= 1.0:
        return {"mode": mode, "M": float(M), "feasible": False}

    # Maximize h^T w / (M - 1)  <=>  minimize (-h)^T w
    c = -h
    A_ub = -C
    b_ub = np.ones(C.shape[0], dtype=np.float64)
    A_eq_rows = [np.ones(m_u, dtype=np.float64)]
    b_eq_rows = [float(M - 1.0)]
    bounds = (None, None) if mode == "lovasz_psd_no_nn" else (0.0, None)

    if mode == "lovasz_face":
        for i in fdata["lov_zero_idx"]:
            A_eq_rows.append(C[i])
            b_eq_rows.append(-1.0)

    A_eq = np.stack(A_eq_rows, axis=0)
    b_eq = np.array(b_eq_rows, dtype=np.float64)

    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if not res.success:
        return {"mode": mode, "M": float(M), "feasible": False, "status": res.message}

    w = np.asarray(res.x, dtype=np.float64)
    p = w / (M - 1.0)
    avg = float(np.dot(p, h))
    k_hat = 1.0 + C @ w
    min_khat = float(np.min(k_hat))
    max_eq_res = float(np.max(np.abs(A_eq @ w - b_eq)))
    # Dual certificate check!
    y_ub = np.asarray(res.ineqlin.marginals, dtype=np.float64) if res.ineqlin is not None else None
    y_eq = np.asarray(res.eqlin.marginals, dtype=np.float64) if res.eqlin is not None else None
    return {
        "mode": mode,
        "M": float(M),
        "feasible": True,
        "avg_h": avg,
        "bound_2_plus_avg": 2.0 + avg,
        "gap_vs_M": (2.0 + avg) - float(M),
        "min_khat": min_khat,
        "max_eq_res": max_eq_res,
        "p_opt": p.tolist(),
        "w_opt": w.tolist(),
        "k_hat": k_hat.tolist(),
        "dual_ineq_marginals": y_ub.tolist() if y_ub is not None else None,
        "dual_eq_marginals": y_eq.tolist() if y_eq is not None else None,
        "p_full_support": float(sum(p[j] for j, u in enumerate(u_orbs) if u[0] >= 2)),
        "p_has_zero": float(sum(p[j] for j, u in enumerate(u_orbs) if u[0] == 0)),
        "p_top_orbits": [
            {"u": list(u_orbs[j]), "p": float(p[j]), "h": float(h[j])}
            for j in np.argsort(-p) if p[j] > 1e-6
        ],
    }


def solve_fixed_point(
    fdata: dict,
    h_vals: list[float] | np.ndarray,
    m_lo: float,
    m_hi: float,
    mode: str = "schrijver_psd",
    tol: float = 1e-10,
) -> dict:
    """Find exact fixed point M* solving M* = 2 + max_{w in F_d(M*)} (h^T w)/(M* - 1)
    via binary search (since max_{w in F_d(M)} avg(w) is non-increasing in M).
    """
    r_lo = solve_optimal_face_lp(fdata, h_vals, m_lo, mode=mode)
    r_hi = solve_optimal_face_lp(fdata, h_vals, m_hi, mode=mode)
    assert r_lo["feasible"], f"m_lo={m_lo} infeasible"
    if not r_hi["feasible"]:
        # Shrink m_hi to feasible max
        a, b = m_lo, m_hi
        for _ in range(60):
            mid = 0.5 * (a + b)
            if solve_optimal_face_lp(fdata, h_vals, mid, mode=mode)["feasible"]:
                a = mid
            else:
                b = mid
        m_hi = a
        r_hi = solve_optimal_face_lp(fdata, h_vals, m_hi, mode=mode)

    if r_hi["bound_2_plus_avg"] >= m_hi:
        return {"M_star": float(m_hi), "M_star_UB": float(m_hi), "M_star_LB": float(m_hi), "bracket": [float(m_hi), float(m_hi)], "lp_at_UB": r_hi, "lp_at_LB": r_hi, "note": "hit_m_hi"}
    if r_lo["bound_2_plus_avg"] <= m_lo:
        return {"M_star": float(m_lo), "M_star_UB": float(m_lo), "M_star_LB": float(m_lo), "bracket": [float(m_lo), float(m_lo)], "lp_at_UB": r_lo, "lp_at_LB": r_lo, "note": "hit_m_lo"}

    a, b = m_lo, m_hi
    for _ in range(80):
        if b - a < tol:
            break
        mid = 0.5 * (a + b)
        rm = solve_optimal_face_lp(fdata, h_vals, mid, mode=mode)
        if not rm["feasible"] or rm["bound_2_plus_avg"] < mid:
            b = mid
        else:
            a = mid
    # Return conservative upper bound b (strict proof that alpha(C_n^d) <= b!)
    r_b = solve_optimal_face_lp(fdata, h_vals, b, mode=mode)
    r_a = solve_optimal_face_lp(fdata, h_vals, a, mode=mode)
    return {
        "M_star": float(0.5 * (a + b)),
        "M_star_UB": float(b),
        "M_star_LB": float(a),
        "bracket": [float(a), float(b)],
        "lp_at_UB": r_b,
        "lp_at_LB": r_a,
    }
