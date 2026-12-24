#!/usr/bin/env python3
"""Move 27A (FLT Direction 1 — Breaking the Degree-2 Shor Barrier on the u_1-Face P_n):
  Sub-exp 1: Exact PHASE 9 Paley-Zygmund second-moment audit E_q[a^2] vs (n Lambda)^2 / (1 - m_n^{1/16})
             via exact FFT eigenvalue-derivative identity (cross-checked by explicit sum_{x,y} at n=1,2,3!).
  Sub-exp 2: Breaking Degree-2 Shor collapse (0.301417^n):
               - Degree-2 Shor/DNN baseline (C_7^1, C_7^2, C_5^2)
               - Unreduced RLT-3 LP, RLT-3 + Shor PSD, RLT-4 LP, and Lasserre-2 SDP on C_7^1 (true max 0.230851)
                 and C_5^1 control
               - Translation-reduced RLT-3 LP & RLT-3 + CircPSD LP (PURE LP!) on C_7^1 (cross-check!),
                 C_5^2 (G1 control >= 0.200000), and C_7^2 (true max 0.063173, floor 0.074680, Shor 0.090852)
  Sub-exp 3: Exact Fourier l_1 / l_2 / l_4 / l_inf norms on Z_7^n \\ B_0.
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations_with_replacement, product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


def cycle_consts(q: int) -> dict:
    m = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * u1
    vt = q / vbar
    return {"q": q, "m": m, "u1": u1, "vbar": vbar, "vt": vt, "ln_vt": math.log(vt)}


def build_b0_eqs(q: int, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    m = q // 2
    N = q ** n
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    rows = [np.ones(N, dtype=np.float64)]
    seen = set()
    for xi in np.where(is_b0)[0]:
        if int(xi) in seen:
            continue
        xv = pts[xi]
        neg_xi = int(((-xv) % q) @ pows)
        seen.add(int(xi))
        seen.add(neg_xi)
        ang = (2.0 * math.pi / q) * ((pts @ xv) % q)
        rows.append(np.cos(ang))
        if neg_xi != int(xi):
            rows.append(np.sin(ang))
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0
    return A_eq, b_eq, is_b0


# ---------- Sub-exp 1: Exact PHASE 9 Paley-Zygmund E_q[a^2] ----------

def pz_stats_fft(q: int, n: int, p_flat: np.ndarray) -> dict:
    """Exact mu = E_q[a], E2 = E_q[a^2] via FFT eigenvalue derivatives of W_s^{otimes n}."""
    c = cycle_consts(q)
    u1 = c["u1"]
    vt = c["vt"]
    p_nd = p_flat.reshape((q,) * n)
    phat = np.fft.fftn(p_nd)
    pwr = (np.abs(phat) ** 2) / float(q ** n)
    # 1D eigenvalues lam_k(u1) = 1 + 2 u1 cos(2pi k / q), derivative dlam_k = 2 cos(2pi k / q)
    lam1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    dlam1 = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    # Build product L(w), first sum S1(w) = sum_j dlam_{w_j}/lam_{w_j} * L(w),
    # second sum S2(w) = sum_{j != l} dlam_{w_j} dlam_{w_l} prod_{r != j,l} lam_{w_r}
    # Compute safely without dividing by lam1 == 0!
    grids = np.meshgrid(*([np.arange(q)] * n), indexing="ij")
    # For each coord j, prefix/suffix products
    lam_c = [lam1[g] for g in grids]
    dlam_c = [dlam1[g] for g in grids]
    L = np.ones((q,) * n, dtype=np.float64)
    for j in range(n):
        L *= lam_c[j]
    S1 = np.zeros((q,) * n, dtype=np.float64)
    for j in range(n):
        term = dlam_c[j].copy()
        for r in range(n):
            if r != j:
                term *= lam_c[r]
        S1 += term
    S2 = np.zeros((q,) * n, dtype=np.float64)
    for j in range(n):
        for l in range(j + 1, n):
            term = dlam_c[j] * dlam_c[l]
            for r in range(n):
                if r != j and r != l:
                    term *= lam_c[r]
            S2 += 2.0 * term
    f0 = float(np.sum(pwr * L))
    f1 = float(np.sum(pwr * S1))
    f2 = float(np.sum(pwr * S2))
    mu = u1 * f1 / f0
    E2 = (u1 * u1 * f2 / f0) + mu
    var = E2 - mu * mu
    # Exact target: E2 <= (n * Lambda)^2 / (1 - m_n^{1/16}) <=> 1 - mu^2 / E2 <= m_n^{1/16}
    # Also compute q_diag = vt^n ||p||_2^2
    n2 = float(np.sum(p_flat * p_flat))
    m_n = vt ** (-n)
    q_diag = (vt ** n) * n2
    pz_ub = 1.0 - (mu * mu) / E2
    target_16 = m_n ** (1.0 / 16.0)
    # Also compute exact 1 - m_n^{1/16} and effective beta from q_diag & pz_ub
    # Note: Lambda_1 = mu_1? We also record mu / n and E2 / (n * Lambda)^2
    return {
        "n": n,
        "f0_vs_mn": f0 / m_n,
        "norm2_sq": n2,
        "q_diag": q_diag,
        "mu": mu,
        "mu_per_n": mu / n,
        "E2": E2,
        "var": var,
        "var_per_n": var / n,
        "pz_ub": pz_ub,
        "target_mn_1_16": target_16,
        "pz_holds": bool(pz_ub <= target_16 + 1e-12),
        "q_diag_holds": bool(q_diag <= target_16 + 1e-12),
        "pz_vs_target_ratio": pz_ub / target_16,
        "implied_exp_qdiag": -math.log(max(q_diag, 1e-300)) / (n * math.log(vt)),
        "implied_exp_pz": -math.log(max(pz_ub, 1e-300)) / (n * math.log(vt)) if pz_ub > 0 else 1e9,
    }


def pz_stats_explicit(q: int, n: int, p_flat: np.ndarray) -> tuple[float, float, float]:
    """Direct O(N^2) pair-law check for n <= 3."""
    c = cycle_consts(q)
    u1, vt = c["u1"], c["vt"]
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    dmat = np.abs(pts[:, None, :] - pts[None, :, :])
    cdist = np.minimum(dmat, q - dmat)
    # Valid pair iff every coord has cdist in {0, 1}
    valid = np.all(cdist <= 1, axis=2)
    a = np.sum(cdist == 1, axis=2)
    W = np.where(valid, u1 ** a, 0.0)
    Q = (vt ** n) * (p_flat[:, None] * p_flat[None, :]) * W
    sum_q = float(np.sum(Q))
    mu = float(np.sum(Q * a)) / sum_q
    E2 = float(np.sum(Q * (a * a))) / sum_q
    return sum_q, mu, E2


def fourier_norms(q: int, n: int, p_flat: np.ndarray) -> dict:
    m = q // 2
    p_nd = p_flat.reshape((q,) * n)
    fh = np.fft.fftn(p_nd).ravel()
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    b0_err = float(np.max(np.abs(fh[is_b0])))
    ab = np.abs(fh)
    nz_ab = ab.copy()
    nz_ab[0] = 0.0
    l1_all = float(np.sum(ab))
    l2_sq = float(np.sum(ab * ab))  # == q^n ||p||_2^2
    l4_4 = float(np.sum(ab ** 4))
    linf_nz = float(np.max(nz_ab))
    c = cycle_consts(q)
    return {
        "n": n,
        "b0_err": b0_err,
        "l1_hat": l1_all,
        "l2_sq_hat": l2_sq,
        "l2_sq_hat_root": l2_sq ** (1.0 / n),
        "l2_sq_over_l1": l2_sq / l1_all,
        "l4_4_hat": l4_4,
        "linf_nz_hat": linf_nz,
        "linf_nz_root": linf_nz ** (1.0 / n),
        "vs_7_1_3": (l2_sq ** (1.0 / n)) / (q ** (1.0 / 3.0)),
        "vs_vt_bar": (l2_sq ** (1.0 / n)) / (q / c["vt"]),
        "norm2_sq": float(np.sum(p_flat * p_flat)),
    }


def get_p1_c7() -> np.ndarray:
    A, b, _ = build_b0_eqs(7, 1)
    # Maximize ||p||_2^2 on Z_7 (exact extreme point)
    best = None
    for idx in range(7):
        c = np.zeros(7); c[idx] = -1.0
        r = linprog(c, A_eq=A, b_eq=b, bounds=(0.0, None), method="highs")
        if r.success:
            v = float(np.sum(r.x ** 2))
            if best is None or v > best[0]:
                best = (v, np.maximum(r.x, 0.0))
    assert best is not None
    p = best[1] / float(np.sum(best[1]))
    # Shift peak to index 0
    sh = int(np.argmax(p))
    return np.roll(p, -sh)


def get_p2_star_c7() -> np.ndarray:
    """Exact max ||p||_2^2 on Z_7^2 (found via 20-restart FW on P_2)."""
    A, b, _ = build_b0_eqs(7, 2)
    rng = np.random.default_rng(27)
    best = (0.0, np.ones(49) / 49.0)
    for _ in range(25):
        g = rng.standard_normal(49)
        r = linprog(g, A_eq=A, b_eq=b, bounds=(0.0, None), method="highs")
        if not r.success:
            continue
        y = np.maximum(r.x, 0.0)
        for _ in range(30):
            r2 = linprog(-2.0 * y, A_eq=A, b_eq=b, bounds=(0.0, None), method="highs")
            if not r2.success:
                break
            v = np.maximum(r2.x, 0.0)
            if float(np.sum(v * v)) <= float(np.sum(y * y)) + 1e-13:
                break
            y = v
        val = float(np.sum(y * y))
        if val > best[0]:
            best = (val, y)
    return best[1] / float(np.sum(best[1]))


def build_h3() -> np.ndarray:
    p = np.zeros((7, 7, 7), dtype=np.float64)
    for a, b, c in product(range(7), repeat=3):
        if (a + 2 * b + 3 * c) % 7 == 0:
            p[a, b, c] = 1.0 / 49.0
    return p.ravel()


# ---------- Sub-exp 2: Degree-2 Shor, RLT-3, RLT-3+CircPSD, RLT-4, Lasserre-2 ----------

def solve_shor_deg2(q: int, n: int) -> dict:
    """Degree-2 DNN/Shor relaxation of max_{p in P_n} ||p||_2^2."""
    t0 = time.perf_counter()
    N = q ** n
    A_eq, b_eq, _ = build_b0_eqs(q, n)
    p = cp.Variable(N, nonneg=True)
    X = cp.Variable((N, N), symmetric=True)
    # Block matrix [[1, p^T], [p, X]] >> 0
    M = cp.bmat([[np.ones((1, 1)), cp.reshape(p, (1, N), order="F")], [cp.reshape(p, (N, 1), order="F"), X]])
    cons = [M >> 0, X >= 0, A_eq @ p == b_eq, A_eq @ X == np.outer(b_eq, np.ones(N)) * 0 + cp.vstack([cp.reshape(p, (1, N), order="F")] + [cp.reshape(np.zeros(N), (1, N), order="F")] * (A_eq.shape[0] - 1))]
    prob = cp.Problem(cp.Maximize(cp.trace(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    return {"q": q, "n": n, "status": str(prob.status), "value": float(prob.value), "elapsed_s": round(time.perf_counter() - t0, 3)}


def solve_unreduced_rlt3(q: int, n: int, with_psd: bool = False) -> dict:
    """Unreduced RLT-3 LP (and optional + Shor PSD) for max_{p in P_n} ||p||_2^2 (n=1)."""
    t0 = time.perf_counter()
    N = q ** n
    A_eq, b_eq, _ = build_b0_eqs(q, n)
    pairs = list(combinations_with_replacement(range(N), 2))
    pair_idx = {pr: i for i, pr in enumerate(pairs)}
    triples = list(combinations_with_replacement(range(N), 3))
    trip_idx = {tr: i for i, tr in enumerate(triples)}

    def pi(a: int, b: int) -> int:
        return pair_idx[(a, b) if a <= b else (b, a)]

    def ti(a: int, b: int, c: int) -> int:
        return trip_idx[tuple(sorted((a, b, c)))]

    p = cp.Variable(N, nonneg=True)
    x = cp.Variable(len(pairs), nonneg=True)
    t = cp.Variable(len(triples), nonneg=True)
    # Build X matrix
    X_rows = []
    for i in range(N):
        X_rows.append(cp.hstack([x[pi(i, j)] for j in range(N)]))
    X = cp.vstack(X_rows)
    cons = [A_eq @ p == b_eq]
    # A_eq @ X[:, j] == b_eq * p[j]
    for j in range(N):
        cons.append(A_eq @ X[:, j] == b_eq * p[j])
    # A_eq @ T[:, j, k] == b_eq * X[j, k] for j <= k
    for j, k in pairs:
        vec = cp.hstack([t[ti(i, j, k)] for i in range(N)])
        cons.append(A_eq @ vec == b_eq * x[pi(j, k)])
    if with_psd:
        M = cp.bmat([[np.ones((1, 1)), cp.reshape(p, (1, N), order="F")], [cp.reshape(p, (N, 1), order="F"), X]])
        cons.append(M >> 0)
    prob = cp.Problem(cp.Maximize(cp.trace(X)), cons)
    if with_psd:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    else:
        prob.solve(solver=cp.HIGHS)
    return {
        "q": q, "n": n, "with_psd": with_psd,
        "n_vars": N + len(pairs) + len(triples),
        "status": str(prob.status),
        "value": float(prob.value),
        "p_sol": p.value.tolist() if p.value is not None else None,
        "X_diag": np.diag(X.value).tolist() if X.value is not None else None,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def solve_unreduced_rlt4_n1(q: int) -> dict:
    """Unreduced RLT-4 LP on P_1 (Z_q): totally symmetric tensors up to degree 4, all >= 0."""
    t0 = time.perf_counter()
    N = q
    A_eq, b_eq, _ = build_b0_eqs(q, 1)
    # Index all multisets of size 1..4
    m_list = [list(combinations_with_replacement(range(N), d)) for d in range(5)]
    m_idx = [{tup: i for i, tup in enumerate(m_list[d])} for d in range(5)]
    offs = [0]
    for d in range(5):
        offs.append(offs[-1] + len(m_list[d]))
    n_vars = offs[-1]

    def vid(tup: tuple[int, ...]) -> int:
        s = tuple(sorted(tup))
        return offs[len(s)] + m_idx[len(s)][s]

    rows, cols, vals, rhs = [], [], [], []
    # y[()] = 1
    rows.append(0); cols.append(0); vals.append(1.0); rhs.append(1.0)
    r_cnt = 1
    # Multiply each A_eq row by each monomial of degree <= 3
    for d in range(4):
        for mono in m_list[d]:
            for ri in range(A_eq.shape[0]):
                for i in range(N):
                    c = A_eq[ri, i]
                    if abs(c) > 1e-14:
                        rows.append(r_cnt)
                        cols.append(vid(mono + (i,)))
                        vals.append(c)
                if abs(b_eq[ri]) > 1e-14:
                    rows.append(r_cnt)
                    cols.append(vid(mono))
                    vals.append(-b_eq[ri])
                rhs.append(0.0)
                r_cnt += 1
    M_eq = csc_matrix((vals, (rows, cols)), shape=(r_cnt, n_vars))
    obj = np.zeros(n_vars, dtype=np.float64)
    for i in range(N):
        obj[vid((i, i))] = -1.0  # maximize sum p_i^2
    res = linprog(obj, A_eq=M_eq, b_eq=np.array(rhs, dtype=np.float64), bounds=(0.0, None), method="highs")
    return {
        "q": q, "n": 1, "n_vars": n_vars, "n_eq": r_cnt,
        "status": int(res.status), "value": float(-res.fun) if res.success else None,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def solve_lasserre2_n1(q: int) -> dict:
    """Exact Lasserre-2 SDP (plus entrywise >= 0) on P_1 (Z_q)."""
    t0 = time.perf_counter()
    N = q
    A_eq, b_eq, _ = build_b0_eqs(q, 1)
    m_list = [list(combinations_with_replacement(range(N), d)) for d in range(5)]
    m_idx = [{tup: i for i, tup in enumerate(m_list[d])} for d in range(5)]
    offs = [0]
    for d in range(5):
        offs.append(offs[-1] + len(m_list[d]))
    n_vars = offs[-1]

    def vid(tup: tuple[int, ...]) -> int:
        s = tuple(sorted(tup))
        return offs[len(s)] + m_idx[len(s)][s]

    y = cp.Variable(n_vars, nonneg=True)
    # Build ideal equality matrix M_eq @ y == rhs
    rows, cols, vals, rhs = [], [], [], []
    rows.append(0); cols.append(0); vals.append(1.0); rhs.append(1.0)
    r_cnt = 1
    for d in range(4):
        for mono in m_list[d]:
            for ri in range(A_eq.shape[0]):
                for i in range(N):
                    c = A_eq[ri, i]
                    if abs(c) > 1e-14:
                        rows.append(r_cnt)
                        cols.append(vid(mono + (i,)))
                        vals.append(c)
                if abs(b_eq[ri]) > 1e-14:
                    rows.append(r_cnt)
                    cols.append(vid(mono))
                    vals.append(-b_eq[ri])
                rhs.append(0.0)
                r_cnt += 1
    M_eq = csc_matrix((vals, (rows, cols)), shape=(r_cnt, n_vars))
    # Moment matrix M_2 indexed by monomials of degree <= 2
    basis = m_list[0] + m_list[1] + m_list[2]
    bd = len(basis)
    lin_r, lin_c = [], []
    for p in range(bd):
        for qq in range(bd):
            lin_r.append(p + qq * bd)
            lin_c.append(vid(basis[p] + basis[qq]))
    P_mom = csc_matrix((np.ones(len(lin_r), dtype=np.float64), (lin_r, lin_c)), shape=(bd * bd, n_vars))
    M2 = cp.reshape(P_mom @ y, (bd, bd), order="F")
    obj = cp.sum([y[vid((i, i))] for i in range(N)])
    prob = cp.Problem(cp.Maximize(obj), [M_eq @ y == np.array(rhs, dtype=np.float64), M2 >> 0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return {
        "q": q, "n": 1, "mom_dim": bd, "n_vars": n_vars, "n_eq": r_cnt,
        "status": str(prob.status), "value": float(prob.value),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def solve_trans_rlt3(q: int, n: int, with_circ_psd: bool = False, save_dual: bool = False) -> dict:
    """EXACT Z_q^n-translation + S_3-argument-reduced RLT-3 LP (and optional + CircPSD = hat(x)>=0)!
    Variables:
      x[d] >= 0 for inversion-orbits of d in Z_q^n (x[-d] = x[d], sum_d x[d] = 1/N, obj = N * x[0])
      t[o] >= 0 for S_3-orbits of (u, v) in (Z_q^n)^2 corresponding to {0, u, v}.
    Constraints:
      sum_d x[d] = 1/N, hat(x)(w) = 0 for w in B_0 \\ {0}
      for every u in Z_q^n: sum_v t[u, v] = x[u], and hat_v(t[u, .])(w) = 0 for w in B_0 \\ {0}
      (if with_circ_psd): hat(x)(w) >= 0 for ALL w in Z_q^n (EXACT condition X_bar >> 0!).
    """
    t0 = time.perf_counter()
    m = q // 2
    N = q ** n
    pts = list(product(range(q), repeat=n))
    idx = {e: i for i, e in enumerate(pts)}

    def add_e(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
        return tuple((a[k] + b[k]) % q for k in range(n))

    def sub_e(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
        return tuple((a[k] - b[k]) % q for k in range(n))

    neg_idx = [idx[sub_e(pts[0], e)] for e in pts]
    # x-orbits under d ~ -d
    x_orb_of = [-1] * N
    x_orbs: list[list[int]] = []
    for i in range(N):
        if x_orb_of[i] >= 0:
            continue
        ni = neg_idx[i]
        oid = len(x_orbs)
        if ni == i:
            x_orbs.append([i])
            x_orb_of[i] = oid
        else:
            x_orbs.append([i, ni])
            x_orb_of[i] = x_orb_of[ni] = oid
    nx = len(x_orbs)
    x_sizes = np.array([len(o) for o in x_orbs], dtype=np.float64)

    # t-orbits under S_3 acting on {0, u, v}
    t_orb_of = {}
    t_orbs: list[tuple[int, int]] = []
    for iu in range(N):
        u = pts[iu]
        for iv in range(N):
            if (iu, iv) in t_orb_of:
                continue
            v = pts[iv]
            mu = sub_e(pts[0], u)
            mv = sub_e(pts[0], v)
            s3 = [
                (iu, iv),
                (iv, iu),
                (idx[mu], idx[sub_e(v, u)]),
                (idx[sub_e(v, u)], idx[mu]),
                (idx[mv], idx[sub_e(u, v)]),
                (idx[sub_e(u, v)], idx[mv]),
            ]
            oid = len(t_orbs)
            for p_uv in s3:
                t_orb_of[p_uv] = oid
            t_orbs.append((iu, iv))
    nt = len(t_orbs)
    n_vars = nx + nt  # x_0..x_{nx-1}, t_0..t_{nt-1}

    pts_arr = np.array(pts, dtype=np.int64)
    is_b0 = np.all(np.minimum(pts_arr, q - pts_arr) < m, axis=1)
    is_b0[0] = False

    # Unique cos/sin rows for B_0 \ {0}
    seen_w = set()
    b0_cos_rows: list[np.ndarray] = []
    b0_sin_rows: list[np.ndarray] = []
    b0_modes: list[list[int]] = []
    for wi in np.where(is_b0)[0]:
        if int(wi) in seen_w:
            continue
        nwi = neg_idx[int(wi)]
        seen_w.add(int(wi))
        seen_w.add(nwi)
        ang = (2.0 * math.pi / q) * ((pts_arr @ pts_arr[wi]) % q)
        b0_cos_rows.append(np.cos(ang))
        b0_modes.append(pts[int(wi)])
        if nwi != int(wi):
            b0_sin_rows.append(np.sin(ang))

    eq_rows: list[int] = []
    eq_cols: list[int] = []
    eq_vals: list[float] = []
    eq_rhs: list[float] = []
    rc = 0

    def add_eq(entries: dict[int, float], rhs_val: float) -> None:
        nonlocal rc
        for c, v in entries.items():
            if abs(v) > 1e-14:
                eq_rows.append(rc)
                eq_cols.append(c)
                eq_vals.append(v)
        eq_rhs.append(rhs_val)
        rc += 1

    # sum_d x[d] = 1/N
    add_eq({xo: float(x_sizes[xo]) for xo in range(nx)}, 1.0 / N)
    # hat(x)(w) = 0 for w in B_0 \ {0} (sin vanishes automatically since x[-d]=x[d])
    for ca in b0_cos_rows:
        ent: dict[int, float] = {}
        for d_i in range(N):
            xo = x_orb_of[d_i]
            ent[xo] = ent.get(xo, 0.0) + float(ca[d_i])
        add_eq(ent, 0.0)

    # For each unique x-orbit rep iu: sum_v t[iu, v] = x[iu], and hat_v(t[iu, .])(w) = 0 on B_0 \ {0}
    for xo in range(nx):
        iu = x_orbs[xo][0]
        # sum_v t[iu, v] - x[xo] = 0
        ent_s: dict[int, float] = {xo: -1.0}
        for iv in range(N):
            to = nx + t_orb_of[(iu, iv)]
            ent_s[to] = ent_s.get(to, 0.0) + 1.0
        add_eq(ent_s, 0.0)
        # B_0 cos rows
        for ca in b0_cos_rows:
            ent_c: dict[int, float] = {}
            for iv in range(N):
                to = nx + t_orb_of[(iu, iv)]
                ent_c[to] = ent_c.get(to, 0.0) + float(ca[iv])
            add_eq(ent_c, 0.0)
        # B_0 sin rows (does NOT vanish for fixed u!)
        for sa in b0_sin_rows:
            ent_sn: dict[int, float] = {}
            for iv in range(N):
                to = nx + t_orb_of[(iu, iv)]
                ent_sn[to] = ent_sn.get(to, 0.0) + float(sa[iv])
            add_eq(ent_sn, 0.0)

    A_eq = csc_matrix((eq_vals, (eq_rows, eq_cols)), shape=(rc, n_vars))
    b_eq = np.array(eq_rhs, dtype=np.float64)

    A_ub = None
    b_ub = None
    if with_circ_psd:
        # hat(x)(w) >= 0 <=> -hat(x)(w) <= 0 for all w in unique {w, -w} orbits
        ub_rows, ub_cols, ub_vals = [], [], []
        urc = 0
        seen_all = set()
        for wi in range(N):
            if wi in seen_all:
                continue
            nwi = neg_idx[wi]
            seen_all.add(wi)
            seen_all.add(nwi)
            ang = (2.0 * math.pi / q) * ((pts_arr @ pts_arr[wi]) % q)
            ca = np.cos(ang)
            ent_u: dict[int, float] = {}
            for d_i in range(N):
                xo = x_orb_of[d_i]
                ent_u[xo] = ent_u.get(xo, 0.0) - float(ca[d_i])
            for c, v in ent_u.items():
                if abs(v) > 1e-14:
                    ub_rows.append(urc)
                    ub_cols.append(c)
                    ub_vals.append(v)
            urc += 1
        A_ub = csc_matrix((ub_vals, (ub_rows, ub_cols)), shape=(urc, n_vars))
        b_ub = np.zeros(urc, dtype=np.float64)

    obj = np.zeros(n_vars, dtype=np.float64)
    obj[x_orb_of[0]] = -float(N)  # maximize N * x[0] = ||p||_2^2
    res = linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    out = {
        "q": q, "n": n, "with_circ_psd": with_circ_psd,
        "nx": nx, "nt": nt, "n_vars": n_vars, "n_eq": rc,
        "n_ub": int(A_ub.shape[0]) if A_ub is not None else 0,
        "status": int(res.status),
        "value": float(-res.fun) if res.success else None,
        "vt_neg_n": float(cycle_consts(q)["vt"] ** (-n)),
        "q_neg_2n3": float(q ** (-2.0 * n / 3.0)),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    if res.success:
        x_sol = res.x[:nx]
        out["x_sol"] = [float(v) for v in x_sol]
        # Verify residual of primal solution
        eq_res = float(np.max(np.abs(A_eq @ res.x - b_eq)))
        ub_res = float(np.max(A_ub @ res.x - b_ub)) if A_ub is not None else 0.0
        out["primal_eq_res"] = eq_res
        out["primal_ub_res"] = ub_res
        if save_dual and hasattr(res, "eqlin") and res.eqlin is not None:
            # Verify dual objective matches primal!
            y_eq = res.eqlin.marginals
            d_obj = float(np.dot(y_eq, b_eq))
            dual_res = A_eq.T @ y_eq
            if A_ub is not None and res.ineqlin is not None:
                y_ub = res.ineqlin.marginals
                d_obj += float(np.dot(y_ub, b_ub))
                dual_res = dual_res + A_ub.T @ y_ub
            # For min obj^T z s.t. A_eq z = b_eq, A_ub z <= b_ub, z >= 0: dual slack = obj - dual_res >= 0
            out["dual_check_obj"] = float(-d_obj)
            out["dual_min_slack"] = float(np.min(obj - dual_res))
            out["dual_n_active_eq"] = int(np.sum(np.abs(y_eq) > 1e-9))
    return out


def main() -> None:
    t0 = time.perf_counter()
    c7 = cycle_consts(7)
    out_path = Path(__file__).resolve().parent / "move27a_u1_rlt3_lasserre2_and_pz_wick_out.json"
    out: dict = {}

    # Load Move 26B solutions if available
    m26b_path = Path(__file__).resolve().parent / "move26b_out.json"
    if not m26b_path.exists():
        m26b_path = (
            Path(__file__).resolve().parents[1]
            / "2026-12-24_move26-h9-h12-non-vartheta-pinch-and-bn-renyi2-stationary-scaling"
            / "move26b_u1_fejer_duals_and_bn_scaling_wick_out.json"
        )
    d26b = None
    if m26b_path.exists():
        with open(m26b_path) as f_in:
            d26b = json.load(f_in)

    p1 = get_p1_c7()
    p2s = get_p2_star_c7()
    h3 = build_h3()
    h3_p1 = np.outer(h3, p1).ravel()
    h3_sq = np.outer(h3, h3).ravel()

    # ---------- Sub-exp 1: PHASE 9 Paley-Zygmund E_q[a^2] ----------
    print("=== Sub-exp 1: Exact PHASE 9 Paley-Zygmund E_q[a^2] Audit ===", flush=True)
    # Cross-check FFT derivative formula vs explicit O(N^2) sum at n=1, 2, 3
    pz_xcheck = []
    for label, n, p in [("p1", 1, p1), ("p2*", 2, p2s), ("H_3", 3, h3)]:
        st = pz_stats_fft(7, n, p)
        sq, mu_e, e2_e = pz_stats_explicit(7, n, p)
        err_mu = abs(st["mu"] - mu_e)
        err_e2 = abs(st["E2"] - e2_e)
        assert abs(sq - 1.0) < 1e-12 and err_mu < 1e-12 and err_e2 < 1e-12, f"PZ mismatch on {label}: {err_mu}, {err_e2}"
        pz_xcheck.append({"label": label, "sum_q": sq, "err_mu": err_mu, "err_e2": err_e2, **st})
        print(
            f"  {label:10s} (n={n}): mu/n={st['mu_per_n']:.5f} var/n={st['var_per_n']:.5f} "
            f"pz_ub={st['pz_ub']:.6f} vs m^{1/16}={st['target_mn_1_16']:.6f} PZ:{st['pz_holds']} "
            f"q_diag={st['q_diag']:.6f} qd:{st['q_diag_holds']} (xchk err={err_e2:.1e})",
            flush=True,
        )

    # Evaluate on H_3 x p_1 (n=4), H_3^2 (n=6), and Lean 35-word Fejer dual (n=5) + full C_7^4 + P_5^stat
    pz_extra = []
    st_h3p1 = pz_stats_fft(7, 4, h3_p1)
    pz_extra.append({"label": "H3_x_p1", **st_h3p1})
    print(f"  {'H3_x_p1':10s} (n=4): mu/n={st_h3p1['mu_per_n']:.5f} pz_ub={st_h3p1['pz_ub']:.6f} vs {st_h3p1['target_mn_1_16']:.6f} PZ:{st_h3p1['pz_holds']} q_diag={st_h3p1['q_diag']:.6f}", flush=True)

    # Exact additive H_3^{\otimes m} for m=1..6 (n=3..18)
    h3_st = pz_stats_fft(7, 3, h3)
    h3_family = []
    for k in range(1, 7):
        n = 3 * k
        mu = k * h3_st["mu"]
        var = k * h3_st["var"]
        e2 = mu * mu + var
        pz_ub = 1.0 - mu * mu / e2
        tgt = (c7["vt"] ** (-n)) ** (1.0 / 16.0)
        qd = h3_st["q_diag"] ** k
        h3_family.append({"k": k, "n": n, "mu": mu, "var": var, "E2": e2, "pz_ub": pz_ub, "q_diag": qd, "target_mn_1_16": tgt, "pz_holds": bool(pz_ub <= tgt)})
        print(f"  H_3^{k} (n={n:2d}): pz_ub={pz_ub:.6f} vs m^(1/16)={tgt:.6f} PZ:{pz_ub<=tgt}  q_diag={qd:.6f}", flush=True)

    # Exact additive p_1^{\otimes n} for n=1..15
    p1_st = pz_stats_fft(7, 1, p1)
    p1_family = []
    for n in [1, 2, 4, 8, 16, 32, 64, 128]:
        mu = n * p1_st["mu"]
        var = n * p1_st["var"]
        e2 = mu * mu + var
        pz_ub = 1.0 - mu * mu / e2
        tgt = (c7["vt"] ** (-n)) ** (1.0 / 16.0)
        p1_family.append({"n": n, "mu": mu, "var": var, "E2": e2, "pz_ub": pz_ub, "target_mn_1_16": tgt, "pz_holds": bool(pz_ub <= tgt)})
    print(f"  p_1^n PZ threshold: n=16 pz={p1_family[4]['pz_ub']:.4f} vs {p1_family[4]['target_mn_1_16']:.4f} ({p1_family[4]['pz_holds']}); n=64 pz={p1_family[6]['pz_ub']:.4f} vs {p1_family[6]['target_mn_1_16']:.4f} ({p1_family[6]['pz_holds']})", flush=True)

    # Lean 35-word Fejer dual at n=5 + full C_7^4 from Move 26B
    fourier_rows = [
        {"label": "p1", **fourier_norms(7, 1, p1)},
        {"label": "p2*", **fourier_norms(7, 2, p2s)},
        {"label": "H_3", **fourier_norms(7, 3, h3)},
        {"label": "H3_x_p1", **fourier_norms(7, 4, h3_p1)},
    ]
    if d26b is not None:
        r5 = d26b["subexp1_fejer_duals"]["C7_d5_Lean35"]
        T5 = [tuple((3 * x) % 7 for x in s) for s in r5["S"]]
        w5 = np.array(r5["opt_max_l2_w"], dtype=np.float64); w5 /= float(np.linalg.norm(w5))
        g5 = np.zeros((7,) * 5, dtype=np.complex128)
        for idx_w, t_pt in enumerate(T5):
            g5[t_pt] += w5[idx_w]
        p_l35 = (np.abs(np.fft.fftn(g5)) ** 2).ravel() / float(7 ** 5)
        st_l35 = pz_stats_fft(7, 5, p_l35)
        pz_extra.append({"label": "Lean35_optL2", **st_l35})
        fourier_rows.append({"label": "Lean35_optL2", **fourier_norms(7, 5, p_l35)})
        print(f"  {'Lean35':10s} (n=5): mu/n={st_l35['mu_per_n']:.5f} pz_ub={st_l35['pz_ub']:.6f} vs {st_l35['target_mn_1_16']:.6f} PZ:{st_l35['pz_holds']} q_diag={st_l35['q_diag']:.6f}", flush=True)

        p4_full = np.zeros(7 ** 4, dtype=np.float64)
        for idx_4, v4 in d26b["subexp3b_full_c7_4"]["y_nz"]:
            p4_full[idx_4] = v4
        st_f4 = pz_stats_fft(7, 4, p4_full)
        pz_extra.append({"label": "full_C7_4", **st_f4})
        fourier_rows.append({"label": "full_C7_4", **fourier_norms(7, 4, p4_full)})

    out["subexp1_pz_audit"] = {"cross_checked": pz_xcheck, "extra": pz_extra, "H3_powers": h3_family, "p1_powers": p1_family}

    # ---------- Sub-exp 2: Breaking Degree-2 Shor Barrier ----------
    print("\n=== Sub-exp 2: Degree-2 Shor vs RLT-3 / RLT-3+CircPSD / RLT-4 / Lasserre-2 ===", flush=True)
    relax: dict = {}

    # Shor degree-2 baselines
    relax["shor_C7_1"] = solve_shor_deg2(7, 1)
    relax["shor_C7_2"] = solve_shor_deg2(7, 2)
    relax["shor_C5_2"] = solve_shor_deg2(5, 2)
    print(f"  Shor-2 C7^1 = {relax['shor_C7_1']['value']:.8f} (vt^-1={c7['vt']**-1:.8f})", flush=True)
    print(f"  Shor-2 C7^2 = {relax['shor_C7_2']['value']:.8f} (vt^-2={c7['vt']**-2:.8f})", flush=True)
    print(f"  Shor-2 C5^2 = {relax['shor_C5_2']['value']:.8f} (vt^-2=0.20000000)", flush=True)

    # n=1 C_7 and C_5: RLT-3, RLT-3+PSD, RLT-4, Lasserre-2
    relax["rlt3_C5_1"] = solve_unreduced_rlt3(5, 1, with_psd=False)
    relax["rlt3_C7_1"] = solve_unreduced_rlt3(7, 1, with_psd=False)
    relax["rlt3_psd_C7_1"] = solve_unreduced_rlt3(7, 1, with_psd=True)
    relax["rlt4_C7_1"] = solve_unreduced_rlt4_n1(7)
    relax["lasserre2_C7_1"] = solve_lasserre2_n1(7)
    print(f"  RLT-3      C5^1 = {relax['rlt3_C5_1']['value']:.8f} [{relax['rlt3_C5_1']['elapsed_s']}s]", flush=True)
    print(f"  RLT-3      C7^1 = {relax['rlt3_C7_1']['value']:.8f} (true=0.23085101, vt^-1={c7['vt']**-1:.8f}) [{relax['rlt3_C7_1']['elapsed_s']}s]", flush=True)
    print(f"  RLT-3+PSD  C7^1 = {relax['rlt3_psd_C7_1']['value']:.8f} [{relax['rlt3_psd_C7_1']['elapsed_s']}s]", flush=True)
    print(f"  RLT-4      C7^1 = {relax['rlt4_C7_1']['value']:.8f} [{relax['rlt4_C7_1']['elapsed_s']}s]", flush=True)
    print(f"  Lasserre-2 C7^1 = {relax['lasserre2_C7_1']['value']:.8f} [{relax['lasserre2_C7_1']['elapsed_s']}s]", flush=True)

    # Cross-check translation-reduced RLT-3 vs unreduced on C_7^1!
    relax["trans_rlt3_C7_1"] = solve_trans_rlt3(7, 1, with_circ_psd=False, save_dual=True)
    relax["trans_rlt3_psd_C7_1"] = solve_trans_rlt3(7, 1, with_circ_psd=True, save_dual=True)
    err_tr1 = abs(relax["trans_rlt3_C7_1"]["value"] - relax["rlt3_C7_1"]["value"])
    err_tr1p = abs(relax["trans_rlt3_psd_C7_1"]["value"] - relax["rlt3_psd_C7_1"]["value"])
    print(f"  Trans-RLT3     C7^1 = {relax['trans_rlt3_C7_1']['value']:.8f} (vs unred err={err_tr1:.1e})", flush=True)
    print(f"  Trans-RLT3+PSD C7^1 = {relax['trans_rlt3_psd_C7_1']['value']:.8f} (vs unred err={err_tr1p:.1e})", flush=True)

    # G1 Control: C_5^2
    relax["trans_rlt3_C5_2"] = solve_trans_rlt3(5, 2, with_circ_psd=False, save_dual=True)
    relax["trans_rlt3_psd_C5_2"] = solve_trans_rlt3(5, 2, with_circ_psd=True, save_dual=True)
    print(f"  Trans-RLT3     C5^2 = {relax['trans_rlt3_C5_2']['value']:.8f} (ctrl>=0.20000000) [{relax['trans_rlt3_C5_2']['elapsed_s']}s]", flush=True)
    print(f"  Trans-RLT3+PSD C5^2 = {relax['trans_rlt3_psd_C5_2']['value']:.8f} (ctrl>=0.20000000) [{relax['trans_rlt3_psd_C5_2']['elapsed_s']}s]", flush=True)

    # TARGET: C_7^2 (true max = 0.06317316, 7^-4/3 = 0.07467969, Shor-2 = 0.09085197)
    relax["trans_rlt3_C7_2"] = solve_trans_rlt3(7, 2, with_circ_psd=False, save_dual=True)
    relax["trans_rlt3_psd_C7_2"] = solve_trans_rlt3(7, 2, with_circ_psd=True, save_dual=True)
    print(f"  [TARGET] Trans-RLT3     C7^2 = {relax['trans_rlt3_C7_2']['value']:.8f} (vt^-2={c7['vt']**-2:.8f}, 7^-4/3={7**(-4/3):.8f}, true=0.06317316) [{relax['trans_rlt3_C7_2']['elapsed_s']}s]", flush=True)
    print(f"  [TARGET] Trans-RLT3+PSD C7^2 = {relax['trans_rlt3_psd_C7_2']['value']:.8f} [{relax['trans_rlt3_psd_C7_2']['elapsed_s']}s]", flush=True)

    out["subexp2_relaxations"] = relax

    # ---------- Sub-exp 3: Fourier l_1 / l_2 / l_4 / l_inf Norms ----------
    print("\n=== Sub-exp 3: Exact Fourier Norms on Z_7^n \\ B_0 ===", flush=True)
    for fr in fourier_rows:
        print(
            f"  {fr['label']:12s} (n={fr['n']}): M2^(1/n)={fr['l2_sq_hat_root']:.5f} (vs 7^(1/3)={fr['vs_7_1_3']:.5f}) "
            f"M2/l1={fr['l2_sq_over_l1']:.4f} linf^(1/n)={fr['linf_nz_root']:.5f} l4^4={fr['l4_4_hat']:.3e}",
            flush=True,
        )
    out["subexp3_fourier_norms"] = fourier_rows
    out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)

    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
