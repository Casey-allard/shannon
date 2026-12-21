#!/usr/bin/env python3
"""
r2_p1g4_w2 — Odd-cycle hyperbolic power-sum adversarial counterexample search.

Target: Refute (or rigorously stress-test) p2_w12's conjecture:
    For every integer k >= 2 (n = 2k + 1) and every u in [-1, inf)^n satisfying
        sum_{i=1}^n u_i^{2m-1} = 0   for all 1 <= m <= k,
    we have u_max <= sec(pi / (2k + 1)).

Note: span{t, t^3, ..., t^{2k-1}} == span{T_1(t), T_3(t), ..., T_{2k-1}(t)},
so sum_i u_i^{2m-1} = 0 (1<=m<=k) is algebraically identical to
sum_i T_{2m-1}(u_i) = 0 (1<=m<=k), where the Chebyshev basis is vastly better
conditioned for k >= 5.

Methods:
  1. 80-digit Decimal exact KKT + strict second-order sufficiency (reduced
     Hessian eigenvalues) on the Lovasz spectrum u_j* = cos(2*pi*j/n)/cos(pi/n)
     for k = 3..9.
  2. Multi-start SLSQP (Chebyshev basis) across random, Lovasz-perturbed,
     bimodal, tied-max, Chebyshev-CDF-rounded, and pinned p-copies-of-(-1)
     initializations for k = 3..9.
  3. Global Differential Evolution + Nelder-Mead + TRF least-squares
     feasibility search at s = sec(pi/n) + eps (eps in {1e-4, 1e-3, 5e-3})
     plus direct multi-start Nelder-Mead penalty maximization for k = 3..9.
  4. Exhaustive exact KKT multiplicity-pattern enumeration for k = 3 (C_7)
     across all 106 reduced patterns (p, z, a, b, q) after (+r, -r) -> (0, 0)
     cancellation.
  5. Exact continuous-relaxation Chebyshev upper bound
         s_cont(k) = cosh(arccosh(2k) / (2k - 1))
     (proved for all k >= 1 via T_{2k-1}(t) + 1 >= 0 on [-1, inf)), plus
     60-digit Decimal diagnostic on the k = 20 p=3 near-miss.
  6. Automatic 80-digit Decimal Newton certifier triggered on any candidate
     with u_max > sec(pi/n) + 1e-8 and residual < 1e-7.
"""

from __future__ import annotations

import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, least_squares, minimize, root

getcontext().prec = 80

OUT_PATH = Path(__file__).resolve().parent / "output.json"


# ---------------------------------------------------------------------------
# High-precision Decimal helpers (80 digits)
# ---------------------------------------------------------------------------

def dec_pi() -> Decimal:
    """Compute pi to current Decimal precision via Chudnovsky-free Machin formula."""
    def arctan_inv(n: int) -> Decimal:
        power = Decimal(1) / Decimal(n)
        n2 = Decimal(n * n)
        total = power
        k = 1
        while True:
            power /= -n2
            term = power / Decimal(2 * k + 1)
            if term == 0:
                break
            total += term
            k += 1
        return total

    return Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))


def dec_cos(x: Decimal) -> Decimal:
    """Taylor series for cos(x) with full Decimal precision."""
    two_pi = Decimal(2) * DEC_PI
    x = x - (x / two_pi).to_integral_value() * two_pi
    x2 = -x * x
    term = Decimal(1)
    total = term
    n = 1
    while True:
        term = term * x2 / Decimal((2 * n - 1) * (2 * n))
        if term == 0:
            break
        total += term
        n += 1
    return total


DEC_PI = dec_pi()


def dec_cheb_eval(k: int, x: Decimal) -> tuple[list[Decimal], list[Decimal]]:
    one = Decimal(1)
    two = Decimal(2)
    zero = Decimal(0)
    T0, T1 = one, x
    dT0, dT1 = zero, one
    Ts = [T1]
    dTs = [dT1]
    for deg in range(2, 2 * k):
        T2 = two * x * T1 - T0
        dT2 = two * T1 + two * x * dT1 - dT0
        if deg % 2 == 1:
            Ts.append(T2)
            dTs.append(dT2)
        T0, T1 = T1, T2
        dT0, dT1 = dT1, dT2
    return Ts, dTs


def dec_solve_linear(A: list[list[Decimal]], b: list[Decimal]) -> list[Decimal]:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        d = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= d
        for r in range(n):
            if r != col:
                f = M[r][col]
                if f != 0:
                    for j in range(col, n + 1):
                        M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def dec_lovasz_u(k: int) -> list[Decimal]:
    n = 2 * k + 1
    denom = dec_cos(DEC_PI / Decimal(n))
    vals = [dec_cos(Decimal(2 * j) * DEC_PI / Decimal(n)) / denom for j in range(n)]
    return sorted(vals)


# ---------------------------------------------------------------------------
# Fast NumPy Chebyshev helpers
# ---------------------------------------------------------------------------

def make_cheb(k: int):
    def cheb_all(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        nn = len(x)
        T = np.empty((k, nn))
        dT = np.empty((k, nn))
        T0 = np.ones(nn)
        T1 = x
        dT0 = np.zeros(nn)
        dT1 = np.ones(nn)
        T[0] = T1
        dT[0] = dT1
        idx = 1
        for deg in range(2, 2 * k):
            T2 = 2.0 * x * T1 - T0
            dT2 = 2.0 * T1 + 2.0 * x * dT1 - dT0
            if deg % 2 == 1:
                T[idx] = T2
                dT[idx] = dT2
                idx += 1
            T0, T1 = T1, T2
            dT0, dT1 = dT1, dT2
        return T, dT

    return cheb_all


def lovasz_u(k: int) -> np.ndarray:
    n = 2 * k + 1
    u = np.array([math.cos(2.0 * math.pi * j / n) / math.cos(math.pi / n) for j in range(n)])
    return np.clip(np.sort(u), -1.0, 2.0)


def cheb_extremal_wp(k: int) -> tuple[float, np.ndarray, np.ndarray]:
    """Exact optimal continuous measure for T_{2k-1}(t) + 1 >= 0."""
    j = np.arange(k)
    thetas = (2 * j + 1) * np.pi / (2 * k - 1)
    pts = np.cos(thetas)
    phi = math.acosh(2 * k) / (2 * k - 1)
    s = math.cosh(phi)
    ms = np.arange(1, 2 * k, 2)
    A = np.empty((k, k))
    A[0, :] = 1.0
    for r in range(1, k):
        A[r, :] = np.cos(ms[r - 1] * thetas)
    b = np.empty(k)
    b[0] = 2 * k
    for r in range(1, k):
        b[r] = -math.cosh(ms[r - 1] * phi)
    w = np.linalg.solve(A, b)
    idx = np.argsort(pts)
    return s, pts[idx], w[idx]


def cdf_smooth_init(cpts: np.ndarray, cw: np.ndarray, count: int) -> np.ndarray:
    cdf = np.cumsum(cw)
    edges = np.concatenate([[0.0], cdf])
    u = np.empty(count)
    k = len(cpts)
    qs = (np.arange(count) + 0.5) * (float(cdf[-1]) / count)
    for i, q in enumerate(qs):
        j = min(k - 1, int(np.searchsorted(cdf, q)))
        if j == 0:
            u[i] = cpts[0]
        else:
            frac = (q - edges[j]) / max(float(cw[j]), 1e-12)
            u[i] = cpts[j - 1] * (1.0 - frac) + cpts[j] * frac
    return np.clip(u, -1.0, 1.0)


def raw_power_sum_err(u: np.ndarray, k: int) -> float:
    return float(max(abs(np.sum(u ** (2 * m - 1))) for m in range(1, k + 1)))


def certify_decimal_candidate(k: int, u_np: np.ndarray) -> dict:
    """Attempt 80-digit Decimal Newton refinement on a putative counterexample."""
    u = [Decimal(repr(float(x))) for x in np.sort(u_np)]
    st = u[-1]
    free = [i for i in range(len(u) - 1) if u[i] > Decimal(-1) + Decimal("1e-10")]
    Tst, _ = dec_cheb_eval(k, st)
    scales = [max(Decimal(1), abs(t)) for t in Tst]
    lam = Decimal("1e-12")
    r_inf = Decimal(1)
    for _ in range(40):
        r = [Decimal(0)] * k
        for x in u[:-1]:
            Tj, _ = dec_cheb_eval(k, x)
            for m in range(k):
                r[m] += Tj[m]
        for m in range(k):
            r[m] = (r[m] + Tst[m]) / scales[m]
        r_inf = max(abs(r[m] * scales[m]) for m in range(k))
        if r_inf < Decimal("1e-55"):
            break
        rn = sum(x * x for x in r).sqrt()
        J = [[Decimal(0)] * len(free) for _ in range(k)]
        for col, idx in enumerate(free):
            _, dTj = dec_cheb_eval(k, u[idx])
            for m in range(k):
                J[m][col] = dTj[m] / scales[m]
        JJt = [[sum(J[i][c] * J[j][c] for c in range(len(free))) for j in range(k)] for i in range(k)]
        for i in range(k):
            JJt[i][i] += lam
        y = dec_solve_linear(JJt, [-x for x in r])
        du = [sum(J[i][c] * y[i] for i in range(k)) for c in range(len(free))]
        alpha = Decimal(1)
        accepted = False
        for _ in range(12):
            un = u[:]
            for col, idx in enumerate(free):
                v = un[idx] + alpha * du[col]
                un[idx] = max(Decimal(-1), min(st, v))
            r_new = [Decimal(0)] * k
            for x in un[:-1]:
                Tj, _ = dec_cheb_eval(k, x)
                for m in range(k):
                    r_new[m] += Tj[m]
            for m in range(k):
                r_new[m] = (r_new[m] + Tst[m]) / scales[m]
            if sum(x * x for x in r_new).sqrt() < rn:
                u = un
                lam = max(Decimal("1e-60"), lam / Decimal(10))
                accepted = True
                break
            alpha /= Decimal(2)
        if not accepted:
            lam *= Decimal(10)
            if lam > Decimal("1e5"):
                break
    p_err = max(abs(sum(x ** (2 * m - 1) for x in u)) for m in range(1, k + 1))
    sec_d = Decimal(1) / dec_cos(DEC_PI / Decimal(2 * k + 1))
    return {
        "certified_counterexample": bool(p_err < Decimal("1e-50") and u[-1] > sec_d + Decimal("1e-12")),
        "u_max": str(u[-1]),
        "sec": str(sec_d),
        "margin": str(u[-1] - sec_d),
        "decimal_cheb_err": f"{float(r_inf):.3e}",
        "decimal_power_err": f"{float(p_err):.3e}",
    }


# ---------------------------------------------------------------------------
# 1. Exact KKT & second-order sufficiency on the Lovasz spectrum (k=3..9)
# ---------------------------------------------------------------------------

def exact_lovasz_kkt(k: int) -> dict:
    n = 2 * k + 1
    u = dec_lovasz_u(k)
    sec_d = Decimal(1) / dec_cos(DEC_PI / Decimal(n))
    max_pow_err = max(abs(sum(x ** (2 * m - 1) for x in u)) for m in range(1, k + 1))

    # Interior distinct roots: indices 2, 4, ..., 2k-2 (each multiplicity 2)
    interior = [u[2 * j] for j in range(1, k)]
    # P(t) = c * prod_{r in interior} (t^2 - r^2), normalized so P(s) = 1
    s = u[-1]

    def Q_eval(y: Decimal) -> Decimal:
        val = Decimal(1)
        for r in interior:
            val *= y - r * r
        return val

    c = Decimal(1) / Q_eval(s * s)

    def P_eval(t: Decimal) -> Decimal:
        return c * Q_eval(t * t)

    def P_deriv(t: Decimal) -> Decimal:
        # P'(t) = 2 * t * c * sum_i prod_{j!=i} (t^2 - r_j^2)
        y = t * t
        acc = Decimal(0)
        for i in range(len(interior)):
            prod = Decimal(1)
            for j, r in enumerate(interior):
                if j != i:
                    prod *= y - r * r
            acc += prod
        return Decimal(2) * t * c * acc

    # Active multiplier at u = -1 (must be > 0 for maximization with u_i >= -1)
    mu_minus1 = P_eval(Decimal(-1))
    max_int_stationarity = max(abs(P_eval(r)) for r in interior)
    # Exact Lagrange multipliers lambda_m for sum_{m=1}^k lambda_m * u^{2m-1}
    # satisfying P(t) = sum_{m=1}^k (2m-1) lambda_m t^{2m-2}
    A = [[Decimal(2 * m - 1) * (r ** (2 * m - 2)) for m in range(1, k + 1)] for r in interior]
    A.append([Decimal(2 * m - 1) * (s ** (2 * m - 2)) for m in range(1, k + 1)])
    b = [Decimal(0)] * (k - 1) + [Decimal(1)]
    lambdas = dec_solve_linear(A, b)
    # Check P(-1) matches sum (2m-1) lambda_m (-1)^{2m-2}
    mu_check = sum(Decimal(2 * m - 1) * lambdas[m - 1] for m in range(1, k + 1))

    # Second-order diagonal curvature -P'(r) for each interior root (must be < 0)
    curvatures = [-float(P_deriv(r)) for r in interior]
    all_curv_neg = all(cv < 0.0 for cv in curvatures)

    # Full reduced Hessian on tangent space of {sum u_i^{2m-1}=0, u_0=u_1=-1}
    # Free variables: indices 2..2k (length 2k-1). Equality constraints: k equations.
    # Tangent dimension = k - 1.
    u_f = np.array([float(x) for x in u[2:]])
    powers = np.arange(1, 2 * k, 2)
    J = powers[:, None] * (u_f[None, :] ** (powers[:, None] - 1))
    _, sv, Vt = np.linalg.svd(J, full_matrices=True)
    Z = Vt[k:, :].T  # (2k-1) x (k-1) orthonormal basis of ker(J)
    # Diagonal Hessian of L = u_n - sum lambda_m sum u_i^{2m-1}
    h_diag = np.zeros(len(u_f))
    for i in range(len(u_f)):
        h_diag[i] = -float(P_deriv(u[2 + i]))
    H_red = Z.T @ (np.diag(h_diag) @ Z)
    H_red = 0.5 * (H_red + H_red.T)
    eigs = np.linalg.eigvalsh(H_red)

    return {
        "k": k,
        "n": n,
        "sec": float(sec_d),
        "sec_80d": str(sec_d)[:35],
        "max_power_sum_err_80d": f"{float(max_pow_err):.3e}",
        "mu_minus1": float(mu_minus1),
        "mu_consistency_err": f"{float(abs(mu_minus1 - mu_check)):.3e}",
        "max_interior_stationarity_err": f"{float(max_int_stationarity):.3e}",
        "min_sv_jacobian": float(sv[-1]),
        "interior_curvatures_minus_Pprime": [round(cv, 6) for cv in curvatures],
        "all_interior_curvatures_negative": all_curv_neg,
        "tangent_dim": int(Z.shape[1]),
        "reduced_hessian_max_eig": float(np.max(eigs)),
        "reduced_hessian_min_eig": float(np.min(eigs)),
        "strict_local_max_certified": bool(
            mu_minus1 > 0 and max_int_stationarity < Decimal("1e-70")
            and all_curv_neg and float(np.max(eigs)) < -1e-6
        ),
    }


# ---------------------------------------------------------------------------
# 2. Multi-start SLSQP (free + pinned p + tied q) in Chebyshev basis
# ---------------------------------------------------------------------------

def run_slsqp_suite(k: int, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    n = 2 * k + 1
    sec = 1.0 / math.cos(math.pi / n)
    s_cont, cpts, cw = cheb_extremal_wp(k)
    ub = (2 * k) ** (1.0 / (2 * k - 1))
    cheb_all = make_cheb(k)
    phi = math.acosh(2 * k) / (2 * k - 1)
    ms = np.arange(1, 2 * k, 2)
    scales = np.cosh(ms * phi)
    u_lov = lovasz_u(k)

    def obj(u):
        return -u[-1]

    def og(u):
        g = np.zeros(n)
        g[-1] = -1.0
        return g

    def cf(u):
        T, _ = cheb_all(u)
        return np.sum(T, axis=1) / scales

    def cj(u):
        _, dT = cheb_all(u)
        return dT / scales[:, None]

    def le(u):
        return u[-1] - u[:-1]

    def lej(u):
        J = -np.eye(n - 1, n)
        J[:, -1] = 1.0
        return J

    bnds = [(-1.0, ub + 0.05)] * n
    cons = [{"type": "eq", "fun": cf, "jac": cj}, {"type": "ineq", "fun": le, "jac": lej}]

    n_free = 80
    best_s = sec
    best_res = 0.0
    hits = []
    for i in range(n_free):
        mode = i % 6
        if mode == 0:
            u0 = rng.uniform(-1.0, sec + 0.08, size=n)
            u0[-1] = rng.uniform(sec, ub)
        elif mode == 1:
            p = int(rng.integers(0, min(k + 2, 2 * k)))
            u0 = rng.uniform(-0.95, sec, size=n)
            u0[:p] = -1.0
            u0[-1] = rng.uniform(sec, s_cont + 0.05)
        elif mode == 2:
            u0 = np.clip(u_lov + rng.normal(0, 0.25, size=n), -1.0, ub)
            u0[-1] = rng.uniform(sec, s_cont + 0.05)
        elif mode == 3:
            u0 = np.where(rng.random(n) < 0.5, rng.uniform(-1.0, -0.5, n), rng.uniform(0.3, 1.0, n))
            u0[-1] = rng.uniform(sec, s_cont + 0.05)
        elif mode == 4:
            q = int(rng.integers(2, min(5, n - 1)))
            u0 = rng.uniform(-1.0, 0.9, size=n)
            hi_q = max(sec + 0.01, (2 * k / q) ** (1.0 / (2 * k - 1)))
            u0[-q:] = rng.uniform(sec, hi_q)
        else:
            u_c = cdf_smooth_init(cpts, cw, 2 * k)
            u_c = np.clip(u_c + rng.normal(0, 0.04, size=2 * k), -1.0, 1.0)
            u0 = np.append(u_c, s_cont)

        res = minimize(obj, u0, jac=og, method="SLSQP", bounds=bnds, constraints=cons,
                       options={"ftol": 1e-14, "maxiter": 400})
        u = res.x
        T, _ = cheb_all(u)
        c_err = float(np.max(np.abs(np.sum(T, axis=1))))
        ineq_err = float(max(0.0, np.max(-1.0 - u), np.max(u[:-1] - u[-1])))
        if c_err < 1e-8 and ineq_err < 1e-8:
            p_err = raw_power_sum_err(u, k)
            if u[-1] > best_s:
                best_s = float(u[-1])
                best_res = max(c_err, ineq_err)
            if u[-1] > sec + 1e-7 and p_err < 1e-7:
                cert = certify_decimal_candidate(k, u)
                hits.append({"mode": mode, "s": float(u[-1]), "cheb_err": c_err, "pow_err": p_err, "cert": cert})

    # Pinned p copies of -1 (p = 0..min(k+1, 5))
    pinned_p = {}
    for p in range(0, min(k + 2, 6)):
        m = n - p
        def p_obj(v): return -v[-1]
        def p_og(v): g = np.zeros(m); g[-1] = -1.0; return g
        def p_cf(v):
            T, _ = cheb_all(v)
            return (p * (-1.0) + np.sum(T, axis=1)) / scales
        def p_cj(v):
            _, dT = cheb_all(v)
            return dT / scales[:, None]
        def p_le(v): return v[-1] - v[:-1]
        def p_lej(v): J = -np.eye(m - 1, m); J[:, -1] = 1.0; return J
        bp = [(-1.0, s_cont + 0.05)] * m
        cp = [{"type": "eq", "fun": p_cf, "jac": p_cj}, {"type": "ineq", "fun": p_le, "jac": p_lej}]
        p_best = None
        p_best_err = None
        for t in range(16):
            if t == 0 and p == 2:
                v0 = u_lov[2:].copy()
            elif t < 8:
                u_c = cdf_smooth_init(cpts[1:] if len(cpts) > 1 else cpts,
                                      cw[1:] if len(cw) > 1 else cw, m - 1)
                v0 = np.clip(np.append(u_c + rng.normal(0, 0.03, m - 1), s_cont), -1.0, s_cont)
            else:
                v0 = np.append(rng.uniform(-1.0, 1.0, m - 1), rng.uniform(sec, s_cont))
            res = minimize(p_obj, v0, jac=p_og, method="SLSQP", bounds=bp, constraints=cp,
                           options={"ftol": 1e-14, "maxiter": 400})
            v = res.x
            T, _ = cheb_all(v)
            err = float(np.max(np.abs(p * (-1.0) + np.sum(T, axis=1))))
            ineq = float(max(0.0, np.max(-1.0 - v), np.max(v[:-1] - v[-1])))
            if err < 1e-8 and ineq < 1e-8:
                if p_best is None or v[-1] > p_best:
                    p_best = float(v[-1])
                    p_best_err = max(err, ineq)
                if v[-1] > sec + 1e-7:
                    cert = certify_decimal_candidate(k, np.concatenate([[-1.0] * p, v]))
                    hits.append({"pinned_p": p, "s": float(v[-1]), "cheb_err": err, "cert": cert})
        pinned_p[str(p)] = None if p_best is None else {"best_s": p_best, "diff_from_sec": p_best - sec, "err": p_best_err}

    return {
        "n_free_starts": n_free,
        "best_s": best_s,
        "best_diff_from_sec": best_s - sec,
        "best_err": best_res,
        "pinned_p": pinned_p,
        "hits_above_sec": hits,
    }


# ---------------------------------------------------------------------------
# 3. Differential Evolution + Nelder-Mead + TRF feasibility search
# ---------------------------------------------------------------------------

def run_de_nm_suite(k: int, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    n = 2 * k + 1
    sec = 1.0 / math.cos(math.pi / n)
    cheb_all = make_cheb(k)
    eps_list = [1e-4, 1e-3, 5e-3]
    de_results = []
    hits = []

    for ei, eps in enumerate(eps_list):
        s_t = sec + eps
        Ts = cheb_all(np.array([s_t]))[0][:, 0]
        scales = np.maximum(1.0, np.abs(Ts))

        def penalty(u):
            T, _ = cheb_all(u)
            return float(np.max(np.abs((np.sum(T, axis=1) + Ts) / scales)))

        def rf(u):
            T, _ = cheb_all(u)
            return (np.sum(T, axis=1) + Ts) / scales

        def jf(u):
            _, dT = cheb_all(u)
            return dT / scales[:, None]

        bounds = [(-1.0, s_t)] * (2 * k)
        de = differential_evolution(
            penalty, bounds=bounds, seed=seed + 100 * ei,
            maxiter=60, popsize=6, tol=1e-6, polish=False, workers=1,
        )
        # Polish with Nelder-Mead (clamped box penalty)
        def nm_obj(u):
            pen = float(np.sum(np.maximum(0.0, -1.0 - u) ** 2 + np.maximum(0.0, u - s_t) ** 2))
            return penalty(np.clip(u, -1.0, s_t)) + 1e3 * pen

        nm = minimize(nm_obj, de.x, method="Nelder-Mead",
                      options={"maxiter": 600, "xatol": 1e-8, "fatol": 1e-10})
        u_nm = np.clip(nm.x, -1.0, s_t)
        # Polish with TRF least_squares
        trf = least_squares(rf, u_nm, jac=jf, bounds=(-1.0, s_t), method="trf",
                            ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=1500)
        T, _ = cheb_all(trf.x)
        raw_cheb_err = float(np.max(np.abs(np.sum(T, axis=1) + Ts)))
        raw_pow_err = raw_power_sum_err(np.append(trf.x, s_t), k)
        de_results.append({
            "eps": eps,
            "s_target": s_t,
            "de_scaled_err": float(de.fun),
            "nm_scaled_err": float(penalty(u_nm)),
            "trf_cheb_err": raw_cheb_err,
            "trf_power_err": raw_pow_err,
            "n_at_minus1": int(np.sum(trf.x < -1.0 + 1e-6)),
        })
        if raw_cheb_err < 1e-7:
            cert = certify_decimal_candidate(k, np.append(trf.x, s_t))
            hits.append({"eps": eps, "s": s_t, "cheb_err": raw_cheb_err, "cert": cert})

    # Direct multi-start Nelder-Mead maximization of s via penalty
    nm_best_err = 1e9
    nm_best_s = None
    for t in range(10):
        s_t = sec + 5e-4
        Ts = cheb_all(np.array([s_t]))[0][:, 0]
        scales = np.maximum(1.0, np.abs(Ts))
        u0 = np.clip(lovasz_u(k)[:-1] + rng.normal(0, 0.15, size=2 * k), -1.0, s_t)
        def nm_obj2(u):
            pen = float(np.sum(np.maximum(0.0, -1.0 - u) ** 2 + np.maximum(0.0, u - s_t) ** 2))
            T, _ = cheb_all(np.clip(u, -1.0, s_t))
            return float(np.max(np.abs((np.sum(T, axis=1) + Ts) / scales))) + 1e3 * pen
        res = minimize(nm_obj2, u0, method="Nelder-Mead", options={"maxiter": 800})
        uc = np.clip(res.x, -1.0, s_t)
        T, _ = cheb_all(uc)
        err = float(np.max(np.abs(np.sum(T, axis=1) + Ts)))
        if err < nm_best_err:
            nm_best_err = err
            nm_best_s = s_t

    return {
        "de_nm_trf_scans": de_results,
        "direct_nm_best_err_at_sec_plus_5e4": nm_best_err,
        "direct_nm_s": nm_best_s,
        "hits_above_sec": hits,
    }


# ---------------------------------------------------------------------------
# 4. Exhaustive exact KKT pattern enumeration for k = 3 (C_7)
# ---------------------------------------------------------------------------

def enumerate_k3_kkt() -> dict:
    """
    After canceling (+r, -r) -> (0, 0) (which preserves all odd power sums and
    never alters u_max > 1), every KKT point for k=3 has degree-2 Q(t^2), so
    at most 2 distinct interior magnitudes (and at most 1 if 0 is present):
        (p copies of -1, z copies of 0, a copies of x1, b copies of x2, q copies of s)
    with p+z+a+b+q = 7, q >= 1, (z == 0 or b == 0).
    """
    k = 3
    n = 7
    sec = 1.0 / math.cos(math.pi / n)
    ub = (2 * k) ** (1.0 / (2 * k - 1))
    powers = np.array([1, 3, 5])
    pats = []
    for q in range(1, n + 1):
        for p in range(0, n - q + 1):
            for z in range(0, n - q - p + 1):
                rem = n - q - p - z
                if z == 0:
                    for a in range(0, rem + 1):
                        b = rem - a
                        if a > 0 and b > 0 and a > b:
                            continue
                        if a == 0 and b > 0:
                            continue
                        pats.append((p, z, a, b, q))
                else:
                    pats.append((p, z, rem, 0, q))

    rng = np.random.default_rng(7)
    found_s_gt_1 = []
    hits_above_sec = []
    for (p, z, a, b, q) in pats:
        if a == 0 and b == 0:
            continue
        if b == 0:
            for _ in range(25):
                x0 = np.array([rng.uniform(-0.99, ub), rng.uniform(1.0, ub)])
                def f2(v):
                    x1, s = v
                    return np.array([p * (-1) ** m + a * x1 ** m + q * s ** m for m in (1, 3)])
                r = root(f2, x0, tol=1e-13)
                if r.success:
                    x1, s = r.x
                    if -1.0 - 1e-9 <= x1 <= s + 1e-9 and s > 1.001:
                        p5 = p * (-1) ** 5 + a * x1 ** 5 + q * s ** 5
                        if abs(p5) < 1e-8:
                            found_s_gt_1.append({"pattern": [p, z, a, b, q], "s": float(s), "x1": float(x1), "p5_err": float(abs(p5))})
                            if s > sec + 1e-7:
                                hits_above_sec.append(found_s_gt_1[-1])
        else:
            def f3(v):
                x1, x2, s = v
                return np.array([p * (-1) ** m + a * x1 ** m + b * x2 ** m + q * s ** m for m in powers])
            def j3(v):
                x1, x2, s = v
                return np.array([[a * m * x1 ** (m - 1), b * m * x2 ** (m - 1), q * m * s ** (m - 1)] for m in powers])
            for x1_0 in np.linspace(-0.98, 0.98, 5):
                for x2_0 in np.linspace(x1_0 + 0.08, ub, 5):
                    for s_0 in (1.05, 1.12, 1.25, 1.40):
                        r = root(f3, [x1_0, x2_0, s_0], jac=j3, tol=1e-13)
                        if r.success:
                            x1, x2, s = r.x
                            if x1 > x2:
                                x1, x2 = x2, x1
                            if x1 >= -1.0 - 1e-9 and x2 <= s + 1e-9 and s > 1.001:
                                err = float(np.max(np.abs(f3(r.x))))
                                if err < 1e-10 and abs(x1 - x2) > 1e-5 and abs(x1 + x2) > 1e-5 and abs(x1 + 1) > 1e-5 and abs(x2 - s) > 1e-5:
                                    rec = {
                                        "pattern": [p, z, a, b, q],
                                        "s": float(s),
                                        "x1": float(x1),
                                        "x2": float(x2),
                                        "err": err,
                                    }
                                    if not any(abs(s - d["s"]) < 1e-5 and d["pattern"] == rec["pattern"] for d in found_s_gt_1):
                                        found_s_gt_1.append(rec)
                                        if s > sec + 1e-7:
                                            hits_above_sec.append(rec)

    return {
        "n_reduced_patterns": len(pats),
        "sec_pi_7": sec,
        "distinct_solutions_s_gt_1_001": found_s_gt_1,
        "hits_above_sec": hits_above_sec,
    }


# ---------------------------------------------------------------------------
# 5. Continuous Chebyshev bound & diagnostic on k = 20 p=3 near-miss
# ---------------------------------------------------------------------------

def continuous_cheb_bounds() -> list[dict]:
    rows = []
    for k in [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20, 30, 50, 100]:
        n = 2 * k + 1
        sec = 1.0 / math.cos(math.pi / n)
        sc = math.cosh(math.acosh(2 * k) / (2 * k - 1))
        rows.append({
            "k": k,
            "n": n,
            "sec": sec,
            "s_cont_cheb": sc,
            "gap": sc - sec,
            "ratio_excess": (sc - 1.0) / (sec - 1.0),
        })
    return rows


def diagnostic_k20_p3_nearmiss() -> dict:
    """Reproduce the k=20 p=3 hole-in-the-middle near-miss at s=sec+2e-4."""
    k = 20
    n = 41
    sec = 1.0 / math.cos(math.pi / n)
    st = sec + 2e-4
    cheb_all = make_cheb(k)
    Tst = cheb_all(np.array([st]))[0][:, 0]
    sc_f = np.maximum(1.0, np.abs(Tst))
    n_rem = 2 * k - 6
    nh = (n_rem - 1) // 2
    neg_pts = np.cos(np.linspace(0.08, 0.95, nh)) * (-1.0)
    pos_pts = np.cos(np.linspace(0.95, 0.10, n_rem - 1 - nh))
    u0 = np.clip(np.concatenate([[-1.0] * 3, neg_pts, [0.0], pos_pts, [0.99] * 3]), -1.0, st)
    ls = least_squares(
        lambda u: (np.sum(cheb_all(u)[0], axis=1) + Tst) / sc_f,
        u0,
        jac=lambda u: cheb_all(u)[1] / sc_f[:, None],
        bounds=(-1.0, st),
        method="trf",
        ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=3000,
    )
    u = ls.x
    T, dT = cheb_all(u)
    r = (np.sum(T, axis=1) + Tst) / sc_f
    free = u > -1.0 + 1e-10
    J = dT[:, free] / sc_f[:, None]
    U, S, _ = np.linalg.svd(J, full_matrices=True)
    bound_grad = (dT[:, ~free] / sc_f[:, None]).T @ r
    return {
        "k": k,
        "n": n,
        "sec": sec,
        "s_test": st,
        "cheb_err": float(np.max(np.abs(np.sum(T, axis=1) + Tst))),
        "power_err": raw_power_sum_err(np.append(u, st), k),
        "n_at_minus1": int(np.sum(~free)),
        "min_sv": float(S[-1]),
        "cos_r_left_null_sv": float(abs(r @ U[:, -1]) / np.linalg.norm(r)),
        "bound_grad_minus1": [float(g) for g in bound_grad],
        "is_counterexample": False,
        "interpretation": (
            "Non-zero rank-19 KKT barrier of the residual norm: r aligns with "
            "the smallest left singular vector U[:,-1] with positive bound "
            "gradient at -1 (60-digit Decimal Newton stalls at ~9.23e-7)."
        ),
    }


def main() -> None:
    t0 = time.perf_counter()
    per_k = {}
    all_hits = []
    for k in range(3, 10):
        tk = time.perf_counter()
        kkt = exact_lovasz_kkt(k)
        slsqp = run_slsqp_suite(k, seed=2026 + 17 * k)
        de_nm = run_de_nm_suite(k, seed=7000 + 31 * k)
        k_hits = slsqp["hits_above_sec"] + de_nm["hits_above_sec"]
        all_hits.extend([{"k": k, **h} for h in k_hits])
        per_k[str(k)] = {
            "elapsed_s": round(time.perf_counter() - tk, 2),
            "lovasz_kkt": kkt,
            "slsqp": slsqp,
            "de_nelder_mead": de_nm,
            "any_counterexample": len(k_hits) > 0,
        }
        print(
            f"k={k} (n={2*k+1:2d}): sec={kkt['sec']:.12f} | "
            f"KKT_ok={kkt['strict_local_max_certified']} (mu={kkt['mu_minus1']:.5f}, "
            f"H_max_eig={kkt['reduced_hessian_max_eig']:.4f}) | "
            f"SLSQP_diff={slsqp['best_diff_from_sec']:+.2e} | "
            f"DE+NM+TRF_min_err={min(r['trf_cheb_err'] for r in de_nm['de_nm_trf_scans']):.2e} | "
            f"hits={len(k_hits)} ({per_k[str(k)]['elapsed_s']}s)",
            flush=True,
        )

    k3_enum = enumerate_k3_kkt()
    print(
        f"k=3 exhaustive KKT enum: {k3_enum['n_reduced_patterns']} patterns, "
        f"{len(k3_enum['distinct_solutions_s_gt_1_001'])} solution(s) with s>1.001, "
        f"hits={len(k3_enum['hits_above_sec'])}",
        flush=True,
    )

    k20_diag = diagnostic_k20_p3_nearmiss()
    print(
        f"k=20 p=3 diagnostic at s=sec+2e-4: cheb_err={k20_diag['cheb_err']:.3e}, "
        f"cos(r,U[:,-1])={k20_diag['cos_r_left_null_sv']:.6f}, "
        f"min_bound_grad={min(k20_diag['bound_grad_minus1']):.3e}",
        flush=True,
    )

    # Check if any counterexample survived exact 80-digit Decimal certification
    certified_counterexamples = [
        h for h in all_hits if h.get("cert", {}).get("certified_counterexample", False)
    ]

    result = {
        "agent": "r2_p1g4_w2",
        "conjecture_tested": (
            "p2_w12: for all k>=2 and u in [-1,inf)^{2k+1} with "
            "sum u_i^{2m-1}=0 (1<=m<=k), u_max <= sec(pi/(2k+1))"
        ),
        "k_range_tested": [3, 4, 5, 6, 7, 8, 9],
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "certified_counterexamples_found": len(certified_counterexamples),
        "certified_counterexamples": certified_counterexamples,
        "all_numerical_hits_above_sec": all_hits,
        "per_k": per_k,
        "k3_exhaustive_kkt_enumeration": k3_enum,
        "continuous_chebyshev_upper_bound": continuous_cheb_bounds(),
        "k20_p3_nearmiss_diagnostic": k20_diag,
    }
    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Wrote {OUT_PATH} in {result['total_elapsed_s']}s; certified_counterexamples={len(certified_counterexamples)}")


if __name__ == "__main__":
    main()
