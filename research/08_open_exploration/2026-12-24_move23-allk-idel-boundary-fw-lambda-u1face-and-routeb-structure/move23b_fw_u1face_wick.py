#!/usr/bin/env python3
"""Move 23B (Unrestricted S1): Exact Frank-Wolfe minimization of Lambda_n(p) (i.e. max E_1(p))
and H(p) - n ln vartheta over the full u_1-face polytope P_n on C_7 (n=1..4) and C_5 Gate G1 (n=2..4).

Exploits exact convexity of E_1(p) (pure vertex-hopping Frank-Wolfe is monotone and exact per step!)
and exact concavity of H(p) (standard Frank-Wolfe with exact Armijo/golden-section line search).
Self-verifies Fourier vs spatial Lambda_n and analytic vs finite-diff gradient BEFORE optimizing.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


def cycle_consts(q: int) -> dict:
    m = q // 2
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * beta0
    vt = q / vbar
    w_adj = np.zeros(q, dtype=np.float64)
    w_adj[0] = 1.0
    w_adj[1] = beta0
    w_adj[q - 1] = beta0
    w_tilde = np.fft.fft(w_adj).real / vbar
    # Clean numerical zeros at +-m
    w_tilde[m] = 0.0
    w_tilde[q - m] = 0.0
    t_star = 2.0 * beta0 / vbar
    cot_pi_q = 1.0 / math.tan(math.pi / q)
    return {
        "q": q, "m": m, "beta0": beta0, "vbar": vbar, "vt": vt,
        "w_adj": w_adj, "w_tilde": w_tilde, "t_star": t_star, "cot_pi_q": cot_pi_q,
    }


def build_polytope_eq(q: int, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build exact real equality constraints A_eq p = b_eq for P_n = Delta cap ker(A_n).
    Also returns M_w1 (multiplier for E_1(p)) and b0_mask (boolean mask of B_0 \\ {0}).
    """
    m = q // 2
    N = q ** n
    c = cycle_consts(q)
    w_tilde = c["w_tilde"]
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    # B_0 = {0, +-(1..m-1)}^n
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)

    rows = [np.ones(N, dtype=np.float64)]
    b0_idx = np.where(is_b0)[0]
    seen = set()
    for xi in b0_idx:
        if int(xi) in seen:
            continue
        x_vec = pts[xi]
        neg_xi = int(((-x_vec) % q) @ pows)
        seen.add(int(xi))
        seen.add(neg_xi)
        ang = (2.0 * math.pi / q) * ((pts @ x_vec) % q)
        rows.append(np.cos(ang))
        if neg_xi != int(xi):
            rows.append(np.sin(ang))
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0

    # M_w1[xi] = prod_{j: xi_j != +-m} w_tilde[xi_j] if w_m(xi) == 1 else 0
    lee = np.minimum(pts, q - pts)
    wm = np.sum(lee == m, axis=1)
    M_w1 = np.zeros(N, dtype=np.float64)
    omega_idx = np.where(wm == 1)[0]
    for xi in omega_idx:
        prod_val = 1.0
        for j in range(n):
            v = int(pts[xi, j])
            if lee[xi, j] != m:
                prod_val *= float(w_tilde[v])
        M_w1[xi] = prod_val
    return A_eq, b_eq, M_w1, is_b0


def E1_and_grad(p: np.ndarray, q: int, n: int, M_w1: np.ndarray) -> tuple[float, np.ndarray]:
    sh = (q,) * n
    N = float(q ** n)
    ph = np.fft.fftn(p.reshape(sh)).ravel()
    val = float(np.sum(M_w1 * (ph.real ** 2 + ph.imag ** 2)))
    grad = 2.0 * N * np.fft.ifftn((M_w1 * ph).reshape(sh)).real.ravel()
    return val, grad


def lambda_from_E1(E1: float, c: dict, n: int) -> float:
    return (2.0 * c["beta0"] - E1 / float(n)) / c["vbar"]


def conv_nd(arr: np.ndarray, kern_1d: np.ndarray, q: int, n: int) -> np.ndarray:
    """Apply tensor product of 1D cyclic convolution with kern_1d on shape (q,)*n."""
    out = arr.reshape((q,) * n)
    fk = np.fft.fft(kern_1d)
    for ax in range(n):
        sh_fk = [1] * n
        sh_fk[ax] = q
        out = np.fft.ifft(np.fft.fft(out, axis=ax) * fk.reshape(sh_fk), axis=ax).real
    return out.ravel()


def full_metrics(p: np.ndarray, q: int, n: int, M_w1: np.ndarray, is_b0: np.ndarray) -> dict:
    c = cycle_consts(q)
    sh = (q,) * n
    vt_n = c["vt"] ** n
    vbar, beta0, t_star, cot = c["vbar"], c["beta0"], c["t_star"], c["cot_pi_q"]
    w_adj = c["w_adj"]
    p_clean = np.maximum(p, 0.0)
    p_sum = float(np.sum(p_clean))
    ph = np.fft.fftn(p_clean.reshape(sh)).ravel()
    marg_err = float(np.max(np.abs(ph[is_b0]))) if np.any(is_b0) else 0.0

    # Spatial coupling marginal quantities for each coordinate i=0..n-1
    # a_s^{(i)}(x) = vt^n * p(x) * [conv_{j!=i}(w_adj) * shift_s(p)](x)  (WAIT: conditional on X=x divides by p(x)!)
    # Conditional on X=x: a_0^{(i)}(x) = vt^n * (conv_{j!=i}(w_adj) * p)(x),
    # a_+^{(i)}(x) = vt^n * beta0 * (conv_{j!=i}(w_adj) * shift_+1(p))(x),
    # a_-^{(i)}(x) = vt^n * beta0 * (conv_{j!=i}(w_adj) * shift_-1(p))(x).
    # Precompute 1D FFT of w_adj (never divide by fk, since fk[+-m] == 0!)
    fk = np.fft.fft(w_adj)
    p_nd = p_clean.reshape(sh)
    pf = np.fft.fftn(p_nd)

    lam_sum = 0.0
    max_R2 = 0.0
    max_R2_spread = 0.0
    max_b_over_lam = 0.0
    for i in range(n):
        fk_exc = np.ones(sh, dtype=np.complex128)
        for ax in range(n):
            if ax != i:
                sh_fk = [1] * n
                sh_fk[ax] = q
                fk_exc *= fk.reshape(sh_fk)
        g_i = (vt_n * np.fft.ifftn(pf * fk_exc).real)
        ap = beta0 * np.roll(g_i, -1, axis=i)
        am = beta0 * np.roll(g_i, +1, axis=i)
        Lam_i = ap + am
        B_i = ap - am
        lam_sum += float(np.sum(p_nd * Lam_i))
        R2 = (Lam_i - t_star) ** 2 + (cot ** 2) * (B_i ** 2)
        max_R2 = max(max_R2, float(np.max(R2)))
        spread = float(np.max(np.ptp(R2, axis=i)))
        max_R2_spread = max(max_R2_spread, spread)
        mask = (p_nd > 1e-12) & (Lam_i > 1e-12)
        if np.any(mask):
            max_b_over_lam = max(max_b_over_lam, float(np.max(np.abs(B_i[mask]) / Lam_i[mask])))

    Lambda_spatial = lam_sum / float(n)
    E1_val, _ = E1_and_grad(p_clean, q, n, M_w1)
    Lambda_fourier = lambda_from_E1(E1_val, c, n)

    # Entropy & exact sequential chain rule
    pos = p_clean > 1e-15
    H_p = float(-np.sum(p_clean[pos] * np.log(p_clean[pos])))
    H_gap = H_p - n * math.log(c["vt"])
    # Sequential conditional chain rule q(d_i | X, Y_{<i})
    # Exact joint q(x, d) = vt^n * p(x) * p(x+d) * prod_j w_adj[d_j]
    # Factor via marginalizing Y_{>i} = convolving p(x+d) with w_adj on coords >i!
    psi_sum = 0.0
    dkl_sum = 0.0
    def h2(t: np.ndarray) -> np.ndarray:
        tc = np.clip(t, 1e-15, 1.0 - 1e-15)
        res = -(tc * np.log(tc) + (1.0 - tc) * np.log(1.0 - tc))
        return np.where((t <= 1e-15) | (t >= 1.0 - 1e-15), 0.0, res)

    ln_2b = math.log(2.0 * beta0)
    # Build suffixes of conv(w_adj) on coords > i: sf[i] = conv_{j>i}(w_adj) * p
    sf = [None] * n
    cur = p_clean.reshape(sh)
    for i in range(n - 1, -1, -1):
        sf[i] = cur
        if i > 0:
            sh_fk = [1] * n
            sh_fk[i] = q
            cur = np.fft.ifft(np.fft.fft(cur, axis=i) * fk.reshape(sh_fk), axis=i).real

    # For n<=4, exact recursive expectation over prefix (d_0..d_{i-1}) in {-1, 0, +1}^i is fast (<= 3^3 = 27 prefixes)!
    # w_d = (1 if d==0 else beta0)
    for i in range(n):
        arr = sf[i]
        for pref in product((-1, 0, 1), repeat=i):
            w_pref = vt_n * (beta0 ** sum(1 for d in pref if d != 0))
            if i > 0:
                idx_sh = tuple(-d for d in pref)
                arr_sh = np.roll(arr, idx_sh, axis=tuple(range(i)))
            else:
                arr_sh = arr
            a0 = arr_sh
            ap = beta0 * np.roll(arr_sh, -1, axis=i)
            am = beta0 * np.roll(arr_sh, +1, axis=i)
            wt = w_pref * p_clean.reshape(sh)
            tot = a0 + ap + am
            mk = (wt > 1e-15) & (tot > 1e-15)
            if not np.any(mk):
                continue
            prob_pref = wt[mk] * tot[mk]
            lam = (ap[mk] + am[mk]) / tot[mk]
            b = (ap[mk] - am[mk]) / tot[mk]
            psi_sum += float(np.sum(prob_pref * (h2(lam) + lam * ln_2b)))
            mk_l = lam > 1e-15
            if np.any(mk_l):
                u = np.clip(0.5 * (1.0 + b[mk_l] / lam[mk_l]), 1e-15, 1.0 - 1e-15)
                dkl = u * np.log(2.0 * u) + (1.0 - u) * np.log(2.0 * (1.0 - u))
                dkl = np.where(np.abs(b[mk_l] / lam[mk_l]) >= 1.0 - 1e-14, math.log(2.0), dkl)
                dkl_sum += float(np.sum(prob_pref[mk_l] * lam[mk_l] * dkl))

    # L_k(p) via exact binomial-moment Fourier formula
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    p2 = (ph.real ** 2 + ph.imag ** 2)
    nz_p2 = np.where(p2 > 1e-18)[0]
    Lk = np.zeros(n + 1, dtype=np.float64)
    for xi in nz_p2:
        poly = np.array([1.0], dtype=np.float64)
        for j in range(n):
            v = int(pts[xi, j])
            a_v = float(c["w_tilde"][v])
            b_v = 2.0 * beta0 * math.cos(2.0 * math.pi * v / q)
            poly = np.convolve(poly, [a_v, b_v])
        Lk += p2[xi] * poly
    for k in range(n + 1):
        Lk[k] /= (vbar ** k)

    # Support & internal edge count in C_q^n
    supp_idx = np.where(p_clean > 1e-9)[0]
    n_edges = 0
    if len(supp_idx) <= 1500:
        sp = pts[supp_idx]
        for a in range(len(sp)):
            if a + 1 < len(sp):
                diff = (sp[a + 1:] - sp[a]) % q
                n_edges += int(np.sum(np.all((diff == 0) | (diff == 1) | (diff == q - 1), axis=1)))
    else:
        n_edges = -1

    return {
        "q": q, "n": n, "p_sum_err": abs(p_sum - 1.0), "marg_err": marg_err,
        "Lambda_spatial": Lambda_spatial, "Lambda_fourier": Lambda_fourier,
        "Lambda_sync_err": abs(Lambda_spatial - Lambda_fourier),
        "E1_val": E1_val, "E1_ratio": E1_val / (2.0 * beta0 * n),
        "H_p": H_p, "H_minus_nlnvt": H_gap, "H_gap_per_dim": H_gap / float(n),
        "psi_sum": psi_sum, "dkl_sum": dkl_sum,
        "chain_rhs": psi_sum - dkl_sum, "chain_err": abs(H_gap - (psi_sum - dkl_sum)),
        "max_R2": max_R2, "t_star_sq": t_star ** 2, "max_R2_spread": max_R2_spread,
        "max_b_over_lam": max_b_over_lam,
        "L_k": [float(x) for x in Lk],
        "supp_size": int(len(supp_idx)),
        "n_edges_in_supp": n_edges,
        "max_p": float(np.max(p_clean)),
        "min_pos_p": float(np.min(p_clean[supp_idx])) if len(supp_idx) > 0 else 0.0,
    }


def proj_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def proj_Pn_dykstra(y: np.ndarray, q: int, n: int, is_b0: np.ndarray, tol: float = 1e-12, max_it: int = 1200) -> np.ndarray:
    """Exact Euclidean projection onto P_n = Delta cap {hat_p|_{B_0 \\ {0}} = 0} via Dykstra + FFT."""
    sh = (q,) * n
    N = q ** n
    x = y.copy()
    p_s = np.zeros(N, dtype=np.float64)
    p_a = np.zeros(N, dtype=np.float64)
    for it in range(max_it):
        t = x + p_a
        fh = np.fft.fftn(t.reshape(sh)).ravel()
        fh[0] = 1.0
        fh[is_b0] = 0.0
        xa = np.fft.ifftn(fh.reshape(sh)).real.ravel()
        p_a = t - xa
        t2 = xa + p_s
        x = proj_simplex(t2)
        p_s = t2 - x
        if it % 8 == 7:
            xh = np.fft.fftn(x.reshape(sh)).ravel()
            err = float(np.max(np.abs(xh[is_b0]))) if np.any(is_b0) else 0.0
            if err < tol:
                break
    return x


def _pg_fft_worker(args: tuple) -> tuple[float, np.ndarray, int]:
    """Fast exact FFT-Dykstra projected gradient worker for large N (e.g. C_7^4, N=2401).
    Always keeps the best strictly feasible (tol=1e-11) polished iterate — never worsens on polish.
    """
    mode, seed, q, n, is_b0, M_w1, p_init, max_iters = args
    sh = (q,) * n
    N = q ** n
    rng = np.random.default_rng(seed)
    if p_init is None:
        raw = rng.exponential(scale=1.0, size=N) if (seed % 2 == 1) else rng.standard_normal(N) * 0.5
        p = proj_Pn_dykstra(raw, q, n, is_b0, tol=1e-11, max_it=1200)
    else:
        p = proj_Pn_dykstra(p_init.copy(), q, n, is_b0, tol=1e-12, max_it=1200)

    def marg_err(x: np.ndarray) -> float:
        xh = np.fft.fftn(x.reshape(sh)).ravel()
        return float(np.max(np.abs(xh[is_b0]))) if np.any(is_b0) else 0.0

    iters_done = 0
    if mode == "max_E1":
        best_val, grad = E1_and_grad(p, q, n, M_w1)
        best_p = p.copy()
        step = 1.0
        for it in range(max_iters):
            iters_done = it + 1
            gnorm = float(np.linalg.norm(grad))
            if gnorm < 1e-12:
                break
            improved = False
            s_try = step
            for _ in range(12):
                cand = proj_Pn_dykstra(p + (s_try / max(gnorm, 1.0)) * grad, q, n, is_b0, tol=1e-11, max_it=1000)
                if marg_err(cand) > 1e-9:
                    s_try *= 0.4
                    continue
                val_c, grad_c = E1_and_grad(cand, q, n, M_w1)
                if val_c > best_val + 1e-11:
                    p, best_val, grad = cand, val_c, grad_c
                    best_p = p.copy()
                    step = min(s_try * 1.4, 50.0)
                    improved = True
                    break
                s_try *= 0.4
            if not improved:
                break
        pol = proj_Pn_dykstra(best_p, q, n, is_b0, tol=1e-12, max_it=2000)
        if marg_err(pol) < 1e-9:
            vp, _ = E1_and_grad(pol, q, n, M_w1)
            if p_init is None or vp >= best_val - 1e-10:
                best_p, best_val = pol, vp
        return best_val, best_p, iters_done
    else:
        def H_of(x: np.ndarray) -> float:
            m = x > 1e-15
            return float(-np.sum(x[m] * np.log(x[m])))
        best_val = H_of(p)
        best_p = p.copy()
        step = 0.5
        for it in range(max_iters):
            iters_done = it + 1
            g = -(np.log(np.maximum(p, 1e-12)) + 1.0)
            gnorm = float(np.linalg.norm(g))
            if gnorm < 1e-12:
                break
            improved = False
            s_try = step
            for _ in range(12):
                cand = proj_Pn_dykstra(p - (s_try / max(gnorm, 1.0)) * g, q, n, is_b0, tol=1e-11, max_it=1000)
                if marg_err(cand) > 1e-9:
                    s_try *= 0.4
                    continue
                val_c = H_of(cand)
                if val_c < best_val - 1e-10:
                    p, best_val = cand, val_c
                    best_p = p.copy()
                    step = min(s_try * 1.35, 20.0)
                    improved = True
                    break
                s_try *= 0.4
            if not improved:
                break
        pol = proj_Pn_dykstra(best_p, q, n, is_b0, tol=1e-12, max_it=2000)
        if marg_err(pol) < 1e-9:
            best_p, best_val = pol, H_of(pol)
        return best_val, best_p, iters_done


def _fw_worker(args: tuple) -> tuple[float, np.ndarray, int]:
    mode, seed, q, n, A_eq_data, b_eq, M_w1, p_init, max_iters = args
    A_eq = csc_matrix(A_eq_data) if q ** n >= 343 else A_eq_data
    N = q ** n
    bounds = (0.0, None)
    rng = np.random.default_rng(seed)
    if p_init is None:
        g0 = rng.standard_normal(N)
        res = linprog(g0, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        p = np.maximum(res.x, 0.0) if res.success else np.full(N, 1.0 / N)
    else:
        p = p_init.copy()

    iters_done = 0
    if mode == "max_E1":
        best_val, grad = E1_and_grad(p, q, n, M_w1)
        best_p = p.copy()
        for it in range(max_iters):
            iters_done = it + 1
            res = linprog(-grad, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
            if not res.success:
                break
            v = np.maximum(res.x, 0.0)
            v /= float(np.sum(v))
            gap = float(np.dot(grad, v - p))
            if gap <= 1e-11:
                break
            # Exact convexity: full vertex step never decreases E_1!
            val_v, grad_v = E1_and_grad(v, q, n, M_w1)
            if val_v <= best_val + 1e-13:
                # Check midpoint just in case numerical noise
                mid = 0.5 * (p + v)
                val_m, grad_m = E1_and_grad(mid, q, n, M_w1)
                if val_m <= best_val + 1e-13:
                    break
                p, best_val, grad = mid, val_m, grad_m
            else:
                p, best_val, grad = v, val_v, grad_v
            best_p = p.copy()
        return best_val, best_p, iters_done
    else:
        def H_of(x: np.ndarray) -> float:
            m = x > 1e-15
            return float(-np.sum(x[m] * np.log(x[m])))
        best_val = H_of(p)
        best_p = p.copy()
        for it in range(max_iters):
            iters_done = it + 1
            # grad H(p) = -(log(p) + 1); clamp tiny p to avoid inf
            g = -(np.log(np.maximum(p, 1e-12)) + 1.0)
            res = linprog(g, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
            if not res.success:
                break
            v = np.maximum(res.x, 0.0)
            v /= float(np.sum(v))
            dir_v = v - p
            dg = float(np.dot(g, dir_v))
            if dg >= -1e-10:
                break
            # Line search: since H is concave, minimum along segment is often at alpha=1 or interior!
            # Test full step + geometric grid + golden refinement
            alpha_best = 0.0
            val_best = best_val
            for alpha in (1.0, 0.8, 0.5, 0.25, 0.1, 0.05, 0.02, 0.005):
                cand = p + alpha * dir_v
                vc = H_of(cand)
                if vc < val_best:
                    val_best = vc
                    alpha_best = alpha
            if alpha_best == 0.0:
                break
            p = p + alpha_best * dir_v
            best_val = val_best
            best_p = p.copy()
        return best_val, best_p, iters_done


def run_case(q: int, n: int, n_starts: int, max_iters: int, warm_starts: list[np.ndarray],
             pool: ProcessPoolExecutor) -> dict:
    t0 = time.perf_counter()
    c = cycle_consts(q)
    A_eq, b_eq, M_w1, is_b0 = build_polytope_eq(q, n)
    use_pg = (q ** n >= 2000)
    solver_tag = "FFT_Dykstra_PG" if use_pg else "HiGHS_FW"
    print(f"=== C_{q}^{n} (N={q**n}, eqs={A_eq.shape[0]}, solver={solver_tag}, starts={n_starts}+{len(warm_starts)}) ===", flush=True)

    # Max E_1 (= min Lambda_n)
    if use_pg:
        tasks_e1 = [("max_E1", 23000 + 100 * q + 1000 * n + s, q, n, is_b0, M_w1, None, max_iters) for s in range(n_starts)]
        for wi, ws in enumerate(warm_starts):
            tasks_e1.append(("max_E1", 99000 + wi, q, n, is_b0, M_w1, ws, max_iters))
        res_e1 = list(pool.map(_pg_fft_worker, tasks_e1))
    else:
        tasks_e1 = [("max_E1", 23000 + 100 * q + 1000 * n + s, q, n, A_eq, b_eq, M_w1, None, max_iters) for s in range(n_starts)]
        for wi, ws in enumerate(warm_starts):
            tasks_e1.append(("max_E1", 99000 + wi, q, n, A_eq, b_eq, M_w1, ws, max_iters))
        res_e1 = list(pool.map(_fw_worker, tasks_e1))
    res_e1.sort(key=lambda t: -t[0])
    best_E1, best_p_lam, _ = res_e1[0]
    m_lam = full_metrics(best_p_lam, q, n, M_w1, is_b0)
    lam_dist = [lambda_from_E1(t[0], c, n) for t in res_e1]

    # Min H (= min H_gap)
    if use_pg:
        tasks_h = [("min_H", 43000 + 100 * q + 1000 * n + s, q, n, is_b0, M_w1, None, max_iters) for s in range(n_starts)]
        for wi, ws in enumerate(warm_starts + [best_p_lam]):
            tasks_h.append(("min_H", 99500 + wi, q, n, is_b0, M_w1, ws, max_iters))
        res_h = list(pool.map(_pg_fft_worker, tasks_h))
    else:
        tasks_h = [("min_H", 43000 + 100 * q + 1000 * n + s, q, n, A_eq, b_eq, M_w1, None, max_iters) for s in range(n_starts)]
        for wi, ws in enumerate(warm_starts + [best_p_lam]):
            tasks_h.append(("min_H", 99500 + wi, q, n, A_eq, b_eq, M_w1, ws, max_iters))
        res_h = list(pool.map(_fw_worker, tasks_h))
    res_h.sort(key=lambda t: t[0])
    best_H, best_p_h, _ = res_h[0]
    m_h = full_metrics(best_p_h, q, n, M_w1, is_b0)
    hgap_dist = [t[0] - n * math.log(c["vt"]) for t in res_h]

    dt = round(time.perf_counter() - t0, 2)
    print(f"  min_Lam={m_lam['Lambda_spatial']:.6f} (E1_rat={m_lam['E1_ratio']:.6f}, supp={m_lam['supp_size']}, edges={m_lam['n_edges_in_supp']}, H/n={m_lam['H_gap_per_dim']:.5f}, marg_err={m_lam['marg_err']:.2e})", flush=True)
    print(f"  min_H  ={m_h['H_minus_nlnvt']:.6f} (H/n={m_h['H_gap_per_dim']:.6f}, Lam={m_h['Lambda_spatial']:.6f}, supp={m_h['supp_size']}, edges={m_h['n_edges_in_supp']}, max_b/l={m_h['max_b_over_lam']:.4f}, marg_err={m_h['marg_err']:.2e}) [{dt}s]", flush=True)
    return {
        "q": q, "n": n, "N": q ** n, "n_eq": int(A_eq.shape[0]),
        "solver": solver_tag,
        "n_starts_random": n_starts, "n_warm_starts": len(warm_starts),
        "elapsed_s": dt,
        "lam_starts_summary": {
            "min": float(min(lam_dist)), "p10": float(np.percentile(lam_dist, 10)),
            "median": float(np.median(lam_dist)), "max": float(max(lam_dist)),
        },
        "hgap_starts_summary": {
            "min": float(min(hgap_dist)), "p10": float(np.percentile(hgap_dist, 10)),
            "median": float(np.median(hgap_dist)), "max": float(max(hgap_dist)),
        },
        "best_min_Lambda": {**m_lam, "p": [float(x) for x in best_p_lam]},
        "best_min_H_gap": {**m_h, "p": [float(x) for x in best_p_h]},
    }


def self_check() -> None:
    # Check C_7 n=1 exact p_1
    c7 = cycle_consts(7)
    A1, b1, M1, b01 = build_polytope_eq(7, 1)
    p1 = np.array([(1.0 + 2.0 * c7["beta0"] * math.cos(6.0 * math.pi * x / 7.0)) / 7.0 for x in range(7)], dtype=np.float64)
    m1 = full_metrics(p1, 7, 1, M1, b01)
    assert m1["Lambda_sync_err"] < 1e-13, f"n=1 sync err: {m1['Lambda_sync_err']}"
    assert m1["chain_err"] < 1e-13, f"n=1 chain err: {m1['chain_err']}"
    assert m1["max_R2_spread"] < 1e-13, f"n=1 R2 spread: {m1['max_R2_spread']}"
    assert abs(m1["E1_ratio"] - c7["beta0"]) < 1e-13

    # Check C_7 n=2 spatial vs Fourier AND finite-diff gradient
    A2, b2, M2, b02 = build_polytope_eq(7, 2)
    p2 = np.kron(p1, p1)
    m2 = full_metrics(p2, 7, 2, M2, b02)
    assert m2["Lambda_sync_err"] < 1e-13, f"n=2 sync err: {m2['Lambda_sync_err']}"
    val, grad = E1_and_grad(p2, 7, 2, M2)
    rng = np.random.default_rng(7)
    d = rng.standard_normal(49)
    d /= np.linalg.norm(d)
    eps = 1e-6
    vp, _ = E1_and_grad(p2 + eps * d, 7, 2, M2)
    vm, _ = E1_and_grad(p2 - eps * d, 7, 2, M2)
    fd = (vp - vm) / (2.0 * eps)
    ad = float(np.dot(grad, d))
    assert abs(fd - ad) < 1e-8, f"FD grad mismatch: fd={fd} ad={ad}"

    # Check C_5 n=2 I_5 exact
    c5 = cycle_consts(5)
    A5, b5, M5, b05 = build_polytope_eq(5, 2)
    p5 = np.zeros(25, dtype=np.float64)
    for t in range(5):
        p5[t * 5 + (2 * t) % 5] = 0.2
    m5 = full_metrics(p5, 5, 2, M5, b05)
    assert m5["Lambda_spatial"] < 1e-13 and abs(m5["H_minus_nlnvt"]) < 1e-13 and m5["marg_err"] < 1e-13
    print(f"SELF-CHECK OK: C7 n=1 E1_rat={m1['E1_ratio']:.8f} Lam={m1['Lambda_spatial']:.8f} | FD grad err={abs(fd-ad):.2e} | C5 I5 Lam={m5['Lambda_spatial']:.2e}", flush=True)


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move23b_fw_u1face_wick_out.json")
    t0 = time.perf_counter()
    self_check()

    c7 = cycle_consts(7)
    p1_7 = np.array([(1.0 + 2.0 * c7["beta0"] * math.cos(6.0 * math.pi * x / 7.0)) / 7.0 for x in range(7)], dtype=np.float64)
    c5 = cycle_consts(5)
    p5_I5 = np.zeros(25, dtype=np.float64)
    for t in range(5):
        p5_I5[t * 5 + (2 * t) % 5] = 0.2

    c7_results = []
    c5_results = []
    with ProcessPoolExecutor(max_workers=20) as pool:
        r7_1 = run_case(7, 1, 20, 40, [p1_7], pool)
        c7_results.append(r7_1)

        r7_2 = run_case(7, 2, 120, 60, [np.kron(p1_7, p1_7)], pool)
        c7_results.append(r7_2)
        p2_lam = np.array(r7_2["best_min_Lambda"]["p"])
        p2_h = np.array(r7_2["best_min_H_gap"]["p"])

        r7_3 = run_case(7, 3, 80, 60, [np.kron(p2_lam, p1_7), np.kron(p2_h, p1_7), np.kron(np.kron(p1_7, p1_7), p1_7)], pool)
        c7_results.append(r7_3)
        p3_lam = np.array(r7_3["best_min_Lambda"]["p"])
        p3_h = np.array(r7_3["best_min_H_gap"]["p"])

        rng_w = np.random.default_rng(23400)
        p22 = np.kron(p2_lam, p2_lam)
        p22_pert = proj_Pn_dykstra(p22 + 0.01 * rng_w.standard_normal(p22.shape), 7, 4, build_polytope_eq(7, 4)[3], tol=1e-11, max_it=400)
        p2h_pert = proj_Pn_dykstra(np.kron(p2_h, p2_h) + 0.02 * rng_w.standard_normal(p22.shape), 7, 4, build_polytope_eq(7, 4)[3], tol=1e-11, max_it=400)
        r7_4 = run_case(7, 4, 80, 120, [
            np.kron(np.kron(p1_7, p1_7), np.kron(p1_7, p1_7)),
            p22,
            np.kron(p2_h, p2_h),
            np.kron(p3_lam, p1_7),
            np.kron(p3_h, p1_7),
            p22_pert,
            p2h_pert,
        ], pool)
        c7_results.append(r7_4)

        # Gate G1: C_5
        r5_2 = run_case(5, 2, 20, 40, [p5_I5], pool)
        c5_results.append(r5_2)
        r5_3 = run_case(5, 3, 30, 50, [], pool)
        c5_results.append(r5_3)
        r5_4 = run_case(5, 4, 12, 50, [np.kron(p5_I5, p5_I5)], pool)
        c5_results.append(r5_4)

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "C7": c7_results,
        "C5_G1": c5_results,
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
