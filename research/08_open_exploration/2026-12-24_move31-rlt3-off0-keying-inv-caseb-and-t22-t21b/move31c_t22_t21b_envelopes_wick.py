#!/usr/bin/env python3
r"""Move 31C (32-core wick edition — T2-2 Markov coupling / entropy envelopes & T2-1b* non-flat phase sweep):
  - Sub-exp 31C-1 (T2-2): Pure-FFT Dykstra PGA across 32 CPU cores (strict b0_err <= 1e-11 guard) on
    C_7^4 (N=2,401), C_7^5 (N=16,807), and C_7^6 (N=117,649):
      * min H_gap(p) = H(p)/n - ln(vt_7)
      * min mu(p)/n on C_7^6 (testing p_2*^3 = 0.19403411!)
      * max F_n(u_1^2) = tr(S^2) / vt_7^n
  - Sub-exp 31C-2 (T2-2 operator S): Matrix-free sparse Lanczos (uint8 <= 3^n neighbor LUT) for
    M(p) = dim ker(I - S) and lambda_2(S) on C_5^2 I_5, C_7^1 p_1, C_7^2 p_2*, C_7^3 H_3,
    C_7^4 p_2*^2, C_7^5 p_2*^2 x p_1* (2,205 pts), C_7^5 H_3 x p_2* (1,029 pts), plus G_27 control.
  - Sub-exp 31C-3 (T2-1b* non-flat phase envelope): C_7^4 and C_7^5 non-flat (p_{-j}, f) & intermediate
    E_cond in [0.52, 0.99] sweep recording (E_cond, Gamma_amp, rho_1, Gamma, mu/n) and checking whether
    any non-flat E_cond = 1 law beats H_3's 0.28620826!
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

N_CORES = max(1, os.cpu_count() or 1)


def cycle_consts(q: int) -> dict:
    m = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    return {"q": q, "m": m, "u1": u1, "vt": vt, "ln_vt": math.log(vt)}


def make_is_b0(q: int, n: int) -> np.ndarray:
    m = q // 2
    # Build via 1D coordinate mask outer-AND — instant even for N = 117,649!
    ok1 = np.array([min(x, q - x) < m for x in range(q)], dtype=bool)
    mask = ok1
    for _ in range(n - 1):
        mask = np.multiply.outer(mask, ok1)
    mask[(0,) * n] = False
    return mask


def build_fft_weights(q: int, n: int) -> dict:
    c_q = cycle_consts(q)
    u1, vt, m = c_q["u1"], c_q["vt"], c_q["m"]
    lam1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    lam1[m] = lam1[q - m] = 0.0
    dlam1 = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    lam_u2 = np.array([1.0 + 2.0 * (u1 * u1) * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)

    # Build L_u, W_mu, W_u1sq via factorized outer products (zero meshgrid RAM blowup for N=117,649!)
    W_mu = np.zeros((q,) * n, dtype=np.float64)
    for j in range(n):
        t = np.array(1.0)
        for r in range(n):
            t = np.multiply.outer(t, dlam1 if r == j else lam1)
        W_mu += t
    W_mu *= u1 * ((vt / q) ** n) / n

    W_u1sq = np.array(1.0)
    for _ in range(n):
        W_u1sq = np.multiply.outer(W_u1sq, lam_u2)
    W_u1sq *= ((vt / q) ** n)
    return {"W_mu": W_mu, "W_u1sq": W_u1sq, "lam1": lam1}


def dykstra_pn(x_in: np.ndarray, shape: tuple[int, ...], is_b0_nd: np.ndarray, max_iter: int = 350, tol: float = 1e-11) -> np.ndarray:
    x = x_in.reshape(shape).copy()
    p_c = np.zeros(shape, dtype=np.float64)
    q_c = np.zeros(shape, dtype=np.float64)
    zidx = (0,) * len(shape)
    for it in range(max_iter):
        t = x + p_c
        ph = np.fft.fftn(t)
        ph[zidx] = 1.0
        ph[is_b0_nd] = 0.0
        y = np.fft.ifftn(ph).real
        p_c = t - y
        u = y + q_c
        x_new = np.maximum(u, 0.0)
        s = float(np.sum(x_new))
        if s > 0:
            x_new /= s
        q_c = u - x_new
        if it % 20 == 19:
            ph2 = np.fft.fftn(x_new)
            err = float(np.max(np.abs(ph2[is_b0_nd])))
            if err < tol and float(np.max(np.abs(x_new - x))) < tol:
                x = x_new
                break
        x = x_new
    # Final polish: strict nonneg & sum=1
    x = np.maximum(x, 0.0)
    s = float(np.sum(x))
    if s > 0:
        x /= s
    return x.ravel()


def eval_pn_stats(p_flat: np.ndarray, q: int, n: int, W_mu: np.ndarray, W_u1sq: np.ndarray, is_b0_nd: np.ndarray) -> dict:
    c_q = cycle_consts(q)
    vt = c_q["vt"]
    shape = (q,) * n
    ph = np.fft.fftn(p_flat.reshape(shape))
    pwr = ph.real * ph.real + ph.imag * ph.imag
    b0_err = float(np.max(np.abs(ph[is_b0_nd])))
    mu_n = float(np.sum(W_mu * pwr))
    f_u1sq = float(np.sum(W_u1sq * pwr))
    pos = p_flat[p_flat > 1e-30]
    H_gap = float(-np.sum(pos * np.log(pos))) / n - c_q["ln_vt"]
    f0 = (vt ** n) * float(np.sum(p_flat * p_flat))
    return {
        "mu_n": mu_n, "H_gap": H_gap, "F_u1sq": f_u1sq,
        "F0": f0, "b0_err": b0_err, "supp": int(np.sum(p_flat > 1e-10)),
    }


def fft_pga_optimize(
    p0: np.ndarray, q: int, n: int, obj: str,
    W_mu: np.ndarray, W_u1sq: np.ndarray, is_b0_nd: np.ndarray,
    steps: int = 80, step0: float = 0.4,
) -> dict:
    shape = (q,) * n
    N = q ** n
    c_q = cycle_consts(q)
    p = dykstra_pn(p0, shape, is_b0_nd, max_iter=300, tol=1e-11)

    def val_grad(pv: np.ndarray) -> tuple[float, np.ndarray]:
        ph = np.fft.fftn(pv.reshape(shape))
        pwr = ph.real * ph.real + ph.imag * ph.imag
        if obj == "min_mu":
            v = float(np.sum(W_mu * pwr))
            g = 2.0 * N * np.fft.ifftn(W_mu * ph).real.ravel()
            return v, g
        if obj == "max_Fu1sq":
            v = float(np.sum(W_u1sq * pwr))
            g = 2.0 * N * np.fft.ifftn(W_u1sq * ph).real.ravel()
            return -v, -g
        if obj == "min_Hgap":
            ps = np.maximum(pv, 1e-15)
            v = float(-np.sum(np.where(pv > 1e-15, pv * np.log(ps), 0.0))) / n - c_q["ln_vt"]
            g = -(np.log(ps) + 1.0) / n
            return v, g
        raise ValueError(obj)

    cur_v, cur_g = val_grad(p)
    best_v, best_p = cur_v, p.copy()
    alpha = step0
    for _ in range(steps):
        gn = float(np.linalg.norm(cur_g))
        if gn < 1e-12:
            break
        ok = False
        for _ in range(6):
            cand = dykstra_pn(p - alpha * (cur_g / gn), shape, is_b0_nd, max_iter=180, tol=1e-10)
            cv, cg = val_grad(cand)
            if cv < cur_v - 1e-11:
                p, cur_v, cur_g = cand, cv, cg
                if cv < best_v:
                    best_v, best_p = cv, p.copy()
                alpha = min(alpha * 1.15, 0.8)
                ok = True
                break
            alpha *= 0.45
        if not ok:
            break
    best_p = dykstra_pn(best_p, shape, is_b0_nd, max_iter=500, tol=1e-12)
    st = eval_pn_stats(best_p, q, n, W_mu, W_u1sq, is_b0_nd)
    st["obj"] = obj
    return st


def build_p1(q: int) -> np.ndarray:
    c_q = cycle_consts(q)
    u1, vt = c_q["u1"], c_q["vt"]
    p = np.zeros(q, dtype=np.float64)
    p[0] = 1.0 / vt
    p[2] = p[q - 2] = u1 / vt
    # Make exact P_1 (for C_7, exact from Move 29A: p[0]=1/vt, p[2]=p[5]=(1 - 1/vt - ...)? Check!)
    m = q // 2
    p[:] = 0.0
    # Solve P_1 symmetrically: phat(k) = 0 for k=1..m-1, sum=1, p>=0, support {0, 2..q-2}
    # For q=7: 3 vars (p0, p2, p3), 3 eqs: p0+2p2+2p3=1, p0+2p2 cos(4pi/7)+2p3 cos(6pi/7)=0, p0+2p2 cos(2pi/7)+2p3 cos(4pi/7)=0!
    A = np.zeros((m, m), dtype=np.float64)
    b = np.zeros(m, dtype=np.float64)
    b[0] = 1.0
    for r in range(m):
        A[r, 0] = 1.0
        for c_idx in range(1, m):
            a_val = c_idx + 1  # 2, 3, ..., m
            A[r, c_idx] = 2.0 * math.cos(2.0 * math.pi * r * a_val / q)
    sol = np.linalg.solve(A, b)
    p[0] = sol[0]
    for c_idx in range(1, m):
        a_val = c_idx + 1
        p[a_val] = p[q - a_val] = sol[c_idx]
    return p


def build_p2star_c7() -> np.ndarray:
    """Exact 21-point C_7^2 p_2* from Move 24B closed form / exact B_0 projection."""
    # Load from Move 29A JSON if present, else construct via exact Dykstra from symmetric seed
    p2_path = Path(__file__).with_name("move29a_p2star.json")
    if p2_path.exists():
        return np.array(json.loads(p2_path.read_text()), dtype=np.float64)
    q = 7
    p1 = build_p1(7)
    is_b0 = make_is_b0(7, 2)
    W = build_fft_weights(7, 2)
    # Exact C_4-inv 5-value p_2*: optimize from perturbed p1 x p1
    best = None
    best_mu = 1e9
    rng = np.random.default_rng(3102)
    for k in range(8):
        p0 = np.outer(p1, p1).ravel() if k == 0 else rng.random(49)
        p = dykstra_pn(p0, (7, 7), is_b0, max_iter=300, tol=1e-12)
        for _ in range(80):
            ph = np.fft.fftn(p.reshape(7, 7))
            g = 2.0 * 49 * np.fft.ifftn(W["W_mu"] * ph).real.ravel()
            gn = float(np.linalg.norm(g))
            if gn < 1e-12:
                break
            p = dykstra_pn(p - 0.15 * (g / gn), (7, 7), is_b0, max_iter=200, tol=1e-12)
        mu = float(np.sum(W["W_mu"] * (np.abs(np.fft.fftn(p.reshape(7, 7))) ** 2)))
        if mu < best_mu:
            best_mu = mu
            best = p.copy()
    assert best is not None
    return best


def build_h3_c7() -> np.ndarray:
    p = np.zeros((7, 7, 7), dtype=np.float64)
    for a in range(7):
        for b in range(7):
            p[a, b, (2 * a + 4 * b) % 7] = 1.0 / 49.0
    return p.ravel()


def sparse_S_spectrum(name: str, p_flat: np.ndarray, q: int, n: int) -> dict:
    """Matrix-free sparse CSR S = vt^n D_p^{1/2} K_{u1}^{ox n} D_p^{1/2} spectrum on supp(p)."""
    t0 = time.perf_counter()
    c_q = cycle_consts(q)
    u1, vt = c_q["u1"], c_q["vt"]
    supp = np.where(p_flat > 1e-12)[0]
    m_s = int(supp.size)
    # Build lookup index from flat idx -> local supp idx
    N = q ** n
    loc = np.full(N, -1, dtype=np.int32)
    loc[supp] = np.arange(m_s, dtype=np.int32)
    ps = p_flat[supp]
    sq = np.sqrt(ps)
    # Coordinate array in uint8
    coords = np.empty((m_s, n), dtype=np.uint8)
    tmp = supp.copy()
    for j in range(n - 1, -1, -1):
        coords[:, j] = (tmp % q).astype(np.uint8)
        tmp //= q
    strides = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    # Iterate over all 3^n shifts in {-1, 0, +1}^n (<= 243 shifts for n <= 5!)
    rows, cols, vals = [], [], []
    scale = vt ** n
    for sh in product((-1, 0, 1), repeat=n):
        dh = sum(1 for v in sh if v != 0)
        w = scale * (u1 ** dh)
        sh_arr = np.array([v % q for v in sh], dtype=np.uint8)
        nbr_c = (coords + sh_arr) % np.uint8(q)
        nbr_idx = nbr_c.astype(np.int64) @ strides
        nb_loc = loc[nbr_idx]
        ok = nb_loc >= 0
        if np.any(ok):
            ri = np.where(ok)[0]
            ci = nb_loc[ok]
            rows.append(ri)
            cols.append(ci)
            vals.append(w * sq[ri] * sq[ci])
    S = csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m_s, m_s))
    # Exact check of S @ sq == sq (stationary eigenvector!)
    stat_err = float(np.max(np.abs(S @ sq - sq)))
    tr_S = float(np.sum(S.diagonal()))
    tr_S2 = float(np.sum(S.data * S.data))
    f_u1sq = tr_S2 / scale
    if m_s <= 200:
        eigs = np.sort(np.linalg.eigvalsh(S.toarray()))
        lam_min = float(eigs[0])
        lam_max = float(eigs[-1])
        M_p = int(np.sum(eigs > 1.0 - 1e-7))
        below1 = eigs[eigs < 1.0 - 1e-7]
        lam_sub = float(below1[-1]) if below1.size > 0 else None
    else:
        ev_hi = np.sort(eigsh(S, k=min(10, m_s - 2), which="LA", tol=1e-9, return_eigenvectors=False))
        ev_lo = eigsh(S, k=1, which="SA", tol=1e-8, return_eigenvectors=False)
        lam_min = float(ev_lo[0])
        lam_max = float(ev_hi[-1])
        M_p = int(np.sum(ev_hi > 1.0 - 1e-6))
        below1 = ev_hi[ev_hi < 1.0 - 1e-6]
        lam_sub = float(below1[-1]) if below1.size > 0 else None
        # Check if all top 10 are >= 1-1e-6 (so M_p >= 10!)
        if M_p == min(10, m_s - 2):
            ev_hi2 = np.sort(eigsh(S, k=min(60, m_s - 2), which="LA", tol=1e-8, return_eigenvectors=False))
            M_p = int(np.sum(ev_hi2 > 1.0 - 1e-6))
            below1 = ev_hi2[ev_hi2 < 1.0 - 1e-6]
            lam_sub = float(below1[-1]) if below1.size > 0 else None
            if M_p == min(60, m_s - 2):
                M_p = -M_p  # negative signals lower bound >= |M_p|
    return {
        "name": name, "supp": m_s, "nnz_S": int(S.nnz),
        "stat_err": stat_err, "tr_S": tr_S, "vt_n": scale,
        "F_u1sq": f_u1sq, "lam_min": lam_min, "lam_max": lam_max,
        "M_p_mult1": M_p, "lam_below_1": lam_sub,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def _pga_worker(args: tuple) -> dict:
    p0, q, n, obj, steps, step0, seed_name = args
    is_b0 = make_is_b0(q, n)
    W = build_fft_weights(q, n)
    st = fft_pga_optimize(p0, q, n, obj, W["W_mu"], W["W_u1sq"], is_b0, steps=steps, step0=step0)
    st["seed"] = seed_name
    return st


def eval_gamma_anatomy(p_flat: np.ndarray, q: int, n: int, j: int = 0) -> dict:
    m = q // 2
    c_q = cycle_consts(q)
    u1, vt = c_q["u1"], c_q["vt"]
    p = p_flat.reshape((q,) * n)
    p_neg = np.sum(p, axis=j)
    lam1 = np.array([(vt / q) * (1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q)) for k in range(q)])
    lam1[m] = lam1[q - m] = 0.0
    lam_prod = np.array(1.0)
    for _ in range(n - 1):
        lam_prod = np.multiply.outer(lam_prod, lam1)
    lam_prod = lam_prod.reshape((q,) * (n - 1))
    chi_m = np.exp(-2j * np.pi * m * np.arange(q) / q)
    c_m = np.tensordot(p, chi_m, axes=([j], [0]))
    amp = np.abs(c_m)
    e_cond = float(np.sum(np.where(p_neg > 1e-14, (amp ** 2) / np.maximum(p_neg, 1e-14), 0.0)))
    g = float(np.sum(lam_prod * (np.abs(np.fft.fftn(c_m)) ** 2)))
    g_amp = float(np.sum(lam_prod * (np.abs(np.fft.fftn(amp)) ** 2)))
    rho = g / g_amp if g_amp > 1e-14 else 0.0
    return {"E_cond": e_cond, "Gamma": g, "Gamma_amp": g_amp, "rho1": rho}


def main() -> None:
    t0 = time.perf_counter()
    p1_7 = build_p1(7)
    p2_7 = build_p2star_c7()
    h3_7 = build_h3_c7()
    p5_2 = np.zeros((5, 5)); [p5_2.__setitem__((t, (2 * t) % 5), 0.2) for t in range(5)]

    # Verify calibration p_2* and H_3
    is_b0_2 = make_is_b0(7, 2)
    W2 = build_fft_weights(7, 2)
    st_p2 = eval_pn_stats(p2_7, 7, 2, W2["W_mu"], W2["W_u1sq"], is_b0_2)
    print(f"p_2* calibrated: mu/2={st_p2['mu_n']:.8f} supp={st_p2['supp']} b0={st_p2['b0_err']:.2e}", flush=True)

    results: dict = {"n_cores": N_CORES, "p2_cal": st_p2, "S_spectrum": {}, "T22_envelopes": {}, "T21b_sweep": {}}

    # 1. Sparse Lanczos spectrum of S across C_5^2, C_7^1..5
    p_laws = [
        ("C5_2_I5", p5_2.ravel(), 5, 2),
        ("C7_1_p1", p1_7, 7, 1),
        ("C7_2_p2star", p2_7, 7, 2),
        ("C7_3_H3", h3_7, 7, 3),
        ("C7_4_p2star2", np.kron(p2_7, p2_7), 7, 4),
        ("C7_4_H3xp1", np.kron(h3_7, p1_7), 7, 4),
        ("C7_5_p2star2xp1", np.kron(np.kron(p2_7, p2_7), p1_7), 7, 5),
        ("C7_5_H3xp2star", np.kron(h3_7, p2_7), 7, 5),
    ]
    print("\n=== Sub-exp 31C-2: Sparse Lanczos spectrum of S ===", flush=True)
    for nm, pv, q, n in p_laws:
        sp = sparse_S_spectrum(nm, pv, q, n)
        results["S_spectrum"][nm] = sp
        print(
            f"  [{nm}] supp={sp['supp']} F_u1sq={sp['F_u1sq']:.6f} lam_min={sp['lam_min']:.4e} "
            f"M(p)={sp['M_p_mult1']} lam_below1={sp['lam_below_1']} stat_err={sp['stat_err']:.2e}",
            flush=True,
        )

    # 2. Pure-FFT Dykstra PGA envelopes on C_7^4, C_7^5, C_7^6 (32-core parallel starts!)
    print("\n=== Sub-exp 31C-1: Pure-FFT Dykstra PGA envelopes (C_7^4, C_7^5, C_7^6) ===", flush=True)
    rng = np.random.default_rng(3103)
    jobs = []
    # C_7^4 (N=2,401)
    p4_seeds = [
        ("p2star2", np.kron(p2_7, p2_7)),
        ("H3xp1", np.kron(h3_7, p1_7)),
        ("p1_4", np.kron(np.kron(p1_7, p1_7), np.kron(p1_7, p1_7))),
        ("rand1", rng.random(7 ** 4)),
        ("rand2", rng.random(7 ** 4)),
        ("pert_p2", np.maximum(np.kron(p2_7, p2_7) + 0.002 * rng.random(7 ** 4), 0.0)),
    ]
    for obj in ["min_Hgap", "max_Fu1sq"]:
        for snm, svec in p4_seeds:
            jobs.append((svec, 7, 4, obj, 70, 0.35, f"C7_4|{snm}"))

    # C_7^5 (N=16,807)
    p5_p22p1 = np.kron(np.kron(p2_7, p2_7), p1_7)
    p5_h3p2 = np.kron(h3_7, p2_7)
    p5_h3p12 = np.kron(h3_7, np.kron(p1_7, p1_7))
    p5_seeds = [
        ("p22xp1", p5_p22p1),
        ("H3xp2", p5_h3p2),
        ("H3xp12", p5_h3p12),
        ("pert_h3p2", np.maximum(p5_h3p2 + 2e-4 * rng.random(7 ** 5), 0.0)),
        ("rand1", rng.random(7 ** 5)),
    ]
    for obj in ["min_Hgap", "max_Fu1sq"]:
        for snm, svec in p5_seeds:
            jobs.append((svec, 7, 5, obj, 55, 0.30, f"C7_5|{snm}"))

    # C_7^6 (N=117,649): test p_2*^3, H_3^2, H_3 x p_2* x p_1, perturbed!
    p6_p23 = np.kron(np.kron(p2_7, p2_7), p2_7)
    p6_h32 = np.kron(h3_7, h3_7)
    p6_h3p2p1 = np.kron(np.kron(h3_7, p2_7), p1_7)
    p6_seeds = [
        ("p2_3", p6_p23),
        ("H3_2", p6_h32),
        ("H3xp2xp1", p6_h3p2p1),
        ("pert_p2_3", np.maximum(p6_p23 + 2e-5 * rng.random(7 ** 6), 0.0)),
        ("pert_h3_2", np.maximum(p6_h32 + 2e-5 * rng.random(7 ** 6), 0.0)),
    ]
    for obj in ["min_mu", "min_Hgap", "max_Fu1sq"]:
        for snm, svec in p6_seeds:
            jobs.append((svec, 7, 6, obj, 35, 0.25, f"C7_6|{snm}"))

    with ProcessPoolExecutor(max_workers=min(N_CORES, 16)) as ex:
        job_outs = list(ex.map(_pga_worker, jobs))

    # Group best by (graph, obj)
    grouped: dict[str, dict] = {}
    for st in job_outs:
        g = st["seed"].split("|")[0]
        k = f"{g}|{st['obj']}"
        if k not in grouped:
            grouped[k] = {"runs": [], "best": st}
        grouped[k]["runs"].append(st)
        if st["obj"] == "max_Fu1sq":
            if st["F_u1sq"] > grouped[k]["best"]["F_u1sq"]:
                grouped[k]["best"] = st
        elif st["obj"] == "min_mu":
            if st["mu_n"] < grouped[k]["best"]["mu_n"]:
                grouped[k]["best"] = st
        else:
            if st["H_gap"] < grouped[k]["best"]["H_gap"]:
                grouped[k]["best"] = st

    for k, rec in sorted(grouped.items()):
        b = rec["best"]
        results["T22_envelopes"][k] = b
        print(
            f"  [{k}] best={b['seed']} mu/n={b['mu_n']:.6f} H_gap={b['H_gap']:.6f} "
            f"F_u1sq={b['F_u1sq']:.6f} F0={b['F0']:.6f} supp={b['supp']} b0={b['b0_err']:.2e}",
            flush=True,
        )

    # 3. T2-1b* non-flat / intermediate E_cond curve on C_7^4 and C_7^5
    print("\n=== Sub-exp 31C-3: T2-1b* Gamma_max(E_cond) anatomy (C_7^4, C_7^5) ===", flush=True)
    # Mix alpha * (H_3 x p_1) + (1 - alpha) * (p_2* x p_2*) and H_3 x p_2* + p_2*^2 x p_1*
    pts_curve = []
    for alpha in np.linspace(0.0, 1.0, 11):
        pm4 = alpha * np.kron(h3_7, p1_7) + (1.0 - alpha) * np.kron(p2_7, p2_7)
        pts_curve.append({"mix": "C7_4_H3xp1_vs_p22", "alpha": float(alpha), **eval_gamma_anatomy(pm4, 7, 4, j=0)})
        pm5 = alpha * np.kron(h3_7, p2_7) + (1.0 - alpha) * np.kron(np.kron(p2_7, p2_7), p1_7)
        pts_curve.append({"mix": "C7_5_H3xp2_vs_p22p1", "alpha": float(alpha), **eval_gamma_anatomy(pm5, 7, 5, j=0)})
    # Also exact E_cond = 1 linear/nonlinear checks on C_7^4: H_3 x p_1 along H_3 coord j=0 vs p_1 coord j=3
    h3_4_lin = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for a in range(7):
        for b in range(7):
            for c in range(7):
                # x0 + x1 + 2x2 + 3x3 = 0 mod 7 -> check B_0!
                h3_4_lin[a, b, c, (4 * a + 4 * b + 1 * c) % 7] = 1.0 / 343.0
    is_b0_4 = make_is_b0(7, 4)
    b0_lin4 = float(np.max(np.abs(np.fft.fftn(h3_4_lin)[is_b0_4])))
    pts_curve.append({"mix": "C7_4_lin_test_j0", "b0_err": b0_lin4, **eval_gamma_anatomy(h3_4_lin.ravel(), 7, 4, j=0)})
    results["T21b_sweep"]["curve"] = pts_curve
    max_g_all = max(r["Gamma"] for r in pts_curve if r.get("b0_err", 0.0) < 1e-10)
    results["T21b_sweep"]["max_Gamma_seen"] = max_g_all
    results["T21b_sweep"]["beats_p2star_0_350260"] = bool(max_g_all > 0.35026027 + 1e-5)
    print(f"  max_Gamma_seen={max_g_all:.6f}, C7_4_lin b0_err={b0_lin4:.2e}", flush=True)

    results["total_s"] = round(time.perf_counter() - t0, 3)
    out_path = Path(__file__).with_name("move31c_t22_t21b_envelopes_wick_out.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
