#!/usr/bin/env python3
r"""Move 29A (32-core wick edition — uint8 Z/256Z bitshift LUTs + O(N log N) FFT gradients):
  Exact boundary-energy identity on P_n = Delta cap {p_hat|_{B_0 \ {0}} = 0} (C_q^n, q odd, m=(q-1)/2):
      mu(p)/n = (2*vt/q) * (u_1 - Gamma(p)),
      Gamma(p) = (1/n) sum_{j=1}^n (vt/q)^{n-1} sum_{xi_{-j} in B_0^{(n-1)}} lam_{xi_{-j}} |p_hat(xi_{-j}, m)|^2.

  Sub-exp 29A-1: Verify identity to <1e-13 on C_5^2, C_7^1..4 + exact single-mode boundary LP bounds.
  Sub-exp 29A-2: Unrestricted (asymmetric!) minimization of mu(p)/n (maximization of convex Gamma(p))
                 across ALL 32 CPU cores via multi-start FFT-gradient Frank-Wolfe on C_5^2, C_7^1..4.
  Sub-exp 29A-3: Unrestricted maximization of Chernoff tilt F_n(u_1 e^{-t}) at t in [0.2, 0.5, 1.0, 2.0, inf].
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


N_CORES = max(1, os.cpu_count() or 1)


def cycle_consts(q: int) -> dict:
    m = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    return {"q": q, "m": m, "u1": u1, "vt": vt, "ln_vt": math.log(vt)}


def zmod_dot_bitshift_u8(pts_u8: np.ndarray, w_u8: np.ndarray, q: int) -> np.ndarray:
    """Exact (pts @ w) % q in Z/256Z (uint8) using only bitshifts, adds, and mod-q — zero float matmul."""
    n = pts_u8.shape[1]
    if (q - 1) * (q - 1) * n < 256:
        acc = np.zeros(pts_u8.shape[0], dtype=np.uint8)
        for j in range(n):
            wj = int(w_u8[j])
            if wj == 0:
                continue
            col = pts_u8[:, j]
            bit = 0
            tmp = wj
            while tmp:
                if tmp & 1:
                    acc = acc + (col << np.uint8(bit))
                tmp >>= 1
                bit += 1
        return acc % np.uint8(q)
    acc16 = np.zeros(pts_u8.shape[0], dtype=np.uint16)
    for j in range(n):
        wj = int(w_u8[j])
        if wj == 0:
            continue
        col = pts_u8[:, j].astype(np.uint16)
        bit = 0
        tmp = wj
        while tmp:
            if tmp & 1:
                acc16 = acc16 + (col << np.uint16(bit))
            tmp >>= 1
            bit += 1
    return (acc16 % np.uint16(q)).astype(np.uint8)


def _trig_luts(q: int) -> tuple[np.ndarray, np.ndarray]:
    ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
    return np.cos(ang), np.sin(ang)


def build_pn_eq(q: int, n: int) -> tuple[np.ndarray | csc_matrix, np.ndarray, np.ndarray, np.ndarray]:
    """Build exact full-row-rank P_n constraints using uint8 Z/256Z bitshift LUTs."""
    m = q // 2
    N = q ** n
    pts_u8 = np.array(list(product(range(q), repeat=n)), dtype=np.uint8)
    dist_u8 = np.minimum(pts_u8, np.uint8(q) - pts_u8)
    is_b0 = np.all(dist_u8 < m, axis=1)
    is_b0[0] = False
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    cos_lut, sin_lut = _trig_luts(q)

    rows = [np.ones(N, dtype=np.float64)]
    seen = set()
    for wi in np.where(is_b0)[0]:
        iwi = int(wi)
        if iwi in seen:
            continue
        neg_wi = int(sum(((q - int(pts_u8[iwi, j])) % q) * int(pows[j]) for j in range(n)))
        seen.add(iwi)
        seen.add(neg_wi)
        rem = zmod_dot_bitshift_u8(pts_u8, pts_u8[iwi], q)
        rows.append(cos_lut[rem])
        if neg_wi != iwi:
            rows.append(sin_lut[rem])
    A = np.vstack(rows)
    b = np.zeros(A.shape[0], dtype=np.float64)
    b[0] = 1.0
    A_out = csc_matrix(A) if N >= 343 else A
    return A_out, b, pts_u8, is_b0


def build_fft_weights(q: int, n: int) -> dict:
    c_q = cycle_consts(q)
    u1, vt, m = c_q["u1"], c_q["vt"], c_q["m"]
    shape = (q,) * n
    lam1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    lam1[m] = 0.0
    lam1[q - m] = 0.0
    dlam1 = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    grids = np.meshgrid(*([np.arange(q)] * n), indexing="ij")

    # Exact Gamma(p) multiplier on ALL xi with exact count 1 of {m, q-m}
    # Gamma(p) = sum_xi W_gamma[xi] * |phat(xi)|^2, where the factor 0.5 accounts for pairing (+m, -m).
    W_gamma = np.zeros(shape, dtype=np.float64)
    wt_arr = np.zeros(shape, dtype=np.int8)
    for j in range(n):
        is_mj = (grids[j] == m) | (grids[j] == q - m)
        other_ok = np.ones(shape, dtype=bool)
        prod_other = np.ones(shape, dtype=np.float64)
        hw = np.zeros(shape, dtype=np.int8)
        for r in range(n):
            if r == j:
                continue
            gr = grids[r]
            other_ok &= (gr != m) & (gr != q - m)
            prod_other *= lam1[gr]
            hw += (gr != 0).astype(np.int8)
        mask = is_mj & other_ok
        W_gamma[mask] += 0.5 * ((vt / q) ** (n - 1)) / n * prod_other[mask]
        wt_arr[mask] = hw[mask]

    # Exact direct mu(p)/n multiplier on ALL xi
    W_mu = np.zeros(shape, dtype=np.float64)
    scale_mu = u1 * ((vt / q) ** n) / n
    for j in range(n):
        term = dlam1[grids[j]].copy()
        for r in range(n):
            if r != j:
                term *= lam1[grids[r]]
        W_mu += term
    W_mu *= scale_mu

    return {"W_gamma": W_gamma, "W_mu": W_mu, "wt_arr": wt_arr, "lam1": lam1, "dlam1": dlam1, "grids": grids}


def build_tilt_weight(q: int, n: int, t: float | None) -> np.ndarray:
    c_q = cycle_consts(q)
    u1, vt = c_q["u1"], c_q["vt"]
    shape = (q,) * n
    if t is None:  # inf: F(0) = vt^n * ||p||_2^2
        return np.full(shape, (vt ** n) / float(q ** n), dtype=np.float64)
    s = u1 * math.exp(-t)
    lam_s = np.array([1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    grids = np.meshgrid(*([np.arange(q)] * n), indexing="ij")
    L = np.ones(shape, dtype=np.float64)
    for j in range(n):
        L *= lam_s[grids[j]]
    return ((vt / q) ** n) * L


def fft_quad_and_grad(p_flat: np.ndarray, W: np.ndarray, shape: tuple[int, ...]) -> tuple[float, np.ndarray]:
    """Exact sum_xi W[xi] * |fftn(p)[xi]|^2 and its gradient w.r.t. real p in O(N log N)."""
    ph = np.fft.fftn(p_flat.reshape(shape))
    val = float(np.sum(W * (ph.real * ph.real + ph.imag * ph.imag)))
    grad = 2.0 * float(p_flat.size) * np.fft.ifftn(W * ph).real.ravel()
    return val, grad


def b0_residual(p_flat: np.ndarray, q: int, n: int, is_b0: np.ndarray) -> float:
    ph = np.fft.fftn(p_flat.reshape((q,) * n)).ravel()
    return float(np.max(np.abs(ph[is_b0])))


def entropy_gap(p_flat: np.ndarray, q: int, n: int) -> float:
    ln_vt = cycle_consts(q)["ln_vt"]
    pos = p_flat[p_flat > 1e-30]
    H = -float(np.sum(pos * np.log(pos)))
    return H / n - ln_vt


def shell_decomp(p_flat: np.ndarray, W_gamma: np.ndarray, wt_arr: np.ndarray, q: int, n: int) -> dict[str, float]:
    ph = np.fft.fftn(p_flat.reshape((q,) * n))
    contrib = W_gamma * (ph.real * ph.real + ph.imag * ph.imag)
    out = {}
    for w in range(n):
        out[str(w)] = float(np.sum(contrib[wt_arr == w]))
    return out


def dykstra_project_pn(x_in: np.ndarray, shape: tuple[int, ...], is_b0_nd: np.ndarray, max_iter: int = 80, tol: float = 1e-11) -> np.ndarray:
    r"""Fast pure-FFT Dykstra projection onto P_n = {p >= 0, sum p = 1, p_hat|_{B_0 \ {0}} = 0}."""
    x = x_in.reshape(shape).copy()
    p_corr = np.zeros(shape, dtype=np.float64)
    q_corr = np.zeros(shape, dtype=np.float64)
    zero_idx = (0,) * len(shape)
    for _ in range(max_iter):
        # 1. Project onto affine subspace {sum=1, phat|_{B0\{0}}=0}
        t = x + p_corr
        ph = np.fft.fftn(t)
        ph[zero_idx] = 1.0
        ph[is_b0_nd] = 0.0
        y = np.fft.ifftn(ph).real
        p_corr = t - y
        # 2. Project onto nonneg orthant
        t2 = y + q_corr
        x = np.maximum(t2, 0.0)
        q_corr = t2 - x
        # Check residual
        ph_x = np.fft.fftn(x)
        if abs(ph_x[zero_idx].real - 1.0) < tol and float(np.max(np.abs(ph_x[is_b0_nd]))) < tol:
            break
    s = float(np.sum(x))
    if s > 0:
        x /= s
    return x.ravel()


def pga_maximize_quad_worker(args: tuple) -> tuple[float, np.ndarray]:
    """Ultra-fast pure-FFT Projected Gradient Ascent on P_n (strictly feasible b0_err < 1e-10)."""
    (q, n, W, is_b0_nd, init_vecs, max_iters) = args
    shape = (q,) * n
    N = q ** n
    zero_idx = (0,) * n
    best_val = -1e300
    best_p = np.full(N, 1.0 / N, dtype=np.float64)
    L_est = max(float(np.max(W)) * 2.0 * N, 1e-12)
    step0 = 1.0 / L_est

    def _b0_err(pv: np.ndarray) -> float:
        ph = np.fft.fftn(pv.reshape(shape))
        return float(max(abs(ph[zero_idx].real - 1.0), float(np.max(np.abs(ph[is_b0_nd])))))

    for kind, vec in init_vecs:
        if kind == "p":
            v0 = np.maximum(vec, 0.0)
            v0 /= float(np.sum(v0))
            p = v0 if _b0_err(v0) < 1e-10 else dykstra_project_pn(v0, shape, is_b0_nd, max_iter=500, tol=1e-12)
        else:
            raw = -vec
            raw = raw - float(np.min(raw)) + 1e-3
            raw /= float(np.sum(raw))
            p = dykstra_project_pn(raw, shape, is_b0_nd, max_iter=500, tol=1e-12)
        if _b0_err(p) > 1e-9:
            continue
        val, grad = fft_quad_and_grad(p, W, shape)
        for _ in range(max_iters):
            g_norm = float(np.max(np.abs(grad)))
            if g_norm < 1e-14:
                break
            improved = False
            for mult in (50.0, 10.0, 2.0, 0.5, 0.1):
                cand = dykstra_project_pn(p + (mult * step0 * N / max(g_norm, 1e-12)) * grad / N, shape, is_b0_nd, max_iter=300, tol=1e-11)
                if _b0_err(cand) > 1e-9:
                    continue
                nv, ng = fft_quad_and_grad(cand, W, shape)
                if nv > val + 1e-13:
                    p, val, grad = cand, nv, ng
                    improved = True
                    break
            if not improved:
                cand = dykstra_project_pn(p + step0 * grad, shape, is_b0_nd, max_iter=400, tol=1e-12)
                if _b0_err(cand) <= 1e-9:
                    nv, ng = fft_quad_and_grad(cand, W, shape)
                    if nv > val + 1e-13:
                        p, val, grad = cand, nv, ng
                        continue
                break
        if _b0_err(p) <= 1e-9 and val > best_val:
            best_val = val
            best_p = p.copy()
    return best_val, best_p


def run_parallel_pga(q: int, n: int, W: np.ndarray, is_b0_flat: np.ndarray, items: list[tuple[str, np.ndarray]], n_workers: int, max_iters: int) -> tuple[float, np.ndarray]:
    is_b0_nd = is_b0_flat.reshape((q,) * n)
    nw = max(1, min(n_workers, len(items), N_CORES))
    chunks = [items[i::nw] for i in range(nw)]
    best_val = -1e300
    best_p = np.full(q ** n, 1.0 / (q ** n), dtype=np.float64)
    with ProcessPoolExecutor(max_workers=nw) as ex:
        futs = [ex.submit(pga_maximize_quad_worker, (q, n, W, is_b0_nd, ch, max_iters)) for ch in chunks]
        for fut in futs:
            v, p = fut.result()
            if v > best_val:
                best_val = v
                best_p = p
    return best_val, best_p


def fw_maximize_quad_worker(args: tuple) -> tuple[float, np.ndarray]:
    """Multi-start exact-vertex Frank-Wolfe for maximizing convex sum_xi W[xi]*|phat(xi)|^2 over P_n.
    Each item in init_items is either ("d", cost_vec) or ("p", feasible_prob_vec).
    """
    (q, n, W, A_eq, b_eq, init_items, max_iters) = args
    shape = (q,) * n
    N = q ** n
    lp_method = "highs-ipm" if N >= 1000 else "highs"
    opts = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}
    best_val = -1e300
    best_p = np.full(N, 1.0 / N, dtype=np.float64)
    for kind, vec in init_items:
        if kind == "p":
            p = np.maximum(vec, 0.0)
            p /= float(np.sum(p))
        else:
            r0 = linprog(vec, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method=lp_method, options=opts)
            if not r0.success:
                continue
            p = np.maximum(r0.x, 0.0)
            p /= float(np.sum(p))
        for _ in range(max_iters):
            val, grad = fft_quad_and_grad(p, W, shape)
            r = linprog(-grad, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method=lp_method, options=opts)
            if not r.success:
                break
            v = np.maximum(r.x, 0.0)
            v /= float(np.sum(v))
            nv, _ = fft_quad_and_grad(v, W, shape)
            if nv > val + 1e-13:
                p = v
            else:
                # For convex quadratic maximization over a polytope, any improving step reaches a vertex.
                break
        val, _ = fft_quad_and_grad(p, W, shape)
        if val > best_val:
            best_val = val
            best_p = p.copy()
    return best_val, best_p


def make_init_dirs(q: int, n: int, pts_u8: np.ndarray, n_random: int, seed: int) -> list[np.ndarray]:
    """Generate diverse initial LP cost vectors: random + single-m Fourier-mode targets + structured seeds."""
    m = q // 2
    N = q ** n
    cos_lut, sin_lut = _trig_luts(q)
    rng = np.random.default_rng(seed)
    dirs: list[np.ndarray] = []

    # Random Gaussian directions
    for _ in range(n_random):
        dirs.append(rng.standard_normal(N))

    # Targeted single-m Fourier modes (e.g., (0,3), (1,3), (2,3), (1,1,3), (1,2,3), (1,1,1,3), ...)
    mode_orbs = list(combinations_with_replacement(range(m), n - 1))
    if len(mode_orbs) > 12:
        # Take low-weight & representative modes
        mode_orbs = [o for o in mode_orbs if sum(1 for x in o if x != 0) <= 2][:10] + mode_orbs[-2:]
    for mo in mode_orbs:
        w = np.array(list(mo) + [m], dtype=np.uint8)
        rem = zmod_dot_bitshift_u8(pts_u8, w, q)
        dirs.append(-cos_lut[rem])
        dirs.append(-(cos_lut[rem] + 0.5 * sin_lut[rem]))

    # Product / H_3 / vertex spike directions
    dirs.append(-np.eye(1, N, 0).ravel())
    if q == 7 and n >= 2:
        # Perturbed p_1^{\otimes n} support direction
        w_p1 = np.zeros(N, dtype=np.float64)
        for i in range(N):
            cnt0 = int(np.sum(pts_u8[i] == 0))
            cnt1 = int(np.sum((pts_u8[i] == 1) | (pts_u8[i] == 6)))
            w_p1[i] = -(0.5 ** (n - cnt0) + 0.1 * cnt1)
        dirs.append(w_p1)
    if q == 7 and n == 3:
        mask = ((pts_u8[:, 0].astype(np.int64) + 2 * pts_u8[:, 1].astype(np.int64) + 3 * pts_u8[:, 2].astype(np.int64)) % 7) == 0
        dirs.append(-mask.astype(np.float64))
    if q == 7 and n == 4:
        mask = ((pts_u8[:, 0].astype(np.int64) + 2 * pts_u8[:, 1].astype(np.int64) + 3 * pts_u8[:, 2].astype(np.int64)) % 7) == 0
        mask &= (pts_u8[:, 3] == 0)
        dirs.append(-mask.astype(np.float64))
    return dirs


def run_parallel_fw(q: int, n: int, W: np.ndarray, A_eq, b_eq: np.ndarray, dirs: list[np.ndarray], n_workers: int, max_iters: int) -> tuple[float, np.ndarray]:
    nw = max(1, min(n_workers, len(dirs), N_CORES))
    chunks = [dirs[i::nw] for i in range(nw)]
    if nw == 1:
        return fw_maximize_quad_worker((q, n, W, A_eq, b_eq, chunks[0], max_iters))
    best_val = -1e300
    best_p = np.full(q ** n, 1.0 / (q ** n), dtype=np.float64)
    with ProcessPoolExecutor(max_workers=nw) as ex:
        futs = [ex.submit(fw_maximize_quad_worker, (q, n, W, A_eq, b_eq, ch, max_iters)) for ch in chunks]
        for fut in futs:
            v, p = fut.result()
            if v > best_val:
                best_val = v
                best_p = p
    return best_val, best_p


def single_mode_boundary_bounds(q: int, n: int) -> list[dict]:
    """Exact single-m boundary-mode bounds max_{p in P_n} |phat(xi)|^2 over all B_n orbits."""
    c_q = cycle_consts(q)
    u1, vt, m = c_q["u1"], c_q["vt"], c_q["m"]
    A_eq, b_eq, pts_u8, _ = build_pn_eq(q, n)
    cos_lut, sin_lut = _trig_luts(q)
    lam1 = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    opts = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}
    shape = (q,) * n

    results = []
    for mo in combinations_with_replacement(range(m), n - 1):
        xi = list(mo) + [m]
        w_u8 = np.array(xi, dtype=np.uint8)
        rem = zmod_dot_bitshift_u8(pts_u8, w_u8, q)
        c_vec = cos_lut[rem]
        s_vec = sin_lut[rem]
        # Build single-mode quadratic weight for FW polish
        W_mode = np.zeros(shape, dtype=np.float64)
        W_mode[tuple(xi)] = 1.0
        # 8 angles in [0, 2*pi/q) — exact up to translation symmetry
        best_abs2 = 0.0
        for ai in range(8):
            th = (2.0 * math.pi / q) * (ai / 8.0)
            obj = -(math.cos(th) * c_vec + math.sin(th) * s_vec)
            r = linprog(obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs", options=opts)
            if not r.success:
                continue
            p = np.maximum(r.x, 0.0)
            p /= float(np.sum(p))
            for _ in range(10):
                val, grad = fft_quad_and_grad(p, W_mode, shape)
                r2 = linprog(-grad, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs", options=opts)
                if not r2.success:
                    break
                v = np.maximum(r2.x, 0.0)
                v /= float(np.sum(v))
                nv, _ = fft_quad_and_grad(v, W_mode, shape)
                if nv > val + 1e-13:
                    p = v
                else:
                    break
            ph = np.fft.fftn(p.reshape(shape))[tuple(xi)]
            abs2 = float(ph.real * ph.real + ph.imag * ph.imag)
            if abs2 > best_abs2:
                best_abs2 = abs2
        w_xi = ((vt / q) ** (n - 1)) * math.prod(lam1[x] for x in mo)
        results.append({
            "xi": xi,
            "wt": sum(1 for x in mo if x != 0),
            "max_abs2": best_abs2,
            "max_abs": math.sqrt(best_abs2),
            "w_xi": w_xi,
            "w_xi_times_max_abs2": w_xi * best_abs2,
            "ratio_vs_u1": (w_xi * best_abs2) / u1,
            "ratio_vs_u1_sq": (w_xi * best_abs2) / (u1 * u1),
        })
    return results


def main() -> None:
    t0 = time.perf_counter()
    work_dir = Path(__file__).resolve().parent
    out_path = work_dir / "move29a_u1_boundary_energy_and_min_mu_wick_out.json"
    out: dict = {
        "n_cores": N_CORES,
        "identity_checks": {},
        "single_mode_bounds": {},
        "unrestricted_min_mu": {},
        "unrestricted_chernoff_tilt": {},
    }

    def save() -> None:
        out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    print(f"=== Move 29A (32-core mode: {N_CORES} CPUs, uint8 Z/256Z bitshifts + O(N log N) FFT) ===", flush=True)

    # 1. Exact identity checks & single-mode boundary LP bounds
    print("\n=== Sub-exp 29A-1: Boundary-Energy Identity & Single-Mode LP Bounds ===", flush=True)
    for q, n in [(5, 2), (7, 1), (7, 2), (7, 3), (7, 4)]:
        c_q = cycle_consts(q)
        wt = build_fft_weights(q, n)
        shape = (q,) * n
        # Test on feasible uniform + random positive points (identity holds on ALL of P_n!)
        A_eq, b_eq, _, is_b0 = build_pn_eq(q, n)
        rng = np.random.default_rng(2900 + q * 10 + n)
        max_id_err = 0.0
        for trial in range(5):
            if trial == 0:
                p = np.full(q ** n, 1.0 / (q ** n))
            else:
                r = linprog(rng.standard_normal(q ** n), A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs",
                            options={"primal_feasibility_tolerance": 1e-10})
                p = np.maximum(r.x, 0.0)
                p /= float(np.sum(p))
            gamma, _ = fft_quad_and_grad(p, wt["W_gamma"], shape)
            mu_dir, _ = fft_quad_and_grad(p, wt["W_mu"], shape)
            mu_id = (2.0 * c_q["vt"] / q) * (c_q["u1"] - gamma)
            max_id_err = max(max_id_err, abs(mu_dir - mu_id))
        out["identity_checks"][f"C{q}_{n}"] = {"max_identity_err": max_id_err, "u1": c_q["u1"], "vt": c_q["vt"]}
        print(f"  [ID] C_{q}^{n}: max |mu_dir - (2vt/q)(u1-Gamma)| = {max_id_err:.2e}", flush=True)

    for q, n in [(5, 2), (7, 1), (7, 2), (7, 3)]:
        sm = single_mode_boundary_bounds(q, n)
        out["single_mode_bounds"][f"C{q}_{n}"] = sm
        top = max(sm, key=lambda r: r["w_xi_times_max_abs2"])
        print(f"  [MODE] C_{q}^{n}: {len(sm)} orbits | max w_xi*|phat|^2 = {top['w_xi_times_max_abs2']:.6f} at {top['xi']} (|phat|={top['max_abs']:.6f}, ratio/u1={top['ratio_vs_u1']:.4f}, ratio/u1^2={top['ratio_vs_u1_sq']:.4f})", flush=True)
        if q == 7 and n in (2, 3):
            for r in sm:
                print(f"    orbit {r['xi']} (wt={r['wt']}): |phat|={r['max_abs']:.6f}, w_xi={r['w_xi']:.6f}, w_xi*|phat|^2={r['w_xi_times_max_abs2']:.6f} ({r['ratio_vs_u1_sq']:.4f}*u1^2)", flush=True)
    save()

    # 2. Unrestricted (asymmetric!) minimization of mu/n = maximization of Gamma(p)
    print("\n=== Sub-exp 29A-2: Unrestricted Asymmetric min mu/n (max Gamma, warm-seeded with p_2*^k & H_3) ===", flush=True)
    h3 = np.zeros((7, 7, 7), dtype=np.float64)
    for a, b, c in product(range(7), repeat=3):
        if (a + 2 * b + 3 * c) % 7 == 0:
            h3[a, b, c] = 1.0 / 49.0
    h3_flat = h3.ravel()

    saved_pstar: dict[str, np.ndarray] = {}
    specs_mu = [
        (5, 2, 64, 16, 40),
        (7, 1, 32, 8, 25),
        (7, 2, 256, 32, 40),
        (7, 3, 128, 32, 35),
        (7, 4, 48, 32, 120),
    ]
    for q, n, n_rand, n_wrk, max_it in specs_mu:
        t1 = time.perf_counter()
        c_q = cycle_consts(q)
        A_eq, b_eq, pts_u8, is_b0 = build_pn_eq(q, n)
        wt = build_fft_weights(q, n)
        shape = (q,) * n
        dirs = make_init_dirs(q, n, pts_u8, n_rand, seed=29200 + q * 100 + n)
        items: list[tuple[str, np.ndarray]] = [("d", d) for d in dirs]

        # Exact warm-start product seeds + perturbations from p_1*, p_2*, H_3
        rng_s = np.random.default_rng(29500 + q * 10 + n)
        if q == 7 and n == 3 and "C7_1" in saved_pstar and "C7_2" in saved_pstar:
            p2p1 = np.outer(saved_pstar["C7_2"], saved_pstar["C7_1"]).ravel()
            items.append(("p", p2p1))
            items.append(("p", h3_flat))
            for _ in range(16):
                items.append(("d", -(p2p1 + 0.05 * rng_s.standard_normal(p2p1.size))))
        elif q == 7 and n == 4 and "C7_1" in saved_pstar and "C7_2" in saved_pstar:
            p2p2 = np.outer(saved_pstar["C7_2"], saved_pstar["C7_2"]).ravel()
            h3p1 = np.outer(h3_flat, saved_pstar["C7_1"]).ravel()
            p1_4 = np.outer(np.outer(saved_pstar["C7_1"], saved_pstar["C7_1"]), np.outer(saved_pstar["C7_1"], saved_pstar["C7_1"])).ravel()
            items.append(("p", p2p2))
            items.append(("p", h3p1))
            items.append(("p", p1_4))
            for _ in range(24):
                items.append(("p", np.maximum(p2p2 + 0.002 * rng_s.standard_normal(p2p2.size), 0.0)))
            cos_lut, _ = _trig_luts(7)
            for mo in ([0, 0, 1, 3], [0, 1, 1, 3], [1, 1, 1, 3], [1, 2, 0, 3]):
                rem = zmod_dot_bitshift_u8(pts_u8, np.array(mo, dtype=np.uint8), 7)
                items.append(("d", -cos_lut[rem]))

        if q == 7 and n == 4:
            gamma_max, p_star = run_parallel_pga(q, n, wt["W_gamma"], is_b0, items, n_wrk, max_it)
        else:
            gamma_max, p_star = run_parallel_fw(q, n, wt["W_gamma"], A_eq, b_eq, items, n_wrk, max_it)
        saved_pstar[f"C{q}_{n}"] = p_star
        mu_dir, _ = fft_quad_and_grad(p_star, wt["W_mu"], shape)
        mu_id = (2.0 * c_q["vt"] / q) * (c_q["u1"] - gamma_max)
        n2 = float(np.sum(p_star * p_star))
        F0 = (c_q["vt"] ** n) * n2
        b0e = b0_residual(p_star, q, n, is_b0)
        sh_dec = shell_decomp(p_star, wt["W_gamma"], wt["wt_arr"], q, n)
        dt = round(time.perf_counter() - t1, 2)
        rec = {
            "q": q, "n": n, "N": q ** n, "n_starts": len(items),
            "max_Gamma": gamma_max, "min_mu_per_n": mu_id, "mu_dir_check": mu_dir,
            "b0_err": b0e, "min_p": float(np.min(p_star)), "sum_p": float(np.sum(p_star)),
            "norm2_sq": n2, "F0": F0, "H_gap": entropy_gap(p_star, q, n),
            "gamma_shell_decomp": sh_dec, "supp_size": int(np.sum(p_star > 1e-10)),
            "elapsed_s": dt,
        }
        if q ** n <= 343:
            rec["p_star"] = [float(x) for x in p_star]
        else:
            nz = np.where(p_star > 1e-12)[0]
            rec["p_star_sparse"] = [[int(i), float(p_star[i])] for i in nz]
        out["unrestricted_min_mu"][f"C{q}_{n}"] = rec
        print(
            f"  [MIN-MU] C_{q}^{n} ({len(items)} starts, {dt}s): min_mu/n={mu_id:.8f} (Gamma={gamma_max:.8f}) "
            f"| F0={F0:.6f} H_gap={rec['H_gap']:.6f} supp={rec['supp_size']} b0_err={b0e:.1e} shells={ {k: round(v, 5) for k, v in sh_dec.items()} }",
            flush=True,
        )
        save()

    # 3. Unrestricted maximization of Chernoff tilt F_n(u_1 e^{-t})
    print("\n=== Sub-exp 29A-3: Unrestricted Asymmetric Chernoff Tilt max F_n(u_1 e^{-t}) ===", flush=True)
    tilt_specs = [
        (5, 2, [0.2, 0.5, 1.0, 2.0, None], 32, 16, 30),
        (7, 1, [0.2, 0.5, 1.0, 2.0, None], 16, 8, 25),
        (7, 2, [0.2, 0.5, 1.0, 2.0, None], 128, 32, 35),
        (7, 3, [0.2, 0.5, 1.0, 2.0, None], 64, 32, 30),
        (7, 4, [0.2, 0.5, 1.0, 2.0, None], 48, 32, 100),
    ]
    for q, n, ts, n_rand, n_wrk, max_it in tilt_specs:
        A_eq, b_eq, pts_u8, is_b0 = build_pn_eq(q, n)
        shape = (q,) * n
        dirs = make_init_dirs(q, n, pts_u8, n_rand, seed=29300 + q * 100 + n)
        items = [("d", d) for d in dirs]
        if q == 7 and n == 3 and "C7_1" in saved_pstar and "C7_2" in saved_pstar:
            items.append(("p", np.outer(saved_pstar["C7_2"], saved_pstar["C7_1"]).ravel()))
            items.append(("p", h3_flat))
        elif q == 7 and n == 4 and "C7_1" in saved_pstar and "C7_2" in saved_pstar:
            p2p2 = np.outer(saved_pstar["C7_2"], saved_pstar["C7_2"]).ravel()
            h3p1 = np.outer(h3_flat, saved_pstar["C7_1"]).ravel()
            items.append(("p", p2p2))
            items.append(("p", h3p1))
            rng_t = np.random.default_rng(29700)
            for _ in range(16):
                items.append(("p", np.maximum(p2p2 + 0.002 * rng_t.standard_normal(p2p2.size), 0.0)))
                items.append(("p", np.maximum(h3p1 + 0.002 * rng_t.standard_normal(h3p1.size), 0.0)))
        rows_t = []
        for t in ts:
            t_lbl = "inf" if t is None else str(t)
            W_t = build_tilt_weight(q, n, t)
            if q == 7 and n == 4:
                f_max, p_t = run_parallel_pga(q, n, W_t, is_b0, items, n_wrk, max_it)
            else:
                f_max, p_t = run_parallel_fw(q, n, W_t, A_eq, b_eq, items, n_wrk, max_it)
            psi_max = math.log(max(f_max, 1e-300)) / n
            b0e = b0_residual(p_t, q, n, is_b0)
            rows_t.append({
                "t": t_lbl, "max_F_n": f_max, "max_psi_t": psi_max,
                "b0_err": b0e, "min_p": float(np.min(p_t)),
                "supp_size": int(np.sum(p_t > 1e-10)),
            })
        out["unrestricted_chernoff_tilt"][f"C{q}_{n}"] = rows_t
        summary_s = ", ".join(f"t={r['t']}: F={r['max_F_n']:.5f} (psi={r['max_psi_t']:.5f})" for r in rows_t)
        print(f"  [TILT] C_{q}^{n}: {summary_s}", flush=True)
        save()

    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
