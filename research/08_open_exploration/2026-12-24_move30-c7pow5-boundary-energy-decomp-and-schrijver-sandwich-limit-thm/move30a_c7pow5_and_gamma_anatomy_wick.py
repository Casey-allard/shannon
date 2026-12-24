#!/usr/bin/env python3
r"""Move 30A (32-core wick edition — C_7^5 pure-FFT Dykstra PGA + Gamma_j amplitude/phase anatomy + RLT-4 C_7^3 size):
  Sub-exp 30A-1: Unrestricted C_7^5 (N = 16,807) min_mu/n & Chernoff tilt F_5(u_1 e^{-t}) across 32 CPU cores
                 via strict-feasibility pure-FFT Dykstra PGA (b0_err <= 1e-9, zero dense matmul / LP!).
                 Seeded with p_2*^2 x p_1*, H_3 x p_2*, H_3 x p_1*^2, p_1*^5, Lean35_optL2, P5_stat_maxL2 + perturbations.
  Sub-exp 30A-2: Exact amplitude-ceiling vs phase-coherence decomposition of Gamma_j(p) across C_5^2 & C_7^1..5:
                   c_j(x_{-j}) = sum_{x_j} p(x_{-j}, x_j) exp(-2 pi i m x_j / q),
                   Gamma_j(p) = vt^{n-1} <c_j, W_{u_1}^{n-1} c_j>,
                   Gamma_j^{amp}(p) = vt^{n-1} <|c_j|, W_{u_1}^{n-1} |c_j|>,
                   rho_j = Gamma_j / Gamma_j^{amp} <= 1.
  Sub-exp 30A-3: Quick degree-2 DNN collapse check on C_7^1 min_mu (== 0!) and exact B_3 x S_4 orbit count for RLT-4 C_7^3.
"""

from __future__ import annotations

import json
import math
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

import cvxpy as cp
import numpy as np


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


def make_is_b0(q: int, n: int) -> tuple[np.ndarray, np.ndarray]:
    m = q // 2
    pts_u8 = np.array(list(product(range(q), repeat=n)), dtype=np.uint8)
    dist_u8 = np.minimum(pts_u8, np.uint8(q) - pts_u8)
    is_b0 = np.all(dist_u8 < m, axis=1)
    is_b0[0] = False
    return pts_u8, is_b0.reshape((q,) * n)


def build_fft_weights(q: int, n: int) -> dict:
    c_q = cycle_consts(q)
    u1, vt, m = c_q["u1"], c_q["vt"], c_q["m"]
    shape = (q,) * n
    lam1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    lam1[m] = 0.0
    lam1[q - m] = 0.0
    dlam1 = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    grids = np.meshgrid(*([np.arange(q)] * n), indexing="ij")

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

    W_mu = np.zeros(shape, dtype=np.float64)
    scale_mu = u1 * ((vt / q) ** n) / n
    for j in range(n):
        term = dlam1[grids[j]].copy()
        for r in range(n):
            if r != j:
                term *= lam1[grids[r]]
        W_mu += term
    W_mu *= scale_mu
    return {"W_gamma": W_gamma, "W_mu": W_mu, "wt_arr": wt_arr, "lam1": lam1}


def build_tilt_weight(q: int, n: int, t: float | None) -> np.ndarray:
    c_q = cycle_consts(q)
    u1, vt = c_q["u1"], c_q["vt"]
    shape = (q,) * n
    if t is None:
        return np.full(shape, (vt ** n) / float(q ** n), dtype=np.float64)
    s = u1 * math.exp(-t)
    lam_s = np.array([1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    grids = np.meshgrid(*([np.arange(q)] * n), indexing="ij")
    L = np.ones(shape, dtype=np.float64)
    for j in range(n):
        L *= lam_s[grids[j]]
    return ((vt / q) ** n) * L


def fft_quad_and_grad(p_flat: np.ndarray, W: np.ndarray, shape: tuple[int, ...]) -> tuple[float, np.ndarray]:
    ph = np.fft.fftn(p_flat.reshape(shape))
    val = float(np.sum(W * (ph.real * ph.real + ph.imag * ph.imag)))
    grad = 2.0 * float(p_flat.size) * np.fft.ifftn(W * ph).real.ravel()
    return val, grad


def dykstra_project_pn(x_in: np.ndarray, shape: tuple[int, ...], is_b0_nd: np.ndarray, max_iter: int = 400, tol: float = 1e-11) -> np.ndarray:
    r"""Pure-FFT Dykstra projection onto P_n = {p >= 0, sum p = 1, p_hat|_{B_0 \ {0}} = 0}."""
    x = x_in.reshape(shape).copy()
    p_corr = np.zeros(shape, dtype=np.float64)
    q_corr = np.zeros(shape, dtype=np.float64)
    zero_idx = (0,) * len(shape)
    for _ in range(max_iter):
        t = x + p_corr
        ph = np.fft.fftn(t)
        ph[zero_idx] = 1.0
        ph[is_b0_nd] = 0.0
        y = np.fft.ifftn(ph).real
        p_corr = t - y
        t2 = y + q_corr
        x = np.maximum(t2, 0.0)
        q_corr = t2 - x
        ph_x = np.fft.fftn(x)
        if abs(ph_x[zero_idx].real - 1.0) < tol and float(np.max(np.abs(ph_x[is_b0_nd]))) < tol:
            break
    s = float(np.sum(x))
    if s > 0:
        x /= s
    return x.ravel()


def pga_maximize_quad_worker(args: tuple) -> tuple[float, np.ndarray]:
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
                cand = dykstra_project_pn(p + (mult * step0 * N / max(g_norm, 1e-12)) * grad / N, shape, is_b0_nd, max_iter=250, tol=1e-11)
                if _b0_err(cand) > 1e-9:
                    continue
                nv, ng = fft_quad_and_grad(cand, W, shape)
                if nv > val + 1e-13:
                    p, val, grad = cand, nv, ng
                    improved = True
                    break
            if not improved:
                cand = dykstra_project_pn(p + step0 * grad, shape, is_b0_nd, max_iter=350, tol=1e-12)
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


def run_parallel_pga(q: int, n: int, W: np.ndarray, is_b0_nd: np.ndarray, items: list[tuple[str, np.ndarray]], n_workers: int, max_iters: int) -> tuple[float, np.ndarray]:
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


def gamma_amp_phase_decomp(q: int, n: int, p_flat: np.ndarray) -> dict:
    """Exact amplitude-ceiling vs phase-coherence decomposition of Gamma_j(p) for every coordinate j."""
    c_q = cycle_consts(q)
    u1, vt, m = c_q["u1"], c_q["vt"], c_q["m"]
    p_nd = p_flat.reshape((q,) * n)
    chi_m = np.exp(-2j * math.pi * m * np.arange(q, dtype=np.float64) / q)
    lam1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    lam1[m] = 0.0
    lam1[q - m] = 0.0

    if n >= 2:
        grids_nm1 = np.meshgrid(*([np.arange(q)] * (n - 1)), indexing="ij")
        L_nm1 = np.full((q,) * (n - 1), (vt / q) ** (n - 1), dtype=np.float64)
        for r in range(n - 1):
            L_nm1 *= lam1[grids_nm1[r]]
    else:
        L_nm1 = None

    per_coord = []
    for j in range(n):
        p_rot = np.moveaxis(p_nd, j, -1)
        c_j = np.sum(p_rot * chi_m, axis=-1)
        p_marg = np.sum(p_rot, axis=-1)
        abs_c = np.abs(c_j)
        mask = p_marg > 1e-15
        ratios = np.zeros_like(abs_c)
        ratios[mask] = abs_c[mask] / p_marg[mask]
        e_cond = float(np.sum(p_marg[mask] * (ratios[mask] ** 2)))
        max_cond = float(np.max(ratios[mask])) if np.any(mask) else 0.0

        if n == 1:
            g_j = float(abs_c * abs_c)
            g_amp = g_j
            marg_norm = 1.0
        else:
            ph_c = np.fft.fftn(c_j)
            ph_a = np.fft.fftn(abs_c)
            ph_m = np.fft.fftn(p_marg)
            g_j = float(np.sum(L_nm1 * (ph_c.real ** 2 + ph_c.imag ** 2)))
            g_amp = float(np.sum(L_nm1 * (ph_a.real ** 2 + ph_a.imag ** 2)))
            marg_norm = float(np.sum(L_nm1 * (ph_m.real ** 2 + ph_m.imag ** 2)))
        rho_j = g_j / g_amp if g_amp > 1e-15 else 0.0
        per_coord.append({
            "j": j,
            "Gamma_j": g_j,
            "Gamma_j_amp": g_amp,
            "rho_j": rho_j,
            "marg_u1_norm": marg_norm,
            "E_cond_ratio2": e_cond,
            "max_cond_ratio": max_cond,
        })

    wt = build_fft_weights(q, n)
    gamma_tot, _ = fft_quad_and_grad(p_flat, wt["W_gamma"], (q,) * n)
    mean_g = sum(r["Gamma_j"] for r in per_coord) / n
    mean_amp = sum(r["Gamma_j_amp"] for r in per_coord) / n
    return {
        "q": q, "n": n,
        "Gamma_total": gamma_tot,
        "mean_Gamma_j": mean_g,
        "id_err": abs(gamma_tot - mean_g),
        "mean_Gamma_amp": mean_amp,
        "mean_rho": mean_g / mean_amp if mean_amp > 1e-15 else 0.0,
        "mu_per_n": (2.0 * vt / q) * (u1 - gamma_tot),
        "min_E_cond_ratio2": min(r["E_cond_ratio2"] for r in per_coord),
        "max_E_cond_ratio2": max(r["E_cond_ratio2"] for r in per_coord),
        "max_cond_ratio": max(r["max_cond_ratio"] for r in per_coord),
        "per_coord": per_coord,
    }


def dnn_deg2_min_mu_c7_1() -> dict:
    """Verify degree-2 DNN collapses to min_mu = 0 (Gamma = u_1) at C_7^1."""
    c7 = cycle_consts(7)
    u1, vt = c7["u1"], c7["vt"]
    X = cp.Variable((7, 7), symmetric=True)
    # Sum_{d} X[d] = 1, hat(x)(w) = 0 for w in B_0 \ {0} (i.e. w = 1, 2)
    pts = np.arange(7, dtype=np.float64)
    c1 = np.cos(2.0 * math.pi * 1.0 * pts / 7.0)
    c2 = np.cos(2.0 * math.pi * 2.0 * pts / 7.0)
    c3 = np.cos(2.0 * math.pi * 3.0 * pts / 7.0)
    # Circulant autocorrelation representation: x[d] = sum_i X[i, (i+d)%7]
    x_expr = [cp.sum([X[i, (i + d) % 7] for i in range(7)]) for d in range(7)]
    xv = cp.hstack(x_expr)
    cons = [
        X >> 0, X >= 0,
        cp.sum(xv) == 1.0,
        c1 @ xv == 0.0,
        c2 @ xv == 0.0,
    ]
    # mu = (2*vt/7) * (u1 - hat(x)(3)), and hat(x)(3) = c3 @ xv
    mu_expr = (2.0 * vt / 7.0) * (u1 - c3 @ xv)
    prob = cp.Problem(cp.Minimize(mu_expr), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return {"status": str(prob.status), "min_mu": float(prob.value), "Gamma": float(u1 - prob.value * 7.0 / (2.0 * vt)), "u1": u1}


def count_rlt4_c7_3_orbits() -> dict:
    """Exact B_3 x S_4 orbit count (nx, nt, nq) for RLT-4 C_7^3."""
    t0 = time.perf_counter()
    q, n = 7, 3
    m = q // 2
    pts = list(product(range(q), repeat=n))

    def cx(v):
        return tuple(sorted(min(x, (q - x) % q) for x in v))

    def cp2(a, b):
        return tuple(sorted(min((x, y), ((q - x) % q, (q - y) % q)) for x, y in zip(a, b)))

    def cp3(a, b, c):
        return tuple(sorted(min((x, y, z), ((q - x) % q, (q - y) % q, (q - z) % q)) for x, y, z in zip(a, b, c)))

    def cs3(u, v):
        mu = tuple((q - x) % q for x in u)
        mv = tuple((q - x) % q for x in v)
        vmu = tuple((y - x) % q for x, y in zip(u, v))
        umv = tuple((x - y) % q for x, y in zip(u, v))
        return min(cp2(u, v), cp2(v, u), cp2(mu, vmu), cp2(vmu, mu), cp2(mv, umv), cp2(umv, mv))

    perms4 = list(permutations(range(4)))

    def cs4(u, v, w):
        pts4 = ((0,) * n, u, v, w)
        best = None
        for p in perms4:
            o = pts4[p[0]]
            a = tuple((pts4[p[1]][j] - o[j]) % q for j in range(n))
            b = tuple((pts4[p[2]][j] - o[j]) % q for j in range(n))
            c = tuple((pts4[p[3]][j] - o[j]) % q for j in range(n))
            k = cp3(a, b, c)
            if best is None or k < best:
                best = k
        return best

    x_orbs = sorted(set(combinations_with_replacement(range(m + 1), n)))
    t_id = {}
    t_reps = []
    for u in x_orbs:
        for v in pts:
            k = cs3(u, v)
            if k not in t_id:
                t_id[k] = len(t_id)
                t_reps.append((u, v))
    q4_set = set()
    for u, v in t_reps:
        for w in pts:
            q4_set.add(cs4(u, v, w))
    dt = round(time.perf_counter() - t0, 3)
    return {"nx": len(x_orbs), "nt": len(t_reps), "nq": len(q4_set), "total_vars": len(x_orbs) + len(t_reps) + len(q4_set), "elapsed_s": dt}


def build_c5_2_i5() -> np.ndarray:
    p = np.zeros((5, 5), dtype=np.float64)
    for t in range(5):
        p[t, (2 * t) % 5] = 0.2
    return p.ravel()


def build_h3() -> np.ndarray:
    h3 = np.zeros((7, 7, 7), dtype=np.float64)
    for a, b, c in product(range(7), repeat=3):
        if (a + 2 * b + 3 * c) % 7 == 0:
            h3[a, b, c] = 1.0 / 49.0
    return h3.ravel()


def load_26b_c7_5(work_dir: Path) -> tuple[np.ndarray | None, np.ndarray | None]:
    p26 = work_dir / "move26b_out.json"
    if not p26.exists():
        p26 = Path(__file__).resolve().parents[1] / "2026-12-24_move26-h9-h12-non-vartheta-pinch-and-bn-renyi2-stationary-scaling" / "move26b_u1_fejer_duals_and_bn_scaling_wick_out.json"
    if not p26.exists():
        return None, None
    with open(p26) as f:
        d26b = json.load(f)
    r5 = d26b["subexp1_fejer_duals"]["C7_d5_Lean35"]
    T5 = [tuple((3 * x) % 7 for x in s) for s in r5["S"]]
    w5 = np.array(r5["opt_max_l2_w"], dtype=np.float64)
    w5 /= float(np.linalg.norm(w5))
    g5 = np.zeros((7,) * 5, dtype=np.complex128)
    for idx_w, tp in enumerate(T5):
        g5[tp] += w5[idx_w]
    p_l35 = (np.abs(np.fft.fftn(g5)) ** 2).ravel() / float(7 ** 5)

    pts5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)
    pows5 = np.array([7 ** (4 - j) for j in range(5)], dtype=np.int64)
    par = list(range(7 ** 5))

    def find(a: int) -> int:
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    sh = np.empty_like(pts5)
    sh[:, :-1] = pts5[:, 1:]
    sh[:, -1] = pts5[:, 0]
    shi = sh @ pows5
    negi = ((-pts5) % 7) @ pows5
    for i in range(7 ** 5):
        ra, rb = find(i), find(int(shi[i]))
        if ra != rb:
            par[max(ra, rb)] = min(ra, rb)
        ra, rb = find(i), find(int(negi[i]))
        if ra != rb:
            par[max(ra, rb)] = min(ra, rb)
    grps: dict[int, list[int]] = {}
    for i in range(7 ** 5):
        grps.setdefault(find(i), []).append(i)
    orbs5 = [np.array(grps[k], dtype=np.int64) for k in sorted(grps)]
    p5s = np.zeros(7 ** 5, dtype=np.float64)
    for oi, yi in d26b["subexp3a_p5_stat"]["max_l2"]["y_nz"]:
        p5s[orbs5[oi]] = yi / len(orbs5[oi])
    return p_l35, p5s


def main() -> None:
    t0 = time.perf_counter()
    work_dir = Path(__file__).resolve().parent
    out_path = work_dir / "move30a_c7pow5_and_gamma_anatomy_wick_out.json"
    out: dict = {"c7_5_identity": {}, "c7_5_min_mu": {}, "c7_5_chernoff_tilt": [], "gamma_amp_phase": [], "dnn_deg2_c7_1": {}, "rlt4_c7_3_size": {}}

    def save() -> None:
        out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    print(f"=== Move 30A (32-core mode: {N_CORES} CPUs, C_7^5 pure-FFT Dykstra PGA + Gamma anatomy) ===", flush=True)

    m29a_path = work_dir / "move29a_u1_boundary_energy_and_min_mu_wick_out.json"
    if not m29a_path.exists():
        m29a_path = Path(__file__).resolve().parents[1] / "2026-12-24_move29-u1-boundary-energy-mu-floor-and-h9-power-schrijver-anatomy" / "move29a_u1_boundary_energy_and_min_mu_wick_out.json"
    with open(m29a_path) as f:
        d29a = json.load(f)

    p1 = np.array(d29a["unrestricted_min_mu"]["C7_1"]["p_star"], dtype=np.float64)
    p2s = np.array(d29a["unrestricted_min_mu"]["C7_2"]["p_star"], dtype=np.float64)
    h3 = build_h3()
    p_l35, p5s = load_26b_c7_5(work_dir)
    c7 = cycle_consts(7)

    # Exact product baselines on C_7^5
    p2_p2_p1 = np.outer(np.outer(p2s, p2s), p1).ravel()
    h3_p2 = np.outer(h3, p2s).ravel()
    h3_p1_p1 = np.outer(np.outer(h3, p1), p1).ravel()
    p1_5 = np.outer(np.outer(np.outer(np.outer(p1, p1), p1), p1), p1).ravel()

    # Sub-exp 30A-1: C_7^5
    print("\n=== Sub-exp 30A-1: Unrestricted C_7^5 (N=16,807) min_mu/n & Chernoff Tilt ===", flush=True)
    pts5_u8, is_b0_5 = make_is_b0(7, 5)
    wt5 = build_fft_weights(7, 5)
    shape5 = (7,) * 5

    # Identity check on C_7^5 feasible seeds
    id_err5 = 0.0
    for pv in [np.full(7 ** 5, 1.0 / (7 ** 5)), p2_p2_p1, h3_p2, h3_p1_p1, p1_5]:
        g, _ = fft_quad_and_grad(pv, wt5["W_gamma"], shape5)
        md, _ = fft_quad_and_grad(pv, wt5["W_mu"], shape5)
        id_err5 = max(id_err5, abs(md - (2.0 * c7["vt"] / 7.0) * (c7["u1"] - g)))
    out["c7_5_identity"] = {"max_identity_err": id_err5}
    print(f"  [ID] C_7^5: max |mu_dir - (2vt/7)(u1-Gamma)| = {id_err5:.2e}", flush=True)

    rng = np.random.default_rng(30100)
    cos_lut, _ = _trig_luts(7)
    mu_items: list[tuple[str, np.ndarray]] = [
        ("p", p2_p2_p1), ("p", h3_p2), ("p", h3_p1_p1), ("p", p1_5),
    ]
    if p_l35 is not None:
        mu_items.append(("p", p_l35))
    if p5s is not None:
        mu_items.append(("p", p5s))
    for _ in range(12):
        mu_items.append(("p", np.maximum(p2_p2_p1 + 0.001 * rng.standard_normal(7 ** 5), 0.0)))
        mu_items.append(("p", np.maximum(h3_p2 + 0.001 * rng.standard_normal(7 ** 5), 0.0)))
    for _ in range(24):
        mu_items.append(("d", rng.standard_normal(7 ** 5)))
    for mo in ([0, 0, 0, 1, 3], [0, 0, 1, 1, 3], [0, 1, 1, 1, 3], [1, 1, 1, 1, 3],
               [0, 0, 1, 2, 3], [0, 1, 2, 0, 3], [0, 0, 0, 2, 3], [0, 0, 2, 2, 3],
               [1, 1, 2, 0, 3], [1, 2, 2, 0, 3]):
        rem = zmod_dot_bitshift_u8(pts5_u8, np.array(mo, dtype=np.uint8), 7)
        mu_items.append(("d", -cos_lut[rem]))

    t1 = time.perf_counter()
    g5_max, p5_star = run_parallel_pga(7, 5, wt5["W_gamma"], is_b0_5, mu_items, 32, 80)
    mu5_dir, _ = fft_quad_and_grad(p5_star, wt5["W_mu"], shape5)
    mu5_id = (2.0 * c7["vt"] / 7.0) * (c7["u1"] - g5_max)
    ph5 = np.fft.fftn(p5_star.reshape(shape5))
    b0e5 = float(max(abs(ph5[(0,) * 5].real - 1.0), float(np.max(np.abs(ph5[is_b0_5])))))
    n2_5 = float(np.sum(p5_star * p5_star))
    F0_5 = (c7["vt"] ** 5) * n2_5
    pos5 = p5_star[p5_star > 1e-30]
    H_gap5 = (-float(np.sum(pos5 * np.log(pos5))) / 5.0) - c7["ln_vt"]
    nz5 = np.where(p5_star > 1e-12)[0]
    out["c7_5_min_mu"] = {
        "n_starts": len(mu_items),
        "max_Gamma": g5_max, "min_mu_per_n": mu5_id, "mu_dir_check": mu5_dir,
        "b0_err": b0e5, "min_p": float(np.min(p5_star)), "sum_p": float(np.sum(p5_star)),
        "norm2_sq": n2_5, "F0": F0_5, "ratio_vs_7_neg_10_3": n2_5 / (7.0 ** (-10.0 / 3.0)),
        "H_gap": H_gap5, "supp_size": int(np.sum(p5_star > 1e-10)),
        "p_star_sparse": [[int(i), float(p5_star[i])] for i in nz5],
        "elapsed_s": round(time.perf_counter() - t1, 2),
    }
    print(f"  [MIN-MU] C_7^5 ({len(mu_items)} starts, {out['c7_5_min_mu']['elapsed_s']}s): min_mu/5={mu5_id:.8f} (Gamma={g5_max:.8f}) | F0={F0_5:.6f} ratio/7^-10/3={out['c7_5_min_mu']['ratio_vs_7_neg_10_3']:.5f} H_gap={H_gap5:.6f} supp={out['c7_5_min_mu']['supp_size']} b0={b0e5:.1e}", flush=True)
    save()

    # C_7^5 Chernoff tilt maximization
    tilt_items = [
        ("p", p2_p2_p1), ("p", h3_p2), ("p", h3_p1_p1), ("p", p1_5),
    ]
    if p_l35 is not None:
        tilt_items.append(("p", p_l35))
    if p5s is not None:
        tilt_items.append(("p", p5s))
    rng_t = np.random.default_rng(30200)
    for _ in range(6):
        tilt_items.append(("p", np.maximum(p2_p2_p1 + 0.001 * rng_t.standard_normal(7 ** 5), 0.0)))
        tilt_items.append(("p", np.maximum(h3_p2 + 0.001 * rng_t.standard_normal(7 ** 5), 0.0)))
    while len(tilt_items) < 32:
        tilt_items.append(("d", rng_t.standard_normal(7 ** 5)))

    max_f0_p = p5_star
    max_f0_val = F0_5
    for t in [0.2, 0.5, 1.0, 2.0, None]:
        t_lbl = "inf" if t is None else str(t)
        W_t = build_tilt_weight(7, 5, t)
        f_max, p_t = run_parallel_pga(7, 5, W_t, is_b0_5, tilt_items, 32, 60)
        ph_t = np.fft.fftn(p_t.reshape(shape5))
        b0e_t = float(max(abs(ph_t[(0,) * 5].real - 1.0), float(np.max(np.abs(ph_t[is_b0_5])))))
        n2_t = float(np.sum(p_t * p_t))
        rec_t = {
            "t": t_lbl, "max_F_n": f_max, "max_psi_t": math.log(max(f_max, 1e-300)) / 5.0,
            "b0_err": b0e_t, "min_p": float(np.min(p_t)), "supp_size": int(np.sum(p_t > 1e-10)),
            "ratio_vs_7_neg_10_3": n2_t / (7.0 ** (-10.0 / 3.0)),
        }
        out["c7_5_chernoff_tilt"].append(rec_t)
        if t is None and f_max >= max_f0_val:
            max_f0_val = f_max
            max_f0_p = p_t
        print(f"  [TILT] C_7^5 t={t_lbl:3s}: F={f_max:.6f} psi={rec_t['max_psi_t']:.6f} ratio/7^-10/3={rec_t['ratio_vs_7_neg_10_3']:.5f} supp={rec_t['supp_size']} b0={b0e_t:.1e}", flush=True)
    save()

    # Sub-exp 30A-2: Amplitude-ceiling vs phase-coherence decomposition of Gamma_j(p)
    print("\n=== Sub-exp 30A-2: Amplitude-Ceiling vs Phase-Coherence Decomposition of Gamma_j(p) ===", flush=True)
    p2p1 = np.outer(p2s, p1).ravel()
    p2p2 = np.outer(p2s, p2s).ravel()
    h3p1 = np.outer(h3, p1).ravel()
    benchmarks: list[tuple[str, int, int, np.ndarray]] = [
        ("C5_2_I5", 5, 2, build_c5_2_i5()),
        ("C7_1_p1", 7, 1, p1),
        ("C7_2_p2*", 7, 2, p2s),
        ("C7_3_H3", 7, 3, h3),
        ("C7_3_p2*xp1", 7, 3, p2p1),
        ("C7_4_p2*xp2*", 7, 4, p2p2),
        ("C7_4_H3xp1", 7, 4, h3p1),
        ("C7_5_min_mu", 7, 5, p5_star),
        ("C7_5_max_F0", 7, 5, max_f0_p),
    ]
    if p_l35 is not None:
        benchmarks.append(("C7_5_Lean35", 7, 5, p_l35))
    if p5s is not None:
        benchmarks.append(("C7_5_P5stat", 7, 5, p5s))
    for lbl, q, n, pv in benchmarks:
        dec = gamma_amp_phase_decomp(q, n, pv)
        dec["label"] = lbl
        out["gamma_amp_phase"].append(dec)
        print(f"  {lbl:14s}: Gamma={dec['Gamma_total']:.5f} <= Gamma_amp={dec['mean_Gamma_amp']:.5f} (rho={dec['mean_rho']:.4f}) | mu/n={dec['mu_per_n']:.5f} | E_cond={dec['min_E_cond_ratio2']:.4f}..{dec['max_E_cond_ratio2']:.4f} max_c/p={dec['max_cond_ratio']:.4f}", flush=True)
    save()

    # Sub-exp 30A-3: Degree-2 DNN collapse check on C_7^1 & RLT-4 C_7^3 orbit count
    print("\n=== Sub-exp 30A-3: Degree-2 DNN Check (C_7^1) & RLT-4 C_7^3 Orbit Count ===", flush=True)
    out["dnn_deg2_c7_1"] = dnn_deg2_min_mu_c7_1()
    print(f"  [DNN-2] C_7^1: min_mu={out['dnn_deg2_c7_1']['min_mu']:.2e}, Gamma={out['dnn_deg2_c7_1']['Gamma']:.8f} (u1={c7['u1']:.8f})", flush=True)
    out["rlt4_c7_3_size"] = count_rlt4_c7_3_orbits()
    print(f"  [RLT-4 C_7^3] nx={out['rlt4_c7_3_size']['nx']}, nt={out['rlt4_c7_3_size']['nt']}, nq={out['rlt4_c7_3_size']['nq']}, total_vars={out['rlt4_c7_3_size']['total_vars']} ({out['rlt4_c7_3_size']['elapsed_s']}s)", flush=True)
    save()
    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
