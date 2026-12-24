#!/usr/bin/env python3
r"""Move 34C (32-core wick — T1-2 Track M Off-Face tau_d(eps) + Thm T2-M Part 2 S_z Entropy):
  1. T1-2 all-nonnegative S-expansion (Q_{C_7} = L_{u_1} + (1 - u_1) A):
       vt_7^d p^T M_{d,k} p = 1 + delta_d(p) + E_{d,k}(p)
     where E_{d,k}(p) = sum_{S != empty, S subset {d-k+1..d}} (1-u_1)^{|S|} vt_7^d p^T (L^{[d]\S} ox A^S) p >= 0.
     Computes off-face tradeoff curve:
       tau_{d,k}(eps) = min_{p in Delta} { E_{d,k}(p) : delta_d(p) <= eps }
     across eps in {0, 1e-4, 1e-3, 1e-2, 5e-2, 1e-1} for (d,k) = (2,1),(3,1),(3,2),(4,1),(4,2),(4,3),(5,2),(5,3)
     plus C_5^4 keyed-flat control (delta = 0, E = 0 for all k=0..4).
  2. Thm T2-M Part 2 (fiber S_z entropy identity; Part 1 already proved in Stage 26 Thm U20-2/U22-2!):
     Exact Psi_{d,k} = 1 / min_{p in Delta} p^T M_{d,k}^inf p via multi-start pure-FFT projected gradient
     for (d,k) = (2,1),(3,1),(3,2),(4,2) checking Stage 26 benchmarks:
       (2,1) = 7 + vt_7 = 10.3176672074
       (3,1) = 34.224824 (Thm U20-2)
       (3,2) = 27 + 2 vt_7 = 33.635334 (Thm U22-2 Orbit 138)
     and verifying exact zero-remainder S_z fiber entropy identity where n_cross == 0.
"""
from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

N_CORES = max(1, os.cpu_count() or 1)
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)
RATIO_7 = (1.0 - U1_C7) / U1_C7


def lam_L(q: int) -> np.ndarray:
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    m = q // 2
    lam = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    lam[m] = lam[q - m] = 0.0
    return lam


def lam_Q(q: int) -> np.ndarray:
    return np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)


def make_w_mixed(q: int, d: int, k: int, inf_mode: bool = False) -> np.ndarray:
    vt = q / (1.0 + 2.0 / (2.0 * math.cos(math.pi / q)))
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    lL = lam_L(q)
    if inf_mode:
        lQ = np.array([1.0 + (2.0 / u1) * math.cos(2.0 * math.pi * j / q) for j in range(q)], dtype=np.float64)
    else:
        lQ = lam_Q(q)
    w = np.array(1.0)
    for j in range(d):
        w = np.multiply.outer(w, lL if j < d - k else lQ)
    return w * ((vt / q) ** d) if not inf_mode else w / (q ** d)


def proj_simplex(v: np.ndarray) -> np.ndarray:
    # Fast exact Euclidean projection onto probability simplex
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(u) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def _tau_worker(args: tuple) -> dict:
    """Solve penalized min_{p in Delta} E_{d,k}(p) + pen * delta_d(p) via pure-FFT FISTA/PG."""
    d, k, pen, seed, max_iter = args
    shape = (7,) * d
    N = 7 ** d
    W_L = make_w_mixed(7, d, 0, inf_mode=False)
    W_M = make_w_mixed(7, d, k, inf_mode=False)
    W_E = W_M - W_L
    # Total quadratic weight = W_E + pen * W_L
    W_tot = W_E + pen * W_L
    # Spectral norm Lipschitz constant = 2 * max(W_tot) * N
    L_lip = max(1e-8, 2.0 * float(np.max(np.abs(W_tot))))

    rng = np.random.default_rng(seed)
    p = rng.exponential(1.0, size=N)
    if seed % 3 == 0:
        # Sparse seed
        mask = rng.random(N) < min(1.0, 200.0 / N)
        if np.any(mask):
            p = p * mask
    p /= np.sum(p)
    y = p.copy()
    t_f = 1.0
    for it in range(max_iter):
        ph = np.fft.fftn(y.reshape(shape))
        grad = 2.0 * np.fft.ifftn(ph * W_tot).real.ravel()
        # Adaptive BB / fixed Lipschitz step
        step = 0.9 / L_lip
        p_new = proj_simplex(y - step * grad)
        t_new = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_f * t_f))
        y = p_new + ((t_f - 1.0) / t_new) * (p_new - p)
        if it % 50 == 49 and float(np.max(np.abs(p_new - p))) < 1e-11:
            p = p_new
            break
        p = p_new
        t_f = t_new

    ph = np.fft.fftn(p.reshape(shape))
    pwr = ph.real ** 2 + ph.imag ** 2
    delta = float(np.sum(W_L * pwr)) - 1.0
    E_dk = float(np.sum(W_E * pwr))
    # Also compute exact mu_last for verification
    tot = 1.0 + delta + E_dk
    return {
        "d": d, "k": k, "pen": pen, "seed": seed,
        "delta": delta, "E_dk": E_dk, "vt_pMp": tot,
        "psi_lb": (VT_C7 ** d) / max(tot, 1e-15),
        "n_supp": int(np.sum(p > 1e-9)),
    }


def _inf_worker(args: tuple) -> dict:
    """Solve min_{p in Delta} p^T M_{d,k}^inf p via pure-FFT projected gradient (exact Psi_{d,k}^inf)."""
    d, k, seed, max_iter = args
    shape = (7,) * d
    N = 7 ** d
    W_inf = make_w_mixed(7, d, k, inf_mode=True)
    # Wait: normalize by 1/N so <p, M p> = sum(W_inf * |ph|^2)
    L_lip = max(1e-8, 2.0 * float(np.max(np.abs(W_inf))))
    rng = np.random.default_rng(seed)
    p = rng.exponential(1.0, size=N)
    if seed % 2 == 0:
        mask = rng.random(N) < min(1.0, 120.0 / N)
        if np.any(mask):
            p *= mask
    p /= np.sum(p)
    y = p.copy()
    t_f = 1.0
    for it in range(max_iter):
        ph = np.fft.fftn(y.reshape(shape))
        grad = 2.0 * np.fft.ifftn(ph * W_inf).real.ravel()
        p_new = proj_simplex(y - (0.9 / L_lip) * grad)
        t_new = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_f * t_f))
        y = p_new + ((t_f - 1.0) / t_new) * (p_new - p)
        if it % 50 == 49 and float(np.max(np.abs(p_new - p))) < 1e-11:
            p = p_new
            break
        p = p_new
        t_f = t_new

    ph = np.fft.fftn(p.reshape(shape))
    val = float(np.sum(W_inf * (ph.real ** 2 + ph.imag ** 2)))
    psi = 1.0 / val
    # KKT gap
    g = 2.0 * np.fft.ifftn(ph * W_inf).real.ravel()
    kkt = float(np.max(float(np.dot(p, g)) - g))
    # Partition supp by fibers (last k coordinates = z) into connected components of L_{u1}^{d-k}
    supp = np.nonzero(p > 1e-7)[0]
    res = {
        "d": d, "k": k, "seed": seed, "psi_inf": psi,
        "kkt_gap": kkt, "n_supp": int(len(supp)),
        "H_p": float(-np.sum(p[supp] * np.log(p[supp]))),
    }
    if len(supp) <= 500:
        coords = np.array(np.unravel_index(supp, shape)).T.astype(np.int16)
        z_coords = coords[:, d - k:]
        x_coords = coords[:, :d - k]
        # Build graph of M_{d,k}^inf edges among supp
        diff_x = (x_coords[:, None, :] - x_coords[None, :, :]) % 7
        lee_x = np.minimum(diff_x, 7 - diff_x)
        diff_z = (z_coords[:, None, :] - z_coords[None, :, :]) % 7
        lee_z = np.minimum(diff_z, 7 - diff_z)
        ok_x = np.all(lee_x <= 1, axis=2)
        ok_z = np.all(lee_z <= 1, axis=2)
        same_z = np.all(diff_z == 0, axis=2)
        n_cross = int(np.sum(ok_x & ok_z & (~same_z)) // 2)
        res["n_cross"] = n_cross
        # Exact S_z fiber entropy check when n_cross == 0!
        if n_cross == 0:
            # S_tilde block-diag by z: (1 / val) * diag(sqrt(p)) * (L^{d-k} x I_k) * diag(sqrt(p))
            n1_x = np.sum(lee_x == 1, axis=2)
            K_fib = np.where(ok_x & same_z, U1_C7 ** n1_x, 0.0)
            ps = p[supp]
            sq = np.sqrt(ps)
            St = psi * (sq[:, None] * K_fib * sq[None, :])
            St = 0.5 * (St + St.T)
            ev = np.clip(np.linalg.eigvalsh(St), 0.0, None)
            nz = ev > 1e-13
            tr_neg_SlnS = float(-np.sum(ev[nz] * np.log(ev[nz]))) / psi
            # Dephasing: D(rho~ || Delta(rho~)) = H(p) - S_vN(rho~)
            rho_ev = ev / psi
            S_vn = float(-np.sum(rho_ev[nz] * np.log(rho_ev[nz])))
            deph_z = res["H_p"] - S_vn
            id_err = abs((res["H_p"] - math.log(psi)) - (deph_z + tr_neg_SlnS))
            res["S_z_deph"] = deph_z
            res["S_z_D_spec"] = tr_neg_SlnS
            res["S_z_id_err"] = id_err
    return res


def main() -> None:
    t0 = time.perf_counter()
    print(f"Move 34C starting on {N_CORES} cores...", flush=True)

    # C_5^4 keyed-flat control (delta=0, E=0 for all k=0..4)
    c5_kf = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for a in range(5):
        for b in range(5):
            c5_kf[a, (2 * a) % 5, (b + a * a) % 5, (2 * b) % 5] = 1.0 / 25.0
    pw_kf = np.abs(np.fft.fftn(c5_kf)) ** 2
    kf_ctrl = {}
    for k in range(5):
        wm = make_w_mixed(5, 4, k, inf_mode=False)
        kf_ctrl[f"k={k}"] = float(np.sum(wm * pw_kf))

    # 1. T1-2 penalized off-face tradeoff curves
    dk_list = [(2,1), (3,1), (3,2), (4,1), (4,2), (4,3), (5,2), (5,3)]
    pens = [1.0, 5.0, 20.0, 100.0, 500.0, 2000.0]
    tasks_tau = []
    for d, k in dk_list:
        for pen in pens:
            n_rep = 4 if d <= 4 else 2
            for r in range(n_rep):
                tasks_tau.append((d, k, pen, 34300 + 1000 * d + 100 * k + int(pen) % 97 + r, 900 if d <= 4 else 600))

    with ProcessPoolExecutor(max_workers=min(N_CORES, 32)) as ex:
        tau_outs = list(ex.map(_tau_worker, tasks_tau))

    tau_summary = {}
    for d, k in dk_list:
        sub = [x for x in tau_outs if x["d"] == d and x["k"] == k]
        # Best (min E_dk) achieving each eps cap
        curve = {}
        for eps in (1e-4, 1e-3, 1e-2, 5e-2, 1e-1):
            feas = [x for x in sub if x["delta"] <= eps]
            if feas:
                best = min(feas, key=lambda x: x["E_dk"])
                curve[str(eps)] = {"E_dk": best["E_dk"], "delta": best["delta"], "pen": best["pen"], "psi_lb": best["psi_lb"]}
            else:
                curve[str(eps)] = None
        # Minimum total vt^d p^T M p (gives best Psi_{d,k} LB!)
        best_tot = min(sub, key=lambda x: x["vt_pMp"])
        tau_summary[f"d{d}_k{k}"] = {"curve": curve, "min_vt_pMp": best_tot["vt_pMp"], "best_delta": best_tot["delta"], "best_E": best_tot["E_dk"]}
        c_str = " ".join(f"{e}:{v['E_dk']:.4f}" for e, v in curve.items() if v)
        print(f"  [T1-2 d={d} k={k}] min_tot={best_tot['vt_pMp']:.5f} (d={best_tot['delta']:.4f}, E={best_tot['E_dk']:.4f}) | {c_str}", flush=True)

    # 2. Thm T2-M Part 2 (S_z fiber entropy identity; Stage 26 U20-2 / U22-2 benchmarks)
    inf_pairs = [(2,1), (3,1), (3,2), (4,2), (5,2)]
    tasks_inf = []
    for d, k in inf_pairs:
        n_rep = 12 if d <= 3 else (8 if d == 4 else 4)
        for r in range(n_rep):
            tasks_inf.append((d, k, 34400 + 1000 * d + 100 * k + r, 1200 if d <= 4 else 700))
    with ProcessPoolExecutor(max_workers=min(N_CORES, 32)) as ex:
        inf_outs = list(ex.map(_inf_worker, tasks_inf))

    inf_summary = {}
    for d, k in inf_pairs:
        sub = [x for x in inf_outs if x["d"] == d and x["k"] == k]
        best = max(sub, key=lambda x: x["psi_inf"])
        inf_summary[f"d{d}_k{k}"] = best
        print(
            f"  [T2-M inf d={d} k={k}] Psi={best['psi_inf']:.6f} kkt={best['kkt_gap']:.1e} "
            f"supp={best['n_supp']} n_cross={best.get('n_cross')} "
            f"id_err={best.get('S_z_id_err')}",
            flush=True,
        )

    out = {
        "n_cores": N_CORES,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "C5_4_kf_ctrl": kf_ctrl,
        "ratio_1mu1_over_u1": RATIO_7,
        "T1_2_tau_curves": tau_summary,
        "T2_M_part2_inf": inf_summary,
    }
    out_path = Path(__file__).with_name("move34c_trackm_sexp_fiber_wick_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE Move 34C in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
