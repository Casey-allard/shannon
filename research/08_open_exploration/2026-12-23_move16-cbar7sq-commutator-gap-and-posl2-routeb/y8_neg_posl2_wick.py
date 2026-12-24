#!/usr/bin/env python3
"""Move 16 Track 2 (wick CPU): Theorem 16-2 positive-L^2 duality on Y8_neg (r=8, N=5,764,801).

Uses 8D real FFT (`np.fft.rfftn` / `np.fft.fftn`) with FISTA on the simplex P_sym(Z),
then computes the unconditional dual certificate via h* = (Y_mu*)_+ / sqrt(E_+*).
Designed for remote `wick` CPU (CUDA_VISIBLE_DEVICES="").
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

Q = 7
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = TH_7 ** 2 / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)


def find_y8_neg() -> tuple[list[int], np.ndarray]:
    T8 = np.array(list(product((-1, 0, 1), repeat=8)), dtype=np.int8)
    T8_nz = np.delete(T8, (3 ** 8) // 2, axis=0).astype(np.int16)
    for cands in [
        [3, 6, 6, 0, 6, 0, 0, 0],
        [3, 6, 6, 0, 6, 1, 0, 0],
        [3, 6, 6, 1, 0, 6, 0, 0],
        [3, 6, 0, 6, 6, 0, 1, 0],
        [3, 6, 6, 0, 0, 6, 1, 0],
        [3, 6, 1, 6, 0, 6, 0, 0],
        [3, 1, 6, 6, 0, 6, 0, 0],
        [3, 6, 6, 0, 6, 0, 1, 0],
    ]:
        Y8 = np.array([[cands[j - s] if j >= s else (-cands[j - s + 8]) % 7 for j in range(8)] for s in range(8)], dtype=np.int64)
        Mb = (T8_nz @ Y8.T) % 7
        if bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2)):
            return cands, Y8
    raise RuntimeError("Could not find Y8_neg")


def proj_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("y8_neg_posl2_wick_out.json")
    t0 = time.perf_counter()

    r = 8
    N = 7 ** r
    sh = (7,) * r
    F0r = F0_7 ** r
    cands, M = find_y8_neg()
    print(f"Found Y8_neg first_row={cands} ({time.perf_counter()-t0:.2f}s)", flush=True)

    # Compute W(xi) in batches using base-7 index decoding (memory efficient!)
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    W = np.empty(N, dtype=np.float64)
    chunk = 500_000
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        idx = np.arange(s, e, dtype=np.int64)
        G = (idx[:, None] // pows[None, :]) % 7
        V = (G @ P) % 7
        W[s:e] = np.prod(W7[V], axis=1)

    sum_core = float(np.sum(W[1:]))
    R2 = float(np.sum(W[1:] ** 2))
    assert abs((1.0 + sum_core) - F0r) < 1e-8, f"sum_core={sum_core}, F0r={F0r}"
    print(f"W built: sum_core={sum_core:.6f}, F0^8={F0r:.6f}, R2={R2:.6f}", flush=True)

    # Compute f0 via 8D FFT (even real array -> real FFT!)
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    assert abs(f0[0] - 1.0) < 1e-8
    Z_idx = np.where(f0 < 1e-9)[0]
    core_idx = np.where(W[1:] > 1e-14)[0] + 1
    nZ = len(Z_idx)
    n_core = len(core_idx)
    print(f"|Z|={nZ}, |Core|={n_core}, R2={R2:.6f}, F0^8/|Z|={F0r/nZ:.6f}", flush=True)

    # Free f0 right away to keep RAM super tight
    del f0

    # Symmetry map: neg_idx on Z_idx and core_idx
    def neg_of(idxs: np.ndarray) -> np.ndarray:
        G = (idxs[:, None] // pows[None, :]) % 7
        return ((-G) % 7) @ pows

    neg_Z = neg_of(Z_idx)
    neg_core = neg_of(core_idx)
    zp_mask = Z_idx < neg_Z
    zp_idx = Z_idx[zp_mask]
    zp_neg = neg_Z[zp_mask]
    n_zp = len(zp_idx)

    p_core = W[core_idx] / sum_core  # sums to 1 over ALL core_idx (both xi and -xi)
    # Free W
    del W
    buf = np.zeros(N, dtype=np.float64)

    def hat_mu_on_core(mu_pair: np.ndarray) -> np.ndarray:
        buf.fill(0.0)
        buf[zp_idx] = 0.5 * mu_pair
        buf[zp_neg] = 0.5 * mu_pair
        return np.fft.fftn(buf.reshape(sh)).real.ravel()[core_idx]

    def hat_q_on_zp(q_core: np.ndarray) -> np.ndarray:
        buf.fill(0.0)
        buf[core_idx] = q_core
        return np.fft.fftn(buf.reshape(sh)).real.ravel()[zp_idx]

    def obj_grad(mu_pair: np.ndarray) -> tuple[float, np.ndarray]:
        Y = -sum_core * hat_mu_on_core(mu_pair)
        Yp = np.maximum(Y, 0.0)
        f = float(np.dot(p_core, Yp * Yp))
        g = -2.0 * sum_core * hat_q_on_zp(p_core * Yp)
        return f, g

    # FISTA on simplex (even 60-120 FFTs take ~15-30s on wick!)
    mu = np.full(n_zp, 1.0 / n_zp, dtype=np.float64)
    z = mu.copy()
    t = 1.0
    L = 1.5 * (sum_core ** 2)
    f_best = 1e30
    mu_best = mu.copy()
    n_iters = 80
    for it in range(n_iters):
        fz, gz = obj_grad(z)
        while True:
            mu_next = proj_simplex(z - gz / L)
            fn, _ = obj_grad(mu_next)
            diff = mu_next - z
            quad = fz + float(np.dot(gz, diff)) + 0.5 * L * float(np.dot(diff, diff))
            if fn <= quad + 1e-11:
                break
            L *= 2.0
            if L > 1e14:
                break
        if fn < f_best:
            f_best = fn
            mu_best = mu_next.copy()
        if float(np.dot(gz, mu_next - mu)) > 0.0:
            t_next = 1.0
            z = mu_next.copy()
        else:
            t_next = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t * t))
            z = mu_next + ((t - 1.0) / t_next) * (mu_next - mu)
        mu = mu_next
        t = t_next
        L = max(1e-6, L * 0.85)
        if it in (0, 9, 19, 39, 59, 79):
            Y_tmp = -sum_core * hat_mu_on_core(mu_best)
            Yp_tmp = np.maximum(Y_tmp, 0.0)
            Ep_tmp = float(np.dot(p_core, Yp_tmp * Yp_tmp))
            h_tmp = Yp_tmp / math.sqrt(Ep_tmp)
            th_tmp = float(np.min(-hat_q_on_zp(p_core * h_tmp)))
            thp_tmp = (1.0 + 1.0 / th_tmp) if th_tmp > 0 else float("inf")
            print(
                f"  iter={it+1:3d} E+={Ep_tmp:.6f} rt_primal={((1+math.sqrt(sum_core*(sum_core/Ep_tmp)))/F0r)**(1/8):.5f} "
                f"t_h={th_tmp:.6f} rt_cert={((thp_tmp/F0r)**(1/8)) if math.isfinite(thp_tmp) else 9.9:.5f} ({time.perf_counter()-t0:.1f}s)",
                flush=True,
            )

    # Final exact stats & dual certificate at mu_best
    Y_star = -sum_core * hat_mu_on_core(mu_best)
    EY = float(np.dot(p_core, Y_star))
    Yp = np.maximum(Y_star, 0.0)
    Ym = np.maximum(-Y_star, 0.0)
    E_pos2 = float(np.dot(p_core, Yp * Yp))
    E_Y2 = float(np.dot(p_core, Y_star * Y_star))
    E_neg = float(np.dot(p_core, Ym))
    pr_pos = float(np.sum(p_core[Y_star > 1e-12]))
    cs_floor = ((1.0 + E_neg) ** 2) / pr_pos
    neg_floor = (1.0 + E_neg) ** 2

    h_star = Yp / math.sqrt(E_pos2)
    t_h = float(np.min(-hat_q_on_zp(p_core * h_star)))
    V_primal = sum_core / E_pos2
    V_cert_ub = 1.0 / (sum_core * t_h * t_h) if t_h > 0 else None
    thp_CS_primal = 1.0 + sum_core / math.sqrt(E_pos2)
    thp_CS_cert = (1.0 + 1.0 / t_h) if t_h > 0 else None

    q_h = (p_core * h_star) / float(np.dot(p_core, h_star))
    t_dir = float(np.min(-hat_q_on_zp(q_h)))
    thp_Dir_cert = (1.0 + 1.0 / t_dir) if t_dir > 0 else None

    out = {
        "name": "Y8_neg (r=8)",
        "first_row": cands,
        "r": r,
        "N": N,
        "F0_8": F0r,
        "n_Z": nZ,
        "n_zp": n_zp,
        "n_core": n_core,
        "R2": R2,
        "EY": EY,
        "E_pos2": E_pos2,
        "E_pos2_root": E_pos2 ** (1.0 / r),
        "E_Y2": E_Y2,
        "pos_share_of_EY2": E_pos2 / E_Y2,
        "E_neg": E_neg,
        "pr_Y_pos": pr_pos,
        "cs_floor": cs_floor,
        "neg_floor": neg_floor,
        "V_primal": V_primal,
        "V_cert_ub": V_cert_ub,
        "t_h": t_h,
        "thp_CS_primal": thp_CS_primal,
        "thp_CS_primal_over_F08": thp_CS_primal / F0r,
        "rt_CS_primal": (thp_CS_primal / F0r) ** (1.0 / r),
        "thp_CS_cert": thp_CS_cert,
        "thp_CS_cert_over_F08": (thp_CS_cert / F0r) if thp_CS_cert else None,
        "rt_CS_cert": ((thp_CS_cert / F0r) ** (1.0 / r)) if thp_CS_cert else None,
        "thp_Dir_cert": thp_Dir_cert,
        "thp_Dir_cert_over_F08": (thp_Dir_cert / F0r) if thp_Dir_cert else None,
        "rt_Dir_cert": ((thp_Dir_cert / F0r) ** (1.0 / r)) if thp_Dir_cert else None,
        "vbar7_pow4": VBAR_7 ** 4,
        "vbar7_pow4_over_F08": (VBAR_7 ** 4) / F0r,
        "beats_vbar7_pow4": bool(thp_CS_cert is not None and thp_CS_cert <= VBAR_7 ** 4),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_s']}s: thp_CS_cert/F0^8={out['thp_CS_cert_over_F08']} (rt={out['rt_CS_cert']}), beats_vbar4={out['beats_vbar7_pow4']}", flush=True)


if __name__ == "__main__":
    main()
