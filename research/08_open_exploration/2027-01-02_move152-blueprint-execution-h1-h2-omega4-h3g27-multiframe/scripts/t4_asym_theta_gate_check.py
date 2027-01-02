#!/usr/bin/env python3
"""Move 152 Track 4 Script 4 (Local Audit of the Asymmetric-Theta Window theta_1 > 0.813831):
Checks whether the exact Haemers-lift window theta = (5/6, 1/18, 1/18, 1/18) (which passes
G_27 < 9.0 EXACTLY via 7^{5/6} * 27^{1/6} = 8.766152 < 9.0!) can survive Cbar_7 Gate-1
and beat vartheta(C_7) = 3.317667 on C_7 (or 11.006916 on C_7^{box 2}), OR whether
subadditivity + minrk + C_7/Cbar_7 bilevel optimization kills it!
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VTBAR_C7 = 7.0 / VT_C7


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def clique_mask(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    cl = A + np.eye(n, dtype=np.int8)
    mask = np.zeros((n, n, n, n), dtype=bool)
    for i, j, k, l in itertools.product(range(n), repeat=4):
        if cl[i, j] and cl[i, k] and cl[i, l] and cl[j, k] and cl[j, l] and cl[k, l]:
            mask[i, j, k, l] = True
    return mask


def apply_mode(X: np.ndarray, M: np.ndarray, mode: int) -> np.ndarray:
    n = X.shape[0]
    Xm = np.moveaxis(X, mode, 0).reshape(n, -1)
    Ym = (M @ Xm).reshape(n, n, n, n)
    return np.moveaxis(Ym, 0, mode)


def mode_rhos_ents(X: np.ndarray, th: np.ndarray):
    n = X.shape[0]
    rhos, ents = [], []
    for m in range(4):
        M = np.moveaxis(X, m, 0).reshape(n, -1)
        rho = M @ M.conj().T
        rho = 0.5 * (rho + rho.conj().T)
        ev = np.maximum(np.linalg.eigvalsh(rho), 0.0)
        s = float(np.sum(ev))
        if s > 0:
            ev /= s
        nz = ev > 1e-300
        ents.append(float(-np.sum(ev[nz] * np.log2(ev[nz]))))
        rhos.append(rho)
    return rhos, ents, float(sum(th[m] * ents[m] for m in range(4)))


def kn_ascent(T_in: np.ndarray, theta: tuple[float, float, float, float], n_iters: int = 80, init_g=None):
    n = T_in.shape[0]
    dtype = np.complex128 if np.iscomplexobj(T_in) else np.float64
    T = T_in.astype(dtype, copy=True)
    th = np.array(theta, dtype=np.float64)
    if init_g is not None:
        g_tot = [g.astype(dtype, copy=True) for g in init_g]
        for m in range(4):
            T = apply_mode(T, g_tot[m], m)
    else:
        g_tot = [np.eye(n, dtype=dtype) for _ in range(4)]
    T /= max(float(np.linalg.norm(T)), 1e-30)

    def mat_exp(H: np.ndarray, t: float) -> np.ndarray:
        H = 0.5 * (H + H.conj().T)
        ev, V = np.linalg.eigh(H)
        ev = np.clip(t * ev, -5.0, 5.0)
        return (V * np.exp(ev)[None, :]) @ V.conj().T

    rhos, ents, cur_obj = mode_rhos_ents(T, th)
    best_obj, best_T, best_g, best_ents = cur_obj, T.copy(), [g.copy() for g in g_tot], list(ents)
    for _ in range(n_iters):
        L_list = []
        for m in range(4):
            ev, V = np.linalg.eigh(rhos[m])
            ev_c = np.maximum(ev, 1e-15)
            L_list.append((V * (np.log(ev_c) + ents[m] * math.log(2.0))[None, :]) @ V.conj().T)
        TL_list = [apply_mode(T, L_list[mp], mp) if th[mp] > 0 else None for mp in range(4)]
        grads = []
        gn2 = 0.0
        for m in range(4):
            Gm = np.zeros((n, n), dtype=dtype)
            if th[m] > 0:
                Gm -= 2.0 * th[m] * (rhos[m] @ L_list[m])
            Tm = np.moveaxis(T, m, 0).reshape(n, -1)
            for mp in range(4):
                if mp == m or th[mp] == 0:
                    continue
                Mm = np.moveaxis(TL_list[mp], m, 0).reshape(n, -1)
                Gm -= 2.0 * th[mp] * (Mm @ Tm.conj().T)
            Gm = 0.5 * (Gm + Gm.conj().T)
            Gm -= (np.trace(Gm) / n) * np.eye(n, dtype=dtype)
            grads.append(Gm)
            gn2 += float(np.sum(np.abs(Gm) ** 2))
        if gn2 < 1e-14:
            break
        step = min(1.0, 2.0 / max(math.sqrt(gn2), 0.5))
        acc = False
        for _ls in range(9):
            X = T
            gs_s = []
            for m in range(4):
                Em = mat_exp(grads[m], step)
                gs_s.append(Em)
                X = apply_mode(X, Em, m)
            nx = float(np.linalg.norm(X))
            if nx > 0:
                X /= nx
                r2, e2, o2 = mode_rhos_ents(X, th)
                if o2 > cur_obj + 1e-12:
                    T, rhos, ents, cur_obj = X, r2, e2, o2
                    g_tot = [gs_s[m] @ g_tot[m] for m in range(4)]
                    for m in range(4):
                        g_tot[m] /= max(float(np.linalg.norm(g_tot[m])), 1e-30)
                    if cur_obj > best_obj:
                        best_obj, best_T, best_g, best_ents = cur_obj, T.copy(), [g.copy() for g in g_tot], list(ents)
                    acc = True
                    break
            step *= 0.4
        if not acc:
            break
    return {"F_kn": 2.0**best_obj, "ents": best_ents, "T_scaled": best_T, "g_tot": best_g}


def danskin_bilevel_small(A: np.ndarray, theta: tuple[float, float, float, float], seeds: int = 8, is_cpx: bool = False) -> dict:
    """Danskin bilevel minimization of F^theta_KN(T) over ALL clique-fitting 4-tensors on small graph A."""
    n = A.shape[0]
    mask = clique_mask(A)
    th = np.array(theta, dtype=np.float64)
    diag = np.arange(n)
    best_overall = 1e9
    best_details = {}

    for seed in range(seeds):
        rng = np.random.default_rng(7000 + seed)
        if is_cpx:
            T = np.where(mask, rng.normal(0.0, 0.5, (n, n, n, n)) + 1j * rng.normal(0.0, 0.5, (n, n, n, n)), 0.0)
        else:
            T = np.where(mask, rng.normal(0.0, 0.5, (n, n, n, n)), 0.0)
        if seed == 0:
            # Start from Haemers rank-min asymmetric lift!
            # Wait: for C_7, a rank-4 fitting matrix; for Cbar_7, Lovasz rank-3 fitting matrix!
            T = np.zeros((n, n, n, n), dtype=np.complex128 if is_cpx else np.float64)
            # Minimal clique cover as clean start for seed 0
            for v in range(n):
                T[v, v, v, v] = 1.0
        T[diag, diag, diag, diag] = 1.0
        g_warm = None
        best_s = 1e9
        best_Ts = T.copy()
        for it in range(50):
            kn = kn_ascent(T, theta, n_iters=35, init_g=g_warm)
            g_warm = kn["g_tot"]
            if kn["F_kn"] < best_s:
                best_s = kn["F_kn"]
                best_Ts = T.copy()
            # Danskin gradient
            gT = T.copy()
            for m in range(4):
                gT = apply_mode(gT, g_warm[m], m)
            nrm = float(np.linalg.norm(gT))
            rhos, ents, _ = mode_rhos_ents(kn["T_scaled"], th)
            G_Y = np.zeros_like(kn["T_scaled"])
            for m in range(4):
                if th[m] == 0:
                    continue
                ev, V = np.linalg.eigh(rhos[m])
                ev_c = np.maximum(ev, 1e-15)
                Lm = (V * (np.log(ev_c) + ents[m] * math.log(2.0))[None, :]) @ V.conj().T
                G_Y -= 2.0 * th[m] * apply_mode(kn["T_scaled"], Lm, m)
            G_T = G_Y
            for m in range(4):
                G_T = apply_mode(G_T, g_warm[m].conj().T, m)
            G_T = np.where(mask, G_T / max(nrm * math.log(2.0), 1e-15), 0.0)
            gn = float(np.linalg.norm(G_T))
            if gn < 1e-12:
                break
            lr = 0.35 / math.sqrt(1.0 + 0.15 * it)
            T = T - (lr / gn) * G_T
            d = T[diag, diag, diag, diag]
            ad = np.abs(d)
            T[diag, diag, diag, diag] = np.where(ad < 1.0, np.where(ad > 1e-12, d / ad, 1.0), d)
        kn_fin = kn_ascent(best_Ts, theta, n_iters=140, init_g=None)
        ranks = [
            int(np.sum(np.linalg.svd(np.moveaxis(best_Ts, m, 0).reshape(n, -1), compute_uv=False) > 1e-6))
            for m in range(4)
        ]
        if kn_fin["F_kn"] < best_overall:
            best_overall = float(kn_fin["F_kn"])
            best_details = {
                "seed": seed,
                "F_kn": round(float(kn_fin["F_kn"]), 6),
                "ents": [round(e, 5) for e in kn_fin["ents"]],
                "approx_ranks": ranks,
            }
    return best_details


def main() -> int:
    A7 = build_cycle(7)
    A7c = build_complement(A7)
    A5 = build_cycle(5)

    thetas = {
        "asym_5_6": (5.0 / 6.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0),
        "asym_85_05": (0.85, 0.05, 0.05, 0.05),
        "asym_90_10_0_0": (0.90, 0.10, 0.00, 0.00),
    }

    out = {}
    for name, th in thetas.items():
        print(f"=== Asymmetric theta = {name} {tuple(round(x, 4) for x in th)} ===")
        r_c7 = danskin_bilevel_small(A7, th, seeds=8, is_cpx=False)
        r_c7_cpx = danskin_bilevel_small(A7, th, seeds=4, is_cpx=True)
        r_c7c = danskin_bilevel_small(A7c, th, seeds=8, is_cpx=False)
        r_c5 = danskin_bilevel_small(A5, th, seeds=4, is_cpx=False)
        # Analytic subadditivity lower bound on C_7^n (from Bucket 16 R_0 >= 3.5^n):
        # F^theta >= R_0^{theta_0 + theta_3}
        exp_subadd = th[0] + th[3]
        c7_subadd_rate = 3.5 ** exp_subadd
        g27_lift = (7.0 ** th[0]) * (27.0 ** (1.0 - th[0]))
        print(f"  G_27 exact Haemers-lift UB = {g27_lift:.6f} (< 9.0!)")
        print(f"  C_7  bilevel real={r_c7['F_kn']:.6f}, cpx={r_c7_cpx['F_kn']:.6f} (vs vt=3.317667), subadd_all_n_LB=3.5^{exp_subadd:.4f}={c7_subadd_rate:.6f}")
        print(f"  Cbar_7 bilevel={r_c7c['F_kn']:.6f} (vs W32.3 kill={VTBAR_C7:.6f}, exact LB=3^{th[0]:.4f}={3**th[0]:.6f})")
        print(f"  C_5  bilevel={r_c5['F_kn']:.6f} (vs sqrt(5)={math.sqrt(5):.6f})")
        out[name] = {
            "theta": list(th),
            "g27_haemers_lift_ub": round(g27_lift, 6),
            "c7_real": r_c7,
            "c7_cpx": r_c7_cpx,
            "c7_subadd_all_n_rate_lb": round(c7_subadd_rate, 6),
            "cbar7_real": r_c7c,
            "c5_real": r_c5,
        }

    out_path = Path(__file__).resolve().parents[1] / "data" / "t4_asym_theta_gate_check.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
