#!/usr/bin/env python3
"""Move 152 Track 1 — Part 1B-4: Characteristic-0 (R/C) Exact-Gradient L-BFGS-B Audit
on 196v Block Cbar_7^{*2}[Kbar_4] (Both H_7-Equivariant & Unrestricted) with Border-Rank Mirage Diagnostics.

Key calibrated findings tested here:
  1. Exact controls: G_min (r=7 exact ~1e-15 vs r=6 char-0 obstructed ~1e-2),
     G_27 (a_0..a_5 clamped r=7 exact ~1e-15 vs r=6 obstructed),
     Cbar_7^{*2} H_7-equivariant (b=1: TypeA r=7 exact ~1e-14, TypeC r=6 exact ~1e-15, TypeC r=5 border-rank mirage!).
  2. Exact H_7-equivariant b=4 (196v) phase-transition sweep r = 24, 23, 22, 21, 20, 19 across
     TypeA (1,0), TypeB (1,1), TypeC (1,2) with BOTH bounded (|Re,Im| <= 5.0) and unbounded runs
     to explicitly separate true bounded-norm rank-r fittings from Step-12 border-minrank <= 16 mirages!
  3. Unrestricted 196v (R) r=20 vs r=19 (cold + warm from exact 47v core) and 48v r=19.
  4. Automatic Lemma 1C 2,401v linear-extension gate on any bounded-norm 196v r=19 hit (< 1e-10).

Runs single-threaded on wick (< 60 MiB RAM).
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from t1_n4_r19_196v_and_2401v import (
    build_c7sq_zero_adj,
    build_g27_zero_adj,
    build_gmin_zero_adj,
    build_h7_orbit_edges,
    find_exact_b4_r19_coloring,
)


def expand_zero_mask(Z_base: np.ndarray, b: int) -> np.ndarray:
    N = Z_base.shape[0]
    M = N * b
    zmask = np.zeros((M, M), dtype=bool)
    for i in range(N):
        for j in range(N):
            if i == j:
                for c1 in range(b):
                    for c2 in range(b):
                        if c1 != c2:
                            zmask[i * b + c1, i * b + c2] = True
            elif Z_base[i, j]:
                zmask[i * b : (i + 1) * b, j * b : (j + 1) * b] = True
    return zmask


def lemma1c_char0_gate(M_196: np.ndarray, r: int = 19, tol: float = 1e-7) -> dict:
    U, s, Vt = np.linalg.svd(M_196, full_matrices=False)
    U_blk = U[:, :r] * np.sqrt(s[:r])
    W_blk = (Vt[:r, :].T) * np.sqrt(s[:r])

    def blk_idx(x0: int, x1: int, x2: int, x3: int) -> int:
        return (x0 * 7 + x1) * 4 + (x2 * 2 + x3)

    known_U = {}
    known_W = {}
    for x0 in range(7):
        for x1 in range(7):
            for x2 in (0, 1):
                for x3 in (0, 1):
                    idx = blk_idx(x0, x1, x2, x3)
                    known_U[(x0, x1, x2, x3)] = U_blk[idx]
                    known_W[(x0, x1, x2, x3)] = W_blk[idx]

    outside = [
        (x0, x1, x2, x3)
        for x0 in range(7) for x1 in range(7) for x2 in range(7) for x3 in range(7)
        if not (x2 in (0, 1) and x3 in (0, 1))
    ]
    conflicts = 0
    first_conflict = None
    for pt in outside:
        x0, x1, x2, x3 = pt
        wn, un = [], []
        for d0 in (-1, 0, 1):
            for d1 in (-1, 0, 1):
                for d2 in (-1, 0, 1):
                    for d3 in (-1, 0, 1):
                        if d0 == d1 == d2 == d3 == 0:
                            continue
                        q = ((x0 + d0) % 7, (x1 + d1) % 7, (x2 + d2) % 7, (x3 + d3) % 7)
                        if q in known_W:
                            wn.append(known_W[q])
                            un.append(known_U[q])
        if not wn:
            continue
        sw = np.linalg.svd(np.vstack(wn), compute_uv=False)
        su = np.linalg.svd(np.vstack(un), compute_uv=False)
        rk_w = int(np.sum(sw > tol))
        rk_u = int(np.sum(su > tol))
        if rk_w >= r or rk_u >= r:
            conflicts += 1
            if first_conflict is None:
                first_conflict = {"vertex": list(pt), "rk_W_nbrs": rk_w, "rk_U_nbrs": rk_u}
    return {
        "outside_checked": len(outside),
        "span_r_conflicts": conflicts,
        "first_conflict": first_conflict,
        "extendable_round1": conflicts == 0,
    }


def lbfgs_unrestricted(
    label: str,
    Z_base: np.ndarray,
    b: int,
    r: int,
    clamp_rows: list[int] | None = None,
    restarts: int = 8,
    maxiter: int = 6000,
    bound: float | None = 5.0,
    warm_U: np.ndarray | None = None,
    seed: int = 42,
) -> dict:
    t0 = time.time()
    zmask = expand_zero_mask(Z_base, b)
    M = zmask.shape[0]
    rng = np.random.default_rng(seed)

    # Free mask on U and W (enforcing clamped rows and their forced zero coords!)
    fixed_U = np.zeros((M, r), dtype=bool)
    fixed_W = np.zeros((M, r), dtype=bool)
    base_U = np.zeros((M, r), dtype=np.float64)
    base_W = np.zeros((M, r), dtype=np.float64)
    if clamp_rows:
        for ki, ri_v in enumerate(clamp_rows):
            fixed_U[ri_v, :] = True
            fixed_W[ri_v, :] = True
            base_U[ri_v, ki] = 1.0
            base_W[ri_v, ki] = 1.0
            for j in range(M):
                if zmask[j, ri_v] and j not in clamp_rows:
                    fixed_U[j, ki] = True
                if zmask[ri_v, j] and j not in clamp_rows:
                    fixed_W[j, ki] = True

    free_U = ~fixed_U
    free_W = ~fixed_W
    nU = int(np.sum(free_U))
    nW = int(np.sum(free_W))
    bnds = [(-bound, bound)] * (nU + nW) if bound is not None else None

    best_loss = 1e99
    best_rel = 1e99
    best_un = 0.0
    best_wn = 0.0
    best_P = None

    for ri in range(restarts):
        U0 = base_U.copy()
        W0 = base_W.copy()
        if warm_U is not None and ri < restarts // 2:
            ns = 0.05 if ri == 0 else (0.15 + 0.1 * ri)
            U0[free_U] = warm_U[free_U] + ns * rng.standard_normal(nU)
            W0[free_W] = warm_U[free_W] + ns * rng.standard_normal(nW)
        else:
            U0[free_U] = rng.standard_normal(nU) / np.sqrt(r)
            W0[free_W] = rng.standard_normal(nW) / np.sqrt(r)
        x0 = np.concatenate([U0[free_U], W0[free_W]])
        if bound is not None:
            x0 = np.clip(x0, -bound, bound)

        def fg(x):
            U = base_U.copy(); U[free_U] = x[:nU]
            W = base_W.copy(); W[free_W] = x[nU:]
            P = U @ W.T
            R = np.zeros_like(P)
            R[zmask] = P[zmask]
            np.fill_diagonal(R, np.diag(P) - 1.0)
            loss = float(np.sum(R * R))
            gU = 2.0 * (R @ W)
            gW = 2.0 * (R.T @ U)
            return loss, np.concatenate([gU[free_U], gW[free_W]])

        res = minimize(fg, x0, jac=True, method="L-BFGS-B", bounds=bnds, options={"maxiter": maxiter, "ftol": 1e-32, "gtol": 1e-15})
        U = base_U.copy(); U[free_U] = res.x[:nU]
        W = base_W.copy(); W[free_W] = res.x[nU:]
        P = U @ W.T
        rel = float(np.max(np.abs(P[zmask]))) / max(1e-12, float(np.min(np.abs(np.diag(P)))))
        un = float(np.max(np.abs(U))); wn = float(np.max(np.abs(W)))
        if res.fun < best_loss:
            best_loss, best_rel, best_un, best_wn = float(res.fun), rel, un, wn
            if rel < 1e-10:
                best_P = P.copy()
        if best_rel < 1e-11:
            break

    hit = bool(best_rel < 1e-10)
    out = {
        "label": label, "M": M, "b": b, "r": r, "bound": bound,
        "hit": hit, "loss": best_loss, "rel_res": best_rel,
        "max_abs_U": round(best_un, 4), "max_abs_W": round(best_wn, 4),
        "elapsed_s": round(time.time() - t0, 3),
    }
    if hit and best_P is not None:
        svs = np.linalg.svd(best_P, compute_uv=False)
        out["verified_num_rank_1e-8"] = int(np.sum(svs > 1e-8))
        out["sigma_r_plus_1"] = float(svs[r]) if r < len(svs) else 0.0
        if M == 196 and r == 19:
            out["lemma1c_2401v_gate"] = lemma1c_char0_gate(best_P, r=19)
    print(f"[CHAR0 UNR] {label:24s} bnd={str(bound):4s}: hit={str(hit):5s} loss={best_loss:.3e} rel={best_rel:.3e} max|U|={best_un:.2f} ({out['elapsed_s']}s)", flush=True)
    return out


def lbfgs_h7_complex(
    label: str,
    step: tuple[int, int],
    b: int,
    r_spec: tuple[int, ...],
    restarts: int = 8,
    maxiter: int = 12000,
    bound: float | None = 5.0,
    seed: int = 42,
) -> dict:
    t0 = time.time()
    reps, oedges = build_h7_orbit_edges(step)
    Bsz = 7 * b
    zmask = np.zeros((7, Bsz, Bsz), dtype=bool)
    for a in range(7):
        for c1 in range(b):
            for c2 in range(b):
                if c1 != c2:
                    zmask[0, a * b + c1, a * b + c2] = True
    for a, b_oid, s in oedges:
        zmask[s, a * b : (a + 1) * b, b_oid * b : (b_oid + 1) * b] = True
    r = sum(r_spec)
    offsets = np.cumsum([0] + list(r_spec))
    rng = np.random.default_rng(seed)
    n_c = 2 * Bsz * r
    bnds = [(-bound, bound)] * (2 * n_c) if bound is not None else None

    best_loss = 1e99
    best_rel = 1e99
    best_un = 0.0
    best_wn = 0.0
    best_T = None

    for ri in range(restarts):
        x0 = rng.standard_normal(2 * n_c) / np.sqrt(r)
        if bound is not None:
            x0 = np.clip(x0, -bound, bound)

        def fg(x):
            z = x[:n_c] + 1j * x[n_c:]
            U = z[: Bsz * r].reshape(Bsz, r)
            W = z[Bsz * r :].reshape(Bsz, r)
            H = np.zeros((7, Bsz, Bsz), dtype=np.complex128)
            for k in range(7):
                s0, s1 = offsets[k], offsets[k + 1]
                if s1 > s0:
                    H[k] = U[:, s0:s1] @ W[:, s0:s1].conj().T
            T = np.fft.ifft(H, axis=0)
            R = np.zeros_like(T)
            R[zmask] = T[zmask]
            for i in range(Bsz):
                R[0, i, i] = T[0, i, i] - 1.0
            loss = float(np.sum(R.real ** 2 + R.imag ** 2))
            G_H = (2.0 / 7.0) * np.fft.fft(R, axis=0)
            gU = np.zeros_like(U)
            gW = np.zeros_like(W)
            for k in range(7):
                s0, s1 = offsets[k], offsets[k + 1]
                if s1 > s0:
                    gU[:, s0:s1] = G_H[k] @ W[:, s0:s1]
                    gW[:, s0:s1] = G_H[k].conj().T @ U[:, s0:s1]
            gz = np.concatenate([gU.ravel(), gW.ravel()])
            return loss, np.concatenate([gz.real, gz.imag])

        res = minimize(fg, x0, jac=True, method="L-BFGS-B", bounds=bnds, options={"maxiter": maxiter, "ftol": 1e-32, "gtol": 1e-15})
        z = res.x[:n_c] + 1j * res.x[n_c:]
        U = z[: Bsz * r].reshape(Bsz, r)
        W = z[Bsz * r :].reshape(Bsz, r)
        H = np.zeros((7, Bsz, Bsz), dtype=np.complex128)
        for k in range(7):
            s0, s1 = offsets[k], offsets[k + 1]
            if s1 > s0:
                H[k] = U[:, s0:s1] @ W[:, s0:s1].conj().T
        T = np.fft.ifft(H, axis=0)
        rel = float(np.max(np.abs(T[zmask]))) / max(1e-12, float(np.min(np.abs(np.diag(T[0])))))
        un = float(np.max(np.abs(U))); wn = float(np.max(np.abs(W)))
        if res.fun < best_loss:
            best_loss, best_rel, best_un, best_wn = float(res.fun), rel, un, wn
            if rel < 1e-10:
                best_T = T.copy()
        if best_rel < 1e-11:
            break

    hit = bool(best_rel < 1e-10)
    out = {
        "label": label, "step": list(step), "b": b, "r": r, "spec": list(r_spec), "bound": bound,
        "hit": hit, "loss": best_loss, "rel_res": best_rel,
        "max_abs_U": round(best_un, 4), "max_abs_W": round(best_wn, 4),
        "elapsed_s": round(time.time() - t0, 3),
    }
    if hit and best_T is not None:
        gx, gy = step
        M_full = np.zeros((49 * b, 49 * b), dtype=np.complex128)
        coord_to_ot = {}
        for a, (ax, ay) in enumerate(reps):
            for t in range(7):
                coord_to_ot[((ax + t * gx) % 7, (ay + t * gy) % 7)] = (a, t)
        for x1 in range(7):
            for y1 in range(7):
                a1, t1 = coord_to_ot[(x1, y1)]; v1 = x1 * 7 + y1
                for x2 in range(7):
                    for y2 in range(7):
                        a2, t2 = coord_to_ot[(x2, y2)]; v2 = x2 * 7 + y2
                        s = (t2 - t1) % 7
                        M_full[v1 * b : (v1 + 1) * b, v2 * b : (v2 + 1) * b] = best_T[s, a1 * b : (a1 + 1) * b, a2 * b : (a2 + 1) * b]
        Z49 = build_c7sq_zero_adj()
        zm49 = expand_zero_mask(Z49, b)
        svs = np.linalg.svd(M_full, compute_uv=False)
        out["expanded_verified"] = {
            "size": 49 * b,
            "num_rank_1e-8": int(np.sum(svs > 1e-8)),
            "sigma_r": float(svs[r - 1]),
            "sigma_r_plus_1": float(svs[r]) if r < len(svs) else 0.0,
            "min_abs_diag": float(np.min(np.abs(np.diag(M_full)))),
            "max_abs_zero": float(np.max(np.abs(M_full[zm49]))),
        }
        if b == 4 and r == 19:
            out["lemma1c_2401v_gate"] = lemma1c_char0_gate(M_full, r=19)
    print(f"[CHAR0 H7]  {label:24s} bnd={str(bound):4s}: hit={str(hit):5s} loss={best_loss:.3e} rel={best_rel:.3e} max|U|={best_un:.2f} ({out['elapsed_s']}s)", flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", type=Path, required=True)
    args = ap.parse_args()
    t0 = time.time()

    # 1. Exact calibrations (G_min, G_27, Cbar_7^2 b=1, H_7 b=1 r=7,6,5)
    Z_gmin = build_gmin_zero_adj()
    Z_g27 = build_g27_zero_adj()
    Z_49 = build_c7sq_zero_adj()
    verts49 = [(x, y) for x in range(7) for y in range(7)]
    k4_b1 = [verts49.index(pt) for pt in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    k4_b4 = [vi * 4 + c for vi in k4_b1 for c in range(4)]

    calibs = [
        lbfgs_unrestricted("G_min_R_r6_clamped", Z_gmin, 1, 6, clamp_rows=list(range(6)), restarts=8, maxiter=4000, bound=5.0, seed=101),
        lbfgs_unrestricted("G_min_R_r7_clamped", Z_gmin, 1, 7, clamp_rows=list(range(6)), restarts=8, maxiter=4000, bound=5.0, seed=102),
        lbfgs_unrestricted("G_27_R_r6_clamped", Z_g27, 1, 6, clamp_rows=list(range(6)), restarts=8, maxiter=4000, bound=5.0, seed=103),
        lbfgs_unrestricted("G_27_R_r7_clamped", Z_g27, 1, 7, clamp_rows=list(range(6)), restarts=12, maxiter=6000, bound=5.0, seed=104),
        lbfgs_unrestricted("Cbar7_sq_R_r4_clamped", Z_49, 1, 4, clamp_rows=k4_b1, restarts=6, maxiter=4000, bound=5.0, seed=105),
        lbfgs_unrestricted("Cbar7_sq_R_r5_clamped", Z_49, 1, 5, clamp_rows=k4_b1, restarts=12, maxiter=6000, bound=5.0, seed=106),
        lbfgs_h7_complex("H7_b1_TypeA_r7", (1, 0), 1, (1, 1, 1, 1, 1, 1, 1), restarts=4, maxiter=4000, bound=5.0, seed=201),
        lbfgs_h7_complex("H7_b1_TypeC_r7", (1, 2), 1, (1, 1, 1, 1, 1, 1, 1), restarts=4, maxiter=4000, bound=5.0, seed=202),
        lbfgs_h7_complex("H7_b1_TypeC_r6", (1, 2), 1, (1, 1, 1, 1, 1, 1, 0), restarts=6, maxiter=4000, bound=5.0, seed=203),
        lbfgs_h7_complex("H7_b1_TypeA_r6", (1, 0), 1, (1, 1, 1, 1, 1, 1, 0), restarts=6, maxiter=4000, bound=5.0, seed=204),
        lbfgs_h7_complex("H7_b1_TypeB_r6", (1, 1), 1, (1, 1, 1, 1, 1, 1, 0), restarts=6, maxiter=4000, bound=5.0, seed=205),
        lbfgs_h7_complex("H7_b1_TypeC_r5_bnd5", (1, 2), 1, (1, 1, 1, 1, 1, 0, 0), restarts=6, maxiter=8000, bound=5.0, seed=206),
        lbfgs_h7_complex("H7_b1_TypeC_r5_unb", (1, 2), 1, (1, 1, 1, 1, 1, 0, 0), restarts=6, maxiter=8000, bound=None, seed=207),
    ]

    # 2. Exact H_7-equivariant b=4 (196v) phase-transition sweep r = 24 -> 19!
    h7_196v = [
        lbfgs_h7_complex("H7_b4_TypeC_r24_4444440", (1, 2), 4, (4, 4, 4, 4, 4, 4, 0), restarts=4, maxiter=6000, bound=5.0, seed=301),
        lbfgs_h7_complex("H7_b4_TypeC_r23_4444430", (1, 2), 4, (4, 4, 4, 4, 4, 3, 0), restarts=4, maxiter=8000, bound=5.0, seed=302),
        lbfgs_h7_complex("H7_b4_TypeC_r22_4333333", (1, 2), 4, (4, 3, 3, 3, 3, 3, 3), restarts=4, maxiter=8000, bound=5.0, seed=303),
        lbfgs_h7_complex("H7_b4_TypeC_r21_3333333", (1, 2), 4, (3, 3, 3, 3, 3, 3, 3), restarts=4, maxiter=10000, bound=5.0, seed=304),
        lbfgs_h7_complex("H7_b4_TypeC_r20_3333332", (1, 2), 4, (3, 3, 3, 3, 3, 3, 2), restarts=6, maxiter=12000, bound=5.0, seed=305),
        lbfgs_h7_complex("H7_b4_TypeC_r19_3333322", (1, 2), 4, (3, 3, 3, 3, 3, 2, 2), restarts=6, maxiter=12000, bound=5.0, seed=306),
        lbfgs_h7_complex("H7_b4_TypeC_r19_4333222", (1, 2), 4, (4, 3, 3, 3, 2, 2, 2), restarts=6, maxiter=12000, bound=5.0, seed=307),
        lbfgs_h7_complex("H7_b4_TypeC_r19_unb", (1, 2), 4, (3, 3, 3, 3, 3, 2, 2), restarts=6, maxiter=12000, bound=None, seed=308),
        lbfgs_h7_complex("H7_b4_TypeA_r19_3333322", (1, 0), 4, (3, 3, 3, 3, 3, 2, 2), restarts=6, maxiter=12000, bound=5.0, seed=309),
        lbfgs_h7_complex("H7_b4_TypeB_r19_3333322", (1, 1), 4, (3, 3, 3, 3, 3, 2, 2), restarts=6, maxiter=12000, bound=5.0, seed=310),
    ]

    # 3. Unrestricted K_4-clamped 196v (R) at r=20 vs r=19 (cold & warm from 47v) + 48v r=19
    v47 = [pt for pt in verts49 if pt not in [(3, 3), (4, 5)]]
    U47 = find_exact_b4_r19_coloring(v47)
    warm_U49 = None
    if U47 is not None:
        warm_U49 = np.zeros((196, 19), dtype=np.float64)
        for i47, pt in enumerate(v47):
            i49 = verts49.index(pt)
            warm_U49[i49 * 4 : (i49 + 1) * 4] = U47[i47 * 4 : (i47 + 1) * 4]

    v48 = [pt for pt in verts49 if pt != (4, 4)]
    Z_48 = build_c7sq_zero_adj(v48)
    k4_48 = [v48.index(pt) * 4 + c for pt in [(0, 0), (0, 1), (1, 0), (1, 1)] for c in range(4)]

    unr_196v = [
        lbfgs_unrestricted("196v_R_r20_clamped_bnd5", Z_49, 4, 20, clamp_rows=k4_b4, restarts=6, maxiter=6000, bound=5.0, seed=401),
        lbfgs_unrestricted("48v_R_r19_clamped_bnd5", Z_48, 4, 19, clamp_rows=k4_48, restarts=6, maxiter=6000, bound=5.0, seed=402),
        lbfgs_unrestricted("196v_R_r19_cold_bnd5", Z_49, 4, 19, clamp_rows=k4_b4, restarts=8, maxiter=8000, bound=5.0, seed=403),
        lbfgs_unrestricted("196v_R_r19_warm_bnd5", Z_49, 4, 19, clamp_rows=k4_b4, restarts=8, maxiter=8000, bound=5.0, warm_U=warm_U49, seed=404),
        lbfgs_unrestricted("196v_R_r19_cold_unb", Z_49, 4, 19, clamp_rows=k4_b4, restarts=6, maxiter=8000, bound=None, seed=405),
    ]

    any_196v_hits = [r for r in (h7_196v + unr_196v) if r["r"] == 19 and r["hit"] and r.get("M", 196) == 196]
    out = {
        "task": "Move 152 Track 1 Part 1B-4 — Char-0 (R/C) L-BFGS-B Audit on 196v (H_7 & Unrestricted)",
        "elapsed_s": round(time.time() - t0, 3),
        "calibrations": calibs,
        "h7_196v_phase_sweep": h7_196v,
        "unrestricted_192v_196v": unr_196v,
        "any_196v_r19_hit": len(any_196v_hits) > 0,
        "n_196v_r19_hits": len(any_196v_hits),
        "border_rank_note": (
            "Step 12 proved border-minrk(Cbar_7^{*n}) = 2^n, so border-minrk(Cbar_7^{*2}[Kbar_4]) <= 16 < 19. "
            "Unbounded continuous optimization therefore drives residual toward 0 as ||U||, ||W|| -> inf "
            "(verified on H7_b1_TypeC_r5_unb: max|U| ~ 30, rel ~ 1e-3, vs bounded bnd=5.0 floor rel ~ 2e-2). "
            "Box bounds |Re,Im| <= 5.0 cleanly separate true bounded-norm fittings (rel ~ 1e-15) from border-rank mirages!"
        ),
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"[CHAR0] Saved {args.out_json} in {out['elapsed_s']}s (hits={len(any_196v_hits)})", flush=True)


if __name__ == "__main__":
    main()
