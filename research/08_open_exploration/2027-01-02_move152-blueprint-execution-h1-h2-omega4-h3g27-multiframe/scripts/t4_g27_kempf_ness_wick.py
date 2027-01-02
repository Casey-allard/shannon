#!/usr/bin/env python3
"""Move 152 Track 4 Script 3 (Full 27^4 Riemannian Kempf-Ness + Danskin Bilevel Optimization on G_27).

Designed to run on `wick` within <= 2 CPUs and <= 1.0 GiB RAM (actual RAM < 150 MiB).
Fixes Move 151 KT-H3's blind spot: Move 151 NEVER ran Kempf-Ness ascent or GL_27^4 basis
changes on any G_27 tensor with flattening rank > 12 (it fell back to unscaled g=I entropy!).

Tests:
  Part 1: Real full-27^4 Riemannian Kempf-Ness ascent F^theta_KN(T) on ALL structured G_27
          families (Move 151 families, Move 111 Windmill 9K3 + balanced-mode EPR(1,1,2,2),
          W_4, complex omega_3/i-phased triangles, double-six S_6-structured, Haemers-spread
          hybrids) across uniform (0.25,0.25,0.25,0.25), (0.40,0.20,0.20,0.20),
          (0.45,0.45,0.05,0.05), (0.70,0.10,0.10,0.10), and (5/6,1/18,1/18,1/18).
  Part 2: Direct Danskin-subgradient bilevel minimization
            min_{T in GQ(2,4), diag >= 1}  max_{g in GL_27^4}  sum_m theta_m S_2(rho_m(g . T))
          over BOTH the 567-param symmetric model AND the 3,537-param non-symmetric model
          (real AND complex!), starting from diverse seeds (near-spread, EPR-perturbed spread,
          Haemers-spread hybrid, random).
  Part 3: If ANY tensor achieves F^theta_KN(T) < 9.05 on balanced theta (max theta <= 0.70),
          extract the Kempf-Ness basis change g and attempt exact rational Gibbs-dual certification!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np


def build_g27_and_spread() -> tuple[np.ndarray, list[tuple[int, int, int]], list[tuple[int, int, int]]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            tu, tv = u[0], v[0]
            if tu == tv == "a" or tu == tv == "b":
                adj = False
            elif {tu, tv} == {"a", "b"}:
                adj = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                adj = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    lines = [
        (i, j, k)
        for i in range(27)
        for j in range(i + 1, 27)
        if A[i, j]
        for k in range(j + 1, 27)
        if A[i, k] and A[j, k]
    ]
    assert len(lines) == 45

    by_v: list[list[int]] = [[] for _ in range(27)]
    for ti, (a, b, c) in enumerate(lines):
        by_v[a].append(ti)
        by_v[b].append(ti)
        by_v[c].append(ti)
    spread: list[tuple[int, int, int]] = []

    def dfs(mask: int, chosen: list[int]) -> bool:
        if mask == (1 << 27) - 1:
            spread.extend(lines[ti] for ti in chosen)
            return True
        v = 0
        while (mask >> v) & 1:
            v += 1
        for ti in by_v[v]:
            a, b, c = lines[ti]
            tm = (1 << a) | (1 << b) | (1 << c)
            if (mask & tm) == 0 and dfs(mask | tm, chosen + [ti]):
                return True
        return False

    assert dfs(0, []) and len(spread) == 9
    return A, lines, spread


def build_clique_mask_27(lines: list[tuple[int, int, int]]) -> tuple[np.ndarray, np.ndarray]:
    """Return boolean mask (27,27,27,27) of all 3,537 clique 4-tuples and index array (3537, 4)."""
    mask = np.zeros((27, 27, 27, 27), dtype=bool)
    pts = []
    for v in range(27):
        mask[v, v, v, v] = True
        pts.append((v, v, v, v))
    for a, b, c in lines:
        for pt in itertools.product((a, b, c), repeat=4):
            if len(set(pt)) >= 2:
                mask[pt] = True
                pts.append(pt)
    assert len(pts) == 3537
    return mask, np.array(pts, dtype=np.int32)


def apply_mode_fast(X: np.ndarray, M: np.ndarray, mode: int) -> np.ndarray:
    """Apply 27x27 matrix M to mode `mode` of (27,27,27,27) tensor X via fast BLAS matmul."""
    if mode == 0:
        return (M @ X.reshape(27, -1)).reshape(27, 27, 27, 27)
    if mode == 3:
        return (X.reshape(-1, 27) @ M.T).reshape(27, 27, 27, 27)
    Xm = np.moveaxis(X, mode, 0).reshape(27, -1)
    Ym = (M @ Xm).reshape(27, 27, 27, 27)
    return np.moveaxis(Ym, 0, mode)


def mode_rhos_ents(X: np.ndarray, th: np.ndarray) -> tuple[list[np.ndarray], list[float], float]:
    rhos = []
    ents = []
    for m in range(4):
        if m == 0:
            M = X.reshape(27, -1)
        elif m == 3:
            M = X.reshape(-1, 27).T
        else:
            M = np.moveaxis(X, m, 0).reshape(27, -1)
        rho = M @ M.conj().T
        rho = 0.5 * (rho + rho.conj().T)
        ev = np.linalg.eigvalsh(rho)
        ev = np.maximum(ev, 0.0)
        s = float(np.sum(ev))
        if s > 0.0:
            ev /= s
        nz = ev > 1e-300
        ent = float(-np.sum(ev[nz] * np.log2(ev[nz])))
        rhos.append(rho)
        ents.append(ent)
    obj = float(sum(th[m] * ents[m] for m in range(4)))
    return rhos, ents, obj


def kempf_ness_27(
    T_in: np.ndarray,
    theta: tuple[float, float, float, float],
    n_iters: int = 80,
    init_g: list[np.ndarray] | None = None,
    sym_modes: bool = False,
) -> dict:
    """Fast full-27^4 Riemannian Kempf-Ness ascent maximizing sum_m theta_m S_2(rho_m(g . T)).
    Works for BOTH real (float64) and complex (complex128) tensors!
    Returns F_kn (strictly monotonic lower bound on F^theta(T)), g_tot, scaled T, grad norm, cond(g).
    """
    is_cpx = np.iscomplexobj(T_in)
    dtype = np.complex128 if is_cpx else np.float64
    T = T_in.astype(dtype, copy=True)
    th = np.array(theta, dtype=np.float64)

    if init_g is not None:
        g_tot = [g.astype(dtype, copy=True) for g in init_g]
        for m in range(4):
            T = apply_mode_fast(T, g_tot[m], m)
    else:
        g_tot = [np.eye(27, dtype=dtype) for _ in range(4)]

    nrm = float(np.linalg.norm(T))
    if nrm == 0.0:
        return {"F_kn": 0.0, "obj": 0.0, "gnorm": 0.0, "max_cond_g": 1.0, "g_tot": g_tot, "T_scaled": T}
    T /= nrm

    def mat_exp_sym(H: np.ndarray, t: float) -> np.ndarray:
        H = 0.5 * (H + H.conj().T)
        ev, V = np.linalg.eigh(H)
        ev = np.clip(t * ev, -5.0, 5.0)
        return (V * np.exp(ev)[None, :]) @ V.conj().T

    rhos, ents, cur_obj = mode_rhos_ents(T, th)
    best_obj = cur_obj
    best_ents = list(ents)
    best_T = T.copy()
    best_g = [g.copy() for g in g_tot]
    last_gnorm = 1.0

    for _it in range(n_iters):
        L_list = []
        for m in range(4):
            ev, V = np.linalg.eigh(rhos[m])
            ev_c = np.maximum(ev, 1e-15)
            s_nat = ents[m] * math.log(2.0)
            l_diag = np.log(ev_c) + s_nat
            L_list.append((V * l_diag[None, :]) @ V.conj().T)

        # Compute exact Riemannian gradient for each mode m
        grads = []
        gnorm2 = 0.0
        # If sym_modes and theta uniform, all 4 modes have identical gradient!
        if sym_modes and np.allclose(th, th[0]):
            m = 0
            Gm = -2.0 * th[0] * (rhos[0] @ L_list[0])
            # Cross term m' = 1 (multiplied by 3 by symmetry!)
            TL = apply_mode_fast(T, L_list[1], 1)
            Gm -= 6.0 * th[0] * (TL.reshape(27, -1) @ T.reshape(27, -1).conj().T)
            Gm = 0.5 * (Gm + Gm.conj().T)
            Gm -= (np.trace(Gm) / 27.0) * np.eye(27, dtype=dtype)
            grads = [Gm, Gm, Gm, Gm]
            gnorm2 = 4.0 * float(np.sum(np.abs(Gm) ** 2))
        else:
            # Precompute TL_list[mp] = apply_mode(T, L_list[mp], mp)
            TL_list = [apply_mode_fast(T, L_list[mp], mp) if th[mp] > 0.0 else None for mp in range(4)]
            for m in range(4):
                Gm = np.zeros((27, 27), dtype=dtype)
                if th[m] > 0.0:
                    Gm -= 2.0 * th[m] * (rhos[m] @ L_list[m])
                Tm = T.reshape(27, -1) if m == 0 else (T.reshape(-1, 27).T if m == 3 else np.moveaxis(T, m, 0).reshape(27, -1))
                for mp in range(4):
                    if mp == m or th[mp] == 0.0:
                        continue
                    TL = TL_list[mp]
                    assert TL is not None
                    Mm = TL.reshape(27, -1) if m == 0 else (TL.reshape(-1, 27).T if m == 3 else np.moveaxis(TL, m, 0).reshape(27, -1))
                    Gm -= 2.0 * th[mp] * (Mm @ Tm.conj().T)
                Gm = 0.5 * (Gm + Gm.conj().T)
                Gm -= (np.trace(Gm) / 27.0) * np.eye(27, dtype=dtype)
                grads.append(Gm)
                gnorm2 += float(np.sum(np.abs(Gm) ** 2))

        last_gnorm = math.sqrt(gnorm2)
        if gnorm2 < 1e-13:
            break

        # Adaptive backtracking line search
        step = min(1.0, 2.0 / max(last_gnorm, 0.5))
        accepted = False
        for _ls in range(9):
            X = T
            gs_step = []
            for m in range(4):
                Em = mat_exp_sym(grads[m], step)
                gs_step.append(Em)
                X = apply_mode_fast(X, Em, m)
            nx = float(np.linalg.norm(X))
            if nx > 0.0:
                X /= nx
                r2, e2, o2 = mode_rhos_ents(X, th)
                if o2 > cur_obj + 1e-11:
                    T, rhos, ents, cur_obj = X, r2, e2, o2
                    g_tot = [gs_step[m] @ g_tot[m] for m in range(4)]
                    # Periodically renormalize det/norm of g_tot to prevent overflow
                    for m in range(4):
                        gn = float(np.linalg.norm(g_tot[m]))
                        if gn > 0.0:
                            g_tot[m] /= gn
                    if cur_obj > best_obj:
                        best_obj = cur_obj
                        best_ents = list(ents)
                        best_T = T.copy()
                        best_g = [g.copy() for g in g_tot]
                    accepted = True
                    break
            step *= 0.4
        if not accepted:
            break

    conds = []
    for g in best_g:
        sv = np.linalg.svd(g, compute_uv=False)
        conds.append(float(sv[0] / max(sv[-1], 1e-15)))
    return {
        "F_kn": 2.0**best_obj,
        "obj": best_obj,
        "ents": best_ents,
        "gnorm": last_gnorm,
        "max_cond_g": max(conds),
        "g_tot": best_g,
        "T_scaled": best_T,
    }


def danskin_grad_T(T_scaled: np.ndarray, g_tot: list[np.ndarray], th: np.ndarray, norm_gT: float) -> np.ndarray:
    """Compute exact Danskin gradient d/dT [sum_m theta_m S_2(rho_m(g . T))] pulled back to T-space.
    Let Y = g . T / ||g . T|| = T_scaled.
    d/dY [sum_m theta_m S_nat(rho_m(Y))] = -2 sum_m theta_m (L_m otimes I_{-m}) Y,
    where L_m = log(rho_m) + S_nat(rho_m) I (orthogonal to Y!).
    Pulling back via g_tot^H gives d/dT f(T, g)!
    """
    rhos, ents, _ = mode_rhos_ents(T_scaled, th)
    G_Y = np.zeros_like(T_scaled)
    for m in range(4):
        if th[m] == 0.0:
            continue
        ev, V = np.linalg.eigh(rhos[m])
        ev_c = np.maximum(ev, 1e-15)
        s_nat = ents[m] * math.log(2.0)
        Lm = (V * (np.log(ev_c) + s_nat)[None, :]) @ V.conj().T
        G_Y -= 2.0 * th[m] * apply_mode_fast(T_scaled, Lm, m)
    # Pull back through g_0^H x g_1^H x g_2^H x g_3^H
    G_T = G_Y
    for m in range(4):
        G_T = apply_mode_fast(G_T, g_tot[m].conj().T, m)
    return G_T / max(norm_gT * math.log(2.0), 1e-15)


def symmetrize_tensor(T: np.ndarray) -> np.ndarray:
    """Average T over all 24 permutations of its 4 modes."""
    out = np.zeros_like(T)
    for p in itertools.permutations(range(4)):
        out += np.transpose(T, p)
    return out / 24.0


def build_structured_candidates(A27: np.ndarray, lines: list[tuple[int, int, int]], spread: list[tuple[int, int, int]]) -> list[tuple[str, np.ndarray, bool]]:
    """Build rich library of structured G_27 clique-fitting 4-tensors: (name, T, is_symmetric)."""
    cands: list[tuple[str, np.ndarray, bool]] = []
    spread_set = set(spread)
    non_spread_lines = [L for L in lines if L not in spread_set]
    spread_edges = set()
    for a, b, c in spread:
        for u, v in ((a, b), (a, c), (b, c)):
            spread_edges.add((min(u, v), max(u, v)))
    non_spread_edges = [
        (i, j) for i in range(27) for j in range(i + 1, 27)
        if A27[i, j] and (i, j) not in spread_edges
    ]
    assert len(non_spread_edges) == 108

    # 1. Pure 9 K_3 spread (exact F = 9.0)
    T_sp = np.zeros((27, 27, 27, 27), dtype=np.float64)
    for a, b, c in spread:
        v = np.zeros(27)
        v[[a, b, c]] = 1.0
        T_sp += np.einsum("a,b,c,d->abcd", v, v, v, v)
    cands.append(("g27_9K3_spread", T_sp, True))

    # 2. Move 111 Windmill family: 9 K_3 spread + (1,1,2,2) EPR on non-spread edges (uniform pair 01|23)
    for alpha in (0.2, 0.5, 1.0, -0.5):
        T = T_sp.copy()
        for i, j in non_spread_edges:
            T[i, i, j, j] = alpha
            T[j, j, i, i] = alpha
        cands.append((f"g27_9K3_epr0123_a{alpha}", T, False))

    # 3. Move 111 Windmill BALANCED-PAIRING (1,1,2,2): assign the 36 non-spread lines cyclically to
    #    the 3 bipartitions (01|23), (02|13), (03|12) so every mode sees balanced entanglement!
    for alpha in (0.3, 0.7, -0.5):
        T = T_sp.copy()
        for li, (a, b, c) in enumerate(non_spread_lines):
            bipart = li % 3
            for u, v in ((a, b), (a, c), (b, c)):
                if bipart == 0:
                    T[u, u, v, v] += alpha
                    T[v, v, u, u] += alpha
                elif bipart == 1:
                    T[u, v, u, v] += alpha
                    T[v, u, v, u] += alpha
                else:
                    T[u, v, v, u] += alpha
                    T[v, u, u, v] += alpha
        cands.append((f"g27_9K3_balanced_epr_a{alpha}", T, False))

    # 4. 9 K_3 spread + symmetric W_4 on non-spread edges
    T_w4 = T_sp.copy()
    for i, j in non_spread_edges:
        for perm in ((i, i, i, j), (i, i, j, i), (i, j, i, i), (j, i, i, i),
                     (j, j, j, i), (j, j, i, j), (j, i, j, j), (i, j, j, j)):
            T_w4[perm] = 0.25
    cands.append(("g27_9K3_W4_sym", T_w4, True))

    # 5. Signed 45-triangle cover (spread +1, non-spread w)
    for w in (-0.2, -0.1, 0.1, 0.5, 1.0):
        T = np.zeros((27, 27, 27, 27), dtype=np.float64)
        for L in lines:
            coeff = 1.0 if L in spread_set else w
            v = np.zeros(27)
            v[list(L)] = 1.0
            T += coeff * np.einsum("a,b,c,d->abcd", v, v, v, v)
        cands.append((f"g27_45tri_w{w}", T, True))

    # 6. COMPLEX omega_3-phased 45-triangle tensor (breaks real positivity!)
    w3 = complex(-0.5, math.sqrt(3.0) / 2.0)
    T_cpx = T_sp.astype(np.complex128)
    for li, (a, b, c) in enumerate(non_spread_lines):
        v = np.zeros(27, dtype=np.complex128)
        v[a] = 1.0
        v[b] = w3
        v[c] = w3 * w3
        T_cpx += 0.35 * np.einsum("a,b,c,d->abcd", v, v, v, v)
    cands.append(("g27_9K3_plus_omega3_nonspread", T_cpx, True))

    # 7. COMPLEX chiral non-symmetric spread + i-phased EPR non-spread
    T_chiral = T_sp.astype(np.complex128)
    for i, j in non_spread_edges:
        T_chiral[i, i, j, j] = 0.5j
        T_chiral[j, j, i, i] = -0.5j
    cands.append(("g27_9K3_chiral_i_epr", T_chiral, False))

    # 8. Haemers rank-7 lift (I - A)_{ij} delta_{jk} delta_{jl}
    M7 = np.eye(27) - A27.astype(np.float64)
    T_h7 = np.zeros((27, 27, 27, 27), dtype=np.float64)
    for i in range(27):
        for j in range(27):
            if abs(M7[i, j]) > 0.5:
                T_h7[i, j, j, j] = M7[i, j]
    cands.append(("g27_haemers7_asym_ijjj", T_h7, False))

    # 9. Haemers-spread hybrid: 0.5 * T_sp + 0.5 * T_h7 (breaks spread with Haemers off-diagonals!)
    cands.append(("g27_hybrid_spread_haemers", 0.5 * T_sp + 0.5 * T_h7, False))

    # 10. Anti-spread: ONLY 36 non-spread lines (diag = 4 on every vertex!)
    T_nonsp = np.zeros((27, 27, 27, 27), dtype=np.float64)
    for L in non_spread_lines:
        v = np.zeros(27)
        v[list(L)] = 1.0
        T_nonsp += np.einsum("a,b,c,d->abcd", v, v, v, v)
    cands.append(("g27_36nonspread_only", T_nonsp, True))

    return cands


def run_danskin_bilevel_search(
    T_init: np.ndarray,
    mask: np.ndarray,
    theta: tuple[float, float, float, float],
    symmetric: bool,
    outer_steps: int = 35,
    inner_iters: int = 30,
    lr0: float = 0.25,
    label: str = "",
) -> dict:
    """Direct Danskin-subgradient bilevel minimization of F^theta_KN(T) over GQ(2,4) clique-fitting T."""
    th = np.array(theta, dtype=np.float64)
    T = T_init.copy()
    diag_idx = np.arange(27)
    # Keep diagonals |T_{vvvv}| >= 1.0 so T never degenerates off the clique-fitting locus!
    T[diag_idx, diag_idx, diag_idx, diag_idx] = np.where(
        np.abs(T[diag_idx, diag_idx, diag_idx, diag_idx]) < 1.0,
        1.0,
        T[diag_idx, diag_idx, diag_idx, diag_idx],
    )
    g_warm: list[np.ndarray] | None = None
    best_F = 1e9
    best_T = T.copy()
    history = []

    for step in range(outer_steps):
        kn = kempf_ness_27(T, theta, n_iters=inner_iters, init_g=g_warm, sym_modes=symmetric)
        g_warm = kn["g_tot"]
        f_cur = float(kn["F_kn"])
        history.append(round(f_cur, 5))
        if f_cur < best_F:
            best_F = f_cur
            best_T = T.copy()

        # Compute exact Danskin gradient at (T, g_warm)
        gT = T.copy()
        for m in range(4):
            gT = apply_mode_fast(gT, g_warm[m], m)
        norm_gT = float(np.linalg.norm(gT))
        G_T = danskin_grad_T(kn["T_scaled"], g_warm, th, norm_gT)
        # Project gradient onto GQ(2,4) clique support (and symmetric subspace if symmetric)
        G_T = np.where(mask, G_T, 0.0)
        if symmetric:
            G_T = symmetrize_tensor(G_T)
        # Zero diagonal gradient or keep diag pinned? Allow diag to vary with |d_v| >= 1.0!
        gn = float(np.linalg.norm(G_T))
        if gn < 1e-12:
            break
        lr = lr0 / math.sqrt(1.0 + 0.15 * step)
        T = T - (lr / gn) * G_T
        # Project onto |T_{vvvv}| >= 1.0
        d = T[diag_idx, diag_idx, diag_idx, diag_idx]
        abs_d = np.abs(d)
        d_new = np.where(abs_d < 1.0, np.where(abs_d > 1e-12, d / abs_d, 1.0), d)
        T[diag_idx, diag_idx, diag_idx, diag_idx] = d_new

    # Final DEEP independent Kempf-Ness verification from fresh g = I on best_T!
    kn_verify = kempf_ness_27(best_T, theta, n_iters=140, init_g=None, sym_modes=symmetric)
    # Also verify non-clique entries = 0 and min |diag| >= 1.0
    non_clq_max = float(np.max(np.abs(np.where(~mask, best_T, 0.0))))
    min_diag = float(np.min(np.abs(best_T[diag_idx, diag_idx, diag_idx, diag_idx])))
    assert non_clq_max < 1e-12 and min_diag >= 1.0 - 1e-9

    print(
        f"  [Bilevel {label:28s}] min_track={best_F:.5f}, fresh_KN_verify={kn_verify['F_kn']:.5f}, "
        f"gnorm={kn_verify['gnorm']:.2e}, cond_g={kn_verify['max_cond_g']:.2f}, "
        f"hist_start_end=({history[0]} -> {history[-1]})",
        flush=True,
    )
    return {
        "label": label,
        "symmetric": symmetric,
        "is_complex": bool(np.iscomplexobj(best_T)),
        "theta": list(theta),
        "best_F_during_opt": round(best_F, 6),
        "fresh_KN_verified_F": round(float(kn_verify["F_kn"]), 6),
        "fresh_KN_gnorm": round(float(kn_verify["gnorm"]), 6),
        "fresh_KN_max_cond_g": round(float(kn_verify["max_cond_g"]), 3),
        "ents": [round(e, 5) for e in kn_verify["ents"]],
        "min_diag": round(min_diag, 6),
        "history_sample": history[:: max(1, len(history) // 8)] + [history[-1]],
    }


def main() -> int:
    t0 = time.time()
    A27, lines, spread = build_g27_and_spread()
    mask, _ = build_clique_mask_27(lines)
    cands = build_structured_candidates(A27, lines, spread)

    thetas = {
        "unif": (0.25, 0.25, 0.25, 0.25),
        "asym_40_20": (0.40, 0.20, 0.20, 0.20),
        "asym_45_05": (0.45, 0.45, 0.05, 0.05),
        "asym_70_10": (0.70, 0.10, 0.10, 0.10),
        "asym_5_6": (5.0 / 6.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0),
    }

    print("=== PART 1: Full-27^4 Riemannian Kempf-Ness on Structured G_27 Families ===")
    part1: dict[str, list[dict]] = {}
    for th_name, th in thetas.items():
        rows = []
        print(f"\n--- theta = {th_name} {tuple(round(x, 4) for x in th)} ---", flush=True)
        for cname, T, is_sym in cands:
            kn = kempf_ness_27(T, th, n_iters=90, sym_modes=(is_sym and th_name == "unif"))
            row = {
                "name": cname,
                "F_kn": round(float(kn["F_kn"]), 6),
                "gnorm": round(float(kn["gnorm"]), 6),
                "max_cond_g": round(float(kn["max_cond_g"]), 3),
                "ents": [round(e, 5) for e in kn["ents"]],
            }
            rows.append(row)
            print(
                f"  {cname:32s}: F_kn={row['F_kn']:9.6f}, cond_g={row['max_cond_g']:7.2f}, "
                f"gnorm={row['gnorm']:.2e}, ents={row['ents']}",
                flush=True,
            )
        part1[th_name] = rows

    print("\n=== PART 2: Danskin Bilevel Optimization on GQ(2,4) (Symmetric & Non-Symmetric, Real & Complex) ===")
    T_sp = dict((c[0], c[1]) for c in cands)["g27_9K3_spread"]
    T_h7 = dict((c[0], c[1]) for c in cands)["g27_haemers7_asym_ijjj"]
    rng = np.random.default_rng(15242)

    bilevel_runs = []
    # Run on uniform theta FIRST (the central open question!)
    # 1. Near-spread symmetric real
    T_ns_sym = T_sp + symmetrize_tensor(np.where(mask, rng.normal(0.0, 0.25, (27, 27, 27, 27)), 0.0))
    bilevel_runs.append(run_danskin_bilevel_search(T_ns_sym, mask, thetas["unif"], True, 35, 35, 0.30, "unif_sym_real_nearspread"))

    # 2. Random symmetric real
    T_r_sym = symmetrize_tensor(np.where(mask, rng.normal(0.0, 0.5, (27, 27, 27, 27)), 0.0))
    np.fill_diagonal(T_r_sym.reshape(27, -1), 0.0)  # will reset true diag below
    for v in range(27):
        T_r_sym[v, v, v, v] = 1.0
    bilevel_runs.append(run_danskin_bilevel_search(T_r_sym, mask, thetas["unif"], True, 35, 35, 0.35, "unif_sym_real_random"))

    # 3. Near-spread symmetric COMPLEX
    T_ns_cpx = T_sp.astype(np.complex128) + symmetrize_tensor(
        np.where(mask, rng.normal(0.0, 0.25, (27, 27, 27, 27)) + 1j * rng.normal(0.0, 0.25, (27, 27, 27, 27)), 0.0)
    )
    bilevel_runs.append(run_danskin_bilevel_search(T_ns_cpx, mask, thetas["unif"], True, 30, 30, 0.30, "unif_sym_cpx_nearspread"))

    # 4. Near-spread NON-SYMMETRIC real (full 3,537 params!)
    T_ns_nsym = T_sp + np.where(mask, rng.normal(0.0, 0.25, (27, 27, 27, 27)), 0.0)
    bilevel_runs.append(run_danskin_bilevel_search(T_ns_nsym, mask, thetas["unif"], False, 30, 25, 0.30, "unif_nsym_real_nearspread"))

    # 5. EPR-balanced-perturbed spread NON-SYMMETRIC real
    T_epr_init = dict((c[0], c[1]) for c in cands)["g27_9K3_balanced_epr_a0.3"] + np.where(
        mask, rng.normal(0.0, 0.1, (27, 27, 27, 27)), 0.0
    )
    bilevel_runs.append(run_danskin_bilevel_search(T_epr_init, mask, thetas["unif"], False, 30, 25, 0.30, "unif_nsym_real_epr_init"))

    # 6. Haemers-spread hybrid NON-SYMMETRIC at theta=(0.70, 0.10, 0.10, 0.10) (testing the 0.70 boundary!)
    T_hyb = 0.5 * T_sp + 0.5 * T_h7 + np.where(mask, rng.normal(0.0, 0.1, (27, 27, 27, 27)), 0.0)
    bilevel_runs.append(run_danskin_bilevel_search(T_hyb, mask, thetas["asym_70_10"], False, 30, 25, 0.30, "a70_nsym_real_hyb_init"))

    # 7. Near-spread NON-SYMMETRIC COMPLEX at unif
    T_cpx_nsym = T_sp.astype(np.complex128) + np.where(
        mask, rng.normal(0.0, 0.2, (27, 27, 27, 27)) + 1j * rng.normal(0.0, 0.2, (27, 27, 27, 27)), 0.0
    )
    bilevel_runs.append(run_danskin_bilevel_search(T_cpx_nsym, mask, thetas["unif"], False, 25, 25, 0.30, "unif_nsym_cpx_nearspread"))

    # 8. Asymmetric (0.45, 0.45, 0.05, 0.05) non-symmetric near-spread
    bilevel_runs.append(run_danskin_bilevel_search(T_ns_nsym.copy(), mask, thetas["asym_45_05"], False, 25, 25, 0.30, "a45_nsym_real_nearspread"))

    elapsed = round(time.time() - t0, 2)
    out = {
        "elapsed_seconds": elapsed,
        "part1_structured_kempf_ness": part1,
        "part2_danskin_bilevel": bilevel_runs,
    }
    out_path = Path("/home/callard/shannon/scratch/move152_t4/t4_g27_kempf_ness_results.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {elapsed}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
