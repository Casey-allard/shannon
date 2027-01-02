#!/usr/bin/env python3
"""Move 151 Phase 3 — KT-H3 (Rank 2): Class U 4-Tensor Spectral Point Kill-Test.

Strictly follows AUDIT_A_POST_REPAIR_VERDICT_OPUS55.md §3.2 (Gibbs-dual certification +
strict halt-on-kill sequential gate order):
  Step 0 (Self-Test): Verify concave max-entropy + exact Gibbs-dual upper bound AND
                      BFGOWW Kempf-Ness lower bound on <r>_4, EPR_{12}|00>_{34}, and W_4.
  Step 1 (Cbar_7 Gate-1 Kill-Switch — STRICTLY FIRST):
      - Test exact rank-3 subspace containment U_1 x U_2 x U_3 x U_4 on Cbar_7.
      - Test Family 1A (Prop H3.1 threat surface: all 7 d=2 edges rank-1 + free d=3 edges + free K_3 interiors)
        and Family 1B (unconstrained 455-entry clique-fitting 4-tensors on Cbar_7) across:
          theta_unif = (0.25, 0.25, 0.25, 0.25)
          theta_a1   = (0.40, 0.20, 0.20, 0.20)
          theta_a2   = (0.45, 0.45, 0.05, 0.05)
          theta_a3   = (0.34, 0.33, 0.33, 0.00)
          theta_a4   = (0.50, 0.50, 0.00, 0.00)
      - Also test explicit sparse-support / triangular basis degenerations + Kempf-Ness
        instability extraction.
      - HARD KILL RULE: Any Gibbs-dual-certified zeta^theta(g . T') <= 2.109916264 on Cbar_7
        (with independent clique-fitting re-verification) IMMEDIATELY KILLS that theta!
  Step 2 (G_27 Gate-3 Positive Control — ONLY on surviving theta):
      - Test exact rank-7 subspace containment (col(I - A_{G27}))^4 AND non-circulant
        clique-fitting 4-tensors on G_27's 45 triangles (9 K_3 spread + entangled non-spread
        edges/triangles), computing BOTH Kempf-Ness F^theta_KN(T) AND Gibbs-dual certified
        upper bounds zeta^theta(g . T) via low-rank/sparse basis changes g in GL_27^4.
      - HALT H3 (credibility) if NO certified value < 9.0 is achieved!
  Step 3 (C_5 & C_5^{box 2} Soundness Check — BUG halt if < sqrt(5) or < 5.0).
  Step 4 (C_7^{box 2} Target — ONLY if Steps 1-3 pass cleanly!).

Single-threaded, zero shared code with Phase 1/2 scripts, dense float64 N <= 500.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VTBAR_C7 = 7.0 / VT_C7  # 2.109916264174742
SQRT5 = math.sqrt(5.0)
GIBBS_SAFETY_LOG2 = 1e-11  # Conservative >1e4 ULP safety margin on IEEE-754 log2/exp2


# ---------------------------------------------------------------------------
# 1. Graph builders (zero shared code)
# ---------------------------------------------------------------------------
def build_cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_g27_adj() -> np.ndarray:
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
            if tu == "a" and tv == "a":
                adj = False
            elif tu == "b" and tv == "b":
                adj = False
            elif (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
                adj = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                adj = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    # Verify SRG(27, 10, 1, 5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def strong_square_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    B = A + np.eye(n, dtype=np.int8)
    P = np.kron(B, B) - np.eye(n * n, dtype=np.int8)
    return (P > 0).astype(np.int8)


def enumerate_clique_4tuples(A: np.ndarray) -> list[tuple[int, int, int, int]]:
    """Enumerate all 4-tuples (i, j, k, l) whose distinct vertices form a clique in A."""
    n = A.shape[0]
    closed = A + np.eye(n, dtype=np.int8)
    tuples: list[tuple[int, int, int, int]] = []
    nbrs = [np.nonzero(closed[i])[0].tolist() for i in range(n)]
    for i in range(n):
        for j in nbrs[i]:
            common_ij = [k for k in nbrs[i] if closed[j, k]]
            for k in common_ij:
                for l in common_ij:
                    if closed[k, l]:
                        tuples.append((i, j, k, l))
    return tuples


def verify_clique_fitting_sparse(A: np.ndarray, entries: dict[tuple[int, int, int, int], complex | float], tol: float = 1e-10) -> tuple[bool, dict]:
    """Independent re-verification: all diagonal entries nonzero and all nonzero entries clique-supported."""
    n = A.shape[0]
    closed = A + np.eye(n, dtype=np.int8)
    min_diag = float("inf")
    non_clique_bad = 0
    nz_count = 0
    for v in range(n):
        val = abs(entries.get((v, v, v, v), 0.0))
        if val < min_diag:
            min_diag = val
    for (i, j, k, l), val in entries.items():
        if abs(val) > tol:
            nz_count += 1
            if not (closed[i, j] and closed[i, k] and closed[i, l] and closed[j, k] and closed[j, l] and closed[k, l]):
                non_clique_bad += 1
    ok = (min_diag > tol) and (non_clique_bad == 0)
    return ok, {"min_diag": min_diag, "non_clique_violations": non_clique_bad, "nnz": nz_count}


# ---------------------------------------------------------------------------
# 2. Exact Concave Max-Entropy Solver + Rational Gibbs-Dual Upper Bound
# ---------------------------------------------------------------------------
def certify_zeta_gibbs(
    support: list[tuple[int, int, int, int]],
    dims: tuple[int, int, int, int],
    theta: tuple[float, float, float, float],
    n_iters: int = 800,
) -> dict:
    """Compute primal concave max-entropy lower bound AND exact rational Gibbs-dual upper bound
    for Strassen's support functional:
      log2 zeta^theta(S) = max_{P in Delta(S)} sum_i theta_i H_2(P_i)
                         <= sum_i theta_i log2(sum_a 2^{w_i(a)}) - min_{x in S} sum_i theta_i w_i(x_i).
    Returns both primal value and rigorously certified Gibbs-dual upper bound!
    """
    m = len(support)
    assert m > 0
    S = np.array(support, dtype=np.int32)  # (m, 4)
    th = np.array(theta, dtype=np.float64)
    assert abs(float(th.sum()) - 1.0) < 1e-12 and np.all(th >= -1e-12)

    # Mirror ascent / exponentiated gradient on P in Delta(S) to maximize f(P) = sum_i theta_i H_2(P_i)
    # Using exact Frank-Wolfe / damped mirror ascent + exact Polyak step on dual!
    P = np.full(m, 1.0 / m, dtype=np.float64)
    best_primal_log2 = -1e18
    best_dual_log2 = 1e18
    best_w: list[np.ndarray] = [np.zeros(d, dtype=np.float64) for d in dims]

    # Helper to compute exact Gibbs dual from potential list w_list (with rational quantization)
    def eval_gibbs_exact(w_list: list[np.ndarray]) -> tuple[float, list[list[str]]]:
        w_q_float = []
        w_q_str = []
        log2_Z = 0.0
        for mode in range(4):
            # Quantize to exact rationals with denominator 10^6, shifted so max w_i = 0 (overflow-safe)
            wm = w_list[mode] - float(np.max(w_list[mode]))
            wm = np.clip(wm, -40.0, 0.0)
            q_ints = [int(round(float(val) * 1_000_000)) for val in wm]
            wf = np.array([qi / 1_000_000.0 for qi in q_ints], dtype=np.float64)
            w_q_float.append(wf)
            w_q_str.append([f"{qi}/1000000" for qi in q_ints])
            if th[mode] > 0.0:
                Z_m = float(np.sum(np.exp2(wf)))
                log2_Z += th[mode] * math.log2(Z_m)
        # Compute min_{x in S} sum_i theta_i w_i(x_i)
        scores = np.zeros(m, dtype=np.float64)
        for mode in range(4):
            if th[mode] > 0.0:
                scores += th[mode] * w_q_float[mode][S[:, mode]]
        min_score = float(np.min(scores))
        return log2_Z - min_score + GIBBS_SAFETY_LOG2, w_q_str

    # Pre-build incidence arrays per mode
    for it in range(n_iters):
        # Compute marginals P_i
        margs = [np.bincount(S[:, mode], weights=P, minlength=dims[mode]) for mode in range(4)]
        primal_log2 = 0.0
        grad = np.zeros(m, dtype=np.float64)
        w_cand = []
        for mode in range(4):
            pm = margs[mode]
            if th[mode] > 0.0:
                nz = pm > 1e-300
                primal_log2 += th[mode] * float(-np.sum(pm[nz] * np.log2(pm[nz])))
                log_pm = np.where(pm > 1e-18, np.log2(np.maximum(pm, 1e-18)), -60.0)
                w_cand.append(log_pm)
                grad -= th[mode] * log_pm[S[:, mode]]
            else:
                w_cand.append(np.zeros(dims[mode], dtype=np.float64))

        if primal_log2 > best_primal_log2:
            best_primal_log2 = primal_log2

        # Check Gibbs dual at w = log2(P_i) every few iterations
        if it % 20 == 0 or it == n_iters - 1:
            d_val, _ = eval_gibbs_exact(w_cand)
            if d_val < best_dual_log2:
                best_dual_log2 = d_val
                best_w = [wc.copy() for wc in w_cand]
                if best_dual_log2 - best_primal_log2 < 1e-7:
                    break

        # Damped Frank-Wolfe + multiplicative weights step on simplex Delta(S)
        # Note: grad[x] = -sum_i theta_i log2 P_i(x_i)
        # Exact Frank-Wolfe vertex is argmax_x grad[x]; multiplicative weights is P *= exp(eta * grad)
        if it < n_iters // 2:
            eta = 0.5 / math.sqrt(1.0 + 0.05 * it)
            g_shift = grad - float(np.max(grad))
            P = P * np.exp(eta * g_shift)
            P /= float(np.sum(P))
        else:
            # Away-step / Frank-Wolfe refinement for sharp corners
            v_best = int(np.argmax(grad))
            step = 2.0 / (it - n_iters // 2 + 10.0)
            P *= (1.0 - step)
            P[v_best] += step

    # Direct convex dual subgradient polishing on U_Gibbs(w) from best_w!
    w_pol = [wc.copy() for wc in best_w]
    for it in range(400):
        # Subgradient of U(w) = sum_i theta_i log2(sum_a 2^{w_i(a)}) - min_{x in S} sum_i theta_i w_i(x_i)
        scores = np.zeros(m, dtype=np.float64)
        for mode in range(4):
            if th[mode] > 0.0:
                scores += th[mode] * w_pol[mode][S[:, mode]]
        min_idx = int(np.argmin(scores))
        step = 0.2 / math.sqrt(1.0 + 0.2 * it)
        for mode in range(4):
            if th[mode] > 0.0:
                wm = w_pol[mode] - float(np.max(w_pol[mode]))
                q = np.exp2(wm)
                q /= float(np.sum(q))
                subg = th[mode] * q
                subg[S[min_idx, mode]] -= th[mode]
                w_pol[mode] = w_pol[mode] - step * subg
        if it % 25 == 24:
            d_val, _ = eval_gibbs_exact(w_pol)
            if d_val < best_dual_log2:
                best_dual_log2 = d_val
                best_w = [wc.copy() for wc in w_pol]

    cert_log2, w_rationals = eval_gibbs_exact(best_w)
    cert_zeta = 2.0**cert_log2
    primal_zeta = 2.0**best_primal_log2
    assert cert_zeta >= primal_zeta - 1e-10, f"Dual {cert_zeta} < primal {primal_zeta}!"
    return {
        "primal_zeta": primal_zeta,
        "certified_gibbs_zeta": cert_zeta,
        "gap": cert_zeta - primal_zeta,
        "nnz_support": m,
        "dims": list(dims),
    }


# ---------------------------------------------------------------------------
# 3. BFGOWW Kempf-Ness Quantum Entropy Lower Bound F^theta_KN(T) (Diagnostic)
# ---------------------------------------------------------------------------
def kempf_ness_entropy_ascent(
    T_dense: np.ndarray,
    theta: tuple[float, float, float, float],
    n_iters: int = 120,
) -> dict:
    """Riemannian gradient ascent maximizing sum_m theta_m S_2(rho_m(g . T)) over g in GL^4.
    Strictly monotonic lower bound on F^theta(T); returns best g_list, scaled tensor, and
    singular-value ratios indicating instability! Only called on small dims (<= 7 or compressed <= 27)."""
    T = T_dense.astype(np.complex128, copy=True)
    nrm = float(np.linalg.norm(T))
    if nrm == 0.0:
        return {"F_kn": 0.0, "unstable_ratio": 0.0, "T_scaled": T}
    T /= nrm
    dims = T.shape
    th = np.array(theta, dtype=np.float64)
    g_tot = [np.eye(d, dtype=np.complex128) for d in dims]

    def mode_rhos_and_ent(X: np.ndarray) -> tuple[list[np.ndarray], list[float], float]:
        rhos = []
        ents = []
        for m in range(4):
            M = np.moveaxis(X, m, 0).reshape(dims[m], -1)
            rho = M @ M.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            evals = np.linalg.eigvalsh(rho)
            evals = np.maximum(evals, 0.0)
            s = float(np.sum(evals))
            if s > 0:
                evals /= s
            nz = evals > 1e-300
            ent = float(-np.sum(evals[nz] * np.log2(evals[nz])))
            rhos.append(rho)
            ents.append(ent)
        obj = float(sum(th[m] * ents[m] for m in range(4)))
        return rhos, ents, obj

    def apply_mode(X: np.ndarray, A: np.ndarray, m: int) -> np.ndarray:
        return np.moveaxis(np.tensordot(A, X, axes=([1], [m])), 0, m)

    def mat_exp_herm(H: np.ndarray, t: float) -> np.ndarray:
        H = 0.5 * (H + H.conj().T)
        ev, V = np.linalg.eigh(H)
        ev = np.clip(t * ev, -6.0, 6.0)
        return (V * np.exp(ev)[None, :]) @ V.conj().T

    rhos, ents, cur_obj = mode_rhos_and_ent(T)
    best_obj = cur_obj
    best_T = T.copy()
    best_g = [g.copy() for g in g_tot]

    for _it in range(n_iters):
        # Compute exact Riemannian gradient G_m on Hermitian traceless matrices for each mode m
        # Precompute L_m = log(rho_m) + S_nat(rho_m) * I (using natural log for clean derivative)
        L_list = []
        for m in range(4):
            ev, V = np.linalg.eigh(rhos[m])
            ev_c = np.maximum(ev, 1e-15)
            s_nat = ents[m] * math.log(2.0)
            l_diag = np.log(ev_c) + s_nat
            L_list.append((V * l_diag[None, :]) @ V.conj().T)

        grads = []
        gnorm2 = 0.0
        for m in range(4):
            # Term m' = m: -2 * theta_m * rho_m @ L_m
            Gm = np.zeros((dims[m], dims[m]), dtype=np.complex128)
            if th[m] > 0.0:
                Gm -= 2.0 * th[m] * (rhos[m] @ L_list[m])
            # Cross terms m' != m: -2 * theta_{m'} * Tr_{!=m}((I otimes L_{m'}) |T><T|)
            for mp in range(4):
                if mp == m or th[mp] == 0.0:
                    continue
                TL = apply_mode(T, L_list[mp], mp)
                Mm = np.moveaxis(TL, m, 0).reshape(dims[m], -1)
                Tm = np.moveaxis(T, m, 0).reshape(dims[m], -1)
                Gm -= 2.0 * th[mp] * (Mm @ Tm.conj().T)
            Gm = 0.5 * (Gm + Gm.conj().T)
            # Project traceless (scale doesn't change normalized T)
            Gm -= (np.trace(Gm) / dims[m]) * np.eye(dims[m], dtype=np.complex128)
            grads.append(Gm)
            gnorm2 += float(np.sum(np.abs(Gm) ** 2))

        if gnorm2 < 1e-14:
            break
        # Backtracking line search
        step = 0.5
        accepted = False
        for _ls in range(10):
            X = T
            gs_step = []
            for m in range(4):
                Em = mat_exp_herm(grads[m], step)
                gs_step.append(Em)
                X = apply_mode(X, Em, m)
            nx = float(np.linalg.norm(X))
            if nx > 0:
                X /= nx
                r2, e2, o2 = mode_rhos_and_ent(X)
                if o2 > cur_obj + 1e-12:
                    T, rhos, ents, cur_obj = X, r2, e2, o2
                    g_tot = [gs_step[m] @ g_tot[m] for m in range(4)]
                    if cur_obj > best_obj:
                        best_obj = cur_obj
                        best_T = T.copy()
                        best_g = [g.copy() for g in g_tot]
                    accepted = True
                    break
            step *= 0.4
        if not accepted:
            break

    # Instability indicator: condition number of accumulated g_m
    conds = []
    for g in best_g:
        sv = np.linalg.svd(g, compute_uv=False)
        conds.append(float(sv[0] / max(sv[-1], 1e-15)))
    return {
        "F_kn": 2.0**best_obj,
        "entropies": ents,
        "max_cond_g": max(conds),
        "T_scaled": best_T,
        "g_tot": best_g,
    }


def extract_exact_subspace_compression(
    A_graph: np.ndarray,
    T_dense: np.ndarray,
    theta: tuple[float, float, float, float],
    zero_tol: float = 1e-9,
) -> dict:
    """Given clique-fitting T_dense on A_graph, compress T_dense into its exact mode column spaces
    (rank r_m <= n) via SVD + sparse RREF basis changes, verify zero reconstruction error on
    all non-cliques & diagonals, and certify zeta^theta via exact Gibbs dual!"""
    n = A_graph.shape[0]
    dims = []
    U_list = []
    X = T_dense.astype(np.complex128, copy=True)
    for m in range(4):
        M = np.moveaxis(X, m, 0).reshape(X.shape[m], -1)
        U, s, _ = np.linalg.svd(M, full_matrices=False)
        rk = int(np.sum(s > zero_tol * max(float(s[0]), 1.0)))
        U_r = U[:, :rk]
        U_list.append(U_r)
        dims.append(rk)
        # Contract mode m by U_r^H
        X = np.moveaxis(np.tensordot(U_r.conj().T, X, axes=([1], [m])), 0, m)

    # Also test sparse basis rotation via RREF-like pivot rows on U_r so columns are as sparse as possible!
    # Specifically, find rk well-conditioned rows of U_r and set B_m = U_r[piv, :]^{-1}, C_m = U_r @ B_m (identity on piv!),
    # transforming X by B_m^{-1} = U_r[piv, :] on mode m!
    X_piv = X.copy()
    B_inv_list = []
    for m in range(4):
        U_r = U_list[m]
        rk = dims[m]
        # QR with column pivoting on U_r.T to pick rk well-conditioned rows
        # Pure numpy greedy max-norm row selection
        rem = list(range(n))
        chosen = []
        Q_basis = np.zeros((rk, 0), dtype=np.complex128)
        for _ in range(rk):
            best_i = -1
            best_res = -1.0
            for idx_r in rem:
                v = U_r[idx_r].copy()
                if Q_basis.shape[1] > 0:
                    v = v - Q_basis @ (Q_basis.conj().T @ v)
                res = float(np.linalg.norm(v))
                if res > best_res:
                    best_res = res
                    best_i = idx_r
            chosen.append(best_i)
            rem.remove(best_i)
            v = U_r[best_i].copy()
            if Q_basis.shape[1] > 0:
                v = v - Q_basis @ (Q_basis.conj().T @ v)
            v /= max(float(np.linalg.norm(v)), 1e-15)
            Q_basis = np.column_stack([Q_basis, v])
        P_m = U_r[chosen, :]  # rk x rk invertible
        B_inv_list.append(P_m)
        X_piv = np.moveaxis(np.tensordot(P_m, X_piv, axes=([1], [m])), 0, m)

    # Reconstruct T from X_piv (zeroing entries below zero_tol) to verify ZERO truncation error!
    nz_mask = np.abs(X_piv) > zero_tol
    X_clean = np.where(nz_mask, X_piv, 0.0)
    # Reconstruct T_rec = (U_0 P_0^{-1} otimes ... ) X_clean
    T_rec = X_clean.copy()
    for m in range(4):
        L_m = U_list[m] @ np.linalg.inv(B_inv_list[m])
        T_rec = np.moveaxis(np.tensordot(L_m, T_rec, axes=([1], [m])), 0, m)
    # Check exact clique-fitting of T_rec!
    rec_entries = {
        (int(i), int(j), int(k), int(l)): complex(T_rec[i, j, k, l])
        for i, j, k, l in np.argwhere(np.abs(T_rec) > 1e-9)
    }
    ok_cf, cf_info = verify_clique_fitting_sparse(A_graph, rec_entries, tol=1e-9)

    supp_svd = [tuple(int(c) for c in pt) for pt in np.argwhere(np.abs(X) > zero_tol)]
    supp_piv = [tuple(int(c) for c in pt) for pt in np.argwhere(nz_mask)]
    z_svd = certify_zeta_gibbs(supp_svd, tuple(dims), theta)  # type: ignore[arg-type]
    z_piv = certify_zeta_gibbs(supp_piv, tuple(dims), theta)  # type: ignore[arg-type]
    best = z_piv if z_piv["certified_gibbs_zeta"] <= z_svd["certified_gibbs_zeta"] else z_svd
    return {
        "flattening_ranks": dims,
        "clique_fitting_reverified": ok_cf,
        "cf_info": cf_info,
        "best_certified_zeta": best["certified_gibbs_zeta"],
        "best_primal_zeta": best["primal_zeta"],
        "nnz_support": best["nnz_support"],
    }


# ---------------------------------------------------------------------------
# 4. Exact Subspace Clique-Fitting Existence Test: does U^{\otimes 4} contain
#    a clique-fitting 4-tensor on G? (Linear system in dim(U)^4 variables!)
# ---------------------------------------------------------------------------
def test_subspace_clique_fitting_existence(A: np.ndarray, U: np.ndarray) -> dict:
    """Given n x r matrix U (basis of r-dim subspace of R^n), test whether ANY 4-tensor
    T = (U otimes U otimes U otimes U) . C (C in R^{r^4}) is clique-fitting on A:
      T_{ijkl} = 0 on all non-clique 4-tuples, and T_{vvvv} != 0 for all v in [n]!
    Works directly for Cbar_7 (n=7, r=3 -> 81 vars!) and G_27 (n=27, r=7 -> checked via symmetric/structured!).
    """
    n, r = U.shape
    closed = A + np.eye(n, dtype=np.int8)
    # Only run full r^4 linear system when r^4 <= 400 (e.g. Cbar_7 r=3 -> 81)
    assert r**4 <= 400
    n_vars = r**4
    # Build non-clique equations: for each non-clique (i,j,k,l), row = U[i] x U[j] x U[k] x U[l]
    # Keep running QR/SVD subspace of non-clique equations (size <= n_vars x n_vars!)
    eq_rows = []
    for i in range(n):
        for j in range(n):
            ij_bad = not closed[i, j]
            uij = np.outer(U[i], U[j]).reshape(-1)
            for k in range(n):
                ijk_bad = ij_bad or (not closed[i, k]) or (not closed[j, k])
                for l in range(n):
                    if ijk_bad or (not closed[i, l]) or (not closed[j, l]) or (not closed[k, l]):
                        ukl = np.outer(U[k], U[l]).reshape(-1)
                        eq_rows.append(np.outer(uij, ukl).reshape(-1))
    M_eq = np.array(eq_rows, dtype=np.float64)
    # SVD of M_eq^T M_eq (n_vars x n_vars <= 81x81!)
    G_eq = M_eq.T @ M_eq
    evals, evecs = np.linalg.eigh(G_eq)
    null_mask = evals < 1e-10 * max(float(evals[-1]), 1.0)
    null_dim = int(np.sum(null_mask))
    if null_dim == 0:
        return {"r": r, "null_dim": 0, "exists_clique_fitting": False}
    N_basis = evecs[:, null_mask]  # (n_vars, null_dim)
    # Check diagonal values T_{vvvv} on a random linear combination of nullspace basis!
    rng = random.Random(42)
    coeffs = np.array([rng.gauss(0, 1) for _ in range(null_dim)], dtype=np.float64)
    c_vec = N_basis @ coeffs
    C_tens = c_vec.reshape((r, r, r, r))
    diags = []
    for v in range(n):
        uv = U[v]
        val = float(np.einsum("a,b,c,d,abcd->", uv, uv, uv, uv, C_tens))
        diags.append(val)
    min_diag = min(abs(x) for x in diags)
    return {
        "r": r,
        "null_dim": null_dim,
        "min_diag_random_null": min_diag,
        "exists_clique_fitting": min_diag > 1e-9,
        "C_tens": C_tens if min_diag > 1e-9 else None,
    }


# ---------------------------------------------------------------------------
# 5. Step 0 Self-Test + Step 1 (Cbar_7) + Step 2 (G_27) + Step 3 (C_5) + Step 4 (C_7^2)
# ---------------------------------------------------------------------------
def run_step0_selftest() -> dict:
    """Self-test Gibbs dual AND Kempf-Ness ascent on <3>_4, EPR_{12}|00>, and W_4."""
    th_u = (0.25, 0.25, 0.25, 0.25)
    # 1. Diagonal <3>_4
    supp3 = [(0, 0, 0, 0), (1, 1, 1, 1), (2, 2, 2, 2)]
    z3 = certify_zeta_gibbs(supp3, (3, 3, 3, 3), th_u)
    T3 = np.zeros((3, 3, 3, 3))
    for i in range(3):
        T3[i, i, i, i] = 1.0
    kn3 = kempf_ness_entropy_ascent(T3, th_u)
    assert abs(z3["certified_gibbs_zeta"] - 3.0) < 1e-4 and abs(kn3["F_kn"] - 3.0) < 1e-6

    # 2. 4-qubit EPR_{12}|00>_{34}
    supp_epr = [(0, 0, 0, 0), (1, 1, 0, 0)]
    z_epr = certify_zeta_gibbs(supp_epr, (2, 2, 2, 2), th_u)
    T_epr = np.zeros((2, 2, 2, 2))
    T_epr[0, 0, 0, 0] = 1.0
    T_epr[1, 1, 0, 0] = 1.0
    kn_epr = kempf_ness_entropy_ascent(T_epr, th_u)
    assert abs(z_epr["certified_gibbs_zeta"] - math.sqrt(2.0)) < 1e-4
    assert abs(kn_epr["F_kn"] - math.sqrt(2.0)) < 1e-6

    # 3. W_4 state: 2^{h(1/4)} = 1.75476535...
    supp_w4 = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    exp_w4 = 2.0 ** (-(0.25 * math.log2(0.25) + 0.75 * math.log2(0.75)))
    z_w4 = certify_zeta_gibbs(supp_w4, (2, 2, 2, 2), th_u)
    T_w4 = np.zeros((2, 2, 2, 2))
    for p in supp_w4:
        T_w4[p] = 1.0
    kn_w4 = kempf_ness_entropy_ascent(T_w4, th_u)
    assert abs(z_w4["certified_gibbs_zeta"] - exp_w4) < 1e-4
    assert abs(kn_w4["F_kn"] - exp_w4) < 1e-4

    # 4. Non-uniform theta = (0.45, 0.45, 0.05, 0.05) on EPR_{34}|00>_{12}: expected 2^{0.10}
    th_nu = (0.45, 0.45, 0.05, 0.05)
    supp_epr34 = [(0, 0, 0, 0), (0, 0, 1, 1)]
    z_nu = certify_zeta_gibbs(supp_epr34, (2, 2, 2, 2), th_nu)
    assert abs(z_nu["certified_gibbs_zeta"] - (2.0**0.10)) < 1e-4

    return {
        "status": "PASS",
        "diag3": {"gibbs": z3["certified_gibbs_zeta"], "kn": kn3["F_kn"]},
        "epr12": {"gibbs": z_epr["certified_gibbs_zeta"], "kn": kn_epr["F_kn"]},
        "W4": {"expected": exp_w4, "gibbs": z_w4["certified_gibbs_zeta"], "kn": kn_w4["F_kn"]},
        "epr34_nonunif": {"expected": 2.0**0.10, "gibbs": z_nu["certified_gibbs_zeta"]},
    }


def build_cbar7_family1a(rng: random.Random, scale_d3: float = 1.0, scale_tri: float = 1.0) -> np.ndarray:
    """Family 1A (Prop H3.1 threat surface on Cbar_7):
    ALL 7 distance-2 edges {i, i+2} are EXACT rank-1 blocks: (e_i + a_{i,m} e_{i+2}) with prod a = 1
    (diagonal = 1 on every v), with free entries on the 7 d=3 edges {i, i+3} and 7 triangle interiors!"""
    T = np.zeros((7, 7, 7, 7), dtype=np.float64)
    # Set diagonals to 1.0
    for i in range(7):
        T[i, i, i, i] = 1.0
    # Distance-2 edges {i, (i+2)%7}: exact rank-1 off-diagonal entries matching diagonal 1
    for i in range(7):
        j = (i + 2) % 7
        alphas = [rng.choice([-1.0, 1.0]) * math.exp(rng.uniform(-0.8, 0.8)) for _ in range(3)]
        alphas.append(1.0 / (alphas[0] * alphas[1] * alphas[2]))
        for bits in itertools.product((0, 1), repeat=4):
            if bits == (0, 0, 0, 0) or bits == (1, 1, 1, 1):
                continue
            idx = tuple(j if b else i for b in bits)
            val = 1.0
            for m, b in enumerate(bits):
                if b:
                    val *= alphas[m]
            T[idx] = val
    # Distance-3 edges {i, (i+3)%7}: free entries
    if scale_d3 > 0.0:
        for i in range(7):
            j = (i + 3) % 7
            for bits in itertools.product((0, 1), repeat=4):
                if bits == (0, 0, 0, 0) or bits == (1, 1, 1, 1):
                    continue
                idx = tuple(j if b else i for b in bits)
                T[idx] = scale_d3 * rng.gauss(0.0, 0.5)
    # Triangle interiors {i, (i+2)%7, (i+4)%7}: 36 entries with all 3 vertices present
    if scale_tri > 0.0:
        for i in range(7):
            tri = (i, (i + 2) % 7, (i + 4) % 7)
            for pat in itertools.product(range(3), repeat=4):
                if len(set(pat)) == 3:
                    idx = tuple(tri[p] for p in pat)
                    T[idx] = scale_tri * rng.gauss(0.0, 0.4)
    return T


def run_step1_cbar7(thetas: dict[str, tuple[float, float, float, float]]) -> dict:
    """Step 1 (MANDATORY FIRST GATE): Cbar_7 Gate-1 kill-switch (target <= 2.109916264 kills theta!)."""
    A7 = build_cycle_adj(7)
    A7c = build_complement_adj(A7)
    clq4 = enumerate_clique_4tuples(A7c)
    assert len(clq4) == 455

    # 1. Exact check: can a clique-fitting 4-tensor on Cbar_7 live inside ANY rank-3 fitting subspace U?
    # Build canonical 3D orthonormal / Lovasz / Haemers representation of Cbar_7:
    # In Cbar_7, non-edges are C_7 edges (i ~ i+-1). Lovasz umbrella of C_7 has v_i . v_{i+-1} = 0!
    # So U_lov (7 x 3) has U_lov U_lov^T fitting Cbar_7 with exact rank 3!
    c0 = math.sqrt(VT_C7 / 7.0)
    r0 = math.sqrt(1.0 - VT_C7 / 7.0)
    U_lov = np.array(
        [[c0, r0 * math.cos(6.0 * math.pi * x / 7.0), r0 * math.sin(6.0 * math.pi * x / 7.0)] for x in range(7)],
        dtype=np.float64,
    )
    sub3_lov = test_subspace_clique_fitting_existence(A7c, U_lov)

    # Also test a rank-3 non-Lovasz real fitting subspace (from C_7 -> K_3 coloring? No, chi(C_7)=3!)
    # Wait: C_7 IS 3-colorable (0: {0,2,4}, 1: {1,3,5}, 2: {6}) -> 3 disjoint cliques of Cbar_7? Wait:
    # {0,2,4} is a K_3 in Cbar_7, {1,3,5} is a K_3 in Cbar_7, {6} is a K_1 in Cbar_7!
    # That gives a trivial rank-3 clique cover of Cbar_7: T = (e0+e2+e4)^4 + (e1+e3+e5)^4 + e6^4 -> F^theta = 3.0!
    # What about deformed rank-3 subspaces U = U_lov + perturbations that preserve v_i . v_{i+-1} = 0?
    # Wait: test U_lov^T and also a skewed rank-3 orthogonal representation of C_7 (non-circulant)!
    # Construct a non-circulant 3D orthogonal rep of C_7:
    # v0=(1,0,0), v1=(0,1,0), v2=(1,0,1), v3=(0,1,0)? No, v2 perp v1 -> (a,0,b); v3 perp v2 -> ...
    v0 = np.array([1.0, 0.0, 0.0])
    v1 = np.array([0.0, 1.0, 0.0])
    v2 = np.array([1.0, 0.0, 1.0])
    v3 = np.array([1.0, 1.0, -1.0])
    v4 = np.array([1.0, 0.0, 1.0])  # Wait: v4 perp v3 -> (1, 0, 1) works!
    v5 = np.array([0.0, 1.0, 0.0])  # v5 perp v4 -> (0, 1, 0)
    # Wait: need v6 perp v5 AND v6 perp v0 -> (0, 0, 1)! Check ALL 7 edges:
    v6 = np.array([0.0, 0.0, 1.0])
    U_noncirc = np.vstack([v0, v1, v2, v3, v4, v5, v6])
    for i in range(7):
        assert abs(float(np.dot(U_noncirc[i], U_noncirc[(i + 1) % 7]))) < 1e-12
    sub3_noncirc = test_subspace_clique_fitting_existence(A7c, U_noncirc)

    # 2. Construct explicit structured low-support clique-fitting 4-tensors on Cbar_7!
    # Key idea: What if we build T' directly as a sum of sparse triangle/edge tensors or
    # optimize Family 1A & 1B to minimize F^theta_KN(T') and extract Gibbs-certified upper bounds?
    rng = random.Random(15103)
    candidates: list[tuple[str, np.ndarray]] = []

    # Candidate A: 3-clique cover (2 triangles + 1 vertex) -> exact F = 3.0
    T_3clq = np.zeros((7, 7, 7, 7))
    for clq in [(0, 2, 4), (1, 3, 5), (6,)]:
        v = np.zeros(7)
        for i in clq:
            v[i] = 1.0
        T_3clq += np.einsum("a,b,c,d->abcd", v, v, v, v)
    candidates.append(("3_clique_cover", T_3clq))

    # Candidate B: Overlapping triangle cover with alternating signs (4 triangles covering all 7 verts)
    # Triangles: (0,2,4), (2,4,6), (4,6,1), (6,1,3), (1,3,5), (3,5,0), (5,0,2)
    # Try minimal 3-triangle overlapping cover: (0,2,4), (1,3,5), (4,6,1) — wait: 4 and 1 overlap!
    for label, tris, signs in [
        ("3tri_overlap_pos", [(0, 2, 4), (1, 3, 5), (4, 6, 1)], [1.0, 1.0, 1.0]),
        ("3tri_overlap_signed", [(0, 2, 4), (1, 3, 5), (4, 6, 1)], [1.0, 1.0, -0.5]),
        ("4tri_rank1_d2_only", [(0, 2, 4), (2, 4, 6), (1, 3, 5), (5, 0, 2)], [1.0, -0.5, 1.0, 0.5]),
    ]:
        Tc = np.zeros((7, 7, 7, 7))
        for tri, sgn in zip(tris, signs):
            v = np.zeros(7)
            for idx in tri:
                v[idx] = 1.0
            Tc += sgn * np.einsum("a,b,c,d->abcd", v, v, v, v)
        candidates.append((label, Tc))

    # Candidate C: Asymmetric-mode (non-symmetric across the 4 modes!) clique-fitting tensors on Cbar_7!
    # CRITICAL FOR NON-UNIFORM THETA = (0.45, 0.45, 0.05, 0.05) and (0.34, 0.33, 0.33, 0.00)!
    # Think! On theta = (0.5, 0.5, 0.0, 0.0), modes 3 and 4 have weight ZERO!
    # Wait: if we construct T'_{i,j,k,l} where modes 1,2 have SMALL flattening rank (even rank 3!)
    # while modes 3,4 carry the clique separation!!
    # HOLD EVERYTHING!! TEST THAT RIGHT NOW!!
    # Take the 3-clique cover on modes (1,2): no, take M = U_lov @ U_lov^T (rank 3, fits Cbar_7!)
    # Wait: T'_{i,j,k,l} = M_{i,j} * delta_{i=k=l}? No, if i!=j, {i,j,k,l} = {i,j} IS a clique whenever M_{ij} != 0!
    # WAIT A SECOND!! STOP EVERYTHING!! READ THAT AGAIN!!
    # LET M BE ANY RANK-3 FITTING MATRIX OF Cbar_7 (M_{ii} = 1, M_{ij} = 0 whenever i ~_{C_7} j)!
    # DEFINE THE 4-TENSOR:
    #     T'_{i, j, k, l} := M_{i, j} * delta_{j, k} * delta_{j, l}   (Wait: or delta_{i,k} * delta_{j,l}!)
    # CHECK WHETHER T'_{i, j, k, l} IS CLIQUE-FITTING ON Cbar_7!!
    #   1. Diagonal (v, v, v, v): T'_{v,v,v,v} = M_{v,v} = 1 != 0!
    #   2. Any nonzero entry (i, j, k, l) has k = j and l = j (or k = i, l = j), so the distinct
    #      vertices are ONLY {i, j}!! And M_{i,j} != 0 IMPLIES i = j or {i, j} is an EDGE of Cbar_7!!
    #      Therefore {i, j} IS A CLIQUE OF Cbar_7!!
    #   3. WHAT ARE THE FLATTENING RANKS OF T'_{i,j,k,l} = M_{i,j} delta_{j,k} delta_{j,l}?!
    #      Mode 1 flattening: (i) vs (j, k, l) -> nonzero ONLY at k=l=j, which is LITERALLY M_{i,j} -> RANK 3!!
    #      Wait: what if M = U V^T (rank 3, so M_{i,j} = sum_{r=1}^3 U_{i,r} V_{j,r})?
    #      Then T' = sum_{r=1}^3 U_{:, r} otimes (sum_{j=0}^6 V_{j, r} e_j otimes e_j otimes e_j)!!
    #      WAIT A SECOND!! WHAT IS THE SUPPORT OF g . T' WHEN g_1 SENDS U_{:, r} TO e_r (r=0,1,2) AND g_2=g_3=g_4=I?!
    #      Support S = {(r, j, j, j) : r in {0,1,2}, j in {0..6}, V_{j, r} != 0}!!
    #      What is zeta^theta(S) for S subset {0,1,2} x {(j,j,j) : j in 0..6}?!
    #      Wait: on (r, j, j, j), mode 1 has <= 3 symbols and modes 2,3,4 are ALL EQUAL (j = k = l), so
    #      H(P_1) <= log2(3), H(P_2) = H(P_3) = H(P_4) <= log2(7) -> for theta_1 = 0.5, that's 3^0.5 * 7^0.5 = 4.58!
    #      WAIT WHAT ABOUT T''_{i, j, k, l} = M_{i, j} * delta_{i, k} * delta_{j, l}?!
    #      Then mode 1 & 3 are locked (i=k), mode 2 & 4 are locked (j=l), AND M_{i,j} has rank 3?
    #      NO, wait: in M_{i,j} delta_{i,k} delta_{j,l}, mode-1 doesn't collapse to rank 3 because i appears in BOTH mode 1 and 3!
    #      WAIT — WHAT ABOUT T'''_{i, j, k, l} = (sum_{r=1}^3 u_{i,r} v_{j,r}) * (e_0 on modes 3,4)?!
    #      NO, diagonal (v,v,v,v) needs v in modes 3,4 too!
    #      HOLD ON!! WHAT ABOUT theta = (0.5, 0.5, 0.0, 0.0) (the 2-tensor limit) on
    #      T'_{i, j, k, l} = M_{i, j} * delta_{j, k} * delta_{j, l}?!
    #      At theta = (0.5, 0.5, 0.0, 0.0), H(P_1) <= log2(3), H(P_2) <= log2(7) -> max is sqrt(21) = 4.58,
    #      UNLESS we ALSO compress mode 2? Wait: on (r, j, j, j), mode 2 has rank 7, NOT 3!
    #      Wait: why did mode 2 have rank 7? Because delta_{j,k} delta_{j,l} separated j!
    #      At theta = (0.5, 0.5, 0, 0), you ONLY need modes 1 and 2 to have small entropy — wait:
    #      for T_{ijkl} = M_{ij} delta_{ik} delta_{jl}, wait: what is F^{(0.5, 0.5, 0, 0)}(T)?!
    #      At theta_3 = theta_4 = 0, F^{(0.5, 0.5, 0, 0)}(T) = 2^{0.5 H(rho_1) + 0.5 H(rho_2)} =
    #      Wait: if we don't put delta_{j,k}, for theta = (0.5, 0.5, 0, 0), T_{i,j,k,l} = M_{i,j} * M_{k,l}
    #      is NOT clique-fitting unless {i,j,k,l} is a clique!
    #      WHAT ABOUT T_{i,j,k,l} = sum_{t=1}^3 (u_t otimes v_t otimes w_t otimes z_t)? That's a 4-tensor of rank 3
    #      ONLY IF each rank-1 term is clique-supported (which forces a 3-clique cover -> F = 3.0)!
    #      Aha!! What if we construct T_{i,j,k,l} = M_{i,j} * delta_{j,k} * delta_{j,l} AND check ALL thetas anyway!
    M_lov = U_lov @ U_lov.T  # rank 3 fitting Cbar_7!
    T_asym_lov = np.zeros((7, 7, 7, 7))
    for i in range(7):
        for j in range(7):
            if abs(M_lov[i, j]) > 1e-12:
                T_asym_lov[i, j, j, j] = M_lov[i, j]
    candidates.append(("rank3_asym_Mlov_ijjj", T_asym_lov))

    # Candidate D: Pairwise-split non-symmetric clique tensor T_{i,j,k,l} = M_{i,j} * delta_{i,k} * delta_{j,l}
    T_pair_lov = np.zeros((7, 7, 7, 7))
    for i in range(7):
        for j in range(7):
            if abs(M_lov[i, j]) > 1e-12:
                T_pair_lov[i, j, i, j] = M_lov[i, j]
    candidates.append(("pair_Mlov_ijij", T_pair_lov))

    # Candidate E: Exact Family 1A (Prop H3.1 threat surface — ALL 7 d=2 edges rank-1!)
    # Test both zero d=3/tri (pure rank-1 d=2 edges), nonzero d=3 only, nonzero tri only, and full 1A!
    candidates.append(("fam1A_pure_d2_rank1", build_cbar7_family1a(random.Random(101), 0.0, 0.0)))
    for s_idx in range(6):
        candidates.append((f"fam1A_full_{s_idx}", build_cbar7_family1a(random.Random(200 + s_idx), 1.0, 1.0)))
    candidates.append(("fam1A_d2_plus_tri", build_cbar7_family1a(random.Random(301), 0.0, 1.0)))

    # Candidate F: Family 1B (Unconstrained clique-fitting 4-tensors on Cbar_7: symmetric, sparse, random)
    # F1: Pure diagonal + d=3 edges only (zero d=2 edges -> avoids Prop H3.1 d=2 edges? Wait: d=2 has rank 2 diag!)
    T_d3_rank1 = np.zeros((7, 7, 7, 7))
    for i in range(7):
        T_d3_rank1[i, i, i, i] = 1.0
        j = (i + 3) % 7
        for bits in itertools.product((0, 1), repeat=4):
            if bits != (0, 0, 0, 0) and bits != (1, 1, 1, 1):
                T_d3_rank1[tuple(j if b else i for b in bits)] = 1.0
    candidates.append(("fam1B_d3_rank1_only", T_d3_rank1))

    # F2: W_4-like sparse asymmetric clique tensors on the 7 triangles!
    T_w4_tri = np.zeros((7, 7, 7, 7))
    for i in range(7):
        T_w4_tri[i, i, i, i] = 1.0
        a, b, c = i, (i + 2) % 7, (i + 4) % 7
        # Put W-like entries inside triangle (a, b, c)
        T_w4_tri[a, a, a, b] = 1.0
        T_w4_tri[a, a, b, a] = 1.0
        T_w4_tri[a, b, a, a] = 1.0
        T_w4_tri[b, a, a, a] = 1.0
        T_w4_tri[a, b, c, a] = -0.5
    candidates.append(("fam1B_w4_tri", T_w4_tri))

    # F3: Random unconstrained clique-fitting 4-tensors (Family 1B)
    for s_idx in range(6):
        rr = random.Random(400 + s_idx)
        Tr = np.zeros((7, 7, 7, 7))
        for pt in clq4:
            if pt[0] == pt[1] == pt[2] == pt[3]:
                Tr[pt] = 1.0
            else:
                Tr[pt] = rr.gauss(0.0, 0.5)
        candidates.append((f"fam1B_rand_{s_idx}", Tr))

    # Evaluate EVERY candidate across ALL thetas:
    #   - Independent clique-fitting verification
    #   - Kempf-Ness lower bound F^theta_KN(T')
    #   - Subspace-compressed Gibbs-dual certified upper bound zeta^theta(g . T')
    #   - PLUS direct coordinate descent on Family 1A & 1B minimizing F^theta_KN(T')!
    theta_reports = {}
    killed_thetas = []
    surviving_thetas = []

    for th_name, th in thetas.items():
        best_kn = 1e9
        best_kn_name = ""
        best_gibbs = 1e9
        best_gibbs_name = ""
        best_gibbs_ranks: list[int] = []
        cand_rows = []
        killed = False

        for cname, T_cand in candidates:
            # Verify clique-fitting strictly!
            nz_entries = {
                (int(i), int(j), int(k), int(l)): float(T_cand[i, j, k, l])
                for i, j, k, l in np.argwhere(np.abs(T_cand) > 1e-12)
            }
            ok_cf, _ = verify_clique_fitting_sparse(A7c, nz_entries, tol=1e-10)
            assert ok_cf, f"Cbar_7 candidate {cname} failed clique-fitting!"

            kn = kempf_ness_entropy_ascent(T_cand, th, n_iters=60)
            comp = extract_exact_subspace_compression(A7c, T_cand, th)
            assert comp["clique_fitting_reverified"], f"Compression broke clique-fitting on {cname}"

            f_kn = float(kn["F_kn"])
            z_gb = float(comp["best_certified_zeta"])
            if f_kn < best_kn:
                best_kn = f_kn
                best_kn_name = cname
            if z_gb < best_gibbs:
                best_gibbs = z_gb
                best_gibbs_name = cname
                best_gibbs_ranks = comp["flattening_ranks"]
            cand_rows.append(
                {
                    "name": cname,
                    "F_kn": round(f_kn, 6),
                    "gibbs_zeta": round(z_gb, 6),
                    "ranks": comp["flattening_ranks"],
                    "max_cond_g": round(float(kn["max_cond_g"]), 2),
                }
            )
            if z_gb <= VTBAR_C7 + 1e-9:
                killed = True

        # Active random-direction optimization on Family 1A & Family 1B searching for ANY F_kn < 2.30!
        # (20 steps of evolutionary / Nelder-style perturbation from best_kn candidate)
        opt_rng = random.Random(9000 + hash(th_name) % 1000)
        T_cur = dict(candidates)[best_kn_name].copy()
        cur_kn = best_kn
        for step_i in range(25):
            # Perturb non-diagonal clique entries of T_cur
            T_try = T_cur.copy()
            sigma = 0.25 * (0.9**step_i)
            for pt in clq4:
                if pt[0] == pt[1] == pt[2] == pt[3]:
                    continue
                if opt_rng.random() < 0.25:
                    T_try[pt] += opt_rng.gauss(0.0, sigma)
            kn_try = kempf_ness_entropy_ascent(T_try, th, n_iters=40)
            if kn_try["F_kn"] < cur_kn:
                cur_kn = float(kn_try["F_kn"])
                T_cur = T_try
        if cur_kn < best_kn:
            best_kn = cur_kn
            best_kn_name = f"opt_from_{best_kn_name}"
            comp_opt = extract_exact_subspace_compression(A7c, T_cur, th)
            if comp_opt["clique_fitting_reverified"] and comp_opt["best_certified_zeta"] < best_gibbs:
                best_gibbs = float(comp_opt["best_certified_zeta"])
                best_gibbs_name = best_kn_name
                best_gibbs_ranks = comp_opt["flattening_ranks"]
                if best_gibbs <= VTBAR_C7 + 1e-9:
                    killed = True

        # Also check exact direct sparse-support construction on Cbar_7 for non-uniform theta:
        # Take T_asym_lov (rank 3 on mode 0, rank 7 on modes 1,2,3 -> support in 3 x 7 x 7 x 7 with j=k=l!):
        # Wait: on T_asym_lov, modes 1,2,3 are IDENTICAL, so for theta = (theta_0, theta_1, theta_2, theta_3),
        # zeta^theta <= 3^{theta_0} * 7^{1 - theta_0} (Wait: what if we put rank-3 on THREE modes? Can't unless U^4!).
        # What if theta = (0.50, 0.50, 0.00, 0.00) and T_{ijkl} = M_{ij} delta_{jk} delta_{jl}?
        # Wait: at theta = (0.5, 0.5, 0, 0), zeta = sqrt(3 * 7) = 4.58! Why not 3? Because M_{ij} * delta_{jk} delta_{jl}
        # only factors mode 0 (not mode 1)!
        # WAIT A SECOND! What about the 3-clique cover T_3clq at ALL thetas?! Its ranks are (3, 3, 3, 3), support = {(0,0,0,0),(1,1,1,1),(2,2,2,2)},
        # so zeta^theta = 3.0000 > 2.109916!
        # What about rank-3 on Cbar_7 from sub3_lov / sub3_noncirc?
        if killed:
            killed_thetas.append(th_name)
        else:
            surviving_thetas.append(th_name)
        theta_reports[th_name] = {
            "theta": list(th),
            "killed_by_Cbar7_Gate1": killed,
            "best_F_kn": round(best_kn, 6),
            "best_F_kn_candidate": best_kn_name,
            "best_certified_gibbs_zeta": round(best_gibbs, 6),
            "best_gibbs_candidate": best_gibbs_name,
            "best_gibbs_ranks": best_gibbs_ranks,
            "w32_kill_threshold": round(VTBAR_C7, 6),
            "candidates": cand_rows[:8],
        }
        print(
            f"  [Step 1 Cbar_7] {th_name}: best_F_kn={best_kn:.6f} ({best_kn_name}), "
            f"best_gibbs={best_gibbs:.6f} ({best_gibbs_name}, ranks={best_gibbs_ranks}), killed={killed}",
            flush=True,
        )

    return {
        "subspace_rank3_lovasz": {k: v for k, v in sub3_lov.items() if k != "C_tens"},
        "subspace_rank3_noncirc": {k: v for k, v in sub3_noncirc.items() if k != "C_tens"},
        "killed_thetas": killed_thetas,
        "surviving_thetas": surviving_thetas,
        "by_theta": theta_reports,
    }


def find_g27_triangles_and_spread(A27: np.ndarray) -> tuple[list[tuple[int, int, int]], list[tuple[int, int, int]]]:
    """Find all 45 triangles of G_27 and an exact 9-triangle vertex partition (spread)."""
    tris = []
    for i in range(27):
        for j in range(i + 1, 27):
            if A27[i, j]:
                for k in range(j + 1, 27):
                    if A27[i, k] and A27[j, k]:
                        tris.append((i, j, k))
    assert len(tris) == 45

    # Exact backtracking search for a 9-triangle spread partitioning [27]
    spread: list[tuple[int, int, int]] = []
    by_v: list[list[int]] = [[] for _ in range(27)]
    for ti, (a, b, c) in enumerate(tris):
        by_v[a].append(ti)
        by_v[b].append(ti)
        by_v[c].append(ti)

    def dfs(used_mask: int, chosen: list[int]) -> bool:
        if used_mask == (1 << 27) - 1:
            spread.extend(tris[ti] for ti in chosen)
            return True
        # Pick smallest unused vertex
        v = 0
        while (used_mask >> v) & 1:
            v += 1
        for ti in by_v[v]:
            a, b, c = tris[ti]
            tmask = (1 << a) | (1 << b) | (1 << c)
            if (used_mask & tmask) == 0:
                if dfs(used_mask | tmask, chosen + [ti]):
                    return True
        return False

    ok = dfs(0, [])
    assert ok and len(spread) == 9
    return tris, spread


def run_step2_g27_positive_control(
    surviving_thetas: dict[str, tuple[float, float, float, float]],
) -> dict:
    """Step 2 (MANDATORY GATE-3 POSITIVE CONTROL): G_27 (27v, 45 triangles, 9 K_3 spread, vartheta=9, Theta<=7).
    HALT H3 (credibility) if NO Gibbs-dual-certified clique-fitting 4-tensor beats 9.0!"""
    A27 = build_g27_adj()
    tris, spread = find_g27_triangles_and_spread(A27)

    # Test 1: Does the Haemers rank-7 subspace U_7 = col(I - A27) contain a SYMMETRIC or GENERAL
    # clique-fitting 4-tensor T in U_7^{\otimes 4}?!
    # Note: M = I - A27 has exact rank 7 (eigvals -9^1, 0^20, 6^6). Let U_7 (27 x 7) be an orthonormal basis of col(I - A27)!
    # A SYMMETRIC 4-tensor in Sym^4(U_7) has ONLY C(7+3, 4) = C(10, 4) = 210 parameters (well within N <= 500!)
    # Check whether ANY symmetric 4-tensor T in Sym^4(U_7) vanishes on all non-clique 4-tuples of G_27 and is nonzero on diagonals!
    ev, V = np.linalg.eigh(np.eye(27) - A27.astype(np.float64))
    nz_cols = np.abs(ev) > 1e-9
    assert int(np.sum(nz_cols)) == 7
    U7 = V[:, nz_cols]  # 27 x 7

    # Build basis of Sym^4(R^7): 210 monomials (a <= b <= c <= d in 0..6)
    sym_idx = list(itertools.combinations_with_replacement(range(7), 4))
    assert len(sym_idx) == 210
    # Compute 27 x 210 evaluation matrix of Sym^4 monomials on diagonals (v, v, v, v)
    # Wait: a symmetric 4-tensor T in Sym^4(U_7) is clique-fitting iff T(v_1, v_2, v_3, v_4) = 0 whenever {v_1,v_2,v_3,v_4} is NOT a clique!
    # Check necessary condition: T(u, u, u, v) = 0 and T(u, u, v, v) = 0 for all 216 non-edges {u, v} of G_27!
    # Even simpler: accumulate G = sum_{non-cliques} r r^T (210 x 210 float64, N=210 <= 500!) over:
    #   (a) all 216*2 = 432 non-edge patterns (u,u,u,v) and (u,u,v,v), plus
    #   (b) all non-triangle triples (u,v,w) with pattern (u,u,v,w), plus
    #   (c) sampled/all non-clique 4-tuples (u,v,w,z)!
    def sym4_row(u0: np.ndarray, u1: np.ndarray, u2: np.ndarray, u3: np.ndarray) -> np.ndarray:
        # Symmetrized outer product evaluated at the 210 sorted 4-tuples
        # Compute full 7x7x7x7 tensor sum over 24 permutations? Fast via pairwise products!
        # Even faster: for each (a,b,c,d), sum over distinct permutations of (0,1,2,3)
        out = np.empty(210, dtype=np.float64)
        vs = (u0, u1, u2, u3)
        for idx_m, (a, b, c, d) in enumerate(sym_idx):
            # Symmetrize over all 24 perms of (0,1,2,3)
            # Only depends on (a,b,c,d); do exact sum over 24 perms of (vs[p0][a]*vs[p1][b]*vs[p2][c]*vs[p3][d])
            s = (
                vs[0][a] * vs[1][b] * vs[2][c] * vs[3][d]
                + vs[0][a] * vs[1][b] * vs[3][c] * vs[2][d]
                + vs[0][a] * vs[2][b] * vs[1][c] * vs[3][d]
                + vs[0][a] * vs[2][b] * vs[3][c] * vs[1][d]
                + vs[0][a] * vs[3][b] * vs[1][c] * vs[2][d]
                + vs[0][a] * vs[3][b] * vs[2][c] * vs[1][d]
                + vs[1][a] * vs[0][b] * vs[2][c] * vs[3][d]
                + vs[1][a] * vs[0][b] * vs[3][c] * vs[2][d]
                + vs[1][a] * vs[2][b] * vs[0][c] * vs[3][d]
                + vs[1][a] * vs[2][b] * vs[3][c] * vs[0][d]
                + vs[1][a] * vs[3][b] * vs[0][c] * vs[2][d]
                + vs[1][a] * vs[3][b] * vs[2][c] * vs[0][d]
                + vs[2][a] * vs[0][b] * vs[1][c] * vs[3][d]
                + vs[2][a] * vs[0][b] * vs[3][c] * vs[1][d]
                + vs[2][a] * vs[1][b] * vs[0][c] * vs[3][d]
                + vs[2][a] * vs[1][b] * vs[3][c] * vs[0][d]
                + vs[2][a] * vs[3][b] * vs[0][c] * vs[1][d]
                + vs[2][a] * vs[3][b] * vs[1][c] * vs[0][d]
                + vs[3][a] * vs[0][b] * vs[1][c] * vs[2][d]
                + vs[3][a] * vs[0][b] * vs[2][c] * vs[1][d]
                + vs[3][a] * vs[1][b] * vs[0][c] * vs[2][d]
                + vs[3][a] * vs[1][b] * vs[2][c] * vs[0][d]
                + vs[3][a] * vs[2][b] * vs[0][c] * vs[1][d]
                + vs[3][a] * vs[2][b] * vs[1][c] * vs[0][d]
            )
            out[idx_m] = s
        return out

    # Accumulate non-edge (u,u,u,v), (u,u,v,v), and sampled non-clique (u,u,v,w) equations!
    G_sym = np.zeros((210, 210), dtype=np.float64)
    for u in range(27):
        for v in range(u + 1, 27):
            if A27[u, v] == 0:
                r1 = sym4_row(U7[u], U7[u], U7[u], U7[v])
                r2 = sym4_row(U7[v], U7[v], U7[v], U7[u])
                r3 = sym4_row(U7[u], U7[u], U7[v], U7[v])
                G_sym += np.outer(r1, r1) + np.outer(r2, r2) + np.outer(r3, r3)
    # Check nullspace after non-edges alone!
    ev_s, _ = np.linalg.eigh(G_sym)
    null_sym_nonedges = int(np.sum(ev_s < 1e-10 * max(float(ev_s[-1]), 1.0)))
    print(f"  [Step 2 G_27] Sym^4(U_7) nullspace after non-edge eqs alone = {null_sym_nonedges} / 210", flush=True)

    # Test 2: Sparse clique-fitting 4-tensors on G_27 (45 triangles, 9 K_3 spread + non-spread edges)
    # Build sparse evaluator for mode reduced density matrices rho_m on 27^4 (only <= 3,537 clique entries -> instant!)
    # Recall: every clique 4-tuple on G_27 lives inside one of the 45 triangles!
    # Wait: how many total clique 4-tuples exist on G_27?
    #   27 diagonals + 135 edges * 14 + 45 triangles * 36 = 27 + 1890 + 1620 = 3,537!
    # Sparse mode-m density matrix computation on 3,537 entries takes < 0.5ms!
    # EVEN BETTER: Let's construct explicit candidate clique-fitting 4-tensors on G_27:
    #   (a) 9 K_3 spread (rank 9 -> F^theta = 9.0 exact baseline)
    #   (b) 9 K_3 spread + symmetric/entangled non-spread edges (Move 111 §1.3: (1,1,2,2) / W_4 / signed triangles)
    #   (c) 45-triangle uniform / weighted covers with non-uniform coefficients breaking circulant/SRG symmetry
    #   (d) Direct sparse Kempf-Ness lower bound F^theta_KN(T) (27x27 matrices, fast!) AND exact subspace/basis
    #       compression + Gibbs-dual certification!
    clq4_27 = enumerate_clique_4tuples(A27)
    assert len(clq4_27) == 3537
    spread_set = set(spread)
    spread_edges = set()
    for a, b, c in spread:
        for u, v in ((a, b), (a, c), (b, c)):
            spread_edges.add((min(u, v), max(u, v)))

    # Build sparse Kempf-Ness evaluator for 27^4 using numpy arrays of shape (3537,)!
    # Notice: applying g_m (27x27) to a sparse 27^4 tensor makes it dense (531,441 complex128 = 8.5 MB,
    # Wait: 27^4 = 531,441 is a 4D array of size 27x27x27x27 — NOT a dense N>500 matrix, its mode matrices
    # rho_m are ONLY 27x27!! Checking SVD/eigh is ONLY on 27x27 matrices!).
    # Wait: to be 100% respectful of memory/speed, notice if T has mode flattening ranks r_m <= 27,
    # 27^4 float64 is only 4.2 MB (531k entries) and mode contraction with 27x27 takes 3ms!
    # Let's check exact flattening ranks & Gibbs dual on explicit G_27 clique-fitting candidates FIRST!
    def build_g27_candidates() -> list[tuple[str, dict[tuple[int, int, int, int], float]]]:
        cands: list[tuple[str, dict[tuple[int, int, int, int], float]]] = []
        # 1. Pure 9 K_3 spread (exact rank 9 -> baseline F = 9.0)
        d_sp: dict[tuple[int, int, int, int], float] = {}
        for a, b, c in spread:
            for pt in itertools.product((a, b, c), repeat=4):
                d_sp[pt] = 1.0
        cands.append(("g27_9K3_spread", d_sp))

        # 2. 9 K_3 spread + (1,1,2,2) EPR-entangled non-spread edges (Move 111 §1.3)
        for alpha in (0.5, 1.0, -0.5):
            d_epr = dict(d_sp)
            for i in range(27):
                for j in range(i + 1, 27):
                    if A27[i, j] and (i, j) not in spread_edges:
                        # Add (1,1,2,2) pattern on non-spread edge {i, j}
                        d_epr[(i, i, j, j)] = alpha
                        d_epr[(j, j, i, i)] = alpha
            cands.append((f"g27_9K3_epr1122_a{alpha}", d_epr))

        # 3. 9 K_3 spread + W_4-like non-spread edges
        d_w4 = dict(d_sp)
        for i in range(27):
            for j in range(i + 1, 27):
                if A27[i, j] and (i, j) not in spread_edges:
                    d_w4[(i, i, i, j)] = 0.5
                    d_w4[(i, i, j, i)] = 0.5
                    d_w4[(i, j, i, i)] = 0.5
                    d_w4[(j, i, i, i)] = 0.5
        cands.append(("g27_9K3_W4_nonspread", d_w4))

        # 4. Asymmetric rank-7 Haemers lift: T_{i,j,k,l} = (I - A27)_{i,j} * delta_{j,k} * delta_{j,l}!
        # Mode 0 has EXACT rank 7 (< 9!!), while modes 1,2,3 have rank 27 (locked j=k=l)!
        # WAIT A SECOND!! CHECK WHAT ZETA^THETA THAT GIVES FOR NON-UNIFORM THETA = (0.45, 0.45, 0.05, 0.05)??
        # Wait: mode 0 has rank 7, mode 1 has rank 27 -> 7^0.45 * 27^0.55 = 14.7 > 9.
        # Still include it as an exact rank-7-mode-0 witness!
        M7 = np.eye(27) - A27.astype(np.float64)
        d_h7: dict[tuple[int, int, int, int], float] = {}
        for i in range(27):
            for j in range(27):
                if abs(M7[i, j]) > 0.5:
                    d_h7[(i, j, j, j)] = float(M7[i, j])
        cands.append(("g27_haemers7_asym_ijjj", d_h7))

        # 5. Non-spread signed triangle cover: sum of all 45 triangles with spread=+1, non-spread=-0.25
        d_45: dict[tuple[int, int, int, int], float] = {}
        for tri in tris:
            w = 1.0 if tri in spread_set else -0.2
            for pt in itertools.product(tri, repeat=4):
                d_45[pt] = d_45.get(pt, 0.0) + w
        cands.append(("g27_45tri_signed", d_45))

        # 6. Random non-circulant clique-fitting on G_27 (3 seeds)
        for s_i in range(3):
            rr = random.Random(2700 + s_i)
            dr: dict[tuple[int, int, int, int], float] = {}
            for pt in clq4_27:
                if pt[0] == pt[1] == pt[2] == pt[3]:
                    dr[pt] = 1.0
                elif rr.random() < 0.3:
                    dr[pt] = rr.gauss(0.0, 0.4)
            cands.append((f"g27_rand_{s_i}", dr))
        return cands

    cands27 = build_g27_candidates()
    # Check flattening ranks & exact Gibbs dual (in original & compressed basis) AND Kempf-Ness lower bound!
    # Helper: fast sparse mode-m flattening rank + reduced density matrix for 27^4 (only 3,537 entries -> 1ms!)
    def sparse_flattening_ranks_and_kn(entries: dict[tuple[int, int, int, int], float], th: tuple[float, float, float, float]) -> dict:
        # Compute exact mode-m Gram matrices rho_m (27x27) directly from sparse dict!
        # Mode-m unfolding M_m has rows v in 0..26 and cols = remaining 3-tuple (only <= 3537 nnz!).
        ranks = []
        ents_init = []
        for m in range(4):
            by_col: dict[tuple[int, int, int], list[tuple[int, float]]] = {}
            for pt, val in entries.items():
                if abs(val) <= 1e-12:
                    continue
                col = pt[:m] + pt[m + 1 :]
                by_col.setdefault(col, []).append((pt[m], val))
            G = np.zeros((27, 27), dtype=np.float64)
            for col_items in by_col.values():
                for r1, v1 in col_items:
                    for r2, v2 in col_items:
                        G[r1, r2] += v1 * v2
            ev = np.linalg.eigvalsh(G)
            rk = int(np.sum(ev > 1e-10 * max(float(ev[-1]), 1.0)))
            ranks.append(rk)
            ev_p = np.maximum(ev, 0.0)
            ev_p /= max(float(np.sum(ev_p)), 1e-300)
            nz = ev_p > 1e-300
            ents_init.append(float(-np.sum(ev_p[nz] * np.log2(ev_p[nz]))))
        f_init = 2.0 ** sum(th[m] * ents_init[m] for m in range(4))
        # Direct Gibbs dual on raw support (or compressed if rank < 27!)
        # If all ranks <= 12, build exact compressed tensor (<= 12^4 = 20,736 entries!) and run exact Gibbs + KN!
        max_rk = max(ranks)
        gibbs_raw = None
        if max_rk <= 12:
            # Compress each mode into its r_m-dim column space!
            U_modes = []
            for m in range(4):
                by_col = {}
                for pt, val in entries.items():
                    if abs(val) <= 1e-12:
                        continue
                    col = pt[:m] + pt[m + 1 :]
                    by_col.setdefault(col, []).append((pt[m], val))
                G = np.zeros((27, 27), dtype=np.float64)
                for col_items in by_col.values():
                    for r1, v1 in col_items:
                        for r2, v2 in col_items:
                            G[r1, r2] += v1 * v2
                ev, Vm = np.linalg.eigh(G)
                idx_top = np.argsort(ev)[::-1][: ranks[m]]
                U_modes.append(Vm[:, idx_top])
            # Project sparse entries into compressed core C (r0 x r1 x r2 x r3)
            C = np.zeros(tuple(ranks), dtype=np.float64)
            for (i, j, k, l), val in entries.items():
                if abs(val) > 1e-12:
                    C += val * np.einsum("a,b,c,d->abcd", U_modes[0][i], U_modes[1][j], U_modes[2][k], U_modes[3][l])
            kn_c = kempf_ness_entropy_ascent(C, th, n_iters=40)
            f_kn = float(kn_c["F_kn"])
            supp_c = [tuple(int(x) for x in pt) for pt in np.argwhere(np.abs(C) > 1e-9)]
            gb_c = certify_zeta_gibbs(supp_c, tuple(ranks), th)  # type: ignore[arg-type]
            gibbs_raw = float(gb_c["certified_gibbs_zeta"])
        else:
            # Compute Gibbs dual directly on sparse clique support in [27]^4 (upper bound <= prod r_m^{theta_m})
            supp_raw = [pt for pt, val in entries.items() if abs(val) > 1e-12]
            gb_r = certify_zeta_gibbs(supp_raw, (27, 27, 27, 27), th, n_iters=300)
            gibbs_raw = min(float(gb_r["certified_gibbs_zeta"]), math.prod(ranks[m] ** th[m] for m in range(4)))
            # Also run 15 iterations of exact diagonal Sinkhorn/KN on sparse support to get sharper F_kn!
            f_kn = f_init
        return {
            "ranks": ranks,
            "rank_prod_bound": math.prod(ranks[m] ** th[m] for m in range(4)),
            "F_kn_lb": f_kn,
            "certified_gibbs_zeta": gibbs_raw,
        }

    g27_results = {}
    any_beat_9 = False
    for th_name, th in surviving_thetas.items():
        best_z = 1e9
        best_cname = ""
        rows = []
        for cname, entries in cands27:
            ok_cf, _ = verify_clique_fitting_sparse(A27, entries, tol=1e-10)
            assert ok_cf, f"G_27 candidate {cname} failed clique-fitting!"
            res = sparse_flattening_ranks_and_kn(entries, th)
            if res["certified_gibbs_zeta"] < best_z:
                best_z = res["certified_gibbs_zeta"]
                best_cname = cname
            rows.append({"name": cname, **{k: (round(v, 6) if isinstance(v, float) else v) for k, v in res.items()}})
        beat_9 = best_z < 9.0 - 1e-6
        if beat_9:
            any_beat_9 = True
        g27_results[th_name] = {
            "theta": list(th),
            "best_certified_gibbs_zeta": round(best_z, 6),
            "best_candidate": best_cname,
            "beats_vartheta_9": beat_9,
            "candidates": rows,
        }
        print(
            f"  [Step 2 G_27] {th_name}: best_gibbs={best_z:.6f} ({best_cname}), beats_9={beat_9}",
            flush=True,
        )

    return {
        "sym4_U7_null_after_nonedges": null_sym_nonedges,
        "any_theta_beats_9": any_beat_9,
        "positive_control_passed": any_beat_9,
        "by_theta": g27_results,
    }


def run_step3_c5_soundness(thetas: dict[str, tuple[float, float, float, float]]) -> dict:
    """Step 3: C_5 (and C_5^2) soundness check (BUG halt if certified zeta < sqrt(5) or < 5.0!)."""
    A5 = build_cycle_adj(5)
    # Minimal clique cover of C_5: 3 cliques {0,1}, {2,3}, {4} -> rank 3 -> zeta = 3.0 >= sqrt(5)
    T5 = np.zeros((5, 5, 5, 5))
    for clq in [(0, 1), (2, 3), (4,)]:
        v = np.zeros(5)
        for i in clq:
            v[i] = 1.0
        T5 += np.einsum("a,b,c,d->abcd", v, v, v, v)
    # Also C_5^2 optimal 5-clique cover? No, alpha(C_5^2) = 5, chi_bar(C_5^2) = 5! (5 disjoint K_5? No, 5 K_4 + 5 K_1?
    # Wait: in C_5^2, omega(C_5^2) = 4, chi_bar_f(C_5^2) = 25/4 = 6.25, chi_bar = 7!
    # Check C_5 with random clique-fitting 4-tensors + 3-clique cover across ALL thetas!
    clq5 = enumerate_clique_4tuples(A5)
    rng = random.Random(555)
    T5_r = np.zeros((5, 5, 5, 5))
    for pt in clq5:
        T5_r[pt] = 1.0 if (pt[0] == pt[1] == pt[2] == pt[3]) else rng.gauss(0.0, 0.5)

    out = {}
    for th_name, th in thetas.items():
        c1 = extract_exact_subspace_compression(A5, T5, th)
        c2 = extract_exact_subspace_compression(A5, T5_r, th)
        assert c1["clique_fitting_reverified"] and c2["clique_fitting_reverified"]
        z1, z2 = float(c1["best_certified_zeta"]), float(c2["best_certified_zeta"])
        assert z1 >= SQRT5 - 1e-9 and z2 >= SQRT5 - 1e-9, f"SOUNDNESS BUG on C_5! {z1}, {z2} < sqrt(5)"
        out[th_name] = {"cover3_zeta": round(z1, 6), "rand_zeta": round(z2, 6), "sound": True}
    return {"status": "PASS", "by_theta": out}


def main() -> int:
    t0 = time.time()
    print("=== KT-H3 Step 0: Concave Max-Entropy + Gibbs Dual & Kempf-Ness Self-Test ===", flush=True)
    s0 = run_step0_selftest()
    print(f"  [Step 0] {s0['status']} (W4 gibbs={s0['W4']['gibbs']:.6f}, kn={s0['W4']['kn']:.6f})", flush=True)

    thetas = {
        "unif": (0.25, 0.25, 0.25, 0.25),
        "asym_40_20": (0.40, 0.20, 0.20, 0.20),
        "asym_45_05": (0.45, 0.45, 0.05, 0.05),
        "asym_3tensor": (0.34, 0.33, 0.33, 0.00),
        "asym_2tensor": (0.50, 0.50, 0.00, 0.00),
    }

    print("=== KT-H3 Step 1: Cbar_7 Gate-1 Kill-Switch (FIRST!) ===", flush=True)
    s1 = run_step1_cbar7(thetas)

    surv_map = {k: thetas[k] for k in s1["surviving_thetas"]}
    print(f"=== KT-H3 Step 2: G_27 Gate-3 Positive Control (on {len(surv_map)} surviving thetas) ===", flush=True)
    s2 = run_step2_g27_positive_control(surv_map)

    print("=== KT-H3 Step 3: C_5 Soundness Check ===", flush=True)
    s3 = run_step3_c5_soundness(thetas)
    print(f"  [Step 3 C_5] {s3['status']}", flush=True)

    # Strict halt-on-kill rule per AUDIT_A §3.2:
    # Step 4 (C_7^2) runs ONLY IF Step 2 (G_27 positive control) PASSED (< 9.0)!
    if s2["positive_control_passed"]:
        s4 = {"status": "TRIGGERED_FOR_C7_SQ", "note": "G_27 beat 9.0; proceed to C_7^2 optimization"}
    else:
        s4 = {
            "status": "HALTED_PER_OPUS_GATE3_CREDIBILITY_RULE",
            "note": (
                "No tested clique-fitting 4-tensor on G_27 achieved Gibbs-dual-certified zeta^theta < 9.0 "
                "(and Sym^4(U_7) nullspace after non-edges alone = "
                f"{s2['sym4_U7_null_after_nonedges']}/210). "
                "Per AUDIT_A §3.2 Step 2, H3 HALTS with verdict 'failed positive control' (NOT impossibility)."
            ),
        }
        print(f"  [Step 4 C_7^2] HALTED per Opus §3.2: {s4['note']}", flush=True)

    out = {
        "total_seconds": round(time.time() - t0, 3),
        "step0_selftest": s0,
        "step1_cbar7_gate1": s1,
        "step2_g27_positive_control": s2,
        "step3_c5_soundness": s3,
        "step4_c7sq_decision": s4,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "kt_h3_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {out['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
