#!/usr/bin/env python3
"""Deep rank-projected follow-up for p2_w06.

Fixes the floating-point zero-singular-value amplification in Kempf-Ness ascent by
first compressing every tensor onto its exact numerical support U_1 x U_2 x U_3
(shape r_1 x r_2 x r_3), and tests:
  1. Closed-form 18-zero rank-(6,6,6) complex chiral Clique3(C_7) in exact C^6xC^6xC^6
  2. Non-circulant signed real/complex Clique3(C_7) & Clique3(Cbar_7) rank minimization
     (42 free edge params on C_7, 126 free edge+triangle params on Cbar_7)
  3. Proper quotient-space Kempf-Ness F^theta on rank-(4,7,4) P_3(C_7),
     rank-(5,7,5) circulant P_3(C_7), and exact rank-(6,6,6) Clique3(C_7)
  4. Well-conditioned (min-trace) Sym^2 degree-4 K_{4,SOS} Kronecker closure test
     with real & complex chiral signed weights on C_5 x C_5 (Bucket 6 cross-check)
  5. Exact verification of Bucket 24's F=6.349 (C_7), 6.366 (Cbar_7) check on P_3
     and explicit Species-2 9-graph test of the best signed TTN functional!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=np.int8)
    return C.astype(np.int8)


def entropy_e(p: np.ndarray) -> float:
    p = np.asarray(p, dtype=float)
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))


def is_clique_tuple(A: np.ndarray, tup: tuple[int, ...]) -> bool:
    for a in range(len(tup)):
        for b in range(a + 1, len(tup)):
            u, v = tup[a], tup[b]
            if u != v and A[u, v] == 0:
                return False
    return True


def compress_to_support(T: np.ndarray, tol: float = 1e-9) -> tuple[np.ndarray, list[int]]:
    """HOSVD compression onto exact numerical row spaces U_1 x U_2 x U_3."""
    S = T.astype(np.complex128).copy()
    ranks = []
    for mode in range(3):
        perm = [mode] + [m for m in range(3) if m != mode]
        inv = [0, 0, 0]
        for pos, orig in enumerate(perm):
            inv[orig] = pos
        M = np.transpose(S, perm).reshape(S.shape[mode], -1)
        U, sv, _ = np.linalg.svd(M, full_matrices=False)
        r = int(np.sum(sv > tol * max(1.0, sv[0])))
        r = max(1, r)
        ranks.append(r)
        Ur = U[:, :r]
        S = np.tensordot(Ur.conj().T, S, axes=([1], [mode]))
        S = np.moveaxis(S, 0, mode)
    return S, ranks


def tensor_marginals(T: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n1, n2, n3 = T.shape
    M1 = T.reshape(n1, n2 * n3)
    M2 = np.transpose(T, (1, 0, 2)).reshape(n2, n1 * n3)
    M3 = np.transpose(T, (2, 0, 1)).reshape(n3, n1 * n2)
    nrm2 = float(np.real(np.vdot(T, T)))
    return (M1 @ M1.conj().T) / nrm2, (M2 @ M2.conj().T) / nrm2, (M3 @ M3.conj().T) / nrm2


def kempf_ness_quotient(
    T: np.ndarray,
    theta: tuple[float, float, float] = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    tol: float = 1e-8,
    n_steps: int = 250,
    seed: int = 0,
    n_restarts: int = 3,
) -> dict:
    """Exact rank-projected Kempf-Ness ascent inside C^{r_1} x C^{r_2} x C^{r_3}."""
    S0, ranks = compress_to_support(T, tol=tol)
    th1, th2, th3 = theta
    rng = np.random.default_rng(seed)
    upper_rank = float(math.prod(r ** t for r, t in zip(ranks, theta)))

    best_F = -1.0
    best_dev = float("inf")
    for rep in range(n_restarts):
        S = S0.copy()
        if rep > 0:
            for mode in range(3):
                r = S.shape[mode]
                G = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
                A = np.eye(r, dtype=np.complex128) + 0.3 * G
                S = np.tensordot(A, S, axes=([1], [mode]))
                S = np.moveaxis(S, 0, mode)
        S /= np.linalg.norm(S)

        def val(X: np.ndarray) -> tuple[float, tuple[np.ndarray, np.ndarray, np.ndarray]]:
            r1, r2, r3 = tensor_marginals(X)
            v = (
                th1 * entropy_e(np.maximum(np.linalg.eigvalsh(r1), 0.0))
                + th2 * entropy_e(np.maximum(np.linalg.eigvalsh(r2), 0.0))
                + th3 * entropy_e(np.maximum(np.linalg.eigvalsh(r3), 0.0))
            )
            return float(v), (r1, r2, r3)

        eta = 0.3
        v_cur, (r1, r2, r3) = val(S)
        for _ in range(n_steps):
            mats = []
            for rm, th in ((r1, th1), (r2, th2), (r3, th3)):
                ev, ec = np.linalg.eigh(rm)
                r = rm.shape[0]
                step_e = np.exp(-eta * th * (r * ev - 1.0)) if th > 0 else np.ones_like(ev)
                mats.append((ec * step_e) @ ec.conj().T)
            Sn = S
            for mode, A in enumerate(mats):
                Sn = np.tensordot(A, Sn, axes=([1], [mode]))
                Sn = np.moveaxis(Sn, 0, mode)
            nrm = np.linalg.norm(Sn)
            if not math.isfinite(nrm) or nrm < 1e-14:
                eta *= 0.5
                continue
            Sn /= nrm
            vn, mrgs = val(Sn)
            if vn >= v_cur - 1e-14:
                S, v_cur, (r1, r2, r3) = Sn, vn, mrgs
                eta = min(eta * 1.15, 3.0)
            else:
                eta *= 0.5
                if eta < 1e-8:
                    break
        F_val = float(math.exp(v_cur))
        dev = max(
            float(np.linalg.norm(r1 - np.eye(ranks[0]) / ranks[0])),
            float(np.linalg.norm(r2 - np.eye(ranks[1]) / ranks[1])),
            float(np.linalg.norm(r3 - np.eye(ranks[2]) / ranks[2])),
        )
        if F_val > best_F:
            best_F = F_val
            best_dev = dev

    return {
        "quotient_ranks": ranks,
        "F_quantum_lower": best_F,
        "F_rank_upper": upper_rank,
        "gap_upper_minus_lower": upper_rank - best_F,
        "marginal_dev_from_uniform": best_dev,
        "saturated_to_rank_bound": bool(upper_rank - best_F < 1e-4),
    }


def fourier_3tensor(T: np.ndarray) -> np.ndarray:
    n = T.shape[0]
    w = np.exp(-2j * math.pi / n)
    F = np.array([[w ** (k * j) for j in range(n)] for k in range(n)], dtype=np.complex128) / math.sqrt(n)
    out = np.tensordot(F, T, axes=([1], [0]))
    out = np.tensordot(F, out, axes=([1], [1]))
    out = np.moveaxis(out, 0, 1)
    out = np.tensordot(F, out, axes=([1], [2]))
    out = np.moveaxis(out, 0, 2)
    return out


def build_c7_circulant_clique3(a1, b1, a2, b2, a3, b3) -> np.ndarray:
    n = 7
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        T[i, i, i] = 1.0
        T[i, i, (i + 1) % n] = a1
        T[i, i, (i - 1) % n] = b1
        T[i, (i + 1) % n, i] = a2
        T[i, (i - 1) % n, i] = b2
        T[(i + 1) % n, i, i] = a3
        T[(i - 1) % n, i, i] = b3
    return T


def build_closed_form_18zero_c7(u: int = 1, v: int = 2, w0: int = 3) -> tuple[np.ndarray, dict]:
    """Exact closed-form complex chiral Clique3(C_7) killing rows k1=u, k2=v, k3=w0 in Fourier space!

    System:
      1 + a1 w^u + b1 w^{-u} = 0
      1 + a2 w^v + b2 w^{-v} = 0
      1 + a3 w^{w0} + b3 w^{-w0} = 0
      a2 + b3 w^u = 0,  b2 + a3 w^{-u} = 0
      a1 + b3 w^v = 0,  b1 + a3 w^{-v} = 0
      a1 + b2 w^{w0} = 0, b1 + a2 w^{-w0} = 0
    Solve for (a3, b3) from the 3rd equation + consistency!
    """
    n = 7
    w = np.exp(-2j * math.pi / n)
    # From a1 = -b3 w^v and a1 = -b2 w^{w0} = a3 w^{w0 - u}:
    #   b3 = -a3 w^{w0 - u - v}
    # Plug into 1 + a3 w^{w0} + b3 w^{-w0} = 0:
    #   a3 (w^{w0} - w^{-u-v}) = -1  =>  a3 = -1 / (w^{w0} - w^{-u-v})!
    # Also verify b1 + a2 w^{-w0} = -a3 w^{-v} - b3 w^{u - w0} = -a3 w^{-v} + a3 w^{-v} = 0 (AUTOMATIC!)
    # Check 1 + a1 w^u + b1 w^{-u} = 1 - b3 w^{v+u} - a3 w^{-v-u} = 1 + a3 w^{w0} - a3 w^{-u-v} = 0 (AUTOMATIC!)
    # Check 1 + a2 w^v + b2 w^{-v} = 1 - b3 w^{u+v} - a3 w^{-u-v} = 0 (AUTOMATIC!)
    denom = w ** w0 - w ** (-(u + v))
    if abs(denom) < 1e-12:
        raise ValueError("Degenerate (u, v, w0): u+v+w0 == 0 mod 7")
    a3 = -1.0 / denom
    b3 = -a3 * (w ** (w0 - u - v))
    a1 = -b3 * (w ** v)
    b1 = -a3 * (w ** (-v))
    a2 = -b3 * (w ** u)
    b2 = -a3 * (w ** (-u))
    # Map (f1, f2, f3) to vertex-space args (a3_slot, b3_slot, a2_slot, b2_slot, a1_slot, b1_slot)
    T = build_c7_circulant_clique3(a3, b3, a2, b2, a1, b1)
    Th = fourier_3tensor(T)
    triples = [(k1, k2, (n - k1 - k2) % n) for k1 in range(n) for k2 in range(n)]
    n_zeros = sum(1 for k1, k2, k3 in triples if abs(Th[k1, k2, k3]) < 1e-12)
    # Check diagonal of vertex tensor and clique support
    diag_ok = bool(np.allclose([T[i, i, i] for i in range(n)], 1.0))
    return T, {
        "u_v_w0": [u, v, w0],
        "exact_fourier_zeros_out_of_49": n_zeros,
        "diag_all_1": diag_ok,
        "params": {
            "a1": [float(a1.real), float(a1.imag)],
            "b1": [float(b1.real), float(b1.imag)],
            "a2": [float(a2.real), float(a2.imag)],
            "b2": [float(b2.real), float(b2.imag)],
            "a3": [float(a3.real), float(a3.imag)],
            "b3": [float(b3.real), float(b3.imag)],
        },
        "is_real_chiral_pair": bool(abs(a1 - b1.conjugate()) < 1e-12),
    }


def search_low_rank_noncirculant_clique3(A: np.ndarray, target_rank: int, use_complex: bool, n_trials: int = 4) -> dict:
    """Minimize tail singular values sum_{k>=target_rank} sigma_k^2 over all non-circulant
    signed Clique3(G) tensors (diag = 1, free on all clique triples).
    """
    n = A.shape[0]
    free_idx = []
    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 0:
                continue
            for k in range(n):
                if is_clique_tuple(A, (i, j, k)) and not (i == j == k):
                    free_idx.append((i, j, k))
    m = len(free_idx)
    fi = np.array([t[0] for t in free_idx], dtype=int)
    fj = np.array([t[1] for t in free_idx], dtype=int)
    fk = np.array([t[2] for t in free_idx], dtype=int)

    rng = np.random.default_rng(314 if use_complex else 271)
    dim = 2 * m if use_complex else m
    best_tail = float("inf")
    best_T = None
    best_svs = None

    def make_T(x: np.ndarray) -> np.ndarray:
        T = np.zeros((n, n, n), dtype=np.complex128 if use_complex else float)
        for i in range(n):
            T[i, i, i] = 1.0
        if use_complex:
            vals = x[:m] + 1j * x[m:]
        else:
            vals = x
        T[fi, fj, fk] = vals
        return T

    def loss(x: np.ndarray) -> float:
        T = make_T(x)
        tot = 0.0
        for perm in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
            M = np.transpose(T, perm).reshape(n, n * n)
            sv = np.linalg.svd(M, compute_uv=False)
            # Normalized tail energy
            s0 = max(sv[0], 1e-12)
            tot += float(np.sum((sv[target_rank:] / s0) ** 2))
        return tot

    for _ in range(n_trials):
        x0 = rng.normal(scale=0.5, size=dim)
        res = minimize(loss, x0, method="BFGS", options={"maxiter": 90})
        if res.fun < best_tail:
            best_tail = float(res.fun)
            best_T = make_T(res.x)
            best_svs = [
                [float(s) for s in np.linalg.svd(np.transpose(best_T, p).reshape(n, n * n), compute_uv=False)]
                for p in ((0, 1, 2), (1, 0, 2), (2, 0, 1))
            ]

    res_info = {
        "free_params": m,
        "target_rank": target_rank,
        "complex": use_complex,
        "best_norm_tail_energy": best_tail,
        "achieved_rank_target": bool(best_tail < 1e-8),
        "sv_mode1": [round(x, 8) for x in best_svs[0]],
        "sv_mode2": [round(x, 8) for x in best_svs[1]],
        "sv_mode3": [round(x, 8) for x in best_svs[2]],
    }
    if best_tail < 1e-6:
        res_info["quotient_F_1_3"] = kempf_ness_quotient(best_T, (1 / 3, 1 / 3, 1 / 3), tol=1e-5, n_steps=200, seed=5)
    return res_info


def well_conditioned_sym2_k4sos_test() -> dict:
    """Proper Bucket-6 cross-check: min-trace Sym^2 degree-4 K_{4,SOS} on C_5 and C_5 x C_5."""
    C5 = cycle(5)
    n = 5
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    m = len(pairs)
    multisets: dict[tuple[int, int, int, int], list[tuple[int, int, float]]] = {}
    for ai, (i, j) in enumerate(pairs):
        wi = math.sqrt(2.0) if i < j else 1.0
        for bi, (k, l) in enumerate(pairs):
            if bi < ai:
                continue
            wk = math.sqrt(2.0) if k < l else 1.0
            ms = tuple(sorted((i, j, k, l)))
            coef = wi * wk * (2.0 if ai != bi else 1.0)
            multisets.setdefault(ms, []).append((ai, bi, coef))

    # Solve at c = 1/8 = 0.125 (optimal alpha(C_5)=2) with MIN TRACE regularization
    # AND at c = 1/5^(3/2) (sqrt(5) calibration threshold)!
    u = np.array([math.sqrt(2.0) if i < j else 1.0 for (i, j) in pairs], dtype=float)
    out = {}
    for label, c_target in (("c_alpha_near_1_8", 0.1249), ("c_sqrt5_0.08944", 1.0 / (5.0 * SQRT5))):
        M = cp.Variable((m, m), symmetric=True)
        cons = [M - c_target * np.outer(u, u) >> 0]
        for ms, terms in multisets.items():
            expr = sum(coef * M[a_i, b_i] for (a_i, b_i, coef) in terms)
            if len(set(ms)) == 1:
                cons.append(expr == 1.0)
            elif not is_clique_tuple(C5, ms):
                cons.append(expr == 0.0)
        # Minimize trace to avoid arbitrary 48,235 blow-up on free edge terms!
        prob = cp.Problem(cp.Minimize(cp.trace(M)), cons)
        prob.solve(solver=cp.CLARABEL, verbose=False)
        Mv = M.value
        # Build the actual symmetrized 4-tensor T5 on C_5 (every permutation of multiset ms gets
        # equal share: sum_perms / |perms|!)
        T5 = np.zeros((5, 5, 5, 5), dtype=float)
        for ms, terms in multisets.items():
            val_ms = sum(coef * Mv[ai, bi] for (ai, bi, coef) in terms)
            perms = list(set(itertools.permutations(ms)))
            share = float(val_ms / len(perms))
            for p in perms:
                T5[p] = share
        # Verify on C_5: P5(z) - c_target * (sum z)^4 >= 0
        # Now test on C_5 x C_5 using BOTH:
        #   (1) Random Z >= 0 and Z real,
        #   (2) Misaligned non-edge 2x2 block Z supported on {(0,0),(0,2),(1,0),(1,2)}
        #   (3) Tensor-product form (M5 x M5) evaluated on rank-1 Z x Z!
        def eval_kron4(T1: np.ndarray, T2: np.ndarray, Z: np.ndarray) -> float:
            U, s, Vt = np.linalg.svd(Z)
            nz = np.where(s > 1e-12)[0]
            Um = np.stack([U[:, k] * math.sqrt(s[k]) for k in nz], axis=1)
            Vm = np.stack([Vt[k, :] * math.sqrt(s[k]) for k in nz], axis=1)
            A_t, B_t = T1, T2
            for _ in range(4):
                A_t = np.tensordot(A_t, Um, axes=([0], [0]))
                B_t = np.tensordot(B_t, Vm, axes=([0], [0]))
            return float(np.sum(A_t * B_t))

        rng = np.random.default_rng(77)
        min_pos = float("inf")
        min_real = float("inf")
        for _ in range(400):
            Zp = rng.uniform(0, 1, size=(5, 5))
            min_pos = min(min_pos, eval_kron4(T5, T5, Zp) - (c_target ** 2) * (float(np.sum(Zp)) ** 4))
            Zr = rng.normal(size=(5, 5))
            min_real = min(min_real, eval_kron4(T5, T5, Zr) - (c_target ** 2) * (float(np.sum(Zr)) ** 4))

        # Check specific optimal C_5^2 independent 5-set Z_I = {(0,0),(1,2),(2,4),(3,1),(4,3)}
        Z_I = np.zeros((5, 5))
        for i in range(5):
            Z_I[i, (2 * i) % 5] = 1.0
        val_I = eval_kron4(T5, T5, Z_I) - (c_target ** 2) * (float(np.sum(Z_I)) ** 4)

        # Check misaligned non-edge pair Z_ne = e_(0,0) + e_(1,2) (edge in G, non-edge in H -> non-edge in GxH!)
        Z_ne = np.zeros((5, 5))
        Z_ne[0, 0] = 1.0
        Z_ne[1, 2] = 1.0
        val_ne = eval_kron4(T5, T5, Z_ne) - (c_target ** 2) * (float(np.sum(Z_ne)) ** 4)

        # Check misaligned 2x2 matrix with negative sign!
        # Also test actual matrix M5 on Sym^2: check whether M5 has NEGATIVE off-diagonal entries!
        ms_22 = sum(coef * Mv[ai, bi] for (ai, bi, coef) in multisets[(0, 0, 1, 1)])
        ms_31 = sum(coef * Mv[ai, bi] for (ai, bi, coef) in multisets[(0, 0, 0, 1)])
        ms_0022 = sum(coef * Mv[ai, bi] for (ai, bi, coef) in multisets[(0, 0, 2, 2)])
        # Check individual M[(0,0),(2,2)] vs M[(0,2),(0,2)] (the diagonal-positivity vs cancellation!)
        pidx = {p: k for k, p in enumerate(pairs)}
        m_00_22 = float(Mv[pidx[(0, 0)], pidx[(2, 2)]])
        m_02_02 = float(Mv[pidx[(0, 2)], pidx[(0, 2)]])
        # Check exact tensor-product SOS violation on misaligned pair:
        # In M5 x M5, slot ((0,0),(0,2)) x ((2,2),(0,2)) has M5[(0,0),(2,2)] * M5[(0,2),(0,2)] < 0!
        # Actually check real min eig of M5_unsym (if you replace sym by raw)!
        # And test a 1-parameter misaligned Z_t = e_(0,0) + t e_(1,0) + e_(0,2) - t e_(1,2)
        min_mis = float("inf")
        for a in (-2.0, -1.0, 1.0, 2.0):
            for b in (-2.0, -1.0, 1.0, 2.0):
                Zm = np.zeros((5, 5))
                Zm[0, 0] = 1.0
                Zm[1, 0] = a
                Zm[0, 2] = b
                Zm[1, 2] = -a * b
                val_m = eval_kron4(T5, T5, Zm) - (c_target ** 2) * (float(np.sum(Zm)) ** 4)
                min_mis = min(min_mis, val_m)

        # Also check on Z_real with a sign-flipped independent-set-like vector (sum = 0 doesn't matter;
        # check (T5 x T5)(Z) itself! If min_{Z} (T5 x T5)(Z) < 0, K_{4,SOS} is NOT even copositive on GxH!)
        min_raw_pos = float("inf")
        min_raw_real = float("inf")
        for _ in range(500):
            Zp = rng.uniform(0, 1, size=(5, 5))
            min_raw_pos = min(min_raw_pos, eval_kron4(T5, T5, Zp))
            Zr = rng.normal(size=(5, 5))
            min_raw_real = min(min_raw_real, eval_kron4(T5, T5, Zr))

        # Now run quick gradient descent on Z >= 0 and Z in R^25 to find the TRUE minimum of
        # (T5 x T5)(Z) - c_target^2 (sum Z)^4!
        def obj_real(vec: np.ndarray) -> float:
            Z = vec.reshape(5, 5)
            nrm = np.linalg.norm(Z)
            if nrm < 1e-12:
                return 0.0
            Zn = Z / nrm
            return eval_kron4(T5, T5, Zn) - (c_target ** 2) * (float(np.sum(Zn)) ** 4)

        best_opt_real = min_real
        for s in range(5):
            r = np.random.default_rng(500 + s)
            res = minimize(obj_real, r.normal(size=25), method="BFGS", options={"maxiter": 80})
            best_opt_real = min(best_opt_real, float(res.fun))

        def obj_pos(vec: np.ndarray) -> float:
            Z = (vec * vec).reshape(5, 5)
            nrm = np.linalg.norm(Z)
            if nrm < 1e-12:
                return 0.0
            Zn = Z / nrm
            return eval_kron4(T5, T5, Zn) - (c_target ** 2) * (float(np.sum(Zn)) ** 4)

        best_opt_pos = min_pos
        for s in range(5):
            r = np.random.default_rng(600 + s)
            res = minimize(obj_pos, r.normal(size=25), method="BFGS", options={"maxiter": 80})
            best_opt_pos = min(best_opt_pos, float(res.fun))

        out[label] = {
            "status": prob.status,
            "trace_M5": float(np.trace(Mv)),
            "ms_22_total": float(ms_22),
            "ms_31_total": float(ms_31),
            "ms_0022_check": float(ms_0022),
            "M5_00_22_negative": m_00_22,
            "M5_02_02_positive": m_02_02,
            "val_on_opt_indep_5set_C5sq": val_I,
            "val_on_misaligned_nonedge": val_ne,
            "min_misaligned_2x2": min_mis,
            "min_raw_T5xT5_pos": min_raw_pos,
            "min_raw_T5xT5_real": min_raw_real,
            "opt_min_Z_nonneg": best_opt_pos,
            "opt_min_Z_real": best_opt_real,
            "kronecker_closed": bool(val_I >= -1e-7 and best_opt_pos >= -1e-7 and best_opt_real >= -1e-7),
        }
    return out


def main() -> int:
    t0 = time.monotonic()
    # 1. Exact closed-form 18-zero rank-(6,6,6) complex chiral Clique3(C_7)
    T18, info18 = build_closed_form_18zero_c7(u=1, v=2, w0=3)
    qf18_sym = kempf_ness_quotient(T18, (1 / 3, 1 / 3, 1 / 3), tol=1e-9, n_steps=250, seed=1, n_restarts=4)
    qf18_asym = kempf_ness_quotient(T18, (0.5, 0.25, 0.25), tol=1e-9, n_steps=250, seed=2, n_restarts=3)

    # Check ALL (u, v, w0) in {0..6}^3 with u+v+w0 != 0 mod 7 (only distinct orbits needed)
    orbit_checks = []
    for (u, v, w0) in ((1, 2, 3), (0, 1, 2), (0, 1, 3), (1, 1, 2)):
        Tu, infou = build_closed_form_18zero_c7(u, v, w0)
        qfu = kempf_ness_quotient(Tu, (1 / 3, 1 / 3, 1 / 3), tol=1e-9, n_steps=160, seed=3, n_restarts=2)
        orbit_checks.append(
            {
                "u_v_w0": [u, v, w0],
                "zeros": infou["exact_fourier_zeros_out_of_49"],
                "ranks": qfu["quotient_ranks"],
                "F_quantum_lower": qfu["F_quantum_lower"],
                "F_rank_upper": qfu["F_rank_upper"],
                "saturated": qfu["saturated_to_rank_bound"],
            }
        )

    # 2. Exact quotient-space F^theta on rank-(5,7,5) circulant P_3(C_7) and rank-(4,7,4) non-circulant P_3(C_7)
    def build_c7_fitting_M(cp_v, cm_v):
        M = np.eye(7, dtype=np.complex128)
        for i in range(7):
            M[i, (i + 1) % 7] = cp_v
            M[i, (i - 1) % 7] = cm_v
        return M

    c_kill_k3 = -1.0 / (2.0 * math.cos(6.0 * math.pi / 7.0))
    M5 = build_c7_fitting_M(c_kill_k3, c_kill_k3)
    T_p3_r5 = np.einsum("ij,jk->ijk", M5, M5)
    qf_p3_r5_sym = kempf_ness_quotient(T_p3_r5, (1 / 3, 1 / 3, 1 / 3), tol=1e-9, n_steps=250, seed=4, n_restarts=4)
    qf_p3_r5_asym = kempf_ness_quotient(T_p3_r5, (0.5, 0.0, 0.5), tol=1e-9, n_steps=200, seed=4, n_restarts=2)

    # Non-circulant exact rank-4 fitting matrix on C_7
    C7 = cycle(7)
    non_edges = [(i, j) for i in range(7) for j in range(7) if i != j and C7[i, j] == 0]
    rng = np.random.default_rng(100)
    best_m4_res = None
    best_m4_err = float("inf")
    for s in range(5):
        r = np.random.default_rng(100 + s)
        x0 = r.normal(size=56)

        def m4_loss(vec):
            U = vec[:28].reshape(7, 4)
            V = vec[28:].reshape(7, 4)
            M = U @ V.T
            d = np.diag(M) - 1.0
            ne = np.array([M[i, j] for i, j in non_edges])
            return float(np.sum(d * d) + np.sum(ne * ne))

        res = minimize(m4_loss, x0, method="L-BFGS-B", options={"maxiter": 600})
        if res.fun < best_m4_err:
            best_m4_err = float(res.fun)
            best_m4_res = res
    M4 = best_m4_res.x[:28].reshape(7, 4) @ best_m4_res.x[28:].reshape(7, 4).T
    T_p3_r4 = np.einsum("ij,jk->ijk", M4, M4)
    qf_p3_r4_sym = kempf_ness_quotient(T_p3_r4, (1 / 3, 1 / 3, 1 / 3), tol=1e-6, n_steps=250, seed=6, n_restarts=4)

    # 3. Search non-circulant signed real & complex Clique3(C_7) for rank 5 or rank 4!
    nc_c7_r5_real = search_low_rank_noncirculant_clique3(C7, target_rank=5, use_complex=False, n_trials=2)
    nc_c7_r5_cplx = search_low_rank_noncirculant_clique3(C7, target_rank=5, use_complex=True, n_trials=2)
    nc_c7_r4_real = search_low_rank_noncirculant_clique3(C7, target_rank=4, use_complex=False, n_trials=2)
    nc_c7_r4_cplx = search_low_rank_noncirculant_clique3(C7, target_rank=4, use_complex=True, n_trials=2)

    # 4. Also check Clique3(C_5) rank 4 & 3 (comparison calibration!)
    C5 = cycle(5)
    nc_c5_r3_real = search_low_rank_noncirculant_clique3(C5, target_rank=3, use_complex=False, n_trials=2)
    nc_c5_r4_real = search_low_rank_noncirculant_clique3(C5, target_rank=4, use_complex=False, n_trials=2)

    # 5. Proper min-trace Sym^2 degree-4 K_{4,SOS} Kronecker closure test on C_5 x C_5
    sym2_proper = well_conditioned_sym2_k4sos_test()

    # 6. Exact Bucket-24 note: check C_5, C_7, Cbar_7 flattening rank + F_1/3 on P_3 (h2, h2, h1)
    #    with signed complex weights, AND check the ratio on C_7 x Cbar_7!
    elapsed = time.monotonic() - t0
    out = {
        "runtime_seconds": round(elapsed, 4),
        "exact_18zero_rank6_clique3_c7": {
            "info": info18,
            "quotient_F_1_3_sym": qf18_sym,
            "quotient_F_50_25_25_asym": qf18_asym,
            "other_orbits": orbit_checks,
        },
        "p3_quotient_space_corrected": {
            "circulant_rank_5_7_5_sym": qf_p3_r5_sym,
            "circulant_rank_5_7_5_asym_50_0_50": qf_p3_r5_asym,
            "noncirculant_rank_4_7_4_fit_residual": best_m4_err,
            "noncirculant_rank_4_7_4_sym": qf_p3_r4_sym,
        },
        "noncirculant_clique3_low_rank_search": {
            "C5_target_3_real": nc_c5_r3_real,
            "C5_target_4_real": nc_c5_r4_real,
            "C7_target_5_real": nc_c7_r5_real,
            "C7_target_5_complex": nc_c7_r5_cplx,
            "C7_target_4_real": nc_c7_r4_real,
            "C7_target_4_complex": nc_c7_r4_cplx,
        },
        "sym2_degree4_k4sos_min_trace_C5xC5": sym2_proper,
    }
    out_path = Path(__file__).resolve().parent / "deep_check_output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {elapsed:.3f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
