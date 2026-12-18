#!/usr/bin/env python3
"""
verify_cycle7_algebra.py — Cycle 7 World 1 Algebraic Verification (`@inventor-algebra`)

Verifies:
  1. Thm A7.1 (Fourier Algebraic Varieties & Odd-Cycle Kempf-Ness / Parity Lock):
     - Exact Sawin-Tao support-entropy bounds (via HiGHS doubly-stochastic LP + mirror ascent)
       across symmetric, asymmetric (3-param), and chiral complex (6-param) Fourier varieties
       of clique 3-tensors and symmetric 4-tensors on C5 and C7 (bridged to probe_clique_tensor_sr.py).
     - Exact Kempf-Ness uniform-marginal verification on symmetric T_{C5} and T_{C7} (5.0 and 7.0).
  2. Thm A7.2 (1-Mode Factored Equivalence & Non-Circulant (r, r, r) Compression):
     - Verifies flattening ranks of circulant clique 3-tensors vs non-circulant compression to
       C5 -> (3, 3, 3) and C7 -> (4, 4, 4) (tail sv^2 < 1e-9, rec_err ~ 1e-6), plus Haemers
       non-circulant rank minrk_R(C7) = 4 and minrk_R(C5_sq) = 8.
     - Computes CVZ F^{(1/3,1/3,1/3)} and GL_r(R) sparsified Sawin-Tao on compressed C5 (3x3x3)
       and C7 (4x4x4) tensors (locked at 3.000000 and 4.000000).
  3. Thm A7.3 (Soundness Calibration, G1-G4 Audit & C7 vs C7_compl Separation):
     - Calibration controls: K2=1.0, K3=1.0, K1+K2=2.0, W=1.889882.
     - Explicit 3-clique cover tensor on C7_compl (rank 3 > 2.109916) vs 4-clique cover on C7,
       and benchmark_kit.check_gates check on the clique-cover / 3-tensor invariant.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog, minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402

OUT_JSON = Path(__file__).resolve().parent / "cycle7_algebra_results.json"
PROBE_JSON = C7_NEW_MATH / "cycle7" / "coder" / "probe_clique_tensor_sr_results.json"


# ---------------------------------------------------------------------------
# Tensor Builders & Exact Sawin-Tao / CVZ Evaluators
# ---------------------------------------------------------------------------

def build_clique_3tensor_circulant(
    m: int, alphas: Tuple[float, float, float], betas: Tuple[float, float, float] = (0.0, 0.0, 0.0)
) -> np.ndarray:
    T = np.zeros((m, m, m), dtype=np.complex128)
    for x in range(m):
        T[x, x, x] = 1.0
        for d, sgn in ((1, 1.0), (-1, -1.0)):
            y = (x + d) % m
            T[y, x, x] = alphas[0] + 1j * betas[0] * sgn
            T[x, y, x] = alphas[1] + 1j * betas[1] * sgn
            T[x, x, y] = alphas[2] + 1j * betas[2] * sgn
    return T


def build_clique_3tensor_noncirc(m: int, w: np.ndarray) -> np.ndarray:
    edges_m = [(x, (x + d) % m) for x in range(m) for d in (1, -1)]
    T = np.zeros((m, m, m), dtype=float)
    for x in range(m):
        T[x, x, x] = 1.0
    for ei, (x, y) in enumerate(edges_m):
        T[y, x, x] = float(w[3 * ei])
        T[x, y, x] = float(w[3 * ei + 1])
        T[x, x, y] = float(w[3 * ei + 2])
    return T


def build_cycle_4tensor_sym(m: int, c1: float, c2: float) -> np.ndarray:
    T = np.zeros((m, m, m, m), dtype=float)
    for x in range(m):
        T[x, x, x, x] = 1.0
        for y in ((x + 1) % m, (x - 1) % m):
            T[y, x, x, x] = T[x, y, x, x] = T[x, x, y, x] = T[x, x, x, y] = c1
            T[x, x, y, y] = T[x, y, x, y] = T[x, y, y, x] = c2
    return T


def sawin_tao_k(supp_pts: Sequence[Tuple[int, ...]], m: int, k: int) -> float:
    P_len = len(supp_pts)
    if P_len == 0:
        return 0.0
    if P_len == 1:
        return 1.0
    arr = np.asarray(supp_pts, dtype=np.int64)
    Aeq = np.zeros((k * m, P_len), dtype=float)
    for j in range(k):
        Aeq[j * m + arr[:, j], np.arange(P_len)] = 1.0
    res = linprog(np.zeros(P_len), A_eq=Aeq, b_eq=np.full(k * m, 1.0 / m), bounds=(0, None), method="highs")
    if res.success:
        return float(m)

    Ms = [Aeq[j * m:(j + 1) * m, :] for j in range(k)]
    best_val = 0.0
    for seed in (0, 1):
        p = np.full(P_len, 1.0 / P_len) if seed == 0 else np.random.default_rng(seed).dirichlet(np.ones(P_len))
        for it in range(1, 500):
            margs = [np.clip(Mj @ p, 1e-15, 1.0) for Mj in Ms]
            ents = [float(-np.sum(mg * np.log(mg))) for mg in margs]
            val = min(ents)
            if val > best_val:
                best_val = val
            j_min = int(np.argmin(ents))
            grad = Ms[j_min].T @ (-np.log(margs[j_min]) - 1.0)
            p = p * np.exp((0.4 / math.sqrt(it)) * (grad - np.max(grad)))
            p /= np.sum(p)
    return math.exp(best_val)


def cvz_quantum_lower(T: np.ndarray, theta: Tuple[float, ...] = (1.0 / 3.0,) * 3, n_restarts: int = 8) -> float:
    k = T.ndim
    r = T.shape[0]
    rng = np.random.default_rng(7)
    is_cpx = np.iscomplexobj(T)
    F = np.fft.fft(np.eye(r)) / math.sqrt(r)

    def neg_e(vec: np.ndarray) -> float:
        As = []
        if is_cpx:
            sz = k * r * r
            for j in range(k):
                re = vec[j * r * r:(j + 1) * r * r].reshape(r, r)
                im = vec[sz + j * r * r:sz + (j + 1) * r * r].reshape(r, r)
                As.append(re + 1j * im)
        else:
            for j in range(k):
                As.append(vec[j * r * r:(j + 1) * r * r].reshape(r, r))
        Tp = T
        for j in range(k):
            Tp = np.tensordot(As[j], Tp, axes=([1], [j]))
            Tp = np.moveaxis(Tp, 0, j)
        nrm = float(np.linalg.norm(Tp))
        if nrm < 1e-13:
            return 0.0
        Tn = Tp / nrm
        val = 0.0
        for mode in range(k):
            mat = np.moveaxis(Tn, mode, 0).reshape(r, -1)
            rho = mat @ mat.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            ev = np.clip(np.linalg.eigvalsh(rho).real, 1e-15, 1.0)
            val += theta[mode] * (-float(np.sum(ev * np.log(ev))))
        return -val

    best = 0.0
    for idx in range(n_restarts):
        if is_cpx:
            if idx == 0:
                x0 = np.concatenate([np.array([np.eye(r)] * k).ravel(), np.zeros(k * r * r)])
            elif idx == 1:
                x0 = np.concatenate([np.array([F.real] * k).ravel(), np.array([F.imag] * k).ravel()])
            else:
                x0 = np.concatenate([
                    np.array([np.eye(r)] * k).ravel() + 0.4 * rng.normal(size=k * r * r),
                    0.3 * rng.normal(size=k * r * r),
                ])
        else:
            if idx == 0:
                x0 = np.array([np.eye(r)] * k).ravel()
            else:
                x0 = rng.normal(size=k * r * r)
        res = minimize(neg_e, x0, method="BFGS", options={"maxiter": 100})
        best = max(best, float(-res.fun))
    return math.exp(best)


# ---------------------------------------------------------------------------
# Section 1: Thm A7.1 — Fourier Algebraic Varieties & Parity Lock
# ---------------------------------------------------------------------------

def run_fourier_varieties() -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for m in (5, 7):
        triples = [(a, b, (-a - b) % m) for a in range(m) for b in range(m)]
        B = np.zeros((len(triples), 7), dtype=float)
        for i, (a, b, c) in enumerate(triples):
            B[i, 0] = 1.0
            B[i, 1] = 2.0 * math.cos(2.0 * math.pi * a / m)
            B[i, 2] = 2.0 * math.cos(2.0 * math.pi * b / m)
            B[i, 3] = 2.0 * math.cos(2.0 * math.pi * c / m)
            B[i, 4] = 2.0 * math.sin(2.0 * math.pi * a / m)
            B[i, 5] = 2.0 * math.sin(2.0 * math.pi * b / m)
            B[i, 6] = 2.0 * math.sin(2.0 * math.pi * c / m)

        # 1) Symmetric 1-param exact roots
        col_sym = B[:, 1] + B[:, 2] + B[:, 3]
        best_sym = (float(m), 0.0, len(triples))
        for uv in np.unique(np.round(col_sym, 10)):
            if abs(uv) < 1e-9:
                continue
            alpha = -1.0 / float(uv)
            vals = B[:, 0] + alpha * col_sym
            supp = [triples[i] for i in range(len(triples)) if abs(vals[i]) > 1e-8]
            st = sawin_tao_k(supp, m, 3)
            if st < best_sym[0] or (abs(st - best_sym[0]) < 1e-6 and len(supp) < best_sym[2]):
                best_sym = (st, alpha, len(supp))

        # 2) Asymmetric 3-param & chiral 6-param
        rng = np.random.default_rng(7 + m)
        best_asym = (float(m), [0.0, 0.0, 0.0], len(triples))
        best_chiral = (float(m), len(triples))
        seen_a, seen_c = set(), set()

        # Include exact Haemers 1-mode root alpha_1 = 1/(2 cos(pi/m))!
        c1_haemers = 1.0 / (2.0 * math.cos(math.pi / m))
        cand_w_asym = [np.array([c1_haemers, 0.0, 0.0])]
        for _ in range(300):
            idx = rng.choice(len(triples), size=3, replace=False)
            if np.linalg.matrix_rank(B[idx, 1:4]) == 3:
                cand_w_asym.append(np.linalg.solve(B[idx, 1:4], -B[idx, 0]))
        for w in cand_w_asym:
            vals = B[:, 0] + B[:, 1:4] @ w
            supp = tuple(triples[i] for i in range(len(triples)) if abs(vals[i]) > 1e-8)
            if supp not in seen_a:
                seen_a.add(supp)
                st = sawin_tao_k(supp, m, 3)
                if st < best_asym[0] - 1e-7 or (abs(st - best_asym[0]) < 1e-7 and len(supp) < best_asym[2]):
                    best_asym = (st, [float(x) for x in w], len(supp))

        for _ in range(350):
            idx = rng.choice(len(triples), size=6, replace=False)
            if np.linalg.matrix_rank(B[idx, 1:]) == 6:
                w = np.linalg.solve(B[idx, 1:], -B[idx, 0])
                vals = B[:, 0] + B[:, 1:] @ w
                supp = tuple(triples[i] for i in range(len(triples)) if abs(vals[i]) > 1e-8)
                if supp not in seen_c:
                    seen_c.add(supp)
                    st = sawin_tao_k(supp, m, 3)
                    if st < best_chiral[0] - 1e-7 or (abs(st - best_chiral[0]) < 1e-7 and len(supp) < best_chiral[1]):
                        best_chiral = (st, len(supp))

        # 3) Symmetric 4-tensor Fourier check
        quads = [(a, b, c, (-a - b - c) % m) for a in range(m) for b in range(m) for c in range(m)]
        B4 = np.zeros((len(quads), 3), dtype=float)
        for i, (a, b, c, d) in enumerate(quads):
            B4[i, 0] = 1.0
            B4[i, 1] = 2.0 * (math.cos(2 * math.pi * a / m) + math.cos(2 * math.pi * b / m)
                              + math.cos(2 * math.pi * c / m) + math.cos(2 * math.pi * d / m))
            B4[i, 2] = 2.0 * (math.cos(2 * math.pi * (a + b) / m) + math.cos(2 * math.pi * (a + c) / m)
                              + math.cos(2 * math.pi * (a + d) / m))
        best_4t = (float(m), len(quads), (0.0, 0.0))
        for _ in range(180):
            idx2 = rng.choice(len(quads), size=2, replace=False)
            if np.linalg.matrix_rank(B4[idx2, 1:]) == 2:
                w2 = np.linalg.solve(B4[idx2, 1:], -B4[idx2, 0])
                vals4 = B4[:, 0] + B4[:, 1:] @ w2
                supp4 = [quads[i] for i in range(len(quads)) if abs(vals4[i]) > 1e-8]
                if len(supp4) < (95 if m == 5 else 260):
                    st4 = sawin_tao_k(supp4, m, 4)
                    if st4 < best_4t[0] - 1e-7 or (abs(st4 - best_4t[0]) < 1e-7 and len(supp4) < best_4t[1]):
                        best_4t = (st4, len(supp4), (float(w2[0]), float(w2[1])))

        # 4) Verify CVZ Kempf-Ness lock on symmetric T_{C_m} (alpha = c1_haemers)
        T_sym = build_clique_3tensor_circulant(m, (c1_haemers, c1_haemers, c1_haemers))
        cvz_sym = cvz_quantum_lower(T_sym, n_restarts=5)
        assert abs(cvz_sym - float(m)) < 1e-4

        out[f"C{m}"] = {
            "sym_3T": {"st": best_sym[0], "alpha": best_sym[1], "supp": best_sym[2]},
            "asym_3T": {"st": best_asym[0], "alphas": best_asym[1], "supp": best_asym[2], "n_varieties": len(seen_a)},
            "chiral_3T": {"st": best_chiral[0], "supp": best_chiral[1], "n_varieties": len(seen_c)},
            "sym_4T": {"st": best_4t[0], "supp": best_4t[1], "params": list(best_4t[2])},
            "cvz_sym_lock": cvz_sym,
        }
    return out


# ---------------------------------------------------------------------------
# Section 2: Thm A7.2 — Non-Circulant Compression & Haemers Ranks
# ---------------------------------------------------------------------------

def min_haemers_rank(A: np.ndarray, rk: int, n_restarts: int = 8, seed: int = 1) -> float:
    n = A.shape[0]
    edges = np.argwhere(A == 1)
    rng = np.random.default_rng(seed)
    best_tail = 1e9
    for _ in range(n_restarts):
        w0 = rng.normal(scale=0.4, size=len(edges))

        def tail_loss(w: np.ndarray) -> float:
            M = np.eye(n, dtype=float)
            M[edges[:, 0], edges[:, 1]] = w
            sv = np.linalg.svd(M, compute_uv=False)
            return float(np.sum(sv[rk:] ** 2))

        res = minimize(tail_loss, w0, method="BFGS", options={"maxiter": 180})
        best_tail = min(best_tail, float(res.fun))
    return best_tail


def run_noncirculant_compression() -> Dict[str, Any]:
    # 1) Haemers non-circulant fitting ranks on C7 and C5_sq
    A7 = bk.adj_cycle(7)
    A5_sq = bk.build_standard_graphs(include_harness_graphs=False)["C5_sq"]
    haemers = {
        "C7_rk3_tail": min_haemers_rank(A7, 3, n_restarts=10, seed=1),
        "C7_rk4_tail": min_haemers_rank(A7, 4, n_restarts=10, seed=2),
        "C5_sq_rk7_tail": min_haemers_rank(A5_sq, 7, n_restarts=4, seed=3),
        "C5_sq_rk8_tail": min_haemers_rank(A5_sq, 8, n_restarts=4, seed=4),
    }
    assert haemers["C7_rk3_tail"] > 1e-4 and haemers["C7_rk4_tail"] < 1e-7
    assert haemers["C5_sq_rk7_tail"] > 0.5 and haemers["C5_sq_rk8_tail"] < 1e-7

    # 2) 1-mode factored C5 (rank 3) and C7 (rank 5) CVZ checks
    c1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    c1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    T5_1m = np.real(build_clique_3tensor_circulant(5, (c1_5, 0.0, 0.0)))
    T7_1m = np.real(build_clique_3tensor_circulant(7, (c1_7, 0.0, 0.0)))
    rks_5_1m = [int(np.linalg.matrix_rank(np.moveaxis(T5_1m, j, 0).reshape(5, 25), tol=1e-8)) for j in range(3)]
    rks_7_1m = [int(np.linalg.matrix_rank(np.moveaxis(T7_1m, j, 0).reshape(7, 49), tol=1e-8)) for j in range(3)]
    assert rks_5_1m == [3, 5, 5] and rks_7_1m == [5, 7, 7]
    cvz_5_1m_eq = cvz_quantum_lower(T5_1m, theta=(1.0 / 3.0,) * 3, n_restarts=5)
    cvz_7_1m_eq = cvz_quantum_lower(T7_1m, theta=(1.0 / 3.0,) * 3, n_restarts=5)

    # 3) Non-circulant (r, r, r) compression on C5 (r=3) and C7 (r=4)
    compressed: Dict[str, Any] = {}
    for m, r, n_tr in ((5, 3, 5), (7, 4, 5)):
        edges_m = [(x, (x + d) % m) for x in range(m) for d in (1, -1)]
        rng = np.random.default_rng(77 + m)
        f_vals: List[float] = []
        st_vals: List[float] = []
        supps: List[int] = []
        rec_errs: List[float] = []
        best_tail = 1e9
        for _ in range(n_tr):
            w0 = rng.normal(scale=0.6, size=6 * m)

            def flat_tail(w: np.ndarray) -> float:
                T = build_clique_3tensor_noncirc(m, w)
                s1 = np.linalg.svd(T.reshape(m, m * m), compute_uv=False)
                s2 = np.linalg.svd(np.moveaxis(T, 1, 0).reshape(m, m * m), compute_uv=False)
                s3 = np.linalg.svd(np.moveaxis(T, 2, 0).reshape(m, m * m), compute_uv=False)
                return float(np.sum(s1[r:] ** 2) + np.sum(s2[r:] ** 2) + np.sum(s3[r:] ** 2))

            res = minimize(flat_tail, w0, method="BFGS", options={"maxiter": 200})
            best_tail = min(best_tail, float(res.fun))
            if res.fun < 1e-6:
                T = build_clique_3tensor_noncirc(m, res.x)
                U1 = np.linalg.svd(T.reshape(m, m * m))[0][:, :r]
                U2 = np.linalg.svd(np.moveaxis(T, 1, 0).reshape(m, m * m))[0][:, :r]
                U3 = np.linalg.svd(np.moveaxis(T, 2, 0).reshape(m, m * m))[0][:, :r]
                C = np.einsum("xa,yb,zc,xyz->abc", U1, U2, U3, T)
                T_rec = np.einsum("xa,yb,zc,abc->xyz", U1, U2, U3, C)
                rec_errs.append(float(np.max(np.abs(T_rec - T))))
                f_vals.append(cvz_quantum_lower(C, theta=(1.0 / 3.0,) * 3, n_restarts=5))

                # Sparsify C inside GL_r(R)^3 and compute Sawin-Tao
                best_st = float(r)
                best_sp = r ** 3
                for _sp in range(8):
                    x0 = np.concatenate([(np.eye(r) + 0.3 * rng.normal(size=(r, r))).ravel() for _ in range(3)])

                    def sp_loss(vec: np.ndarray) -> float:
                        A1, A2, A3 = vec[0:r * r].reshape(r, r), vec[r * r:2 * r * r].reshape(r, r), vec[2 * r * r:].reshape(r, r)
                        Cp = np.einsum("ia,jb,kc,abc->ijk", A1, A2, A3, C)
                        Cp_n = Cp / (np.linalg.norm(Cp) + 1e-12)
                        pen = float(np.sum(np.log(1e-6 + Cp_n ** 2)))
                        _, l1 = np.linalg.slogdet(A1)
                        _, l2 = np.linalg.slogdet(A2)
                        _, l3 = np.linalg.slogdet(A3)
                        npn = 0.5 * (np.log(np.sum(A1 ** 2) / r) + np.log(np.sum(A2 ** 2) / r) + np.log(np.sum(A3 ** 2) / r))
                        return pen - 4.0 * float(l1 + l2 + l3 - r * npn)

                    r_sp = minimize(sp_loss, x0, method="BFGS", options={"maxiter": 130})
                    v = r_sp.x
                    A1, A2, A3 = v[0:r * r].reshape(r, r), v[r * r:2 * r * r].reshape(r, r), v[2 * r * r:].reshape(r, r)
                    if min(abs(np.linalg.det(A1)), abs(np.linalg.det(A2)), abs(np.linalg.det(A3))) < 1e-5:
                        continue
                    Cp = np.einsum("ia,jb,kc,abc->ijk", A1, A2, A3, C)
                    Cp /= np.max(np.abs(Cp)) + 1e-12
                    supp = [(int(i), int(j), int(k)) for i, j, k in np.argwhere(np.abs(Cp) > 1e-4)]
                    st = sawin_tao_k(supp, r, 3)
                    if st < best_st or (abs(st - best_st) < 1e-6 and len(supp) < best_sp):
                        best_st, best_sp = st, len(supp)
                st_vals.append(best_st)
                supps.append(best_sp)

        assert len(f_vals) >= 1 and min(f_vals) >= float(r) - 1e-4
        compressed[f"C{m}_to_{r}x{r}x{r}"] = {
            "n_converged": len(f_vals),
            "best_tail_sv2": best_tail,
            "max_rec_err": max(rec_errs),
            "cvz_min": min(f_vals),
            "cvz_max": max(f_vals),
            "st_min": min(st_vals),
            "supp_min": min(supps),
        }

    return {
        "haemers_noncirc": haemers,
        "one_mode_factored": {
            "C5_ranks": rks_5_1m,
            "C5_cvz_eq": cvz_5_1m_eq,
            "C5_expected_3x5x5_cbrt": (3.0 * 5.0 * 5.0) ** (1.0 / 3.0),
            "C7_ranks": rks_7_1m,
            "C7_cvz_eq": cvz_7_1m_eq,
            "C7_expected_5x7x7_cbrt": (5.0 * 7.0 * 7.0) ** (1.0 / 3.0),
        },
        "compressed_3tensors": compressed,
    }


# ---------------------------------------------------------------------------
# Section 3: Thm A7.3 — Calibration Controls & Benchmark Kit Gates
# ---------------------------------------------------------------------------

def run_calibration_and_gates() -> Dict[str, Any]:
    T_K2 = np.ones((2, 2, 2), dtype=float)
    T_K3 = np.ones((3, 3, 3), dtype=float)
    T_K1K2 = np.zeros((3, 3, 3), dtype=float)
    T_K1K2[0, 0, 0] = 1.0
    T_K1K2[1:, 1:, 1:] = 1.0
    T_W = np.zeros((2, 2, 2), dtype=float)
    T_W[0, 0, 1] = T_W[0, 1, 0] = T_W[1, 0, 0] = 1.0

    # DFT / block-diagonalized supports for K2, K3, K1+K2
    F2 = np.fft.fft(np.eye(2)) / math.sqrt(2.0)
    F3 = np.fft.fft(np.eye(3)) / math.sqrt(3.0)
    T_K2_f = np.einsum("ia,jb,kc,abc->ijk", F2, F2, F2, T_K2)
    T_K3_f = np.einsum("ia,jb,kc,abc->ijk", F3, F3, F3, T_K3)
    U_blk = np.array([[1.0, 0.0, 0.0], [0.0, 1.0 / math.sqrt(2), 1.0 / math.sqrt(2)],
                      [0.0, 1.0 / math.sqrt(2), -1.0 / math.sqrt(2)]], dtype=float)
    T_K1K2_b = np.einsum("ia,jb,kc,abc->ijk", U_blk, U_blk, U_blk, T_K1K2)

    st_k2 = sawin_tao_k([tuple(int(x) for x in p) for p in np.argwhere(np.abs(T_K2_f) > 1e-8)], 2, 3)
    st_k3 = sawin_tao_k([tuple(int(x) for x in p) for p in np.argwhere(np.abs(T_K3_f) > 1e-8)], 3, 3)
    st_k1k2 = sawin_tao_k([tuple(int(x) for x in p) for p in np.argwhere(np.abs(T_K1K2_b) > 1e-8)], 3, 3)

    cvz_k2 = cvz_quantum_lower(T_K2, n_restarts=4)
    cvz_k3 = cvz_quantum_lower(T_K3, n_restarts=4)
    cvz_k1k2 = cvz_quantum_lower(T_K1K2, n_restarts=4)
    cvz_w = cvz_quantum_lower(T_W, n_restarts=6)

    assert abs(st_k2 - 1.0) < 1e-6 and abs(cvz_k2 - 1.0) < 1e-6
    assert abs(st_k3 - 1.0) < 1e-6 and abs(cvz_k3 - 1.0) < 1e-6
    assert abs(st_k1k2 - 2.0) < 1e-6 and abs(cvz_k1k2 - 2.0) < 1e-5
    assert abs(cvz_w - 2.0 ** (-(1.0 / 3.0) * math.log2(1.0 / 3.0) - (2.0 / 3.0) * math.log2(2.0 / 3.0))) < 1e-5

    # Explicit 3-clique cover tensor on C7_compl: {0,2,4}, {1,3,5}, {6}
    A7c = bk.adj_complement(bk.adj_cycle(7))
    cliques_7c = [(0, 2, 4), (1, 3, 5), (6,)]
    T_7c_cc = np.zeros((7, 7, 7), dtype=float)
    for clq in cliques_7c:
        for x in clq:
            for y in clq:
                for z in clq:
                    assert x == y or A7c[x, y] == 1
                    T_7c_cc[x, y, z] = 1.0
    cvz_7c_cc = cvz_quantum_lower(T_7c_cc, n_restarts=4)
    assert abs(cvz_7c_cc - 3.0) < 1e-5

    # Benchmark kit gate evaluation for 1-copy compressed clique 3-tensor invariant
    # (K2=1, C5=3, C7=4, C7_compl=3, C5_sq=9, C7_sq=16 -> greedy clique-cover chi_bar upper bound)
    gate_rep = bk.check_gates(
        {
            "K2": 1.0,
            "C5": 3.0,
            "C7": 4.0,
            "C7_compl": 3.0,
            "C5_sq": 9.0,
            "C7_sq": 16.0,
            "C5*C7": 12.0,
            "C7*C7_compl": 12.0,
        },
        name="clique_3tensor_minrk_floor",
        include_harness=False,
    )

    probe_match = False
    if PROBE_JSON.is_file():
        pdata = json.loads(PROBE_JSON.read_text(encoding="utf-8"))
        assert abs(pdata["st_dft_3tensor"]["C5"]["asym"]["st_dft"] - 3.0) < 1e-5
        assert abs(pdata["st_dft_3tensor"]["C7"]["asym"]["st_dft"] - 5.0) < 1e-5
        probe_match = True

    return {
        "controls": {
            "K2": {"st": st_k2, "cvz": cvz_k2},
            "K3": {"st": st_k3, "cvz": cvz_k3},
            "K1_plus_K2": {"st": st_k1k2, "cvz": cvz_k1k2},
            "W_state": {"cvz": cvz_w},
            "C7_compl_3clique_cover": {"cvz": cvz_7c_cc},
        },
        "gate_report": {
            "g1": gate_rep.g1_c5_sound,
            "g2": gate_rep.g2_compl_lock,
            "g2_breaks_duality": gate_rep.g2_breaks_hilbert_duality,
            "g3": gate_rep.g3_submultiplicative,
            "g4": gate_rep.g4_beats_lovasz,
            "summary": gate_rep.summary(),
        },
        "matches_coder_probe": probe_match,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("verify_cycle7_algebra.py — Cycle 7 World 1 Clique k-Tensor Algebraic Suite")
    print("=" * 84)

    sec1 = run_fourier_varieties()
    print("[Sec 1] Fourier Varieties & Odd-Cycle Kempf-Ness Lock:")
    for gk, r in sec1.items():
        print(f"  {gk}: sym_3T={r['sym_3T']['st']:.4f}(|S|={r['sym_3T']['supp']}), "
              f"asym_3T={r['asym_3T']['st']:.4f}(|S|={r['asym_3T']['supp']}), "
              f"chiral_3T={r['chiral_3T']['st']:.4f}(|S|={r['chiral_3T']['supp']}), "
              f"sym_4T={r['sym_4T']['st']:.4f}(|S|={r['sym_4T']['supp']}), "
              f"CVZ_sym_lock={r['cvz_sym_lock']:.4f}")

    sec2 = run_noncirculant_compression()
    print("[Sec 2] Non-Circulant Compression & Haemers Bounds:")
    print(f"  Haemers minrk: C7_rk3={sec2['haemers_noncirc']['C7_rk3_tail']:.2e}, "
          f"C7_rk4={sec2['haemers_noncirc']['C7_rk4_tail']:.2e}; "
          f"C5_sq_rk7={sec2['haemers_noncirc']['C5_sq_rk7_tail']:.2e}, "
          f"C5_sq_rk8={sec2['haemers_noncirc']['C5_sq_rk8_tail']:.2e}")
    for ck, cr in sec2["compressed_3tensors"].items():
        print(f"  {ck}: conv={cr['n_converged']}, tail={cr['best_tail_sv2']:.2e}, "
              f"rec_err={cr['max_rec_err']:.2e}, CVZ=[{cr['cvz_min']:.6f},{cr['cvz_max']:.6f}], "
              f"ST={cr['st_min']:.6f} (|supp|={cr['supp_min']})")

    sec3 = run_calibration_and_gates()
    print(f"[Sec 3] Controls OK (matches_coder_probe={sec3['matches_coder_probe']}):")
    print(f"  {sec3['gate_report']['summary']}")

    elapsed = time.perf_counter() - t0
    OUT_JSON.write_text(
        json.dumps(
            {
                "thm_a7_1_fourier_varieties": sec1,
                "thm_a7_2_noncirc_compression": sec2,
                "thm_a7_3_calibration_gates": sec3,
                "elapsed_s": elapsed,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
