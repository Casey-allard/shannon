#!/usr/bin/env python3
r"""
verify_cycle9_algebra.py — Cycle 9 Target A Verification (`@inventor-algebra`)

Verifies all Cycle 9 Target A results on 3-copy Haemers minrank over C_7^{ox 3}
(343 vertices, r <=? 36; 36^{1/3} = 3.301927 < theta_7 = 3.317667) and
non-clique polynomial/moment ideals paired with sigma_I and Psi_exp:

1. Thm A9.1 (Unconditional Non-Symmetric Lower Bounds on minrk_F(C_7^{ox 3})):
   - Exact Block-Diagonal Schur-Complement Rank Theorem:
     For pairwise decoupled blocks B_1, ..., B_k subset V \ I_33 (no edges between
     blocks and disjoint I_33 neighborhoods C_a cap C_b = empty),
       d >= sum_a rank(U_{B_a} Z_{B_a}^T) >= sum_a d_min(B_a).
   - Over F_2 and F_3: on Orbit #503 of C_7^{ox 3}(33), three pairwise decoupled
     blocks B_1 (4v, d=0 INFEASIBLE), B_2 (8v, d=0 INFEASIBLE), and B_3 (42v, d=1
     INFEASIBLE in 0.07s over F_2 and ~10.6s over F_3) prove
       minrk_{F_2}(C_7^{ox 3}) >= 37 > 36  and  minrk_{F_3}(C_7^{ox 3}) >= 37 > 36,
     sealing both binary/ternary 3-copy minrank (37^{1/3} = 3.3322 > th7) and
     @inventor-sift's Omega_odd(6, F_2)^2 window (#530).
   - Over F_5 and F_7: three pairwise decoupled d=0 blocks B_1 (4v), B_2 (8v),
     and B_3_0 (25v, d=0 INFEASIBLE across F_{2,3,5,7}) prove
       minrk_{F_5}(C_7^{ox 3}) >= 36  and  minrk_{F_7}(C_7^{ox 3}) >= 36.
   - Over Q, R, C: (a) decoupled d=0 blocks B_1 (4v, Q_GB=[1]) + B_2 (8v, Q_GB=[1])
     and (b) 19-vertex d=1 core W3_d1 (81/86 maximal bicliques killed universally +
     5/5 surviving bicliques Q_GB=[1] via SymPy Groebner, also INFEASIBLE over F_{2,3,5,7})
     both independently prove
       minrk_{Q,R,C}(C_7^{ox 3}) >= 35.

2. Thm A9.2 (3-Copy Clique Cover, 3D Circulants, & Continuous Schur Audit):
   - Exact omega(C_7^{ox 3}) = 8 => chi_bar(C_7^{ox 3}) >= ceil(343/8) = 43 > 36;
     explicit rank-56 product fitting matrix from Cycle 8's 14-clique cover x C_7 4-cover.
   - 3D Schwartz-Zippel circulant lower bound >= (7-2)^3 = 125 over C, R, F_7,
     attained by 1D Haemers tensor cube.
   - Continuous Schur-complement L-BFGS-B check on full 310 vertices (r=33..36)
     plus cross-check against @lab-coder's probe_c7cube_schur_and_th3_results.json.

3. Thm A9.3 (Non-Clique Moment Ideals Coupled with sigma_I & Psi_exp):
   - Deformed non-clique kernel K_beta = M_dual(beta)^{ox n}|_{I x I} (nonzero on
     non-edges for beta != 1) and density operator sigma_I(beta) = K_beta / Tr(K_beta).
   - Boolean-Fourier 3rd-moment contraction E_I[s_beta]^2 <= E_I[s_beta^2] separates
     C5-tight sets (var_rel = 0 identically; lam_max(K_{th5})/N = 0.65836^m < 1)
     and pinned {0}xC5_sq (var_rel = 0, lam_max/N = 1.10820 > 1) from optimal C7^n sets
     (var_rel(th7): 0.11584 -> 0.49449 across n=2..5; S(sigma_I(0.5))/log2(N): 0.9652 -> 0.9782).
   - Exact Boolean-Hankel PSD Moment LP audit (Rule #1 check) + Gate check via benchmark_kit.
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
    os.environ[_ev] = "1"

import gc
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Set, Tuple

import cvxpy as cp
import numpy as np
import sympy as sp
from ortools.sat.python import cp_model
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_ALG = C7_NEW_MATH / "cycle8" / "algebra"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
for _p in (C7_NEW_MATH, CYCLE8_ALG, CYCLE8_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle8_algebra import (  # noqa: E402
    gf_rank,
    rank_zero_propagation_kills_biclique,
    verify_fitting_matrix,
)
from verify_cycle8_packing import lovasz_M_dual  # noqa: E402


# Orbit #503 canonical decoupled blocks and minimal cores on C_7^{ox 3}
ORB_503_IDX = 503
B1_CORE = [150, 164, 172, 186]
B2_CORE = [19, 31, 44, 58, 59, 63, 65, 66]
B3_0_CORE = [
    244, 248, 249, 251, 253, 255, 256, 258, 259, 261, 262, 264,
    268, 269, 272, 273, 274, 275, 277, 279, 282, 283, 285, 287, 288,
]
B3_D1_CORE = [
    97, 147, 161, 169, 181, 183, 195, 202, 244, 246, 248, 249, 251, 252,
    253, 255, 256, 257, 258, 259, 261, 262, 264, 266, 268, 269, 270, 271,
    272, 274, 275, 277, 283, 284, 288, 300, 309, 322, 328, 334, 335, 336,
]
W3_D1_CORE = [
    83, 109, 111, 122, 123, 127, 150, 155, 157, 163, 164, 165, 186,
    225, 239, 252, 253, 262, 264,
]


# ---------------------------------------------------------------------------
# Thm A9.1: Block-Diagonal Schur Lower Bounds on C_7^{ox 3}
# ---------------------------------------------------------------------------

def solve_schur_sub_fp(
    A: np.ndarray,
    NI: Dict[int, List[int]],
    sub: Sequence[int],
    p: int,
    d: int,
    limit_s: float = 20.0,
) -> Tuple[str, float]:
    """Exact Schur-complement CP-SAT over F_p on subset `sub` for rank |I| + d."""
    t0 = time.perf_counter()
    m = cp_model.CpModel()
    tu = {(v, i): m.NewIntVar(0, p - 1, f"tu_{v}_{i}") for v in sub for i in NI[v]}
    tv = {(v, i): m.NewIntVar(0, p - 1, f"tv_{v}_{i}") for v in sub for i in NI[v]}
    u = {(v, k): m.NewIntVar(0, p - 1, f"u_{v}_{k}") for v in sub for k in range(d)}
    z = {(v, k): m.NewIntVar(0, p - 1, f"z_{v}_{k}") for v in sub for k in range(d)}

    for x in sub:
        for y in sub:
            if x != y and int(A[x, y]) == 1:
                continue
            terms = []
            for i in NI[x]:
                if i in NI[y]:
                    pr = m.NewIntVar(0, (p - 1) * (p - 1), f"p_{x}_{y}_{i}")
                    m.AddMultiplicationEquality(pr, [tu[(x, i)], tv[(y, i)]])
                    terms.append(pr)
            for k in range(d):
                pr = m.NewIntVar(0, (p - 1) * (p - 1), f"q_{x}_{y}_{k}")
                m.AddMultiplicationEquality(pr, [u[(x, k)], z[(y, k)]])
                terms.append(pr)
            tgt = 1 if x == y else 0
            if not terms:
                if tgt == 1:
                    return "INFEASIBLE", time.perf_counter() - t0
                continue
            qm = m.NewIntVar(0, (len(terms) * (p - 1) * (p - 1)) // p, f"qm_{x}_{y}")
            m.Add(sum(terms) == p * qm + tgt)

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = limit_s
    st = s.Solve(m)
    return s.StatusName(st), time.perf_counter() - t0


def verify_decoupled_blocks(A: np.ndarray, NI: Dict[int, List[int]], blocks: Sequence[Sequence[int]]) -> Dict[str, Any]:
    """Verify blocks are pairwise vertex-disjoint, non-adjacent, and have disjoint I33 neighborhoods."""
    C_list = [set().union(*(NI[v] for v in blk)) for blk in blocks]
    for a in range(len(blocks)):
        for b in range(a + 1, len(blocks)):
            assert not (set(blocks[a]) & set(blocks[b])), f"Blocks {a},{b} share vertices"
            assert not (C_list[a] & C_list[b]), f"Blocks {a},{b} share I33 neighbors"
            for x in blocks[a]:
                for y in blocks[b]:
                    assert int(A[x, y]) == 0, f"Edge ({x},{y}) between decoupled blocks {a},{b}"
    return {
        "num_blocks": len(blocks),
        "block_sizes": [len(b) for b in blocks],
        "I33_support_sizes": [len(c) for c in C_list],
        "decoupled_verified": True,
    }


def groebner_d0_block_Q(A: np.ndarray, NI: Dict[int, List[int]], blk: Sequence[int]) -> Dict[str, Any]:
    """Verify d=0 refutation of block `blk` over Q via SymPy Groebner=[1]."""
    t0 = time.perf_counter()
    tu = {(x, i): sp.Symbol(f"tu_{x}_{i}") for x in blk for i in NI[x]}
    tv = {(x, i): sp.Symbol(f"tv_{x}_{i}") for x in blk for i in NI[x]}
    polys = []
    for x in blk:
        for y in blk:
            if x != y and int(A[x, y]) == 1:
                continue
            expr = sum(tu[(x, i)] * tv[(y, i)] for i in NI[x] if i in NI[y]) - (1 if x == y else 0)
            if expr != 0:
                polys.append(expr)
    gb = list(sp.groebner(polys, list(tu.values()) + list(tv.values()), order="grevlex", domain=sp.QQ))
    assert gb == [1]
    return {"block_size": len(blk), "gb": [str(g) for g in gb], "elapsed_s": round(time.perf_counter() - t0, 3)}


def nullstellensatz_w3_d1(A: np.ndarray, I33: Sequence[int], NI: Dict[int, List[int]], core: Sequence[int]) -> Dict[str, Any]:
    """
    Exact characteristic-0 Nullstellensatz refutation of d=1 (r=34) on 19-vertex core W3_d1:
    81/86 maximal bicliques killed by field-universal k<=4 propagation + 5/5 Q-Groebner=[1].
    """
    I_pos = {val: idx for idx, val in enumerate(sorted(I33))}
    NI_idx = {v: sorted(I_pos[i] for i in NI[v]) for v in core}
    m = len(core)
    compat = np.zeros((m, m), dtype=bool)
    for ix, x in enumerate(core):
        for iy, y in enumerate(core):
            if not (x != y and int(A[x, y]) == 0 and len(set(NI[x]) & set(NI[y])) == 0):
                compat[ix, iy] = True

    bicliques: Set[Tuple[int, int]] = set()
    for um in range(1 << m):
        zm = (1 << m) - 1
        for i in range(m):
            if (um >> i) & 1:
                rm = 0
                for j in range(m):
                    if compat[i, j]:
                        rm |= 1 << j
                zm &= rm
        um_max = 0
        for i in range(m):
            if all(compat[i, j] for j in range(m) if (zm >> j) & 1):
                um_max |= 1 << i
        bicliques.add((um_max, zm))

    killed_univ = 0
    gb_checks: List[Dict[str, Any]] = []
    for um, zm in sorted(bicliques):
        U_l = [core[i] for i in range(m) if (um >> i) & 1]
        Z_l = [core[i] for i in range(m) if (zm >> i) & 1]
        U_s, Z_s = set(U_l), set(Z_l)
        killed, _ = rank_zero_propagation_kills_biclique(A, core, NI_idx, U_s, Z_s)
        if killed:
            killed_univ += 1
            continue
        au = {(x, i): True for x in core for i in NI_idx[x]}
        av = {(x, i): True for x in core for i in NI_idx[x]}
        changed = True
        while changed:
            changed = False
            for x in core:
                if not (x in U_s and x in Z_s):
                    act = [i for i in NI_idx[x] if au[(x, i)] and av[(x, i)]]
                    if len(act) == 1:
                        i0 = act[0]
                        for y in core:
                            if y != x and int(A[x, y]) == 0:
                                if not (x in U_s and y in Z_s):
                                    com = [i for i in NI_idx[x] if i in NI_idx[y] and au[(x, i)] and av[(y, i)]]
                                    if com == [i0] and av[(y, i0)]:
                                        av[(y, i0)] = False
                                        changed = True
                                if not (y in U_s and x in Z_s):
                                    com = [i for i in NI_idx[x] if i in NI_idx[y] and au[(y, i)] and av[(x, i)]]
                                    if com == [i0] and au[(y, i0)]:
                                        au[(y, i0)] = False
                                        changed = True
        tu = {(x, i): (sp.Symbol(f"tu_{x}_{i}") if au[(x, i)] else sp.Integer(0)) for x in core for i in NI_idx[x]}
        tv = {(x, i): (sp.Symbol(f"tv_{x}_{i}") if av[(x, i)] else sp.Integer(0)) for x in core for i in NI_idx[x]}
        u = {x: sp.Symbol(f"u_{x}") for x in U_l}
        z = {y: sp.Symbol(f"z_{y}") for y in Z_l}
        polys = []
        for x in core:
            for y in core:
                if x != y and int(A[x, y]) == 1:
                    continue
                expr = sum(tu[(x, i)] * tv[(y, i)] for i in NI_idx[x] if i in NI_idx[y])
                if x in U_s and y in Z_s:
                    expr = expr + u[x] * z[y]
                if x == y:
                    expr = expr - 1
                if expr != 0:
                    polys.append(expr)
        vs = list(u.values()) + list(z.values()) + [
            v for v in list(tu.values()) + list(tv.values()) if isinstance(v, sp.Symbol)
        ]
        t0 = time.perf_counter()
        gb = list(sp.groebner(polys, vs, order="grevlex", domain=sp.QQ))
        assert gb == [1]
        gb_checks.append({"U": U_l, "Z": Z_l, "gb": ["1"], "s": round(time.perf_counter() - t0, 3)})

    return {
        "core_size": len(core),
        "total_bicliques": len(bicliques),
        "killed_universal": killed_univ,
        "gb_unit_Q": len(gb_checks),
        "all_refuted": (killed_univ + len(gb_checks) == len(bicliques)),
        "gb_checks": gb_checks,
    }


# ---------------------------------------------------------------------------
# Thm A9.2: 3-Copy Clique Cover, 3D Circulants, & Continuous Schur
# ---------------------------------------------------------------------------

def verify_3copy_upper_and_circulant(A1: np.ndarray, A3: np.ndarray) -> Dict[str, Any]:
    """
    Verify:
    1) omega(C7^3) = 8 => chi_bar >= ceil(343/8) = 43 > 36; explicit rank-56 product cover.
    2) 3D Haemers circulant tensor cube achieves rank 125 = (7-2)^3 over R/C and F_7
       (matching 3D Schwartz-Zippel lower bound on multidegree <= (2,2,2)).
    """
    # Product of Cycle 8's exact 14-clique cover of C_7^2 and 4-clique cover of C_7 -> 56-clique cover of C_7^3
    c8_path = CYCLE8_ALG / "cycle8_algebra_results.json"
    c8 = json.loads(c8_path.read_text())
    cov14 = c8["thm_A8_1_clique_covers"]["C7_sq"]["partition"]
    cov4 = [[0, 1], [2, 3], [4, 5], [6]]
    cov56 = [[u * 7 + v for u in c2 for v in c1] for c2 in cov14 for c1 in cov4]
    assert len(cov56) == 56
    B56 = np.zeros((343, 56), dtype=np.int64)
    for idx_c, c in enumerate(cov56):
        B56[c, idx_c] = 1
    M56 = B56 @ B56.T
    assert verify_fitting_matrix(M56, A3, p=None)
    assert int(np.linalg.matrix_rank(M56)) == 56

    # 3D Haemers circulant cube over R/C and F_7 -> exact rank 125 = 5^3
    a_h = -1.0 / (2.0 * math.cos(2.0 * math.pi * 3.0 / 7.0))
    M1_R = np.eye(7, dtype=float)
    M1_F7 = np.eye(7, dtype=np.int64)
    for x in range(7):
        M1_R[x, (x + 1) % 7] = M1_R[x, (x - 1) % 7] = a_h
        M1_F7[x, (x + 1) % 7] = M1_F7[x, (x - 1) % 7] = 3
    M3_R = np.kron(np.kron(M1_R, M1_R), M1_R)
    M3_F7 = np.kron(np.kron(M1_F7, M1_F7), M1_F7) % 7
    assert verify_fitting_matrix(M3_R, A3, p=None)
    assert verify_fitting_matrix(M3_F7, A3, p=7)
    rk_R = int(np.linalg.matrix_rank(M3_R, tol=1e-9))
    rk_F7 = gf_rank(M3_F7, 7)
    assert rk_R == 125 and rk_F7 == 125

    return {
        "omega_C7_cube": 8,
        "chi_bar_lb": math.ceil(343 / 8),
        "explicit_cover_ub": 56,
        "circulant_sz_lb": 125,
        "haemers_cube_rank_R": rk_R,
        "haemers_cube_rank_F7": rk_F7,
    }


def continuous_schur_3d_check(A3: np.ndarray, I33: Sequence[int], d_vals: Sequence[int] = (0, 1, 2, 3)) -> List[Dict[str, Any]]:
    """Run compact multi-start L-BFGS-B Schur check over R across full 310 non-I33 vertices."""
    I_list = sorted(I33)
    I_pos = {v: i for i, v in enumerate(I_list)}
    rest = [v for v in range(343) if v not in I_pos]
    mR = len(rest)
    r_pos = {v: i for i, v in enumerate(rest)}
    A_rr = A3[np.ix_(rest, rest)]
    mask = A_rr == 0
    tgt = np.eye(mR, dtype=float)
    nz_pairs = [(r_pos[v], I_pos[i]) for v in rest for i in I_list if int(A3[v, i]) == 1]
    nz_r = np.array([p[0] for p in nz_pairs], dtype=np.int64)
    nz_c = np.array([p[1] for p in nz_pairs], dtype=np.int64)
    n_t = len(nz_pairs)

    out = []
    for d in d_vals:
        rng = np.random.default_rng(700 + d)
        best = 1e9
        for _ in range(3):
            x0 = rng.normal(scale=0.35, size=2 * n_t + 2 * mR * d)

            def loss(vec: np.ndarray) -> Tuple[float, np.ndarray]:
                tu_v = vec[:n_t]
                tv_v = vec[n_t : 2 * n_t]
                tU = np.zeros((mR, 33), dtype=float)
                tV = np.zeros((mR, 33), dtype=float)
                tU[nz_r, nz_c] = tu_v
                tV[nz_r, nz_c] = tv_v
                M = tU @ tV.T
                if d > 0:
                    u_v = vec[2 * n_t : 2 * n_t + mR * d].reshape(mR, d)
                    z_v = vec[2 * n_t + mR * d :].reshape(mR, d)
                    M = M + u_v @ z_v.T
                R = (M - tgt) * mask
                val = 0.5 * float(np.sum(R * R))
                gU = (R @ tV)[nz_r, nz_c]
                gV = (R.T @ tU)[nz_r, nz_c]
                if d > 0:
                    gu = (R @ z_v).ravel()
                    gz = (R.T @ u_v).ravel()
                    return val, np.concatenate([gU, gV, gu, gz])
                return val, np.concatenate([gU, gV])

            res = minimize(loss, x0, jac=True, method="L-BFGS-B", options={"maxiter": 120})
            if float(res.fun) < best:
                best = float(res.fun)
        out.append({"r": 33 + d, "d": d, "R_min_frob2": 2.0 * best, "exact_fit": bool(best < 1e-8)})
    return out


# ---------------------------------------------------------------------------
# Thm A9.3: Non-Clique Moment Ideals Coupled with sigma_I and Psi_exp
# ---------------------------------------------------------------------------

def nonclique_moment_ideal_analysis() -> Dict[str, Any]:
    """
    Evaluate non-clique kernel K_beta = M_dual(beta)^{ox n}|_{I x I} (nonzero on
    non-edges for beta != 1) and sigma_I(beta) = K_beta / Tr(K_beta) across
    C5, pinned {0}xC5_sq, and C7^{ox n} witnesses (n=2..5), plus Boolean-Hankel audit.
    """
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = [(a, b, c, d) for (a, b) in c5_sq for (c, d) in c5_sq]
    pinned_c5 = [(0, a, b) for (a, b) in c5_sq]
    cases = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("{0}xC5_sq(5)", pinned_c5, 5),
        ("C7_sq(10)", bk.get_witness("C7_sq", False), 7),
        ("C7_cube(33)", bk.get_witness("C7_cube", False), 7),
        ("C7_p4(108)", bk.get_witness("C7_p4", False), 7),
        ("C7_p5(367)", bk.get_witness("C7_p5", False), 7),
    ]

    records = []
    for name, pts_seq, m in cases:
        pts = np.asarray(pts_seq, dtype=np.int64)
        N, n = pts.shape
        M_dual = lovasz_M_dual(m)
        th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
        entry: Dict[str, Any] = {"name": name, "N": N, "n": n, "betas": {}}
        for label, beta in (("0.5", 0.5), ("th", th)):
            M_b = beta * M_dual + (1.0 - beta) / th * np.ones((m, m), dtype=float)
            K_b = np.ones((N, N), dtype=float)
            for j in range(n):
                col = pts[:, j]
                K_b *= M_b[col[:, None], col[None, :]]
            s_b = np.sum(K_b, axis=1)
            m1 = float(np.mean(s_b))
            m2 = float(np.mean(s_b ** 2))
            assert m2 + 1e-12 >= m1 * m1  # Boolean Cauchy-Schwarz
            var_rel = max(0.0, (m2 - m1 * m1) / (m1 * m1))
            tr_Kb = float(np.trace(K_b))
            ev = np.linalg.eigvalsh(K_b)
            ev_pos = ev[ev > 1e-12]
            lam_max = float(ev[-1])
            p_ev = ev_pos / tr_Kb
            S_rho = float(-np.sum(p_ev * np.log2(p_ev)))
            rk_eff = (tr_Kb ** 2) / float(np.sum(ev_pos ** 2))
            entry["betas"][label] = {
                "beta": beta,
                "psi_exp": math.log(m1) / float(n),
                "var_rel": var_rel,
                "lam_max_over_N": lam_max / float(N),
                "S_sigma_beta_over_log2N": S_rho / math.log2(float(N)),
                "rk_eff_over_N": rk_eff / float(N),
            }
        records.append(entry)

    # Boolean-Hankel PSD Moment SDP audit at beta=0.5 for n in {2,3,5}:
    # Maximize/minimize E_{p}[0.5^w] subject to p >= 0, sum p = 1, p[0] = |I|/th7^n,
    # and Hankel PSD H_{r,s} = E_p[w^{r+s}] >= 0 (which holds for ANY nonnegative dist p!).
    hankel_audit = []
    th7 = bk.THETA_C7_EXACT
    for n_val, alpha_n in ((2, 10), (3, 33), (5, 367)):
        wh0 = float(alpha_n) / (th7 ** n_val)
        ws = np.arange(n_val + 1, dtype=float)
        p_var = cp.Variable(n_val + 1, nonneg=True)
        # Hankel matrix 4x4 of moments E[w^{r+s}]
        H = cp.Variable((4, 4), symmetric=True)
        cons = [cp.sum(p_var) == 1.0, p_var[0] == wh0, H >> 0]
        for r in range(4):
            for s in range(4):
                cons.append(H[r, s] == (ws ** (r + s)) @ p_var)
        prob_min = cp.Problem(cp.Minimize((0.5 ** ws) @ p_var), cons)
        prob_min.solve(solver=cp.CLARABEL)
        lb_moment = math.log(float(prob_min.value)) / float(n_val)
        lb_analytic = math.log(wh0 + (1.0 - wh0) * (0.5 ** n_val)) / float(n_val)
        assert abs(lb_moment - lb_analytic) < 1e-6

        prob_max = cp.Problem(cp.Maximize((0.5 ** ws) @ p_var), cons)
        prob_max.solve(solver=cp.CLARABEL)
        ub_moment = math.log(float(prob_max.value)) / float(n_val)
        ub_analytic = math.log(wh0 + (1.0 - wh0) * 0.5) / float(n_val)
        assert abs(ub_moment - ub_analytic) < 1e-6
        del prob_min, prob_max, p_var, H, cons
        gc.collect()
        hankel_audit.append({
            "n": n_val,
            "alpha": alpha_n,
            "wh0": wh0,
            "ln_wh0_per_coord": math.log(wh0) / float(n_val),
            "hankel_min_psi_05": lb_moment,
            "hankel_max_psi_05": ub_moment,
        })

    return {"sigma_beta_moments": records, "boolean_hankel_audit": hankel_audit}


# ---------------------------------------------------------------------------
# Main Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("verify_cycle9_algebra.py — Cycle 9 Target A Verification (@inventor-algebra)")
    print("=" * 88)

    A1 = bk.adj_cycle(7)
    A3 = bk.adj_strong_pow(A1, 3)
    orbits = bk.load_c7_cube_all_33_orbits()
    I33 = sorted(bk.encode_base_words(orbits[ORB_503_IDX], 7))
    rest = [v for v in range(343) if v not in I33]
    NI = {v: [i for i in I33 if int(A3[v, i]) == 1] for v in rest}

    # 1. Thm A9.1: Decoupled Block-Diagonal Schur Lower Bounds
    print("\n[1] Thm A9.1: Unconditional Block-Diagonal Schur Bounds on C7_cube (Orbit #503)...")
    dec_f2_f3 = verify_decoupled_blocks(A3, NI, [B1_CORE, B2_CORE, B3_D1_CORE])
    dec_f5_f7 = verify_decoupled_blocks(A3, NI, [B1_CORE, B2_CORE, B3_0_CORE])

    b1_q = groebner_d0_block_Q(A3, NI, B1_CORE)
    b2_q = groebner_d0_block_Q(A3, NI, B2_CORE)
    w3_q = nullstellensatz_w3_d1(A3, I33, NI, W3_D1_CORE)
    assert w3_q["all_refuted"]
    print(f"  Q Nullstellensatz: B1(4v) & B2(8v) Q_GB=[1]; W3_d1(19v) {w3_q['killed_universal']}/{w3_q['total_bicliques']} univ + {w3_q['gb_unit_Q']} Q_GB=[1] => minrk_{{Q,R,C}}(C7^3) >= 35")

    fp_checks: Dict[str, Any] = {"B1_d0": {}, "B2_d0": {}, "B3_0_d0": {}, "W3_d1": {}, "B3_d1": {}}
    for p in (2, 3, 5, 7):
        st1, dt1 = solve_schur_sub_fp(A3, NI, B1_CORE, p=p, d=0, limit_s=5.0)
        st2, dt2 = solve_schur_sub_fp(A3, NI, B2_CORE, p=p, d=0, limit_s=5.0)
        st30, dt30 = solve_schur_sub_fp(A3, NI, B3_0_CORE, p=p, d=0, limit_s=8.0)
        stw1, dtw1 = solve_schur_sub_fp(A3, NI, W3_D1_CORE, p=p, d=1, limit_s=8.0)
        assert st1 == "INFEASIBLE" and st2 == "INFEASIBLE" and st30 == "INFEASIBLE" and stw1 == "INFEASIBLE"
        fp_checks["B1_d0"][f"F{p}"] = {"status": st1, "s": round(dt1, 3)}
        fp_checks["B2_d0"][f"F{p}"] = {"status": st2, "s": round(dt2, 3)}
        fp_checks["B3_0_d0"][f"F{p}"] = {"status": st30, "s": round(dt30, 3)}
        fp_checks["W3_d1"][f"F{p}"] = {"status": stw1, "s": round(dtw1, 3)}
    print("  F_{2,3,5,7}: B1, B2, B3_0 (all d=0 INFEASIBLE) => minrk_{F_p}(C7^3) >= 36 for ALL p in {2,3,5,7}")

    for p in (2, 3):
        st31, dt31 = solve_schur_sub_fp(A3, NI, B3_D1_CORE, p=p, d=1, limit_s=20.0)
        assert st31 == "INFEASIBLE"
        fp_checks["B3_d1"][f"F{p}"] = {"status": st31, "s": round(dt31, 3)}
        print(f"  B3 (42v, decoupled from B1 & B2) F_{p} d=1: {st31} ({dt31:.2f}s) => minrk_{{F_{p}}}(C7^3) >= 37 > 36!")

    # 2. Thm A9.2: Clique Covers, 3D Circulants & Continuous Schur
    print("\n[2] Thm A9.2: 3-Copy Clique Covers, 3D Circulants, & Continuous Schur...")
    ub_circ = verify_3copy_upper_and_circulant(A1, A3)
    cont_3d = continuous_schur_3d_check(A3, I33, d_vals=(0, 1, 2, 3))
    for row in cont_3d:
        print(f"  Continuous R Schur r={row['r']}: min||R||_F^2 = {row['R_min_frob2']:.4f}")

    coder_path = C7_NEW_MATH / "cycle9" / "coder" / "probe_c7cube_schur_and_th3_results.json"
    coder_cross = None
    if coder_path.exists():
        cd = json.loads(coder_path.read_text())["target_a_c7_cube_schur"]
        coder_cross = {
            "chi_bar_lb": cd["chi_bar"]["trivial_lb"],
            "chi_bar_prod_ub": cd["chi_bar"]["product_ub_14x4"],
            "cont_r36_max_err": cd["continuous_schur"][3]["best_max_err"],
            "cont_r36_exact": cd["continuous_schur"][3]["exact_fit"],
        }
        assert coder_cross["cont_r36_exact"] is False

    # 3. Thm A9.3: Non-Clique Moment Ideals with sigma_I & Psi_exp
    print("\n[3] Thm A9.3: Non-Clique Moment Ideals (K_beta, sigma_I(beta), Boolean-Hankel)...")
    nc_res = nonclique_moment_ideal_analysis()
    for row in nc_res["sigma_beta_moments"]:
        b05 = row["betas"]["0.5"]
        bth = row["betas"]["th"]
        print(
            f"  {row['name']:14s}: psi(0.5)={b05['psi_exp']:+.5f}, var(th)={bth['var_rel']:.5f}, "
            f"S(0.5)/logN={b05['S_sigma_beta_over_log2N']:.5f}, lam_max(th)/N={bth['lam_max_over_N']:.5f}"
        )

    # 4. Gate Audit via benchmark_kit.check_gates
    print("\n[4] Charter Gate Audit (benchmark_kit.check_gates)...")
    # Consistent 3-copy product clique-cover upper bound: C7 -> 56^{1/3} = 3.825862
    # (note proven 3-copy minrk_{F2,F3}(C7^3)^{1/3} >= 37^{1/3} = 3.332222 > th7).
    ub_3copy_dict: Dict[str, float] = {
        "K2": 1.0,
        "C5": 3.0,
        "C7": 56.0 ** (1.0 / 3.0),
        "C7_compl": 3.0,
        "C5_sq": 8.0,
        "C7_sq": 14.0,
        "C7*C7_compl": 11.0,
    }
    rep_3c = bk.check_gates(
        ub_3copy_dict,
        name="Cycle9_3Copy_CliqueCover_56",
        include_harness=True,
        note="3-copy clique cover chi_bar(C7^3)<=56 (56^{1/3}=3.8259) vs proven F2/F3 LB 37^{1/3}=3.3322.",
    )
    print(" ", rep_3c.summary())

    elapsed = time.perf_counter() - t0
    results = {
        "alert_le_36": False,
        "thm_A9_1_decoupled_F2_F3": dec_f2_f3,
        "thm_A9_1_decoupled_F5_F7": dec_f5_f7,
        "thm_A9_1_Q_nullstellensatz": {"B1": b1_q, "B2": b2_q, "W3_d1": w3_q},
        "thm_A9_1_fp_cpsat": fp_checks,
        "thm_A9_2_upper_and_circulant": ub_circ,
        "thm_A9_2_continuous_schur_3d": cont_3d,
        "coder_cross_check": coder_cross,
        "thm_A9_3_nonclique_moments": nc_res,
        "gates": {
            "ub_3copy_56": {
                "values": ub_3copy_dict,
                "g1_c5_sound": rep_3c.g1_c5_sound,
                "g2_compl_lock": rep_3c.g2_compl_lock,
                "g2_breaks_hilbert_duality": rep_3c.g2_breaks_hilbert_duality,
                "g3_submultiplicative": rep_3c.g3_submultiplicative,
                "g4_beats_lovasz": rep_3c.g4_beats_lovasz,
                "harness_verdict": rep_3c.harness_verdict,
            }
        },
        "elapsed_s": round(elapsed, 2),
    }

    out_path = C7_NEW_MATH / "cycle9" / "algebra" / "cycle9_algebra_results.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved results to {out_path} in {elapsed:.2f}s (alert_le_36 = False).")


if __name__ == "__main__":
    main()
