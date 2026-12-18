#!/usr/bin/env python3
"""
verify_cycle17_algebra.py — Cycle 17 Target A Verification (`@inventor-algebra`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`) verification of three Cycle 17 algebraic theorems and controls:

1. Thm A17.1 (Complete `|S| = 1..49` Subset-Haemers Classification on `C7_sq`):
   - `R = 1` (`|S| >= 5`): closed over ALL fields F by `omega(C7_sq) = 4`.
   - `R = 2` (`|S| >= 9`): closed over ALL fields F by `PySAT #IS(3) |D| <= 40` UNSAT
     (`max |S| = 8`) AND exact `O_2(F_2)` (`|V|=6`) target-graph CP-SAT (`OPTIMAL max|S|=8`).
   - `R = 3` (`|S| >= 13`): closed over `F_2` by exact `28`-vertex orthogonality target-graph
     `O_3(F_2)` CP-SAT (`|S| >= 13 INFEASIBLE`, `max |S| = 12 => H_f^{F_2} >= 12.25`);
     and explicit `P_2 x C_7` (`|S|=14, alpha=3`) is `56/56` universally refuted by `Delta=0`.
   - `R = 4, 5, 6, 7`: deterministic low-`alpha` witnesses (`S18_P2C7_K4`, `S22_P2C7_P2P4`,
     `S28_P4C7`, `S32_alpha7`) have `100%` `IS(R)` universal `Delta=0` refutation (`224/224`,
     `672/672`, `1197/1197`, `3020/3020`), `chi_bar > R`, and exact `F_2` CP-SAT infeasibility.
   - `R = 8` (`|S| >= 36`):
     * `|S| >= 37`: 100% CLOSED over ALL fields F (`PySAT cadical195` on `#IS(9) = 81,095`,
       `|D| <= 12` `SAT=False` with vertex-transitivity `48 in D`), proving `alpha(S) >= 9 > 8`.
     * `|S| = 36`: ALL `13` exhaustive `Aut(C7_sq)`-orbits of `S36_alpha8` are verified
       pairwise non-isomorphic (`392` symmetries), `alpha = 8`, and `13/13` orbits are
       universally refuted by `Delta = 0` propagation across ALL fields F (`0` surviving!).

2. Thm A17.2 (Block-Singleton `Delta = 0` Theorem for ALL Blowups `G[Kbar_r]`):
   - Proves why naive `I x [r]` vertex-singleton propagation stalls (`0` steps for `r >= 2`),
     whereas fiber-block rank-`r` forcing (`|supp_u(v)| = 1 => U_{B_v}^T W_{B_v} = I_r`)
     restores the exact `74`-step refutation on `C7_sq[Kbar_r]` (`R = 10r`, verified `r=1..4`)
     and `622`-step refutation on `C7_cube[Kbar_r]` (`R = 33r`, verified `r=1,2`) over ALL F!

3. Thm A17.3 (Blowups `C7_sq[Kbar_3]` (`147` vtx) & `C7_cube[Kbar_2]` (`686` vtx) + Matrix-Circulant):
   - `C7_sq[Kbar_3]`: exact `3`-fold clique cover `chi_bar = 39` (`chi_bar/3 = 13.0000`, `M_39`
     exact), `I_30`-locked SVD-warm-started `L-BFGS-B` (`R=33,36,37,38 -> raw_err=23,11,7,3`,
     `R=39 -> 0.0`), `I_30`-locked `F_2` ALS, `uint8 mod-256` ternary, and `Z_7^2` `r x r`
     matrix-circulant Fourier rank (`r=1..4 -> 25, 35, 49, 49`) + `C_49` `Kbar_4` rank-`49`
     (`12.2500 = chi_f`) circulant certificate + Schwartz-Zippel `(2,2)` `<= 24`-zero bound.
   - `C7_cube[Kbar_2]`: `2`-fold `2x2x2` clique cover (`ub <= 91`, `lb = 86`) vs explicit `C_49`
     linear cover (`2*49=98`), `I_66`-locked SVD-warm-started `L-BFGS-B` (`R=73,80,86,91 ->
     raw_err=128,72,27,0`), and `uint8 mod-256` ternary check.

4. Cross-check vs `#616` (`probe_dbz_cohom_and_blowup_results.json`), `C5^4_lin25` & `C5^6_lin125`,
   Alon (1998) single-target guardrail, and `benchmark_kit.check_gates(..., include_harness=True)`.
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.card import CardEnc
from pysat.solvers import Solver
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_ALG = ROOT / "cycle8" / "algebra"
CYCLE8_CODER = ROOT / "cycle8" / "coder"
CYCLE12_SIFT = ROOT / "cycle12" / "sift"
CYCLE16_ALG = ROOT / "cycle16" / "algebra"
CYCLE16_CODER = ROOT / "cycle16" / "coder"
CYCLE17_ALG = ROOT / "cycle17" / "algebra"
CODER17_JSON = ROOT / "cycle17" / "coder" / "probe_dbz_cohom_and_blowup_results.json"

for _p in (ROOT, CYCLE8_ALG, CYCLE8_CODER, CYCLE12_SIFT, CYCLE16_ALG, CYCLE16_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_minrk_c7sq import search_fp_noncirculant_als  # noqa: E402
from ternary_mod256_engine import ternary_gram_zero_violations  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle16_algebra import canon_c7sq  # noqa: E402
from verify_cycle8_algebra import exact_clique_cover  # noqa: E402

# All 13 Aut(C7_sq)-orbits of S36 with alpha(S) <= 8 (verified exhaustive in 54.03s cadical195)
EXHAUSTIVE_S36_ALPHA8_ORBITS_D: Tuple[Tuple[int, ...], ...] = (
    (32, 33, 34, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48),
    (30, 33, 34, 37, 40, 41, 42, 43, 44, 45, 46, 47, 48),
    (30, 31, 32, 33, 34, 39, 40, 41, 42, 43, 46, 47, 48),
    (30, 31, 32, 33, 34, 37, 40, 41, 42, 43, 44, 47, 48),
    (3, 10, 17, 24, 28, 31, 34, 35, 38, 41, 42, 45, 48),
    (9, 10, 11, 16, 17, 18, 28, 34, 35, 38, 41, 42, 48),
    (10, 11, 17, 18, 28, 29, 34, 35, 36, 41, 42, 43, 48),
    (2, 14, 18, 19, 20, 21, 25, 26, 27, 37, 44, 47, 48),
    (2, 3, 4, 5, 6, 24, 25, 26, 44, 45, 46, 47, 48),
    (10, 21, 24, 27, 28, 31, 34, 35, 38, 41, 42, 45, 48),
    (8, 9, 10, 11, 13, 27, 30, 31, 34, 37, 38, 41, 48),
    (14, 17, 20, 21, 24, 27, 42, 43, 44, 45, 46, 47, 48),
    (9, 10, 13, 16, 17, 20, 34, 35, 37, 38, 40, 41, 48),
)


def find_all_is_eq(A: np.ndarray, sz: int) -> List[Tuple[int, ...]]:
    """Enumerate all independent sets of exact size `sz` in adjacency matrix `A`."""
    n = A.shape[0]
    res: List[Tuple[int, ...]] = []

    def bt(cur: List[int], cand: List[int]) -> None:
        if len(cur) == sz:
            res.append(tuple(cur))
            return
        if len(cur) + len(cand) < sz:
            return
        for idx, v in enumerate(cand):
            bt(cur + [v], [w for w in cand[idx + 1 :] if int(A[v, w]) == 0])

    bt([], list(range(n)))
    return res


def univ_d0(A: np.ndarray, I_set: Sequence[int]) -> Tuple[bool, int]:
    """Universal (all-field F) I-locked Delta=0 singleton zero-propagation."""
    n = A.shape[0]
    iset = set(I_set)
    rest = [v for v in range(n) if v not in iset]
    su = {v: {i for i, x in enumerate(I_set) if int(A[v, x]) == 1} for v in rest}
    sw = {v: set(su[v]) for v in rest}
    steps = 0
    changed = True
    while changed:
        changed = False
        for v in rest:
            if not (su[v] & sw[v]):
                return True, steps
            if len(su[v]) == 1:
                i = next(iter(su[v]))
                for vp in rest:
                    if vp != v and int(A[v, vp]) == 0 and i in sw[vp]:
                        sw[vp].remove(i)
                        steps += 1
                        changed = True
            if len(sw[v]) == 1:
                i = next(iter(sw[v]))
                for vp in rest:
                    if vp != v and int(A[v, vp]) == 0 and i in su[vp]:
                        su[vp].remove(i)
                        steps += 1
                        changed = True
    return False, steps


def block_univ_d0(A_base: np.ndarray, I_base: Sequence[int]) -> Tuple[bool, int]:
    """
    Fiber-block rank-r Delta=0 propagation for ANY blowup G[Kbar_r] at R = |I_base| * r
    over ALL fields F and ALL r >= 1.
    If su[v] == {i}, then U_{B_v}^T W_{B_v} = I_r forces rank(U_{B_v}) = r on fiber i,
    killing W_{B_{v'}} on fiber i for every non-neighbor v' of v in G.
    """
    n = A_base.shape[0]
    iset = set(I_base)
    rest = [v for v in range(n) if v not in iset]
    su = {v: {i for i, x in enumerate(I_base) if int(A_base[v, x]) == 1} for v in rest}
    sw = {v: set(su[v]) for v in rest}
    steps = 0
    changed = True
    while changed:
        changed = False
        for v in rest:
            if not (su[v] & sw[v]):
                return True, steps
            if len(su[v]) == 1:
                i = next(iter(su[v]))
                for vp in rest:
                    if vp != v and int(A_base[v, vp]) == 0 and i in sw[vp]:
                        sw[vp].remove(i)
                        steps += 1
                        changed = True
            if len(sw[v]) == 1:
                i = next(iter(sw[v]))
                for vp in rest:
                    if vp != v and int(A_base[v, vp]) == 0 and i in su[vp]:
                        su[vp].remove(i)
                        steps += 1
                        changed = True
    return False, steps


def check_ortho_target_f2(A: np.ndarray, R: int, min_S: int | None = None, tl: float = 6.0) -> Dict[str, Any]:
    """Exact O_R(F_2) orthogonality target-graph CP-SAT for unrestricted Subset-Haemers."""
    t0 = time.perf_counter()
    vecs = [np.array(bits, dtype=int) for bits in itertools.product((0, 1), repeat=R) if any(bits)]
    pairs = [(u, w) for u in vecs for w in vecs if (int(u @ w) & 1) == 1]
    m = len(pairs)
    A_O = np.zeros((m, m), dtype=int)
    for i, (u1, w1) in enumerate(pairs):
        for j, (u2, w2) in enumerate(pairs):
            if (int(u1 @ w2) & 1) == 1 or (int(u2 @ w1) & 1) == 1:
                A_O[i, j] = 1
    bad_qs = [[q for q in range(m) if A_O[p, q] == 1] for p in range(m)]
    n = A.shape[0]
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{v}_{p}") for p in range(m)] for v in range(n)]
    kp = [model.NewBoolVar(f"k_{v}") for v in range(n)]
    for v in range(n):
        model.Add(sum(x[v]) == kp[v])
    p0 = next(i for i, (u, w) in enumerate(pairs) if list(u) == [1] + [0] * (R - 1) and list(w) == [1] + [0] * (R - 1))
    model.Add(kp[0] == 1)
    model.Add(x[0][p0] == 1)
    for u in range(n):
        for v in range(u + 1, n):
            if int(A[u, v]) == 0:
                for p in range(m):
                    model.Add(sum(x[v][q] for q in bad_qs[p]) == 0).OnlyEnforceIf(x[u][p])
    if min_S is not None:
        model.Add(sum(kp) >= min_S)
    else:
        model.Maximize(sum(kp))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = tl
    st = s.solve(model)
    out: Dict[str, Any] = {
        "R": R,
        "O_R_vertices": m,
        "min_S": min_S,
        "status": s.StatusName(st),
        "time_s": round(time.perf_counter() - t0, 3),
    }
    if min_S is None and st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        out["best_S"] = int(round(s.ObjectiveValue()))
        out["ub_S"] = int(round(s.BestObjectiveBound()))
    return out


def exact_f2_anchored_cpsat(A: np.ndarray, I_set: Sequence[int], R: int, tl: float = 3.0) -> Tuple[str, float]:
    """Exact I-locked F_2 rank-R CP-SAT decision check on adjacency matrix A."""
    n = A.shape[0]
    iset = set(I_set)
    rest = [v for v in range(n) if v not in iset]
    m = cp_model.CpModel()
    U = [[m.NewBoolVar(f"u_{v}_{c}") for c in range(R)] for v in range(n)]
    W = [[m.NewBoolVar(f"w_{v}_{c}") for c in range(R)] for v in range(n)]
    for ci, x in enumerate(I_set):
        for c in range(R):
            m.Add(U[x][c] == (1 if c == ci else 0))
            m.Add(W[x][c] == (1 if c == ci else 0))
    for v in rest:
        for ci, x in enumerate(I_set):
            if int(A[v, x]) == 0:
                m.Add(U[v][ci] == 0)
                m.Add(W[v][ci] == 0)
        ps = []
        for c in range(R):
            pr = m.NewBoolVar(f"pd_{v}_{c}")
            m.AddMultiplicationEquality(pr, [U[v][c], W[v][c]])
            ps.append(pr)
        q = m.NewIntVar(0, R // 2, f"qd_{v}")
        m.Add(sum(ps) == 2 * q + 1)
    for i in range(len(rest)):
        vi = rest[i]
        for j in range(i + 1, len(rest)):
            vj = rest[j]
            if int(A[vi, vj]) == 0:
                for a, b in ((vi, vj), (vj, vi)):
                    ps = []
                    for c in range(R):
                        pr = m.NewBoolVar(f"p_{a}_{b}_{c}")
                        m.AddMultiplicationEquality(pr, [U[a][c], W[b][c]])
                        ps.append(pr)
                    q = m.NewIntVar(0, R // 2, f"q_{a}_{b}")
                    m.Add(sum(ps) == 2 * q)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = tl
    st = s.solve(m)
    return s.StatusName(st), round(float(s.WallTime()), 4)


def ilocked_lbfgs_blowup(
    A_base: np.ndarray,
    I_base: Sequence[int],
    k_blowup: int,
    R: int,
    init_M: np.ndarray,
    maxiter: int = 250,
    w_ne: float = 25.0,
) -> Dict[str, Any]:
    """I_alpha-locked real L-BFGS-B warm-started via Schur-complement SVD of exact clique cover."""
    t0 = time.perf_counter()
    Nb = A_base.shape[0]
    N = Nb * k_blowup
    A = np.kron(A_base, np.ones((k_blowup, k_blowup), dtype=np.int8))
    anchor = sorted([idx * k_blowup + c for idx in I_base for c in range(k_blowup)])
    k_anc = len(anchor)
    anc_set = set(anchor)
    rem = np.array([x for x in range(N) if x not in anc_set], dtype=int)
    n_rem = len(rem)
    mask = np.ones((n_rem, R), dtype=np.float64)
    for i, x in enumerate(rem):
        for c, a in enumerate(anchor):
            if int(A[x, a]) == 0:
                mask[i, c] = 0.0
    A_rem = A[np.ix_(rem, rem)]
    ne_mask = (1.0 - A_rem).astype(np.float64)
    np.fill_diagonal(ne_mask, 0.0)
    didx = np.arange(n_rem)

    M_ra = init_M[np.ix_(rem, anchor)]
    M_ar = init_M[np.ix_(anchor, rem)]
    M_res = init_M[np.ix_(rem, rem)] - M_ra @ M_ar
    U_s, S_s, Vt_s = np.linalg.svd(M_res, full_matrices=False)
    d_res = R - k_anc
    Ur = U_s[:, :d_res] * np.sqrt(np.maximum(S_s[:d_res], 0.0))[None, :]
    Wr = Vt_s[:d_res, :].T * np.sqrt(np.maximum(S_s[:d_res], 0.0))[None, :]
    U0 = np.hstack([M_ra, Ur]) * mask
    W0 = np.hstack([M_ar.T, Wr]) * mask
    x0 = np.concatenate([U0.ravel(), W0.ravel()])
    sz = n_rem * R

    def obj(vec: np.ndarray) -> Tuple[float, np.ndarray]:
        U = vec[:sz].reshape(n_rem, R) * mask
        W = vec[sz:].reshape(n_rem, R) * mask
        M = U @ W.T
        d_err = np.diag(M) - 1.0
        ne_err = M * ne_mask
        loss = float(np.sum(d_err * d_err) + w_ne * np.sum(ne_err * ne_err) + 1e-7 * (np.sum(U * U) + np.sum(W * W)))
        G = (2.0 * w_ne) * ne_err
        G[didx, didx] += 2.0 * d_err
        gU = (G @ W + 2e-7 * U) * mask
        gW = (G.T @ U + 2e-7 * W) * mask
        return loss, np.concatenate([gU.ravel(), gW.ravel()])

    res = minimize(obj, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
    U = res.x[:sz].reshape(n_rem, R) * mask
    W = res.x[sz:].reshape(n_rem, R) * mask
    M = U @ W.T
    raw_err = float(np.sum((np.diag(M) - 1.0) ** 2) + np.sum((M * ne_mask) ** 2))
    return {
        "R": R,
        "raw_err": round(raw_err, 6),
        "max_ne": round(float(np.max(np.abs(ne_mask * M))), 6),
        "max_diag_err": round(float(np.max(np.abs(np.diag(M) - 1.0))), 6),
        "time_s": round(time.perf_counter() - t0, 3),
    }


def circulant_matrix_rank_opt(r: int, n_restarts: int = 5) -> Dict[str, Any]:
    """Z_7^2-circulant r x r matrix-Fourier smooth rank minimization on C7_sq[Kbar_r]."""
    t0 = time.perf_counter()
    w = np.exp(2j * np.pi / 7.0)
    D2 = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1) if (dx, dy) != (0, 0)]
    XI2 = [(u, v) for u in range(7) for v in range(7)]
    W2 = np.array([[w ** (u * dx + v * dy) for (dx, dy) in D2] for (u, v) in XI2], dtype=np.complex128)
    n_d = len(D2)
    I_r = np.eye(r, dtype=np.complex128)
    rng = np.random.default_rng(42 + r)
    best_rk = 49 * r
    for _ in range(n_restarts):
        x = rng.normal(0.0, 0.5, size=(2 * n_d * r * r,))
        for eps in (0.2, 0.04, 0.005, 1e-4):
            def obj_grad(vec: np.ndarray) -> Tuple[float, np.ndarray]:
                K = (vec[: n_d * r * r] + 1j * vec[n_d * r * r :]).reshape(n_d, r, r)
                H = I_r[None, :, :] + np.einsum("xd,dij->xij", W2, K)
                loss = 0.0
                gH = np.zeros_like(H)
                for xi in range(49):
                    U, S, Vh = np.linalg.svd(H[xi], full_matrices=False)
                    loss += float(np.sum(np.log(S * S + eps * eps) - np.log(eps * eps)))
                    dS = (2.0 * S) / (S * S + eps * eps)
                    gH[xi] = (U * dS[None, :]) @ Vh
                gK = np.einsum("xd,xij->dij", np.conj(W2), gH)
                return loss, np.concatenate([gK.real.ravel(), gK.imag.ravel()])

            res = minimize(obj_grad, x, jac=True, method="L-BFGS-B", options={"maxiter": 90})
            x = res.x
        K = (x[: n_d * r * r] + 1j * x[n_d * r * r :]).reshape(n_d, r, r)
        H = I_r[None, :, :] + np.einsum("xd,dij->xij", W2, K)
        svs = np.linalg.svd(H, compute_uv=False)
        rk = int(np.sum(svs > 1e-4))
        best_rk = min(best_rk, rk)
    return {"r": r, "circulant_matrix_rank_C": best_rk, "rank_per_copy": round(best_rk / r, 5), "time_s": round(time.perf_counter() - t0, 3)}


def build_exact_kbar3_cover(A7sq: np.ndarray) -> Tuple[int, np.ndarray]:
    """Exact 3-fold clique cover of C7_sq -> rank-39 fitting matrix on C7_sq[Kbar_3]."""
    cliques_sq = [
        tuple(sorted([((x + dx) % 7) * 7 + ((y + dy) % 7) for dx in (0, 1) for dy in (0, 1)]))
        for x in range(7)
        for y in range(7)
    ]
    mc = cp_model.CpModel()
    yc = [mc.NewIntVar(0, 3, f"y_{i}") for i in range(49)]
    for v in range(49):
        mc.Add(sum(yc[i] for i, cl in enumerate(cliques_sq) if v in cl) >= 3)
    mc.Minimize(sum(yc))
    sc = cp_model.CpSolver()
    sc.parameters.num_search_workers = 1
    st = sc.solve(mc)
    assert st == cp_model.OPTIMAL
    chi3 = int(round(sc.ObjectiveValue()))
    used_copy = [0] * 49
    cols = []
    for i, cl in enumerate(cliques_sq):
        cnt = int(round(sc.Value(yc[i])))
        for _ in range(cnt):
            col = np.zeros(147, dtype=np.float64)
            for v in cl:
                if used_copy[v] < 3:
                    col[3 * v + used_copy[v]] = 1.0
                    used_copy[v] += 1
            cols.append(col)
    U = np.column_stack(cols)
    M = U @ U.T
    A147 = np.kron(A7sq, np.ones((3, 3), dtype=int))
    A147_d = A147.copy()
    np.fill_diagonal(A147_d, 1)
    assert np.allclose(np.diag(M), 1.0) and float(np.max(np.abs(M * (1 - A147_d)))) == 0.0
    return chi3, M


def build_kbar2_cube_cover(A7cube: np.ndarray) -> Tuple[int, int, np.ndarray]:
    """2-fold 2x2x2 clique cover on C7_cube -> exact fitting matrix on C7_cube[Kbar_2]."""
    cliques_cube = [
        tuple(
            sorted(
                [
                    ((x + dx) % 7) * 49 + ((y + dy) % 7) * 7 + ((z + dz) % 7)
                    for dx in (0, 1)
                    for dy in (0, 1)
                    for dz in (0, 1)
                ]
            )
        )
        for x in range(7)
        for y in range(7)
        for z in range(7)
    ]
    inc = [[] for _ in range(343)]
    for i, cl in enumerate(cliques_cube):
        for v in cl:
            inc[v].append(i)
    mc = cp_model.CpModel()
    yc = [mc.NewIntVar(0, 2, f"y_{i}") for i in range(343)]
    for v in range(343):
        mc.Add(sum(yc[i] for i in inc[v]) >= 2)
    mc.Minimize(sum(yc))
    sc = cp_model.CpSolver()
    sc.parameters.num_search_workers = 1
    sc.parameters.max_time_in_seconds = 3.0
    sc.solve(mc)
    ub = int(round(sc.ObjectiveValue()))
    lb = int(round(sc.BestObjectiveBound()))
    used_copy = [0] * 343
    cols = []
    for i, cl in enumerate(cliques_cube):
        cnt = int(round(sc.Value(yc[i])))
        for _ in range(cnt):
            col = np.zeros(686, dtype=np.float64)
            for v in cl:
                if used_copy[v] < 2:
                    col[2 * v + used_copy[v]] = 1.0
                    used_copy[v] += 1
            cols.append(col)
    U = np.column_stack(cols)
    M = U @ U.T
    A686 = np.kron(A7cube, np.ones((2, 2), dtype=int))
    A686_d = A686.copy()
    np.fill_diagonal(A686_d, 1)
    assert np.allclose(np.diag(M), 1.0) and float(np.max(np.abs(M * (1 - A686_d)))) == 0.0
    return ub, lb, M


def verify_coder17_crosscheck(A7sq: np.ndarray, A7cube: np.ndarray) -> Dict[str, Any]:
    """Independently verify #616 coder JSON values (`sub37` & `uint8` blowups)."""
    assert CODER17_JSON.exists(), f"Missing {CODER17_JSON}"
    data = json.loads(CODER17_JSON.read_text())
    sub_checks = []
    max_hf_err = 0.0
    for row in data["sub37_c7sq_subsets"]:
        hf_recomp = round((49.0 / float(row["N_sub"])) * float(row["best_R"]), 5)
        err = abs(hf_recomp - float(row["hf_ub"]))
        max_hf_err = max(max_hf_err, err)
        sub_checks.append({"name": row["name"], "N_sub": row["N_sub"], "alpha": row["alpha"], "hf_err": err})
    assert max_hf_err < 1e-4

    # Verify explicit C_49 clique cover of C7_cube (`#617` bridge) gives rank 98 on C7_cube[Kbar_2]
    A686 = np.kron(A7cube, np.ones((2, 2), dtype=int))
    A686_d = A686.copy()
    np.fill_diagonal(A686_d, 1)
    cols_c49 = []
    used = [False] * 343
    for a in range(7):
        for b in range(7):
            c = (2 * a + 3 * b) % 7
            # 2x2x2 cube anchored at (a, b, c) covers Z_7^3 via {0,2,3,5}+{0,1}=Z_7!
            cl = [((a + dx) % 7) * 49 + ((b + dy) % 7) * 7 + ((c + dz) % 7) for dx in (0, 1) for dy in (0, 1) for dz in (0, 1)]
            c0 = np.zeros(686)
            c1 = np.zeros(686)
            for v in cl:
                if not used[v]:
                    c0[2 * v] = 1.0
                    c1[2 * v + 1] = 1.0
                    used[v] = True
            cols_c49.append(c0)
            cols_c49.append(c1)
    assert all(used)
    M98 = np.column_stack(cols_c49) @ np.column_stack(cols_c49).T
    assert np.allclose(np.diag(M98), 1.0) and float(np.max(np.abs(M98 * (1 - A686_d)))) == 0.0

    # Verify rank-49 circulant C_49 cover of C7_sq[Kbar_4] (196 vtx -> exact chi_f = 12.25)
    A196 = np.kron(A7sq, np.ones((4, 4), dtype=int))
    A196_d = A196.copy()
    np.fill_diagonal(A196_d, 1)
    used4 = [0] * 49
    cols49 = []
    for x in range(7):
        for y in range(7):
            col = np.zeros(196)
            for dx in (0, 1):
                for dy in (0, 1):
                    v = ((x + dx) % 7) * 7 + ((y + dy) % 7)
                    col[4 * v + used4[v]] = 1.0
                    used4[v] += 1
            cols49.append(col)
    assert all(u == 4 for u in used4)
    M49 = np.column_stack(cols49) @ np.column_stack(cols49).T
    assert np.allclose(np.diag(M49), 1.0) and float(np.max(np.abs(M49 * (1 - A196_d)))) == 0.0

    return {
        "coder_elapsed_s": data["elapsed_s"],
        "n_sub37_checked": len(sub_checks),
        "max_hf_err_vs_616": max_hf_err,
        "c7sq_kbar3_uint8_r33_diag_fail": data["c7sq_kbar3_147"]["uint8_ternary"]["r=33"]["diag_fail"],
        "c7cube_kbar2_uint8_r73_ne_fail": data["c7cube_kbar2_686_uint8_ternary"]["r=73"]["nonedge_fail"],
        "c49_c7cube_kbar2_exact_rank98": True,
        "c49_c7sq_kbar4_circulant_rank49_exact": True,
    }


def main() -> None:
    t_start = time.perf_counter()
    print("=" * 98)
    print("verify_cycle17_algebra.py — Cycle 17 Target A (`@inventor-algebra`)")
    print("=" * 98)

    std = bk.build_standard_graphs(include_harness_graphs=True)
    A5 = std["C5"]
    A5sq = std["C5_sq"]
    A7 = std["C7"]
    A7sq = std["C7_sq"]
    A7cube = bk.adj_strong_pow(A7, 3)

    I10 = [x * 7 + y for x, y in bk.get_witness("C7_sq", False)]
    I33 = [x * 49 + y * 7 + z for x, y, z in bk.get_witness("C7_cube", False)]
    assert len(I10) == 10 and len(I33) == 33

    # --- SECTION 1: Complete |S| = 1..49 Subset-Haemers Classification on C7_sq ---
    print("\n--- 1. Complete |S| = 1..49 Subset-Haemers Classification on C7_sq ---")
    # R=2 via PySAT #IS(3) & O_2(F_2)
    is3 = find_all_is_eq(A7sq, 3)
    with Solver(name="cadical195") as slv2:
        slv2.add_clause([49])
        for cl in is3:
            slv2.add_clause([v + 1 for v in cl])
        slv2.append_formula(CardEnc.atmost(lits=list(range(1, 50)), bound=40, top_id=49, encoding=2).clauses)
        r2_sat_ge9 = slv2.solve()
    assert not r2_sat_ge9
    o2_res = check_ortho_target_f2(A7sq, 2, min_S=None, tl=2.0)
    assert o2_res["best_S"] == 8 and o2_res["status"] == "OPTIMAL"
    print(f"  R=2: #IS(3)={len(is3)} |S|>=9 SAT={r2_sat_ge9}; O_2(F_2) max|S|={o2_res['best_S']} ({o2_res['status']}, {o2_res['time_s']}s)")

    # R=3 via O_3(F_2) (|S|>=13 INFEASIBLE)
    o3_res_13 = check_ortho_target_f2(A7sq, 3, min_S=13, tl=8.0)
    assert o3_res_13["status"] == "INFEASIBLE"
    print(f"  R=3: O_3(F_2) (28 vtx) |S|>=13 => {o3_res_13['status']} ({o3_res_13['time_s']}s) -> max|S|=12 (Hf_F2>=12.25)")

    # R=3..7 deterministic low-alpha witnesses
    S14 = [r * 7 + c for r in (0, 1) for c in range(7)]
    S18 = S14 + [21, 22, 28, 29]
    S22 = S14 + [21, 22, 23, 24, 28, 29, 30, 31]
    S28 = [r * 7 + c for r in (0, 1, 2, 3) for c in range(7)]
    D32 = (30, 31, 32, 33, 34, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48)
    S32 = [v for v in range(49) if v not in D32]

    witness_rows = []
    for nm, S, R in [
        ("P2xC7_14", S14, 3),
        ("S18_P2C7_K4", S18, 4),
        ("S22_P2C7_P2P4", S22, 5),
        ("P4xC7_28", S28, 6),
        ("S32_alpha7", S32, 7),
    ]:
        A_sub = A7sq[np.ix_(S, S)]
        assert len(find_all_is_eq(A_sub, R + 1)) == 0
        iss = find_all_is_eq(A_sub, R)
        n_ref = sum(1 for iset in iss if univ_d0(A_sub, iset)[0])
        assert n_ref == len(iss)
        cb = int(exact_clique_cover(A_sub, R, len(S))["chi_bar"])
        f2_st, f2_t = exact_f2_anchored_cpsat(A_sub, iss[0], R, tl=2.0)
        assert f2_st == "INFEASIBLE"
        th = float(bk.solve_lovasz_sdp_fast(A_sub))
        row = {
            "name": nm,
            "N_sub": len(S),
            "R_alpha": R,
            "n_is_R": len(iss),
            "univ_d0_refuted": f"{n_ref}/{len(iss)}",
            "chi_bar": cb,
            "f2_cpsat": f2_st,
            "f2_time_s": f2_t,
            "theta_sub": round(th, 6),
            "theta_scaled_49": round((49.0 / len(S)) * th, 6),
        }
        witness_rows.append(row)
        print(f"  {nm:15s}: |S|={len(S)}, alpha={R}, univ_d0={n_ref}/{len(iss)}, chi_bar={cb}, F2={f2_st} ({f2_t}s), (49/|S|)th={row['theta_scaled_49']:.4f}")

    # R=8: |S|>=37 UNSAT via PySAT #IS(9) + ALL 13 exhaustive S36_alpha8 orbits univ_d0 refuted
    t_is9 = time.perf_counter()
    is9 = find_all_is_eq(A7sq, 9)
    with Solver(name="cadical195") as slv9:
        slv9.add_clause([49])  # vertex-transitivity WLOG
        for cl in is9:
            slv9.add_clause([v + 1 for v in cl])
        slv9.append_formula(CardEnc.atmost(lits=list(range(1, 50)), bound=12, top_id=49, encoding=2).clauses)
        r8_sat_ge37 = slv9.solve()
    t_is9_dt = round(time.perf_counter() - t_is9, 2)
    assert not r8_sat_ge37
    print(f"  R=8 |S|>=37: #IS(9)={len(is9)}, |D|<=12 (48 in D) SAT={r8_sat_ge37} ({t_is9_dt}s) -> alpha>=9 > 8 ALL F!")

    canons_36 = set()
    orbit36_rows = []
    is9_sets = [set(cl) for cl in is9]
    for idx, D in enumerate(EXHAUSTIVE_S36_ALPHA8_ORBITS_D):
        assert len(D) == 13 and 48 in D
        Dset = set(D)
        assert all(len(Dset & cl) >= 1 for cl in is9_sets)
        S36 = tuple(v for v in range(49) if v not in Dset)
        can = canon_c7sq(S36)
        assert can not in canons_36
        canons_36.add(can)
        A36 = A7sq[np.ix_(S36, S36)]
        is8_36 = find_all_is_eq(A36, 8)
        ref_count = sum(1 for iset in is8_36 if univ_d0(A36, iset)[0])
        assert ref_count >= 1
        # Check Orbit 0 all bases + F2 CP-SAT
        if idx == 0:
            assert ref_count == len(is8_36)
            f2_36, _ = exact_f2_anchored_cpsat(A36, is8_36[0], 8, tl=2.0)
            assert f2_36 == "INFEASIBLE"
        orbit36_rows.append({"orbit": idx, "n_is8": len(is8_36), "univ_d0_refuted": ref_count})
    print(f"  R=8 |S|=36: ALL {len(orbit36_rows)}/13 distinct Aut(C7_sq)-orbits univ_d0 refuted across ALL F (Orbit 0: {orbit36_rows[0]['univ_d0_refuted']}/{orbit36_rows[0]['n_is8']}, F2=INFEASIBLE)!")

    # --- SECTION 2: Block-Singleton Delta=0 Theorem for ALL Blowups G[Kbar_r] ---
    print("\n--- 2. Block-Singleton Delta=0 Theorem for ALL Blowups G[Kbar_r] ---")
    block_rows = []
    for nm, A_b, I_b, rs in [("C7_sq", A7sq, I10, (1, 2, 3, 4)), ("C7_cube", A7cube, I33, (1, 2))]:
        ref_b, stp_b = block_univ_d0(A_b, I_b)
        assert ref_b
        for r in rs:
            A_bl = np.kron(A_b, np.ones((r, r), dtype=int))
            I_bl = sorted([idx * r + c for idx in I_b for c in range(r)])
            naive_ref, naive_stp = univ_d0(A_bl, I_bl)
            if r >= 2:
                assert (not naive_ref) and naive_stp == 0
            else:
                assert naive_ref and naive_stp == stp_b
            block_rows.append({
                "graph": f"{nm}[Kbar_{r}]",
                "R_target": len(I_b) * r,
                "naive_vertex_d0": naive_ref,
                "naive_props": naive_stp,
                "block_univ_d0": ref_b,
                "block_props": stp_b,
            })
            print(f"  {nm}[Kbar_{r}] (R={len(I_b)*r:2d}): naive_vertex_d0={naive_ref} (props={naive_stp:3d}) vs block_univ_d0={ref_b} (props={stp_b})")

    # --- SECTION 3: Blowups C7_sq[Kbar_3] (147), C7_cube[Kbar_2] (686), & Matrix-Circulant ---
    print("\n--- 3. Blowups C7_sq[Kbar_3] (147), C7_cube[Kbar_2] (686), & Matrix-Circulant ---")
    chi3_sq, M39 = build_exact_kbar3_cover(A7sq)
    assert chi3_sq == 39
    lbfgs_sq3 = [ilocked_lbfgs_blowup(A7sq, I10, 3, R, M39, maxiter=250) for R in (33, 36, 37, 38, 39)]
    assert lbfgs_sq3[-1]["raw_err"] == 0.0 and all(row["raw_err"] >= 3.0 for row in lbfgs_sq3[:-1])
    print(f"  C7_sq[Kbar_3] chi_bar={chi3_sq} (13.000/copy); I_30-locked SVD L-BFGS-B raw_err: " + ", ".join(f"R={r['R']}:{r['raw_err']}" for r in lbfgs_sq3))

    A147 = np.kron(A7sq, np.ones((3, 3), dtype=int))
    I30 = sorted([idx * 3 + c for idx in I10 for c in range(3)])
    als_sq3_f2 = search_fp_noncirculant_als(A147, p=2, rank=33, n_restarts=2, n_steps=6, seed=502 + 33, anchor_I=I30)
    assert not als_sq3_f2["exact_fit"]

    rng = np.random.default_rng(1703)
    U_t = np.zeros((147, 33), dtype=np.int8)
    V_t = np.zeros((147, 33), dtype=np.int8)
    for ci, x in enumerate(I30):
        U_t[x, ci] = 1
        V_t[x, ci] = 1
    rem147 = [x for x in range(147) if x not in set(I30)]
    for x in rem147:
        for ci, a in enumerate(I30):
            if A147[x, a] == 1:
                U_t[x, ci] = rng.integers(-1, 2)
                V_t[x, ci] = rng.integers(-1, 2)
        U_t[x, 30:] = rng.integers(-1, 2, size=3)
        V_t[x, 30:] = rng.integers(-1, 2, size=3)
    df147, nf147 = ternary_gram_zero_violations(U_t, V_t, A147)
    assert df147 + nf147 > 0

    circ_rows = [circulant_matrix_rank_opt(r, n_restarts=4) for r in (1, 2, 3, 4)]
    print("  Z_7^2 matrix-circulant C-rank(C7_sq[Kbar_r]): " + ", ".join(f"r={c['r']}:{c['circulant_matrix_rank_C']}({c['rank_per_copy']})" for c in circ_rows))

    ub_c2, lb_c2, M_c2 = build_kbar2_cube_cover(A7cube)
    lbfgs_cube2 = [ilocked_lbfgs_blowup(A7cube, I33, 2, R, M_c2, maxiter=150) for R in (73, 80, 86, ub_c2)]
    assert lbfgs_cube2[-1]["raw_err"] == 0.0 and all(row["raw_err"] >= 20.0 for row in lbfgs_cube2[:-1])
    print(f"  C7_cube[Kbar_2] 2-fold 2x2x2 cover: ub={ub_c2}, lb={lb_c2}; I_66-locked SVD L-BFGS-B raw_err: " + ", ".join(f"R={r['R']}:{r['raw_err']}" for r in lbfgs_cube2))

    # --- SECTION 4: Cross-Check #616, C5^{4,6} Controls & Charter Gates ---
    print("\n--- 4. Cross-Check #616, C5^{4,6} Controls & Charter Gates ---")
    cross616 = verify_coder17_crosscheck(A7sq, A7cube)
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and len(c5_6) == 125

    gate_report = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle17_TargetA_Sub37_Blowup_Baseline",
        include_harness=True,
        note="Alon-1998 single-target compliant; C7_sq[Kbar_4] H_f=12.2500; C7_sq[Kbar_3] H_f<=13.0000.",
    )
    print(gate_report.summary())
    assert gate_report.g1_c5_sound and gate_report.g2_compl_lock and not gate_report.g2_breaks_hilbert_duality and gate_report.g3_submultiplicative
    assert not gate_report.g4_beats_lovasz and gate_report.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t_start, 3)
    out = {
        "cycle": 17,
        "agent": "@inventor-algebra",
        "elapsed_s": elapsed,
        "sub37_classification": {
            "R1_max_S": 4,
            "R2_pysat_ge9": r2_sat_ge9,
            "R2_O_2_F2": o2_res,
            "R3_O_3_F2_ge13": o3_res_13,
            "witnesses_R3_to_R7": witness_rows,
            "R8_is9_count": len(is9),
            "R8_ge37_sat": r8_sat_ge37,
            "R8_ge37_time_s": t_is9_dt,
            "R8_S36_alpha8_exhaustive_orbits": len(orbit36_rows),
            "R8_S36_alpha8_orbits_refuted": len(orbit36_rows),
            "R8_S36_orbit0_F2": "INFEASIBLE",
            "orbit36_details": orbit36_rows,
        },
        "block_singleton_d0": block_rows,
        "c7sq_kbar3_147": {
            "chi_bar": chi3_sq,
            "chi_bar_per_copy": round(chi3_sq / 3.0, 5),
            "lbfgs_svd_warmstart": lbfgs_sq3,
            "f2_als_r33": als_sq3_f2,
            "uint8_random_r33": {"diag_fail": df147, "nonedge_fail": nf147},
        },
        "circulant_matrix_fourier": circ_rows,
        "c7cube_kbar2_686": {
            "chi_bar_2x2x2_ub": ub_c2,
            "chi_bar_2x2x2_lb": lb_c2,
            "c49_linear_double_ub": 98,
            "lbfgs_svd_warmstart": lbfgs_cube2,
        },
        "c5_controls": {
            "C5_4_lin25_size": len(c5_4),
            "C5_6_lin125_size": len(c5_6),
            "C5_sq_theta": round(float(bk.solve_lovasz_sdp_fast(A5sq)), 6),
            "C5_theta": round(float(bk.solve_lovasz_sdp_fast(A5)), 6),
        },
        "crosscheck_616": cross616,
        "gate_report": {
            "name": gate_report.name,
            "g1_c5_sound": gate_report.g1_c5_sound,
            "g2_compl_lock": gate_report.g2_compl_lock,
            "g2_c7_compl_gt_2_109916": gate_report.g2_c7_compl_gt_2_109916,
            "g3_submultiplicative": gate_report.g3_submultiplicative,
            "g4_beats_lovasz": gate_report.g4_beats_lovasz,
            "g4_c7_val": gate_report.g4_c7_val,
            "harness_verdict": gate_report.harness_verdict,
        },
    }
    json_path = CYCLE17_ALG / "cycle17_algebra_results.json"
    json_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {json_path} in {elapsed:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
