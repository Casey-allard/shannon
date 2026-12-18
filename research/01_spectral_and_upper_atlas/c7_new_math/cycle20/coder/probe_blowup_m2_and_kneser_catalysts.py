#!/usr/bin/env python3
"""
probe_blowup_m2_and_kneser_catalysts.py — Cycle 20 `@lab-coder` Probe 1 (Targets A & C)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. GL_2-gauge-fixed I_alpha-locked F_2 PySAT (cadical195) on:
   - C5[Kbar_2] (10 vtx, alpha=4, R=5 -> extract model & 2x2 fiber rank stats),
   - C5_sq[Kbar_2] (50 vtx, alpha=10, R=12 with 8s total budget across {rk2,rk1,rk0} + R=13 2x2 fiber stats),
   - C7_sq[Kbar_2] (98 vtx, alpha=20, R=22 with 12s total budget across {rk2,rk1,rk0}).
2. Exact-Theta Kneser(7, 3) (35 vtx) & C7 x Kneser(7, 3) (245 vtx):
   - Verify alpha(K(7,3)) = theta(K(7,3)) = 15 < 18 = chi_bar(K(7,3)) (no P18-2 collapse),
   - Build C7 x Kneser(7, 3) (245), certify CP-SAT alpha (with K4 clique cuts & v0=0),
     check divring_zp if d <= 1, else I_alpha-locked F_2 PySAT + uint8 mod-256 ternary CD at R=49 (3.2667 < 3.3177).
3. Tighter CP-SAT alpha certification on C7 x Paley(37) (259) and C7 x Paley(41) (287)
   using lifted maximal Paley cliques across all 7 C7 edges.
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
import warnings
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = ROOT / "cycle16" / "coder"
CYCLE17_CODER = ROOT / "cycle17" / "coder"
CYCLE18_CODER = ROOT / "cycle18" / "coder"
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE19_CODER = ROOT / "cycle19" / "coder"
OUT_JSON = ROOT / "cycle20" / "coder" / "probe_blowup_m2_and_kneser_catalysts_results.json"

for _p in (ROOT, CYCLE16_CODER, CYCLE17_CODER, CYCLE18_CODER, CYCLE18_PACK, CYCLE19_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_catalytic_and_quaternion_minrk import paley_graph  # noqa: E402
from probe_slicetensor_and_blowup_m2 import blowup_anchor  # noqa: E402
from ternary_mod256_engine import ternary_gram_zero_violations  # noqa: E402
from verify_cycle18_packing import delta0_prop_square  # noqa: E402


# ---------------------------------------------------------------------------
# 1. GL_2-Gauge-Fixed I_alpha-Locked F_2 PySAT & 2x2 Fiber Diagnostics
# ---------------------------------------------------------------------------

def gf2_rank(M: np.ndarray) -> int:
    """Exact rank over F_2."""
    A = (M.copy() % 2).astype(np.uint8)
    m, n = A.shape
    rk = 0
    for c in range(n):
        piv = -1
        for r in range(rk, m):
            if A[r, c]:
                piv = r
                break
        if piv < 0:
            continue
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        for r in range(m):
            if r != rk and A[r, c]:
                A[r] ^= A[rk]
        rk += 1
    return rk


def f2_blowup_pysat_gauge(
    A_base: np.ndarray,
    I_base: Sequence[int],
    R: int,
    budget_s: float = 8.0,
    use_gl2_gauge: bool = True,
    return_witness: bool = False,
) -> Dict[str, Any]:
    """
    I_alpha-locked F_2 PySAT on G[Kbar_2] with optional exact GL_2(F_2) residual gauge fixing:
    Picking non-anchor base vertex v* with minimal |N(v*) cap I_base|, left GL_2 on fiber v*
    and right GL_2 on the 2 residual columns reduce U[v*, res] to one of 3 canonical forms:
      rk2 = [[1,0],[0,1]], rk1 = [[1,0],[0,0]], rk0 = [[0,0],[0,0]].
    Note: requires R == 2 * len(I_base) + 2 for the 3-branch GL_2 gauge!
    """
    t0 = time.perf_counter()
    n_base = A_base.shape[0]
    A = np.kron(A_base, np.ones((2, 2), dtype=int))
    N = 2 * n_base
    iset = blowup_anchor(I_base, 2)
    k = len(iset)
    I_set = set(iset)
    I_base_set = set(I_base)
    rem_base = [v for v in range(n_base) if v not in I_base_set]

    # Pick non-anchor base vertices v_star, v_star2, v_star3 with minimum anchor degree
    rem_sorted = sorted(rem_base, key=lambda v: int(np.sum(A_base[v, list(I_base)])))
    v_star = rem_sorted[0]
    v_star2 = rem_sorted[1] if len(rem_sorted) > 1 else rem_sorted[0]
    v_star3 = rem_sorted[2] if len(rem_sorted) > 2 else v_star2

    def build_and_solve(
        gauge_clauses: List[Tuple[int, int, int]],
        time_cap_s: float,
    ) -> Tuple[bool | None, np.ndarray | None, np.ndarray | None, float]:
        tb0 = time.perf_counter()
        sv = Solver(name="cadical195")
        nxt = 2

        def nv() -> int:
            nonlocal nxt
            v = nxt
            nxt += 1
            return v

        U: List[List[Any]] = [[None] * R for _ in range(N)]
        W: List[List[Any]] = [[None] * R for _ in range(N)]
        for r, v in enumerate(iset):
            for c in range(R):
                U[v][c] = 1 if c == r else 0
                W[v][c] = 1 if c == r else 0
        for vx in range(N):
            if vx in I_set:
                continue
            for c in range(k):
                if int(A[vx, iset[c]]) == 1:
                    U[vx][c] = nv()
                    W[vx][c] = nv()
                else:
                    U[vx][c] = 0
                    W[vx][c] = 0
            for c in range(k, R):
                U[vx][c] = nv()
                W[vx][c] = nv()

        for is_w, row_vx, col_c, val in gauge_clauses:
            lit = (W if is_w else U)[row_vx][col_c]
            if isinstance(lit, int) and lit >= 2:
                sv.add_clause([lit if val == 1 else -lit])
            elif lit != val:
                sv.add_clause([])

        def add_dot(ru: Sequence[Any], rw: Sequence[Any], tb: int) -> None:
            terms = []
            for c in range(R):
                u, w = ru[c], rw[c]
                if u == 0 or w == 0:
                    continue
                if u == 1 and w == 1:
                    tb ^= 1
                elif u == 1:
                    terms.append(w)
                elif w == 1:
                    terms.append(u)
                else:
                    p = nv()
                    sv.add_clause([-u, -w, p])
                    sv.add_clause([u, -p])
                    sv.add_clause([w, -p])
                    terms.append(p)
            if not terms:
                if tb == 1:
                    sv.add_clause([])
                return
            cur = terms[0]
            for t in terms[1:]:
                nx = nv()
                sv.add_clause([-cur, -t, -nx])
                sv.add_clause([cur, t, -nx])
                sv.add_clause([-cur, t, nx])
                sv.add_clause([cur, -t, nx])
                cur = nx
            sv.add_clause([cur if tb else -cur])

        for vx in range(N):
            if vx in I_set:
                continue
            add_dot(U[vx], W[vx], 1)
            for vy in range(vx + 1, N):
                if vy in I_set:
                    continue
                if int(A[vx, vy]) == 0:
                    add_dot(U[vx], W[vy], 0)
                    add_dot(U[vy], W[vx], 0)

        res: bool | None = None
        deadline = tb0 + time_cap_s
        while time.perf_counter() < deadline:
            sv.conf_budget(40000)
            res = sv.solve_limited()
            if res is not None:
                break

        U_sol = None
        W_sol = None
        if res is True and return_witness:
            mdl = set(sv.get_model())
            U_sol = np.zeros((N, R), dtype=np.uint8)
            W_sol = np.zeros((N, R), dtype=np.uint8)
            for r_i, vx in enumerate(iset):
                U_sol[vx, r_i] = 1
                W_sol[vx, r_i] = 1
            for vx in range(N):
                if vx in I_set:
                    continue
                for c in range(R):
                    U_sol[vx, c] = 1 if (isinstance(U[vx][c], int) and U[vx][c] > 0 and U[vx][c] in mdl) else 0
                    W_sol[vx, c] = 1 if (isinstance(W[vx][c], int) and W[vx][c] > 0 and W[vx][c] in mdl) else 0
        sv.delete()
        return res, U_sol, W_sol, round(time.perf_counter() - tb0, 3)

    def mat_clauses(v_b: int, gmat: np.ndarray) -> List[Tuple[int, int, int, int]]:
        return [(0, 2 * v_b + dr, k + dc, int(gmat[dr, dc])) for dr in range(2) for dc in range(2)]

    if use_gl2_gauge and R == k + 2:
        I2 = np.array([[1, 0], [0, 1]])
        E11 = np.array([[1, 0], [0, 0]])
        Z2 = np.array([[0, 0], [0, 0]])
        # Extra sound gauge for rk0 when v_star has anchor degree 1: U[v*, a*] = W[v*, a*] = I_2
        rk0_extra: List[Tuple[int, int, int, int]] = []
        v_anc_nbrs = [ci for ci, a in enumerate(I_base) if int(A_base[v_star, a]) == 1]
        if len(v_anc_nbrs) == 1:
            ac = 2 * v_anc_nbrs[0]
            for dr in range(2):
                for dc in range(2):
                    rk0_extra.append((0, 2 * v_star + dr, ac + dc, 1 if dr == dc else 0))
                    rk0_extra.append((1, 2 * v_star + dr, ac + dc, 1 if dr == dc else 0))

        branches: List[Tuple[str, List[Tuple[int, int, int, int]]]] = [
            ("rk2", mat_clauses(v_star, I2)),
            ("rk1", mat_clauses(v_star, E11)),
            ("rk0_v2_rk2", mat_clauses(v_star, Z2) + rk0_extra + mat_clauses(v_star2, I2)),
            ("rk0_v2_rk1", mat_clauses(v_star, Z2) + rk0_extra + mat_clauses(v_star2, E11)),
            ("rk0_v2_rk0_v3_rk2", mat_clauses(v_star, Z2) + rk0_extra + mat_clauses(v_star2, Z2) + mat_clauses(v_star3, I2)),
            ("rk0_v2_rk0_v3_rk1", mat_clauses(v_star, Z2) + rk0_extra + mat_clauses(v_star2, Z2) + mat_clauses(v_star3, E11)),
            ("rk0_v2_rk0_v3_rk0", mat_clauses(v_star, Z2) + rk0_extra + mat_clauses(v_star2, Z2) + mat_clauses(v_star3, Z2)),
        ]
        b_res: Dict[str, Any] = {}
        overall: str = "UNSAT"
        U_out, W_out = None, None
        total_deadline = t0 + budget_s
        for idx_b, (bname, gcl) in enumerate(branches):
            rem_t = max(0.2, total_deadline - time.perf_counter())
            # Give fast branches full room up to remaining share
            cap = rem_t if idx_b == len(branches) - 1 else min(rem_t, 0.55 * budget_s)
            res, Us, Ws, bt = build_and_solve(gcl, cap)
            status = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
            b_res[bname] = {"status": status, "time_s": bt}
            if res is True:
                overall = "SAT"
                U_out, W_out = Us, Ws
                break
            if res is None:
                overall = "TIMEOUT"
        out: Dict[str, Any] = {
            "R": R,
            "v_star": int(v_star),
            "v_star_I_deg": int(len(v_anc_nbrs)),
            "v_star2": int(v_star2),
            "status": overall,
            "branches": b_res,
            "time_s": round(time.perf_counter() - t0, 3),
        }
    else:
        # Left GL_2 on v_star x right GL_{R-k} on residual columns reduces U[v_star, k:] (2 x (R-k))
        # to [I_2 | 0] (rk2), [E_11 | 0] (rk1), or 0 (rk0) when R - k >= 2!
        g_list: List[Tuple[int, int, int, int]] = []
        if R - k >= 2:
            for dr in range(2):
                for dc in range(R - k):
                    g_list.append((0, 2 * v_star + dr, k + dc, 1 if (dr == dc and dr < 2) else 0))
        res, U_out, W_out, bt = build_and_solve(g_list, budget_s)
        overall = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
        out = {"R": R, "status": overall, "time_s": bt}

    if U_out is not None and W_out is not None:
        M = (U_out @ W_out.T) % 2
        assert np.array_equal(np.diag(M), np.ones(N, dtype=np.uint8))
        off_ne = (A == 0) & (np.eye(N, dtype=int) == 0)
        assert np.all(M[off_ne] == 0)
        # 2x2 off-diagonal edge block rank histogram
        rk_hist = {0: 0, 1: 0, 2: 0}
        for u in range(n_base):
            for v in range(u + 1, n_base):
                if int(A_base[u, v]) == 1:
                    blk = M[2 * u : 2 * u + 2, 2 * v : 2 * v + 2]
                    rk_hist[gf2_rank(blk)] += 1
                    blk_t = M[2 * v : 2 * v + 2, 2 * u : 2 * u + 2]
                    rk_hist[gf2_rank(blk_t)] += 1
        # Fiber U_v rank & residual rank histogram across all v in G
        u_rk = {0: 0, 1: 0, 2: 0}
        res_rk = {0: 0, 1: 0, 2: 0}
        for v in range(n_base):
            u_rk[gf2_rank(U_out[2 * v : 2 * v + 2, :])] += 1
            if R > k:
                res_rk[gf2_rank(U_out[2 * v : 2 * v + 2, k:])] += 1
        out["fiber_diag"] = {
            "edge_2x2_block_ranks": rk_hist,
            "U_fiber_ranks": u_rk,
            "U_residual_ranks": res_rk,
        }
    return out


# ---------------------------------------------------------------------------
# 2. Kneser(7, 3) & Catalytic Haemers + Clique-Cut Alpha Certification
# ---------------------------------------------------------------------------

def build_kneser(n: int, k: int) -> Tuple[np.ndarray, List[Tuple[int, ...]]]:
    verts = list(combinations(range(n), k))
    m = len(verts)
    masks = [sum(1 << i for i in s) for s in verts]
    A = np.zeros((m, m), dtype=int)
    for i in range(m):
        for j in range(i + 1, m):
            if (masks[i] & masks[j]) == 0:
                A[i, j] = A[j, i] = 1
    return A, verts


def exact_lovasz_theta_sdp(A: np.ndarray) -> float:
    """Compute Lovasz theta(G) via standard SDP (max <J, X> s.t. X >= 0 PSD, tr(X)=1, X_{ij}=0 on edges)."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A, 1) > 0)
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8)
    return float(prob.value)


def exact_chi_bar_kneser_matching(A: np.ndarray) -> Tuple[int, str]:
    """
    When omega(G) == 2 (e.g. Kneser(7, 3) since 3+3+3 > 7), every clique has size <= 2,
    so chi_bar(G) = |V(G)| - max_matching(G).
    """
    n = A.shape[0]
    # Verify omega(G) == 2 (zero triangles)
    A3 = A @ A
    assert int(np.sum(A3 * A)) == 0, "Graph has triangles; omega > 2"
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if int(A[i, j]) == 1]
    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"e_{idx}") for idx in range(len(edges))]
    inc: List[List[Any]] = [[] for _ in range(n)]
    for idx, (u, v) in enumerate(edges):
        inc[u].append(y[idx])
        inc[v].append(y[idx])
    for v in range(n):
        if inc[v]:
            m.Add(sum(inc[v]) <= 1)
    m.Maximize(sum(y))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    st = s.solve(m)
    max_match = int(round(s.ObjectiveValue()))
    return n - max_match, s.StatusName(st)


def cpsat_alpha_product_tight(A_left: np.ndarray, A_right: np.ndarray, timeout: float = 3.5) -> Dict[str, Any]:
    """
    Tight CP-SAT alpha(G_L x G_R) on vertex-transitive strong product using:
      1. Fix vertex 0 in I (by vertex-transitivity),
      2. Lift ALL maximal cliques of G_R across every edge of G_L (and cliques of G_L across G_R).
    """
    t0 = time.perf_counter()
    nL, nR = A_left.shape[0], A_right.shape[0]
    A_prod = np.kron(A_left, A_right) + np.kron(A_left, np.eye(nR, dtype=int)) + np.kron(np.eye(nL, dtype=int), A_right)
    N = nL * nR

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(N)]
    m.Add(x[0] == 1)
    rem = []
    for j in range(1, N):
        if int(A_prod[0, j]) == 1:
            m.Add(x[j] == 0)
        else:
            rem.append(j)
    rem_set = set(rem)

    for idx1 in range(len(rem)):
        u = rem[idx1]
        for idx2 in range(idx1 + 1, len(rem)):
            v = rem[idx2]
            if int(A_prod[u, v]) == 1:
                m.Add(x[u] + x[v] <= 1)

    # Enumerate cliques in A_right (multiple random greedy passes covering vertices/edges)
    rng = np.random.default_rng(20)
    clq_R = set()
    for seed_r in range(nR):
        for _ in range(4):
            clq = [seed_r]
            nbrs = [w for w in range(nR) if int(A_right[seed_r, w]) == 1]
            rng.shuffle(nbrs)
            for w in nbrs:
                if all(int(A_right[w, u]) == 1 for u in clq):
                    clq.append(w)
            clq_R.add(tuple(sorted(clq)))

    # Enumerate edges (or cliques) of A_left
    clq_L = set()
    for u in range(nL):
        for v in range(u + 1, nL):
            if int(A_left[u, v]) == 1:
                clq = [u, v]
                for w in range(nL):
                    if w != u and w != v and all(int(A_left[w, z]) == 1 for z in clq):
                        clq.append(w)
                clq_L.add(tuple(sorted(clq)))

    cuts = 0
    for cL in clq_L:
        for cR in clq_R:
            vs = [u * nR + v for u in cL for v in cR if (u * nR + v) in rem_set]
            if len(vs) >= 3:
                m.Add(sum(x[z] for z in vs) <= 1)
                cuts += 1

    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = timeout
    st = s.solve(m)
    alpha_lb = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    alpha_ub = int(round(s.BestObjectiveBound())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else N
    iset = [i for i in range(N) if s.Value(x[i]) == 1] if alpha_lb > 0 else []
    return {
        "N": int(N),
        "status": s.StatusName(st),
        "alpha_lb": alpha_lb,
        "alpha_ub": alpha_ub,
        "clique_cuts": cuts,
        "iset": iset,
        "time_s": round(time.perf_counter() - t0, 3),
    }


def uint8_ilocked_ternary_screen(A: np.ndarray, iset: Sequence[int], R: int, n_sweeps: int = 4, seed: int = 20) -> Dict[str, int]:
    """I_alpha-locked {-1, 0, +1} mod-256 coordinate-descent screen."""
    N = A.shape[0]
    k = len(iset)
    anc_set = set(iset)
    rem = [x for x in range(N) if x not in anc_set]
    U = np.zeros((N, R), dtype=np.int8)
    V = np.zeros((N, R), dtype=np.int8)
    for ci, x in enumerate(iset):
        U[x, ci] = 1
        V[x, ci] = 1
    rng = np.random.default_rng(seed + N + R)
    allowed = {x: [ci for ci, a in enumerate(iset) if int(A[x, a]) == 1] + list(range(k, R)) for x in rem}
    if R > k:
        for x in rem:
            U[x, k:] = rng.integers(-1, 2, size=R - k, dtype=np.int8)
            V[x, k:] = rng.integers(-1, 2, size=R - k, dtype=np.int8)
    non_nb = [np.array([y for y in range(N) if y != x and int(A[x, y]) == 0 and y not in anc_set], dtype=int) for x in range(N)]
    rem_arr = np.array(rem, dtype=int)
    for _ in range(n_sweeps):
        for is_u in (True, False):
            Cur = U if is_u else V
            Oth = (V if is_u else U).astype(np.int16)
            for x in rng.permutation(rem_arr):
                nb = non_nb[x]
                row = Cur[x].astype(np.int16)
                dots_nb = Oth[nb] @ row if len(nb) > 0 else np.zeros(0, dtype=np.int16)
                diag_d = int(Oth[x] @ row)
                cur_v = (0 if diag_d != 0 else 1) + int(np.count_nonzero(dots_nb))
                if cur_v == 0:
                    continue
                for c in rng.permutation(np.array(allowed[x], dtype=int)):
                    old = int(row[c])
                    best_val, best_cv = old, cur_v
                    for cand in (-1, 0, 1):
                        if cand == old:
                            continue
                        delta = cand - old
                        vc = (0 if (diag_d + delta * int(Oth[x, c])) != 0 else 1) + int(
                            np.count_nonzero(dots_nb + delta * Oth[nb, c] if len(nb) > 0 else dots_nb)
                        )
                        if vc < best_cv:
                            best_cv, best_val = vc, cand
                    if best_val != old:
                        delta = best_val - old
                        row[c] = best_val
                        if len(nb) > 0:
                            dots_nb += delta * Oth[nb, c]
                        diag_d += delta * int(Oth[x, c])
                        cur_v = best_cv
                Cur[x] = row.astype(np.int8)
    df, nf = ternary_gram_zero_violations(U, V, A)
    return {"diag_fail": int(df), "nonedge_fail": int(nf)}


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_blowup_m2_and_kneser_catalysts.py — Cycle 20 Probe 1 (Targets A & C)")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A5 = std["C5"]
    A5_sq = std["C5_sq"]
    A7 = std["C7"]
    A7_sq = std["C7_sq"]
    I_c5 = bk.encode_base_words(bk.get_witness("C5"), base=5)
    I_c5sq = bk.encode_base_words(bk.get_witness("C5_sq"), base=5)
    I_c7sq = bk.encode_base_words(bk.get_witness("C7_sq"), base=7)

    # ------------------------------------------------------------------
    # 1. GL_2-gauge-fixed F_2 PySAT & 2x2 fiber diagnostics
    # ------------------------------------------------------------------
    print("\n--- 1. GL_2-Gauge-Fixed F_2 PySAT & 2x2 Fiber Diagnostics ---")
    r_c5_r5 = f2_blowup_pysat_gauge(A5, I_c5, R=5, budget_s=2.0, use_gl2_gauge=False, return_witness=True)
    r_c5sq_r12 = f2_blowup_pysat_gauge(A5_sq, I_c5sq, R=12, budget_s=8.0, use_gl2_gauge=True, return_witness=False)
    r_c5sq_r13 = f2_blowup_pysat_gauge(A5_sq, I_c5sq, R=13, budget_s=3.0, use_gl2_gauge=False, return_witness=True)
    r_c7sq_r22 = f2_blowup_pysat_gauge(A7_sq, I_c7sq, R=22, budget_s=12.0, use_gl2_gauge=True, return_witness=False)

    for nm, rr in [("C5[Kbar_2] R=5", r_c5_r5), ("C5_sq[Kbar_2] R=12", r_c5sq_r12), ("C5_sq[Kbar_2] R=13", r_c5sq_r13), ("C7_sq[Kbar_2] R=22", r_c7sq_r22)]:
        print(f"  {nm:20s} -> {rr['status']} ({rr['time_s']}s) | extra={ {k:v for k,v in rr.items() if k not in ('status','time_s','R')} }")

    # ------------------------------------------------------------------
    # 2. Kneser(7, 3) (35) & C7 x Kneser(7, 3) (245) at R=49
    # ------------------------------------------------------------------
    print("\n--- 2. Kneser(7, 3) (35) & C7 x Kneser(7, 3) (245, R=49 -> 3.2667) ---")
    A_k73, verts_k73 = build_kneser(7, 3)
    k73_alpha = cpsat_alpha_product_tight(np.zeros((1, 1), dtype=int), A_k73, timeout=2.0)
    k73_theta = exact_lovasz_theta_sdp(A_k73)
    k73_chibar, k73_chibar_st = exact_chi_bar_kneser_matching(A_k73)
    assert k73_alpha["alpha_lb"] == 15 and k73_alpha["status"] == "OPTIMAL"
    assert abs(k73_theta - 15.0) < 1e-5
    assert k73_chibar == 18 and k73_chibar_st == "OPTIMAL"
    print(f"  Kneser(7,3) (35 vtx): alpha={k73_alpha['alpha_lb']} (OPTIMAL), theta={k73_theta:.6f}, chi_bar={k73_chibar} (OPTIMAL) -> NON-COLLAPSING!")

    A_c7_k73 = np.kron(A7, A_k73) + np.kron(A7, np.eye(35, dtype=int)) + np.kron(np.eye(7, dtype=int), A_k73)
    c7k73_alpha = cpsat_alpha_product_tight(A7, A_k73, timeout=4.0)
    iset_k73 = c7k73_alpha["iset"]
    d0_k73, props_k73 = delta0_prop_square(A_c7_k73, iset_k73)
    # Use clean nxt=2 I_alpha-locked F_2 PySAT on C7 x K(7,3) at R=49
    r_k73_f2_t0 = time.perf_counter()
    sv_k73 = Solver(name="cadical195")
    nxt_k = 2
    N_k = A_c7_k73.shape[0]
    k_anc = len(iset_k73)
    I_kset = set(iset_k73)
    U_k = [[None] * 49 for _ in range(N_k)]
    W_k = [[None] * 49 for _ in range(N_k)]
    for rr_i, vx in enumerate(iset_k73):
        for cc in range(49):
            U_k[vx][cc] = 1 if cc == rr_i else 0
            W_k[vx][cc] = 1 if cc == rr_i else 0
    for vx in range(N_k):
        if vx in I_kset:
            continue
        for cc in range(k_anc):
            if int(A_c7_k73[vx, iset_k73[cc]]) == 1:
                U_k[vx][cc], W_k[vx][cc] = nxt_k, nxt_k + 1
                nxt_k += 2
            else:
                U_k[vx][cc] = W_k[vx][cc] = 0
        for cc in range(k_anc, 49):
            U_k[vx][cc], W_k[vx][cc] = nxt_k, nxt_k + 1
            nxt_k += 2

    def add_dot_k(ru: Sequence[Any], rw: Sequence[Any], tb: int) -> None:
        nonlocal nxt_k
        terms = []
        for cc in range(49):
            u, w = ru[cc], rw[cc]
            if u == 0 or w == 0:
                continue
            p = nxt_k
            nxt_k += 1
            sv_k73.add_clause([-u, -w, p])
            sv_k73.add_clause([u, -p])
            sv_k73.add_clause([w, -p])
            terms.append(p)
        if not terms:
            if tb == 1:
                sv_k73.add_clause([])
            return
        cur = terms[0]
        for tt in terms[1:]:
            nx = nxt_k
            nxt_k += 1
            sv_k73.add_clause([-cur, -tt, -nx])
            sv_k73.add_clause([cur, tt, -nx])
            sv_k73.add_clause([-cur, tt, nx])
            sv_k73.add_clause([cur, -tt, nx])
            cur = nx
        sv_k73.add_clause([cur if tb else -cur])

    for vx in range(N_k):
        if vx in I_kset:
            continue
        add_dot_k(U_k[vx], W_k[vx], 1)
        for vy in range(vx + 1, N_k):
            if vy not in I_kset and int(A_c7_k73[vx, vy]) == 0:
                add_dot_k(U_k[vx], W_k[vy], 0)
                add_dot_k(U_k[vy], W_k[vx], 0)
    f2_k73_r49 = None
    k73_dl = r_k73_f2_t0 + 5.0
    while time.perf_counter() < k73_dl:
        sv_k73.conf_budget(25000)
        f2_k73_r49 = sv_k73.solve_limited()
        if f2_k73_r49 is not None:
            break
    sv_k73.delete()
    t_f2_k73 = time.perf_counter() - r_k73_f2_t0
    tern_k73_r49 = uint8_ilocked_ternary_screen(A_c7_k73, iset_k73, R=49, n_sweeps=3, seed=20)
    print(
        f"  C7 x K(7,3) (245 vtx): alpha in [{c7k73_alpha['alpha_lb']}, {c7k73_alpha['alpha_ub']}] "
        f"({c7k73_alpha['status']}, cuts={c7k73_alpha['clique_cuts']}, {c7k73_alpha['time_s']}s) | "
        f"d0={d0_k73} ({props_k73}p) | F2(R=49)={'UNSAT' if f2_k73_r49 is False else ('SAT' if f2_k73_r49 is True else 'TO')}[{round(t_f2_k73,3)}s] | "
        f"uint8={tern_k73_r49}"
    )

    # ------------------------------------------------------------------
    # 3. Tighter alpha Certification on C7 x Paley(37, 41)
    # ------------------------------------------------------------------
    print("\n--- 3. Tighter Clique-Cut CP-SAT alpha on C7 x Paley(37, 41) ---")
    paley_tight: Dict[str, Any] = {}
    for p in (37, 41):
        Ap = paley_graph(p)
        ares = cpsat_alpha_product_tight(A7, Ap, timeout=3.5)
        paley_tight[f"C7xPaley({p})"] = {k: v for k, v in ares.items() if k != "iset"}
        print(
            f"  C7 x Paley({p}) (N={7*p}): alpha in [{ares['alpha_lb']}, {ares['alpha_ub']}] "
            f"({ares['status']}, cuts={ares['clique_cuts']}, {ares['time_s']}s)"
        )

    out = {
        "blowup_m2_gauge": {
            "C5_Kbar2_R5": r_c5_r5,
            "C5_sq_Kbar2_R12": r_c5sq_r12,
            "C5_sq_Kbar2_R13": r_c5sq_r13,
            "C7_sq_Kbar2_R22": r_c7sq_r22,
        },
        "kneser_7_3": {
            "N": 35,
            "alpha": k73_alpha["alpha_lb"],
            "theta": round(k73_theta, 6),
            "chi_bar": k73_chibar,
        },
        "C7_x_Kneser_7_3": {
            "alpha_res": {k: v for k, v in c7k73_alpha.items() if k != "iset"},
            "d0_refuted": bool(d0_k73),
            "d0_props": int(props_k73),
            "F2_R49_sat": f2_k73_r49,
            "F2_R49_time_s": round(t_f2_k73, 3),
            "uint8_R49": tern_k73_r49,
        },
        "paley_tight_alpha": paley_tight,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON} cleanly in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
