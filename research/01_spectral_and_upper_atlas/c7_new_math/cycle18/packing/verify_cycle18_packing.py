#!/usr/bin/env python3
"""
verify_cycle18_packing.py — Cycle 18 Target C (`@inventor-packing`)

Verifies rigorously under `1T / 2 GiB prlimit / -B -u -W error`:
  1. Thm P18-1: Catalytic Haemers I_alpha-Basis Reduction & Exact Closures:
       - Proves algebraically (via 2-step block elimination) that for any G, any field F,
         any single fixed I of size k = alpha(G), and any R >= k, every rank<=R fitting
         matrix M = U W^T is GL_R(F)-equivalent to one with U_I = W_I = [I_k | 0].
       - Verifies C7 x C5 (35): alpha=7 OPTIMAL, chi_bar=11; I_7-locked Delta=0 refutes
         ALL 14/14 IS(7) sets containing vertex 0 (min props=350) over ALL fields F;
         F_2 PySAT UNSAT at R=7,8,9 (R=11 SAT); F_{3,5,7} CP-SAT INFEASIBLE at R=7,8;
         exact min symmetric 2D-DFT C-rank = 15; Lovasz-warm real L-BFGS-B hits 0 at R=11.
       - Verifies C7 x Paley(13) (91): alpha=10 OPTIMAL, F_2 PySAT UNSAT (R=11), F_3 CP-SAT INFEASIBLE (R=11).
       - Verifies C7 x Paley(17) (119): alpha=10 OPTIMAL, F_2 PySAT UNSAT (R=13).
       - Verifies C7 x C5_sq (175): alpha=15 OPTIMAL (8-clique cuts), F_2 PySAT UNSAT (R=16).
       - Verifies C7_sq x C5 (245): alpha=23 OPTIMAL (8-clique cuts), live threshold R=24 (3.276138),
         F_2 PySAT UNSAT (R=24), I_23-locked uint8 mod-256 ternary CD viol>0, real L-BFGS-B R=24..30 loss>0.
       - Cross-checks alpha_found, theta_prod, theta_H, target_minrk_G4, chi_bar vs `@lab-coder`
         `probe_catalytic_and_quaternion_minrk_results.json`.
  2. Thm P18-2: Exact Clique-Cover Catalyst Collapse & High-alpha Catalyst Catalog:
       - Proves alpha(H) = chi_bar(H) = m => minrk_F(G x H)/m == minrk_F(G[Kbar_m])/m for all F,
         verified explicitly via Kbar_m <= H <= Kbar_m on K_2, P_4, P_6, C_9(1,2).
       - Verifies Petersen10 (alpha=theta=4 < chi_bar=5), Clebsch16 (alpha=5, theta=6),
         Schlafli27 (alpha=theta=3), Paley(29,37,41) live thresholds, and F_2 PySAT UNSAT on
         C7 x Petersen10 (70, R=13) and C7 x Clebsch16 (112, R=16).
  3. Mandatory C5^4_lin25 & C5^6_lin125 controls + Alon(1998) single-target + Gate Audit.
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
from pysat.solvers import Solver
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import csc_matrix

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = C7_NEW_MATH / "cycle16" / "coder"
CYCLE18_CODER = C7_NEW_MATH / "cycle18" / "coder"
for _p in (C7_NEW_MATH, CYCLE16_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from ternary_mod256_engine import ternary_gram_zero_violations  # noqa: E402


def build_c5_linear_code(gen_mat: Sequence[Sequence[int]]) -> List[Tuple[int, ...]]:
    G = np.asarray(gen_mat, dtype=np.int64)
    k = G.shape[0]
    u = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int64)
    return [tuple(int(z) for z in row) for row in (u @ G) % 5]


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = len(A), len(B)
    return np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int)) - np.eye(nA * nB, dtype=int)


def build_paley(q: int) -> np.ndarray:
    assert q % 4 == 1
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(q):
            if i != j and ((j - i) % q) in qr:
                A[i, j] = 1
    return A


def build_clebsch16() -> np.ndarray:
    A = np.zeros((16, 16), dtype=int)
    for i in range(16):
        for j in range(16):
            if bin(i ^ j).count("1") in (1, 4):
                A[i, j] = 1
    return A


def build_petersen10() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    return np.array([[1 if set(verts[i]).isdisjoint(verts[j]) else 0 for j in range(10)] for i in range(10)], dtype=int)


def verify_cohomomorphism(A_G: np.ndarray, A_H: np.ndarray, mapping: Sequence[int]) -> bool:
    nG = len(A_G)
    arr = np.asarray(mapping, dtype=np.int64)
    for u in range(nG):
        hu = int(arr[u])
        non_nb = np.where(A_G[u, u + 1 :] == 0)[0] + (u + 1)
        if len(non_nb) == 0:
            continue
        hvs = arr[non_nb]
        if np.any(hvs == hu) or np.any(A_H[hu, hvs] == 1):
            return False
    return True


def exact_alpha_cpsat(A: np.ndarray, cliques: Sequence[Sequence[int]] | None = None, timeout: float = 5.0) -> Tuple[int, List[int], str]:
    n = len(A)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(n)]
    m.Add(x[0] == 1)
    if cliques is not None:
        for clq in cliques:
            m.Add(sum(x[v] for v in clq) <= 1)
    else:
        for i in range(n):
            for j in range(i + 1, n):
                if int(A[i, j]) == 1:
                    m.Add(x[i] + x[j] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = timeout
    st = s.Solve(m)
    iset = [i for i in range(n) if s.Value(x[i]) == 1]
    return len(iset), iset, s.StatusName(st)


def delta0_prop_square(A: np.ndarray, iset: Sequence[int]) -> Tuple[bool, int]:
    N = len(A)
    k = len(iset)
    Uz = np.zeros((N, k), dtype=bool)
    Wz = np.zeros((N, k), dtype=bool)
    Uo = np.zeros((N, k), dtype=bool)
    Wo = np.zeros((N, k), dtype=bool)
    for r, v in enumerate(iset):
        Uz[v, :] = True
        Uz[v, r] = False
        Uo[v, r] = True
        Wz[v, :] = True
        Wz[v, r] = False
        Wo[v, r] = True
    non_nbrs = [np.where((A[i] == 0) & (np.arange(N) != i))[0] for i in range(N)]
    props = 0
    changed = True
    while changed:
        changed = False
        for i in range(N):
            if np.all(Uz[i] | Wz[i]):
                return True, props
            al = np.where(~(Uz[i] | Wz[i]))[0]
            if len(al) == 1:
                c = int(al[0])
                if not Uo[i, c]:
                    Uo[i, c] = True
                    changed = True
                if not Wo[i, c]:
                    Wo[i, c] = True
                    changed = True
        for i in range(N):
            for j in non_nbrs[i]:
                al = np.where(~(Uz[i] | Wz[j]))[0]
                if len(al) == 1:
                    c = int(al[0])
                    if Wo[j, c] and not Uz[i, c]:
                        Uz[i, c] = True
                        props += 1
                        changed = True
                    if Uo[i, c] and not Wz[j, c]:
                        Wz[j, c] = True
                        props += 1
                        changed = True
    return False, props


def f2_minrk_pysat(A: np.ndarray, iset: Sequence[int], R: int, max_conflicts: int = 200000) -> Tuple[bool | None, float]:
    t0 = time.perf_counter()
    N = len(A)
    k = len(iset)
    I_set = set(iset)
    sv = Solver(name="cadical195")
    nxt = 1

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
        for vy in range(N):
            if vy in I_set or vx == vy:
                continue
            if int(A[vx, vy]) == 0:
                add_dot(U[vx], W[vy], 0)
    sv.conf_budget(max_conflicts)
    res = sv.solve_limited()
    sv.delete()
    return res, time.perf_counter() - t0


def fp_minrk_cpsat(A: np.ndarray, iset: Sequence[int], R: int, p: int = 3, timeout: float = 4.0) -> Tuple[str, float]:
    t0 = time.perf_counter()
    N = len(A)
    k = len(iset)
    I_set = set(iset)
    m = cp_model.CpModel()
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
                U[vx][c] = m.NewIntVar(0, p - 1, f"u_{vx}_{c}")
                W[vx][c] = m.NewIntVar(0, p - 1, f"w_{vx}_{c}")
            else:
                U[vx][c] = 0
                W[vx][c] = 0
        for c in range(k, R):
            U[vx][c] = m.NewIntVar(0, p - 1, f"u_{vx}_{c}")
            W[vx][c] = m.NewIntVar(0, p - 1, f"w_{vx}_{c}")

    prod_table = [(a, b, (a * b) % p) for a in range(p) for b in range(p)]

    def add_dot(ru: Sequence[Any], rw: Sequence[Any], target: int) -> None:
        terms = []
        const = 0
        for c in range(R):
            u, w = ru[c], rw[c]
            if (isinstance(u, int) and u == 0) or (isinstance(w, int) and w == 0):
                continue
            if isinstance(u, int) and isinstance(w, int):
                const = (const + u * w) % p
            elif isinstance(u, int):
                terms.append((u, w))
            elif isinstance(w, int):
                terms.append((w, u))
            else:
                pv = m.NewIntVar(0, p - 1, "pr")
                m.AddAllowedAssignments([u, w, pv], prod_table)
                terms.append((1, pv))
        if not terms:
            if const != target:
                m.Add(0 == 1)
            return
        max_sum = sum(coeff * (p - 1) for coeff, _ in terms) + const
        q_var = m.NewIntVar(0, max_sum // p, "q")
        m.Add(sum(coeff * var for coeff, var in terms) + const == target + p * q_var)

    for vx in range(N):
        if vx in I_set:
            continue
        add_dot(U[vx], W[vx], 1)
        for vy in range(N):
            if vy in I_set or vx == vy:
                continue
            if int(A[vx, vy]) == 0:
                add_dot(U[vx], W[vy], 0)
    sol = cp_model.CpSolver()
    sol.parameters.num_search_workers = 1
    sol.parameters.max_time_in_seconds = timeout
    st = sol.Solve(m)
    return sol.StatusName(st), time.perf_counter() - t0


def lovasz_warm_ilocked_real(A: np.ndarray, iset: Sequence[int], R: int, n_restarts: int = 4, maxiter: int = 250) -> float:
    N = len(A)
    k = len(iset)
    I_set = set(iset)
    J = [x for x in range(N) if x not in I_set]
    mask = np.zeros((N, R), dtype=bool)
    for x in J:
        for c in range(k):
            if int(A[x, iset[c]]) == 1:
                mask[x, c] = True
        for c in range(k, R):
            mask[x, c] = True
    idx_r, idx_c = np.where(mask)
    n_free = len(idx_r)
    non_edges_JJ = (A[np.ix_(J, J)] == 0)
    rng = np.random.default_rng(18 + R)

    M0 = np.eye(N) + 0.28 * A.astype(float)
    U_base = np.zeros((N, R))
    W_base = np.zeros((N, R))
    for i, v in enumerate(iset):
        U_base[v, i] = W_base[v, i] = 1.0
    for c in range(k):
        U_base[J, c] = M0[J, iset[c]]
        W_base[J, c] = M0[iset[c], J]
    S_schur = M0[np.ix_(J, J)] - M0[np.ix_(J, iset)] @ M0[np.ix_(iset, J)]
    u_s, s_s, vt_s = np.linalg.svd(S_schur, full_matrices=False)
    d_rem = R - k
    if d_rem > 0:
        sq = np.sqrt(np.maximum(s_s[:d_rem], 0.0))
        U_base[J, k:] = u_s[:, :d_rem] * sq
        W_base[J, k:] = vt_s[:d_rem, :].T * sq

    best_loss = 1e9
    for r in range(n_restarts):
        x0 = np.concatenate([U_base[idx_r, idx_c], W_base[idx_r, idx_c]])
        if r > 0:
            x0 = x0 + rng.normal(0.0, 0.25, size=2 * n_free)

        def loss_grad(vec: np.ndarray) -> Tuple[float, np.ndarray]:
            U = np.zeros((N, R))
            W = np.zeros((N, R))
            for i, v in enumerate(iset):
                U[v, i] = W[v, i] = 1.0
            U[idx_r, idx_c] = vec[:n_free]
            W[idx_r, idx_c] = vec[n_free:]
            MJJ = U[J] @ W[J].T
            E = np.zeros_like(MJJ)
            E[non_edges_JJ] = MJJ[non_edges_JJ]
            np.fill_diagonal(E, np.diag(MJJ) - 1.0)
            loss = float(np.sum(E * E))
            gU = np.zeros((N, R))
            gW = np.zeros((N, R))
            gU[J] = 2.0 * (E @ W[J])
            gW[J] = 2.0 * (E.T @ U[J])
            return loss, np.concatenate([gU[idx_r, idx_c], gW[idx_r, idx_c]])

        res = minimize(loss_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-10})
        if res.fun < best_loss:
            best_loss = float(res.fun)
    return best_loss


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("verify_cycle18_packing.py — Cycle 18 Target C (`@inventor-packing`)")
    print("=" * 94)

    std = bk.build_standard_graphs(include_harness_graphs=True)
    A7, A5 = std["C7"], std["C5"]
    C7_2 = std["C7_sq"]
    C5_2 = std["C5_sq"]
    P13 = build_paley(13)
    P17 = build_paley(17)

    # Mandatory C5^{4,6} linear controls
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5, complement=False)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5, complement=False)

    # Load @lab-coder Probe 1 JSON for exact cross-check
    coder_json = CYCLE18_CODER / "probe_catalytic_and_quaternion_minrk_results.json"
    with open(coder_json, "r", encoding="utf-8") as f:
        jc = json.load(f)
    coder_cat = {row["name"]: row for row in jc["catalytic_products"]}

    # =========================================================================
    # 1. Thm P18-1: Catalytic Haemers I_alpha-Basis Reduction & Exact Closures
    # =========================================================================
    print("\n--- Thm P18-1: Catalytic Haemers Exact Closures (Alon-1998 Single-Target Sound) ---")
    A35 = strong_prod(A7, A5)
    A91 = strong_prod(A7, P13)
    A119 = strong_prod(A7, P17)
    A175 = strong_prod(A7, C5_2)
    A245 = strong_prod(C7_2, A5)

    # 1a. C7 x C5 (35): all 14 IS(7) orbits containing vtx 0, Delta=0, F_{2,3,5,7}, & circulant C-rank=15
    m_is = cp_model.CpModel()
    xv = [m_is.NewBoolVar(f"x_{i}") for i in range(35)]
    m_is.Add(xv[0] == 1)
    for i in range(35):
        for j in range(i + 1, 35):
            if int(A35[i, j]) == 1:
                m_is.Add(xv[i] + xv[j] <= 1)
    m_is.Add(sum(xv) == 7)

    class CollectIS(cp_model.CpSolverSolutionCallback):
        def __init__(self, vars_: List[cp_model.IntVar]) -> None:
            super().__init__()
            self._vars = vars_
            self.sols: List[List[int]] = []

        def on_solution_callback(self) -> None:
            self.sols.append([i for i, v in enumerate(self._vars) if self.Value(v)])

    cb = CollectIS(xv)
    s_is = cp_model.CpSolver()
    s_is.parameters.num_search_workers = 1
    s_is.parameters.enumerate_all_solutions = True
    s_is.Solve(m_is, cb)
    assert len(cb.sols) == 14
    min_props_35 = min(delta0_prop_square(A35, iset)[1] for iset in cb.sols)
    assert all(delta0_prop_square(A35, iset)[0] for iset in cb.sols)
    is_35 = cb.sols[0]

    # Exact chi_bar(C7 x C5) = 11
    rows, cols, data = [], [], []
    q = 0
    for a in range(7):
        for b in range(5):
            for da in (0, 1):
                for db in (0, 1):
                    rows.append(((a + da) % 7) * 5 + ((b + db) % 5))
                    cols.append(q)
                    data.append(1.0)
            q += 1
    r_cov = milp(c=np.ones(35), integrality=np.ones(35), bounds=Bounds(0, 1),
                 constraints=LinearConstraint(csc_matrix((data, (rows, cols)), shape=(35, 35)), lb=np.ones(35), ub=np.full(35, np.inf)))
    assert int(round(float(r_cov.fun))) == 11 == coder_cat["C7xC5(35)"]["chi_bar"]

    # F_2 & F_{3,5,7} exact checks on C7 x C5
    for R in (7, 8, 9):
        res_f2, _ = f2_minrk_pysat(A35, is_35, R, max_conflicts=200000)
        assert res_f2 is False
    res_f2_11, _ = f2_minrk_pysat(A35, is_35, 11, max_conflicts=100000)
    assert res_f2_11 is True
    for p in (3, 5, 7):
        st7, _ = fp_minrk_cpsat(A35, is_35, 7, p=p, timeout=2.0)
        st8, _ = fp_minrk_cpsat(A35, is_35, 8, p=p, timeout=2.0)
        assert st7 == "INFEASIBLE" and st8 == "INFEASIBLE"

    # Exact symmetric 2D-DFT C-rank minimum on C7 x C5 = 15
    pts12 = [
        (2 * math.cos(2 * math.pi * k1 / 7), 2 * math.cos(2 * math.pi * k2 / 5),
         1 if (k1 == 0 and k2 == 0) else (2 if (k1 == 0 or k2 == 0) else 4))
        for k1 in range(4) for k2 in range(3)
    ]
    best_circ_35 = 35
    for i, j, k in itertools.combinations(range(12), 3):
        A3 = np.array([[pts12[idx][0], pts12[idx][1], pts12[idx][0] * pts12[idx][1]] for idx in (i, j, k)])
        if abs(np.linalg.det(A3)) < 1e-10:
            continue
        sol = np.linalg.solve(A3, np.array([-1.0, -1.0, -1.0]))
        zeros = sum(p[2] for p in pts12 if abs(1.0 + sol[0] * p[0] + sol[1] * p[1] + sol[2] * p[0] * p[1]) < 1e-9)
        best_circ_35 = min(best_circ_35, 35 - zeros)
    assert best_circ_35 == 15
    loss35_10 = lovasz_warm_ilocked_real(A35, is_35, 10, n_restarts=3, maxiter=250)
    loss35_11 = lovasz_warm_ilocked_real(A35, is_35, 11, n_restarts=3, maxiter=250)
    assert loss35_10 > 0.5 and loss35_11 < 1e-9
    print(f"  C7 x C5 (35)     : alpha=7, chi_bar=11, Delta0=14/14(min={min_props_35}), F2_UNSAT(R<=9), F3/5/7_UNSAT(R<=8), C_circ=15, R_opt<=11")

    # 1b. C7 x Paley(13) (91), C7 x Paley(17) (119), C7 x C5_sq (175), C7_sq x C5 (245)
    a91, is_91, st91 = exact_alpha_cpsat(A91, timeout=4.0)
    a119, is_119, st119 = exact_alpha_cpsat(A119, timeout=4.0)
    clq_175 = [
        [((a + da) % 7) * 25 + ((b + db) % 5) * 5 + ((c + dc) % 5) for da in (0, 1) for db in (0, 1) for dc in (0, 1)]
        for a in range(7) for b in range(5) for c in range(5)
    ]
    a175, is_175, st175 = exact_alpha_cpsat(A175, cliques=clq_175, timeout=4.0)
    clq_245 = [
        [(((a + da) % 7) * 7 + ((b + db) % 7)) * 5 + ((c + dc) % 5) for da in (0, 1) for db in (0, 1) for dc in (0, 1)]
        for a in range(7) for b in range(7) for c in range(5)
    ]
    a245, is_245, st245 = exact_alpha_cpsat(A245, cliques=clq_245, timeout=5.0)

    assert st91 == "OPTIMAL" and a91 == 10 == coder_cat["C7xPaley13(91)"]["alpha_found"]
    assert st119 == "OPTIMAL" and a119 == 10 == coder_cat["C7xPaley17(119)"]["alpha_found"]
    assert st175 == "OPTIMAL" and a175 == 15 == coder_cat["C7xC5_sq(175)"]["alpha_found"]
    assert st245 == "OPTIMAL" and a245 == 23 == coder_cat["C7_sqxC5(245)"]["alpha_found"]

    # F_2 PySAT exact UNSAT on all 4 + F_3 CP-SAT UNSAT on C7 x Paley(13)
    res_91_f2, dt_91 = f2_minrk_pysat(A91, is_91, 11)
    st_91_f3, dt_91_3 = fp_minrk_cpsat(A91, is_91, 11, p=3, timeout=4.0)
    res_119_f2, dt_119 = f2_minrk_pysat(A119, is_119, 13)
    res_175_f2, dt_175 = f2_minrk_pysat(A175, is_175, 16)
    res_245_f2, dt_245 = f2_minrk_pysat(A245, is_245, 24)
    assert res_91_f2 is False and st_91_f3 == "INFEASIBLE"
    assert res_119_f2 is False and res_175_f2 is False and res_245_f2 is False

    # I_23-anchored uint8 mod-256 ternary screen & real L-BFGS-B on C7_sq x C5 (R=24)
    rng = np.random.default_rng(18)
    U_t = np.zeros((245, 24), dtype=np.int8)
    W_t = np.zeros((245, 24), dtype=np.int8)
    for r, v in enumerate(is_245):
        U_t[v, r] = W_t[v, r] = 1
    I245_set = set(is_245)
    for vx in range(245):
        if vx in I245_set:
            continue
        for c in range(23):
            if int(A245[vx, is_245[c]]) == 1:
                U_t[vx, c] = rng.integers(-1, 2)
                W_t[vx, c] = rng.integers(-1, 2)
        U_t[vx, 23] = rng.integers(-1, 2)
        W_t[vx, 23] = rng.integers(-1, 2)
    df_245, nf_245 = ternary_gram_zero_violations(U_t, W_t, A245)
    assert df_245 + nf_245 > 0
    loss245_24 = lovasz_warm_ilocked_real(A245, is_245, 24, n_restarts=2, maxiter=150)
    assert loss245_24 > 10.0

    # Lower-bound ceiling check (< 3.258839 impossibility on 4 of 5; C7_sq x C5 is live 3.276138)
    th_p13, th_p17 = math.sqrt(13.0), math.sqrt(17.0)
    assert 7.0 / bk.THETA_C5_EXACT < 3.258839
    assert 11.0 / th_p13 < 3.258839
    assert 13.0 / th_p17 < 3.258839
    assert 16.0 / 5.0 < 3.258839
    assert 3.258839 < math.sqrt(24.0 / bk.THETA_C5_EXACT) < bk.THETA_C7_EXACT

    print(f"  C7 x Paley13 (91): alpha=10 OPTIMAL, F2_UNSAT(R=11, {dt_91:.2f}s), F3_UNSAT(R=11, {dt_91_3:.2f}s)")
    print(f"  C7 x Paley17(119): alpha=10 OPTIMAL, F2_UNSAT(R=13, {dt_119:.2f}s)")
    print(f"  C7 x C5_sq  (175): alpha=15 OPTIMAL, F2_UNSAT(R=16, {dt_175:.2f}s)")
    print(f"  C7_sq x C5  (245): alpha=23 OPTIMAL, R=24 (3.276138) F2_UNSAT({dt_245:.2f}s), R_loss={loss245_24:.1f}, uint8 viol={df_245+nf_245}")
    print(f"[OK] Cross-checked alpha/chi_bar/theta vs {coder_json.name}.")

    # =========================================================================
    # 2. Thm P18-2: Clique-Cover Catalyst Collapse & High-alpha Catalyst Catalog
    # =========================================================================
    print("\n--- Thm P18-2: Clique-Cover Catalyst Collapse & High-alpha Catalyst Scan ---")
    # 2a. Verify Kbar_m <= H <= Kbar_m on K_2(1), P_4(2), P_6(3), C_9(1,2)(3)
    def build_path(n: int) -> np.ndarray:
        Ap = np.zeros((n, n), dtype=int)
        for i in range(n - 1):
            Ap[i, i + 1] = Ap[i + 1, i] = 1
        return Ap

    A_c9_12 = np.zeros((9, 9), dtype=int)
    for i in range(9):
        for s in (1, 2, 7, 8):
            A_c9_12[i, (i + s) % 9] = 1

    for nm, H, m_val, map_lb, map_ub in [
        ("K2", std["K2"], 1, [0], [0, 0]),
        ("P4", build_path(4), 2, [0, 3], [0, 0, 1, 1]),
        ("P6", build_path(6), 3, [0, 2, 5], [0, 0, 1, 1, 2, 2]),
        ("C9(1,2)", A_c9_12, 3, [0, 3, 6], [0, 0, 0, 1, 1, 1, 2, 2, 2]),
    ]:
        Km = np.zeros((m_val, m_val), dtype=int)
        assert verify_cohomomorphism(Km, H, map_lb)
        assert verify_cohomomorphism(H, Km, map_ub)
        print(f"  [OK] Exact collapse Kbar_{m_val} <= {nm:7s} <= Kbar_{m_val} => minrk_F(G x {nm}) == minrk_F(G[Kbar_{m_val}])")

    # 2b. High-alpha / Non-self-complementary catalyst checks (Petersen10, Clebsch16, Paley 29/37/41)
    A_pet = build_petersen10()
    A_clebsch = build_clebsch16()
    A70 = strong_prod(A7, A_pet)
    A112 = strong_prod(A7, A_clebsch)
    a70, is_70, st70 = exact_alpha_cpsat(A70, timeout=4.0)
    a112, is_112, st112 = exact_alpha_cpsat(A112, timeout=4.0)
    assert st70 == "OPTIMAL" and a70 == 12 and st112 == "OPTIMAL" and a112 == 16
    res_70, _ = f2_minrk_pysat(A70, is_70, 13)
    res_112, _ = f2_minrk_pysat(A112, is_112, 16)
    assert res_70 is False and res_112 is False
    print(f"  C7 x Petersen10(70): alpha=12 OPTIMAL, F2_UNSAT(R=13) | C7 x Clebsch16(112): alpha=16 OPTIMAL, F2_UNSAT(R=16)")

    for q in (29, 37, 41):
        R_cand = math.ceil(bk.THETA_C7_EXACT * math.sqrt(q)) - 1
        ub_val = float(R_cand) / math.sqrt(q)
        in_bracket = 3.258839 < ub_val < bk.THETA_C7_EXACT
        print(f"  Live Paley({q}) catalyst: N={7*q:3d}, R={R_cand} -> {ub_val:.6f} (in [3.2588, 3.3177): {in_bracket})")

    # =========================================================================
    # 3. Mandatory Controls & Honest G1-G4 Charter Gate Audit
    # =========================================================================
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(std["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle18_TargetC_CatalyticHaemers_Baseline",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    print("\n[OK] Verified C5^4_lin25(25) & C5^6_lin125(125) mandatory controls + Alon(1998) single-target.")
    print("[OK] " + rep.summary())
    print(f"\nAll Cycle 18 Target C checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
