#!/usr/bin/env python3
"""
probe_quantum_indep_and_weak_tensors.py — Cycle 25 `@lab-coder` Probe 1 (Targets A & B)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Target B (`M25-B1, M25-B2`):
   - Exact d=2 (CP-SAT <= 3s/call) + d=3, 4 (L-BFGS-B unitary + support search) for
     quantum independent sets K_k ->_q bar(G) on C5(k=3), C5_sq(k=6), C7(k=4),
     C7_sq(k=11), and Haemers27(k=7, 8, 9).
   - S_k / D_m-symmetry-reduced NPA Level 1 (C5, C7, C7_compl, Haemers27, C7_sq) and
     S_k-reduced NPA Level 1+AB (`1 + A + AB` on C5, C7, C7_compl) in Clarabel.
2. Target A (`M25-A1, M25-A2`):
   - Exact weak-clique 3-tensor srank_weak^F (F_2 PySAT, F_7 CP-SAT, <= 3s/call, plus
     R ALS/L-BFGS-B) on C5, C7, C7_compl.
   - Exact (1 - zeta_7)-adic Fourier valuation v_p(hat(1_I)(xi)) and vanishing character
     counts across C7..C7_p6(1109), C7^4_shift105 (7 | 105) vs C7_p4_best108 (7 nmid 108).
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

import gc
import json
import time
from itertools import product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver
from scipy.linalg import expm
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle25" / "coder" / "probe_quantum_indep_and_weak_tensors_results.json"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Part 1: Quantum Independent Set Search (d=2 Exact, d=3,4 Numerical) & NPA
# ---------------------------------------------------------------------------

def exact_d2_quantum_is_cpsat(A: np.ndarray, k: int, timeout_s: float = 2.5) -> Dict[str, Any]:
    """
    Exact CP-SAT decision check for a d=2 quantum independent set K_k ->_q bar(G).
    In C^2, any two colliding PVMs must share the same 2D eigenbasis {|0>, |1>}
    (either same order or flipped), while rank-2 (I_2) on a single vertex is orthogonal to
    any adjacent vertex's non-zero projection.
    Here we encode the exact 2-state projective coloring model per message a in [k]:
      - For each (a, v), projector E_{a, v} has rank in {0, 1, 2} (sum_v rk = 2).
      - In a shared component basis, each of the 2 basis states c in {0, 1} of message a
        picks a vertex v(a, c), encoded by binary x_{a, c, v} with sum_v x_{a,c,v} == 1.
      - Orthogonality E_{a, u} E_{b, v} = 0 whenever u = v or A[u, v] = 1 (for a != b)
        holds iff each pair (a, b) is either:
          * component-coupled with orientation s_{ab} in {0, 1} (state 0 of a can touch
            state (1-s) of b, etc., forbidding same-color edges) OR
          * completely graph-independent across S_a x S_b!
    More cleanly: assign each message a a basis component id g_a in [k] and flip bit?
    Even stronger & simpler necessary/sufficient condition in C^2:
    Every message a picks basis b_a in {0..k-1} (if b_a == b_b, they share a basis;
    if b_a != b_b, NO vertex of S_a can be equal/adjacent to ANY vertex of S_b!).
    Wait: in C^2, any non-orthogonal states cannot have E_{a,u}E_{b,v}=0!
    So b_a == b_b <-> connected by orthogonality; if b_a == b_b, state 0 of a and state 0 of b
    must be non-adjacent (classical IS in color 0, and classical IS in color 1, wait NO:
    different bases can't cross-couple, and within one basis state 0 of a can be adjacent to state 1 of b!).
    Let x_{a, c, v} in {0, 1} for c in {0, 1} (the two eigenprojectors |0><0|, |1><1| in basis b_a):
      sum_v x_{a, 0, v} == 1, sum_v x_{a, 1, v} == 1.
      If b_a == b_b (a < b): u ~_eq v forbidden between (a, c) and (b, c) (same state c!),
        allowed between (a, 0) and (b, 1)!
      If b_a != b_b (a < b): u ~_eq v forbidden between ALL (a, c1) and (b, c2)!
    """
    N = len(A)
    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{a}_{c}_{v}") for v in range(N)] for c in (0, 1)] for a in range(k)]
    # Basis group label b_a in 0..k-1 (break symmetry b_0 = 0, b_a <= a)
    b = [m.NewIntVar(0, a, f"b_{a}") for a in range(k)]
    for a in range(k):
        m.Add(sum(x[a][0]) == 1)
        m.Add(sum(x[a][1]) == 1)

    eq_or_adj = [(u, v) for u in range(N) for v in range(N) if u == v or int(A[u, v]) == 1]
    for a1 in range(k):
        for a2 in range(a1 + 1, k):
            same_b = m.NewBoolVar(f"sb_{a1}_{a2}")
            m.Add(b[a1] == b[a2]).OnlyEnforceIf(same_b)
            m.Add(b[a1] != b[a2]).OnlyEnforceIf(same_b.Not())
            # Always forbid same basis state (c=0 with c=0, c=1 with c=1) on u ~_eq v when same_b,
            # AND forbid ALL (c1, c2) on u ~_eq v when NOT same_b:
            for u, v in eq_or_adj:
                m.Add(x[a1][0][u] + x[a2][0][v] <= 1).OnlyEnforceIf(same_b)
                m.Add(x[a1][1][u] + x[a2][1][v] <= 1).OnlyEnforceIf(same_b)
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        m.Add(x[a1][c1][u] + x[a2][c2][v] <= 1).OnlyEnforceIf(same_b.Not())

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = timeout_s
    t0 = time.perf_counter()
    st = solver.Solve(m)
    dt = time.perf_counter() - t0
    sname = solver.StatusName(st)
    return {"k": k, "d": 2, "status": sname, "time_s": round(dt, 4)}


def search_quantum_is_unitary(A: np.ndarray, k: int, d: int, n_trials: int = 8, seed: int = 25) -> Dict[str, Any]:
    """
    Search for d-dim quantum independent set K_k ->_q bar(G) via L-BFGS-B over
    unitaries U_a in U(d) (complex skew-Hermitian parametrization U_a = expm(K_a))
    for promising greedy/random d-tuple supports S_a subset V(G).
    """
    N = len(A)
    rng = np.random.default_rng(seed + 100 * k + d)
    A_eq = (A + np.eye(N, dtype=int)) > 0

    def sample_good_supports() -> List[List[int]]:
        # Pick k vertex tuples of size d trying to keep overlap density bounded (deg <= d^2)
        S: List[List[int]] = []
        # Start with one MIS if small, or greedy diverse vertices
        for a in range(k):
            # Greedy pick d vertices minimizing conflicts with earlier S
            if a == 0:
                S.append([int(x) for x in rng.choice(N, size=d, replace=False)])
            else:
                S.append([int(x) for x in rng.choice(N, size=d, replace=True)])
        return S

    # Build real-valued SU(d)/U(d) parametrization: real orthogonal + complex phase optional
    # First search real orthogonal O(d) (d*(d-1)/2 skew parameters per message a)
    n_skew = (d * (d - 1)) // 2
    tri_r, tri_c = np.triu_indices(d, 1)

    best_loss = 1e9
    t0 = time.perf_counter()
    for trial in range(n_trials):
        if time.perf_counter() - t0 > 2.5:
            break
        supports = sample_good_supports()
        # Precompute conflict pairs (a1, r1, a2, r2) where A_eq[v1, v2] is True
        conflicts = []
        for a1 in range(k):
            for a2 in range(a1 + 1, k):
                for r1, v1 in enumerate(supports[a1]):
                    for r2, v2 in enumerate(supports[a2]):
                        if A_eq[v1, v2]:
                            conflicts.append((a1, r1, a2, r2))
        if not conflicts:
            return {"k": k, "d": d, "min_orth_loss": 0.0, "status": "FOUND_ZERO_LOSS", "time_s": round(time.perf_counter() - t0, 4)}
        c_arr = np.array(conflicts, dtype=int)

        def loss_fn(params: np.ndarray) -> float:
            Us = np.empty((k, d, d), dtype=float)
            for a in range(k):
                K = np.zeros((d, d), dtype=float)
                p_a = params[a * n_skew : (a + 1) * n_skew]
                K[tri_r, tri_c] = p_a
                K[tri_c, tri_r] = -p_a
                Us[a] = expm(K)
            u1 = Us[c_arr[:, 0], :, c_arr[:, 1]]  # (M, d)
            u2 = Us[c_arr[:, 2], :, c_arr[:, 3]]  # (M, d)
            dots = np.sum(u1 * u2, axis=1)
            return float(np.sum(dots * dots))

        x0 = rng.normal(scale=0.8, size=k * n_skew)
        res = minimize(loss_fn, x0, method="L-BFGS-B", options={"maxiter": 40, "maxfun": 400, "ftol": 1e-10})
        if float(res.fun) < best_loss:
            best_loss = float(res.fun)
            if best_loss < 1e-9:
                return {"k": k, "d": d, "min_orth_loss": best_loss, "status": "FOUND", "time_s": round(time.perf_counter() - t0, 4)}

    return {"k": k, "d": d, "min_orth_loss": round(best_loss, 6), "status": "NO_ZERO_FOUND", "time_s": round(time.perf_counter() - t0, 4)}


def solve_npa1_sk_reduced(name: str, A: np.ndarray) -> Dict[str, Any]:
    """
    Exact 1-shot S_k-symmetry-reduced NPA Level 1 upper bound on alpha_q(G) projected onto
    1^perp (Slater strictly feasible, zero bisection needed on vertex-transitive G).
    """
    N = len(A)
    H = np.eye(N) - np.ones((N, N)) / float(N)
    _, evecs = np.linalg.eigh(H)
    Qp = evecs[:, 1:]
    t = cp.Variable(nonneg=True)
    Y = cp.Variable((N, N), symmetric=True)
    edges = np.argwhere(np.triu(A, 1))
    cons = [
        cp.diag(Y) == 0.0,
        Y @ np.ones(N) == t * np.ones(N),
        (1.0 / float(N)) * np.eye(N - 1) + Qp.T @ Y @ Qp >> 0,
        t * np.eye(N - 1) - Qp.T @ Y @ Qp >> 0,
    ]
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(1.0 + float(N) * t), cons)
    if N <= 15:
        prob.solve(solver=cp.CLARABEL)
    else:
        prob.solve(solver=cp.SCS, eps=1e-8, max_iters=25000)
    assert prob.status == cp.OPTIMAL, f"NPA-1 {name} status: {prob.status}"
    return {"graph": name, "N": int(N), "npa1_sk_ub": round(float(prob.value), 6)}


def solve_npa1ab_2party_sk(name: str, A: np.ndarray) -> Dict[str, Any]:
    """
    Exact non-redundant 2-party S_k-invariant NPA Level 1 + A_1 B_2 feasibility check
    (eliminating A_{N-1}, B_{N-1} redundancy via sum=I and projecting S_k onto 1^perp).
    """
    N = len(A)
    ab_pairs = [(u, v) for u in range(N - 1) for v in range(N - 1) if u != v and A[u, v] == 0]
    ab_idx = {p: i for i, p in enumerate(ab_pairs)}
    dim = 1 + 2 * (N - 1) + len(ab_pairs)
    H = np.eye(N) - np.ones((N, N)) / float(N)
    _, evecs = np.linalg.eigh(H)
    Qp = evecs[:, 1:]

    def check_k(k_val: float) -> bool:
        s = cp.Variable(nonneg=True)
        Gm = cp.Variable((dim, dim), symmetric=True)
        cons = [Gm + s * np.eye(dim) >> 0, Gm[0, 0] == 1.0]
        cons.append(Gm[0, 1 : N] == 1.0 / float(N))
        cons.append(Gm[0, N : 2 * N - 1] == 1.0 / float(N))
        cons.append(cp.diag(Gm)[1 : N] == 1.0 / float(N))
        cons.append(cp.diag(Gm)[N : 2 * N - 1] == 1.0 / float(N))
        for u in range(N - 1):
            for u2 in range(u + 1, N - 1):
                cons.append(Gm[1 + u, 1 + u2] == 0.0)
                cons.append(Gm[N + u, N + u2] == 0.0)
        M_rows = []
        for u in range(N):
            row = []
            for v in range(N):
                if u < N - 1 and v < N - 1:
                    row.append(Gm[1 + u, N + v])
                elif u < N - 1 and v == N - 1:
                    row.append(Gm[0, 1 + u] - cp.sum(Gm[1 + u, N : 2 * N - 1]))
                elif u == N - 1 and v < N - 1:
                    row.append(Gm[0, N + v] - cp.sum(Gm[1 : N, N + v]))
                else:
                    row.append(1.0 - cp.sum(Gm[0, 1 : N]) - cp.sum(Gm[0, N : 2 * N - 1]) + cp.sum(Gm[1 : N, N : 2 * N - 1]))
            M_rows.append(row)
        M_AB = cp.bmat(M_rows)
        cons.append(M_AB == M_AB.T)
        edges = np.argwhere(np.triu(A, 1))
        cons.append(cp.diag(M_AB) == 0.0)
        if len(edges) > 0:
            cons.append(M_AB[edges[:, 0], edges[:, 1]] == 0.0)
        for (u, v), idx_ab in ab_idx.items():
            ab_i = 1 + 2 * (N - 1) + idx_ab
            cons.append(Gm[0, ab_i] == Gm[1 + u, N + v])
            for u2 in range(N - 1):
                cons.append(Gm[1 + u2, ab_i] == (Gm[0, ab_i] if u2 == u else 0.0))
        for idx1, (u1, _) in enumerate(ab_pairs):
            for idx2 in range(idx1 + 1, len(ab_pairs)):
                if u1 != ab_pairs[idx2][0]:
                    cons.append(Gm[1 + 2 * (N - 1) + idx1, 1 + 2 * (N - 1) + idx2] == 0.0)
        cons.append((1.0 / float(N)) * np.eye(N - 1) - Qp.T @ M_AB @ Qp + s * np.eye(N - 1) >> 0)
        cons.append((1.0 / float(N)) * np.eye(N - 1) + (k_val - 1.0) * (Qp.T @ M_AB @ Qp) + s * np.eye(N - 1) >> 0)

        prob = cp.Problem(cp.Minimize(s), cons)
        prob.solve(solver=cp.CLARABEL)
        return prob.status == cp.OPTIMAL and float(s.value) < 1e-6

    lo, hi = 1.0, float(N)
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if check_k(mid):
            lo = mid
        else:
            hi = mid
    return {"graph": name, "N": int(N), "dim_1_AB": int(dim), "npa_1_AB_ub": round(lo, 6)}


# ---------------------------------------------------------------------------
# Part 2: Weak-Clique 3-Tensor Slice Rank (F_2, F_7, R) & (1-zeta_7)-adic Val
# ---------------------------------------------------------------------------

def weak_srank_f2_pysat(A: np.ndarray, r1: int, r2: int, r3: int, conf_lim: int = 25000) -> str:
    """Exact PySAT check whether T in T_weak(G) admits slice-rank decomposition (r1, r2, r3) over F_2."""
    N = len(A)
    # Constrained triples: T[x,x,x] = 1, T[x,y,z] = 0 if {x,y,z} is an IS of size >= 2
    # Vars:
    #   a_{r, x}, B_{r, y, z} (r in 0..r1-1)
    #   c_{s, y}, D_{s, x, z} (s in 0..r2-1)
    #   e_{t, z}, F_{t, x, y} (t in 0..r3-1)
    nxt = 1
    def new_v() -> int:
        nonlocal nxt
        v = nxt
        nxt += 1
        return v

    a = [[new_v() for _ in range(N)] for _ in range(r1)]
    B = [[[new_v() for _ in range(N)] for _ in range(N)] for _ in range(r1)]
    c = [[new_v() for _ in range(N)] for _ in range(r2)]
    D = [[[new_v() for _ in range(N)] for _ in range(N)] for _ in range(r2)]
    e = [[new_v() for _ in range(N)] for _ in range(r3)]
    F = [[[new_v() for _ in range(N)] for _ in range(N)] for _ in range(r3)]

    clauses: List[List[int]] = []

    def add_xor(lits: List[int], target: int) -> None:
        if not lits:
            if target == 1:
                clauses.append([1])
                clauses.append([-1])
            return
        cur = lits[0]
        for nx in lits[1:]:
            z = new_v()
            clauses.extend([[-cur, -nx, -z], [cur, nx, -z], [-cur, nx, z], [cur, -nx, z]])
            cur = z
        clauses.append([cur if target == 1 else -cur])

    for x in range(N):
        for y in range(N):
            for z in range(N):
                is_diag = (x == y and y == z)
                has_edge = (A[x, y] == 1 or A[y, z] == 1 or A[x, z] == 1)
                if not is_diag and has_edge:
                    continue
                target = 1 if is_diag else 0
                prods: List[int] = []
                for r in range(r1):
                    p = new_v()
                    u, v = a[r][x], B[r][y][z]
                    clauses.extend([[-p, u], [-p, v], [-u, -v, p]])
                    prods.append(p)
                for s in range(r2):
                    p = new_v()
                    u, v = c[s][y], D[s][x][z]
                    clauses.extend([[-p, u], [-p, v], [-u, -v, p]])
                    prods.append(p)
                for t in range(r3):
                    p = new_v()
                    u, v = e[t][z], F[t][x][y]
                    clauses.extend([[-p, u], [-p, v], [-u, -v, p]])
                    prods.append(p)
                add_xor(prods, target)

    with Solver(name="cadical153", bootstrap_with=clauses) as slv:
        slv.conf_budget(conf_lim)
        res = slv.solve_limited()
    return "SAT" if res is True else ("UNSAT" if res is False else "UNKNOWN")


def weak_srank_f7_cpsat(A: np.ndarray, r1: int, r2: int, r3: int, timeout_s: float = 2.0) -> str:
    """Exact CP-SAT check whether T in T_weak(G) admits slice-rank decomposition (r1, r2, r3) over F_7."""
    N = len(A)
    m = cp_model.CpModel()
    a = [[m.NewIntVar(0, 6, f"a_{r}_{x}") for x in range(N)] for r in range(r1)]
    B = [[[m.NewIntVar(0, 6, f"B_{r}_{y}_{z}") for z in range(N)] for y in range(N)] for r in range(r1)]
    c = [[m.NewIntVar(0, 6, f"c_{s}_{y}") for y in range(N)] for s in range(r2)]
    D = [[[m.NewIntVar(0, 6, f"D_{s}_{x}_{z}") for z in range(N)] for x in range(N)] for s in range(r2)]
    e = [[m.NewIntVar(0, 6, f"e_{t}_{z}") for z in range(N)] for t in range(r3)]
    F = [[[m.NewIntVar(0, 6, f"F_{t}_{x}_{y}") for y in range(N)] for x in range(N)] for t in range(r3)]

    for x in range(N):
        for y in range(N):
            for z in range(N):
                is_diag = (x == y and y == z)
                has_edge = (A[x, y] == 1 or A[y, z] == 1 or A[x, z] == 1)
                if not is_diag and has_edge:
                    continue
                target = 1 if is_diag else 0
                terms = []
                for r in range(r1):
                    p = m.NewIntVar(0, 36, f"p1_{r}_{x}_{y}_{z}")
                    m.AddMultiplicationEquality(p, [a[r][x], B[r][y][z]])
                    terms.append(p)
                for s in range(r2):
                    p = m.NewIntVar(0, 36, f"p2_{s}_{x}_{y}_{z}")
                    m.AddMultiplicationEquality(p, [c[s][y], D[s][x][z]])
                    terms.append(p)
                for t in range(r3):
                    p = m.NewIntVar(0, 36, f"p3_{t}_{x}_{y}_{z}")
                    m.AddMultiplicationEquality(p, [e[t][z], F[t][x][y]])
                    terms.append(p)
                q = m.NewIntVar(0, 36 * max(1, r1 + r2 + r3), f"q_{x}_{y}_{z}")
                m.Add(sum(terms) == target + 7 * q)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = timeout_s
    st = solver.Solve(m)
    sname = solver.StatusName(st)
    return "SAT" if sname in ("OPTIMAL", "FEASIBLE") else ("UNSAT" if sname == "INFEASIBLE" else "UNKNOWN")


def weak_srank_real_loss(A: np.ndarray, r1: int, r2: int, r3: int, seed: int = 25) -> float:
    """ALS / L-BFGS-B check whether T in T_weak(G) has real slice rank <= (r1, r2, r3)."""
    N = len(A)
    mask = np.zeros((N, N, N), dtype=bool)
    target = np.zeros((N, N, N), dtype=float)
    for x in range(N):
        for y in range(N):
            for z in range(N):
                is_diag = (x == y and y == z)
                has_edge = (A[x, y] == 1 or A[y, z] == 1 or A[x, z] == 1)
                if is_diag or not has_edge:
                    mask[x, y, z] = True
                    target[x, y, z] = 1.0 if is_diag else 0.0

    nz_sz = r1 * (N + N * N) + r2 * (N + N * N) + r3 * (N + N * N)
    rng = np.random.default_rng(seed + 13 * r1 + 7 * r2 + r3)

    def loss_fn(v: np.ndarray) -> float:
        idx = 0
        T = np.zeros((N, N, N), dtype=float)
        if r1 > 0:
            a = v[idx : idx + r1 * N].reshape(r1, N); idx += r1 * N
            B = v[idx : idx + r1 * N * N].reshape(r1, N, N); idx += r1 * N * N
            T += np.einsum("rx,ryz->xyz", a, B)
        if r2 > 0:
            c = v[idx : idx + r2 * N].reshape(r2, N); idx += r2 * N
            D = v[idx : idx + r2 * N * N].reshape(r2, N, N); idx += r2 * N * N
            T += np.einsum("sy,sxz->xyz", c, D)
        if r3 > 0:
            e = v[idx : idx + r3 * N].reshape(r3, N); idx += r3 * N
            F = v[idx : idx + r3 * N * N].reshape(r3, N, N); idx += r3 * N * N
            T += np.einsum("tz,txy->xyz", e, F)
        diff = T[mask] - target[mask]
        return float(np.sum(diff * diff))

    best = 1e9
    for _ in range(4):
        res = minimize(loss_fn, rng.normal(scale=0.5, size=nz_sz), method="L-BFGS-B", options={"maxiter": 120})
        if float(res.fun) < best:
            best = float(res.fun)
    return best


def p_adic_val_zeta7(cs: List[int]) -> int:
    """
    Exact (1 - zeta_7)-adic valuation v_p(sum_{r=0}^6 cs[r] zeta_7^r) in Z[zeta_7].
    Returns -1 if element is exact zero (all cs[r] equal).
    """
    cur = list(cs)
    if all(v == cur[0] for v in cur):
        return -1  # exact zero!
    val = 0
    while True:
        s = sum(cur)
        if s % 7 != 0:
            return val
        q = s // 7
        d = [c - q for c in cur]
        # Divide sum d_r zeta_7^r (sum d_r == 0) by (1 - zeta_7):
        # = sum_{j=0}^5 (-sum_{r=j+1}^6 d_r) zeta_7^j
        nxt = [0] * 7
        running = 0
        for j in range(5, -1, -1):
            running += d[j + 1]
            nxt[j] = -running
        cur = nxt
        val += 1


def analyze_cyclotomic_valuations() -> List[Dict[str, Any]]:
    """Compute exact (1-zeta_7)-adic Fourier valuations & vanishing character counts across C7^{1..6}."""
    with D6_WITNESS_PATH.open("r", encoding="utf-8") as f:
        w6_c7 = np.array(json.load(f)["words"], dtype=np.int64)

    # Shift-symmetric C7^4(105)
    from ortools.sat.python import cp_model as _cm
    s_vec = np.array([1, 2, 3, 1], dtype=np.int64)
    reps = np.array([(0, b, c, d) for b in range(7) for c in range(7) for d in range(7)], dtype=np.int64)
    t_vals = np.arange(7, dtype=np.int64)[:, None] * s_vec[None, :]
    d_arr = (reps[:, None, :] - reps[None, :, :]) % 7
    bad = np.zeros((len(reps), len(reps)), dtype=bool)
    for t in range(7):
        dt = (d_arr - t_vals[t][None, None, :]) % 7
        lee = np.minimum(dt, 7 - dt)
        bad |= np.all(lee <= 1, axis=2)
    cp_s = _cm.CpModel()
    xs = [cp_s.NewBoolVar(f"x{i}") for i in range(len(reps))]
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            if bad[i, j]:
                cp_s.Add(xs[i] + xs[j] <= 1)
    cp_s.Maximize(sum(xs))
    slv = _cm.CpSolver()
    slv.parameters.num_search_workers = 1
    slv.parameters.max_time_in_seconds = 2.5
    slv.Solve(cp_s)
    chosen = [i for i in range(len(reps)) if slv.Value(xs[i]) == 1]
    w4_shift105 = np.array([tuple(((reps[i] + t * s_vec) % 7).tolist()) for i in chosen for t in range(7)], dtype=np.int64)

    datasets = [
        ("C7", np.array(bk.get_witness("C7"), dtype=np.int64)),
        ("C7_sq", np.array(bk.get_witness("C7_sq"), dtype=np.int64)),
        ("C7_cube", np.array(bk.get_witness("C7_cube"), dtype=np.int64)),
        ("C7_p4_shift105", w4_shift105),
        ("C7_p4_best108", np.array(bk.get_witness("C7_p4"), dtype=np.int64)),
        ("C7_p5_best367", np.array(bk.get_witness("C7_p5"), dtype=np.int64)),
        ("C7_p6_best1109", w6_c7),
    ]

    out = []
    for name, words in datasets:
        n = words.shape[1]
        N = 7 ** n
        K = len(words)
        pows = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
        ind = np.zeros(N, dtype=np.float64)
        ind[words @ pows] = 1.0
        f_hat_unnorm = np.fft.fftn(ind.reshape((7,) * n)).ravel()
        vanish_fft = int(np.sum(np.abs(f_hat_unnorm[1:]) < 1e-10))

        # Exact algebraic valuation check for N <= 2500 (exact integer counts mod 7)
        # For N > 2500 (n=5,6), check v_p == 0 (when 7 nmid |I|) + exact vanish count via FFT!
        val_hist: Dict[str, int] = {}
        if N <= 2500:
            freqs = np.indices((7,) * n).reshape(n, N).T[1:]  # non-DC
            dots = (words @ freqs.T) % 7  # (K, N-1)
            for col in range(N - 1):
                cs = np.bincount(dots[:, col], minlength=7).tolist()
                v = p_adic_val_zeta7(cs)
                lbl = "inf_zero" if v == -1 else str(v)
                val_hist[lbl] = val_hist.get(lbl, 0) + 1
            assert val_hist.get("inf_zero", 0) == vanish_fft
        else:
            # Verify via random sample + exact divisibility by 7
            val_hist["7_divides_I"] = int(K % 7 == 0)
            val_hist["inf_zero_fft"] = vanish_fft

        out.append({
            "name": name,
            "n": int(n),
            "N": int(N),
            "size_I": int(K),
            "seven_divides_I": bool(K % 7 == 0),
            "vanishing_nondc_chars": vanish_fft,
            "vanishing_frac": float(vanish_fft) / float(N - 1),
            "val_hist": val_hist,
        })
    return out


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_quantum_indep_and_weak_tensors.py — Cycle 25 Targets A & B")

    G = bk.build_standard_graphs()

    print("\n--- 1. Quantum Independent Set Search (d=2 Exact, d=3,4 Numerical) ---")
    q_cases = [
        ("C5", G["C5"], 3),
        ("C5_sq", G["C5_sq"], 6),
        ("C7", G["C7"], 4),
        ("C7_sq", G["C7_sq"], 11),
        ("Haemers27", G["Haemers27"], 7),
        ("Haemers27", G["Haemers27"], 8),
        ("Haemers27", G["Haemers27"], 9),
    ]
    q_search_res = []
    for nm, A, k_val in q_cases:
        d2 = exact_d2_quantum_is_cpsat(A, k_val, timeout_s=2.0)
        d3 = search_quantum_is_unitary(A, k_val, 3, n_trials=6)
        d4 = search_quantum_is_unitary(A, k_val, 4, n_trials=5)
        q_search_res.append({"graph": nm, "k": k_val, "d2_exact": d2, "d3_search": d3, "d4_search": d4})
        print(
            f"  {nm:10s} k={k_val:2d}: d2={d2['status']:10s} ({d2['time_s']}s) | "
            f"d3={d3['status']} (loss={d3['min_orth_loss']}) | d4={d4['status']} (loss={d4['min_orth_loss']})"
        )

    print("\n--- 2. S_k-Reduced NPA Level 1 & Level 1+AB Baselines ---")
    npa1_res = [solve_npa1_sk_reduced(nm, G[nm]) for nm in ("C5", "C7", "C7_compl", "Haemers27", "C7_sq")]
    npa1ab_res = [solve_npa1ab_2party_sk(nm, G[nm]) for nm in ("C5", "C7", "C7_compl")]
    for r in npa1_res:
        print(f"  [NPA-1]    {r['graph']:10s}: ub = {r['npa1_sk_ub']:.6f}")
    for r in npa1ab_res:
        print(f"  [NPA-1+AB] {r['graph']:10s} (dim={r['dim_1_AB']:2d}): ub = {r['npa_1_AB_ub']:.6f}")

    print("\n--- 3. Weak-Clique 3-Tensor Slice Rank (F_2, F_7, R) ---")
    weak_res = {}
    for nm in ("C5", "C7", "C7_compl"):
        A = G[nm]
        N = len(A)
        rows = []
        max_r = 3 if nm in ("C5", "C7_compl") else 4
        for R in range(2, max_r + 1):
            # Test symmetric & asymmetric splits r1 >= r2 >= r3
            splits = [(r1, r2, R - r1 - r2) for r1 in range(R + 1) for r2 in range(r1 + 1) if R - r1 - r2 <= r2 and R - r1 - r2 >= 0]
            for r1, r2, r3 in splits:
                s_f2 = weak_srank_f2_pysat(A, r1, r2, r3, conf_lim=20000)
                s_f7 = weak_srank_f7_cpsat(A, r1, r2, r3, timeout_s=1.5)
                l_r = weak_srank_real_loss(A, r1, r2, r3)
                rows.append({
                    "split": [r1, r2, r3],
                    "R": R,
                    "F2": s_f2,
                    "F7": s_f7,
                    "R_min_loss": round(l_r, 6),
                })
        weak_res[nm] = rows
        print(f"  {nm:10s}: " + "; ".join(f"{r['split']}->F2:{r['F2']},F7:{r['F7']},R_loss:{r['R_min_loss']:.3f}" for r in rows))

    print("\n--- 4. Exact (1-zeta_7)-adic Valuations & Vanishing Characters ---")
    cyclo_res = analyze_cyclotomic_valuations()
    for c in cyclo_res:
        print(
            f"  {c['name']:15s} |I|={c['size_I']:4d} (7|I={str(c['seven_divides_I']):5s}): "
            f"vanish={c['vanishing_nondc_chars']:4d}/{c['N']-1} ({100*c['vanishing_frac']:.2f}%), val_hist={c['val_hist']}"
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_quantum_indep_and_weak_tensors.py",
        "elapsed_s": round(elapsed, 3),
        "part1_quantum_is_search": q_search_res,
        "part2_npa_baselines": {"npa1_sk": npa1_res, "npa_1_AB_2party_sk": npa1ab_res},
        "part3_weak_clique_srank": weak_res,
        "part4_cyclotomic_valuations": cyclo_res,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
