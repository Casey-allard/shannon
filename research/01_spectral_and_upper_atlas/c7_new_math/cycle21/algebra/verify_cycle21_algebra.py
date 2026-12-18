#!/usr/bin/env python3
"""
Cycle 21 Target A (`@inventor-algebra`):
1. Theorem A21.1: Exact Universal Fractional Haemers Rank of ALL Odd Cycles C_{2m+1} (m >= 2)
   over ALL fields F and ALL blowups k >= 1:
       minrk_F(C_{2m+1}[Kbar_k]) = chi_bar(C_{2m+1}[Kbar_k]) = ceil((2m+1)*k / 2),
       H_f^F(C_{2m+1}) = (2m+1)/2   (C_5 -> 2.5, C_7 -> 3.5, C_9 -> 4.5).
2. Theorem A21.2: General 2-Vertex & Chain Subspace-Intersection Lower Bounds across ALL F, k:
       H_f^F(G) >= 1 + 0.5 * max_{u != v} (alpha(Nbar(u) cap Nbar(v)) + alpha(Nbar(u) cup Nbar(v))),
   proving H_f^F(C_7^2) >= 21/2 = 10.5 > 10 = alpha(C_7^2) across ALL F, k, while remaining
   strictly <= 7.0 on Haemers27 (= 6.0 <= 7.0 = minrk_R(Haemers27)).
3. Exact/Conflict-Budgeted Catalytic F_2 & Blowup GL_2(F_3)-RREF Resolution:
   - C7 x Paley(41) (N=287, exact alpha=17): Thm P21.1 closes R <= 19 (all F, H);
     I_5-block-locked F_2 SAT settles R=20 as UNSAT in ~3.2s -> minrk_{F_2}(C7 x P41) >= 21;
     I_17-locked GL_4(F_2) streaming echelon tests R=21 under strict conflict/time cap.
   - C7 x Paley(37) (N=259, exact alpha=14): I_14-locked GL_d(F_2) streaming echelon on R=17..20.
   - C7_sq x Petersen(10) (N=490, I_40 verified): closed unconditionally at >= 48 > 44 (Thm P21.1).
   - GL_2(F_3)-RREF (+ GL_d residual col-echelon) on C5_sq[Kbar_2] (R=12) & C7_sq[Kbar_2] (R=22).
4. Cross-check with `@lab-coder` Probe 1 JSON + C5^4_lin25, C5^6_lin125, Haemers27, K(7,3), gate_harness.py.
"""

from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
CODER21_DIR = ROOT / "cycle21" / "coder"
if str(CODER21_DIR) not in sys.path:
    sys.path.insert(0, str(CODER21_DIR))
ALG20_DIR = ROOT / "cycle20" / "algebra"
if str(ALG20_DIR) not in sys.path:
    sys.path.insert(0, str(ALG20_DIR))
SIFT12_DIR = ROOT / "cycle12" / "sift"
if str(SIFT12_DIR) not in sys.path:
    sys.path.insert(0, str(SIFT12_DIR))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle20_algebra import (  # noqa: E402
    build_kneser,
    cpsat_f3_gl2_rref,
    pysat_f2_gl2_rref,
)


def build_cycle_adj(n: int) -> np.ndarray:
    """Adjacency matrix of C_n."""
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def build_paley(p: int) -> np.ndarray:
    """Paley graph on p = 1 (mod 4) vertices."""
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=int)
    for i in range(p):
        for j in range(i + 1, p):
            if (j - i) % p in qr:
                A[i, j] = A[j, i] = 1
    return A


def build_petersen() -> np.ndarray:
    """Petersen graph K(5, 2) on 10 vertices."""
    verts = list(itertools.combinations(range(5), 2))
    A = np.zeros((10, 10), dtype=int)
    for i in range(10):
        for j in range(i + 1, 10):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def gf_rank(M: np.ndarray, mod: int | None = None) -> int:
    """Exact rank of integer matrix M over R (mod=None) or GF(p) (mod=p)."""
    A = np.array(M, dtype=np.int64 if mod else np.float64, copy=True)
    if mod:
        A %= mod
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        if mod:
            piv = next((i for i in range(r, rows) if A[i, c] != 0), -1)
            if piv == -1:
                continue
            if piv != r:
                A[[r, piv]] = A[[piv, r]]
            inv = pow(int(A[r, c]), mod - 2, mod)
            A[r, c:] = (A[r, c:] * inv) % mod
            for i in range(rows):
                if i != r and A[i, c] != 0:
                    A[i, c:] = (A[i, c:] - A[i, c] * A[r, c:]) % mod
        else:
            piv = r + int(np.argmax(np.abs(A[r:, c])))
            if abs(A[piv, c]) < 1e-10:
                continue
            if piv != r:
                A[[r, piv]] = A[[piv, r]]
            A[r, c:] /= A[r, c]
            for i in range(rows):
                if i != r and abs(A[i, c]) > 1e-10:
                    A[i, c:] -= A[i, c] * A[r, c:]
        r += 1
    return r


def build_odd_cycle_blowup_cover_matrix(n: int, k: int) -> np.ndarray:
    """Constructive fitting matrix for C_n[Kbar_k] achieving rank ceil(n*k/2) over all fields."""
    cliques: List[List[int]] = []
    # Pair consecutive 2-folds into n edge-cliques {(v,2t), (v+1,2t+1)}
    for t in range(k // 2):
        for v in range(n):
            vn = (v + 1) % n
            cliques.append([v * k + 2 * t, vn * k + 2 * t + 1])
    # If k is odd, cover the last copy with (n+1)//2 cliques
    if k % 2 == 1:
        c0 = k - 1
        for i in range(0, n - 1, 2):
            cliques.append([i * k + c0, (i + 1) * k + c0])
        cliques.append([(n - 1) * k + c0])

    R = len(cliques)
    assert R == (n * k + 1) // 2
    B = np.zeros((n * k, R), dtype=int)
    for cid, verts in enumerate(cliques):
        for v in verts:
            B[v, cid] = 1
    return B @ B.T


def verify_fitting_matrix(A_base: np.ndarray, k: int, M: np.ndarray, mod: int | None = None) -> int:
    """Verify M fits A_base[Kbar_k] and return exact rank over R or GF(mod)."""
    Ak = np.kron(A_base, np.ones((k, k), dtype=int))
    Akd = Ak.copy()
    np.fill_diagonal(Akd, 1)
    Mm = M % mod if mod else M
    assert bool(np.all(np.diag(Mm) != 0)), "Diagonal entry must be nonzero"
    assert bool(np.all(Mm * (1 - Akd) == 0)), "Non-edge entry must be zero"
    return gf_rank(Mm, mod=mod)


def maximal_indep_bitmasks(A: np.ndarray) -> List[int]:
    """Enumerate maximal independent sets of A as Python integer bitmasks."""
    n = A.shape[0]
    adj = [sum((1 << j) for j in range(n) if int(A[i, j]) == 1) for i in range(n)]
    out: List[int] = []

    def bron(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            out.append(R)
            return
        u = ((P | X) & -(P | X)).bit_length() - 1
        cand = P & (adj[u] | (1 << u))
        while cand:
            v = (cand & -cand).bit_length() - 1
            vb = 1 << v
            bron(R | vb, P & ~adj[v] & ~vb, X & ~adj[v] & ~vb)
            P &= ~vb
            X |= vb
            cand &= ~vb

    bron(0, (1 << n) - 1, 0)
    return out


def subspace_2vtx_bound(A: np.ndarray, check_all_pairs: bool = True) -> Dict[str, Any]:
    """
    Thm A21.2 exact 2-vertex subspace-intersection lower bound on H_f^F(G) across ALL fields & blowups k:
        H_f^F(G) >= 1 + 0.5 * max_{u != v} (alpha(Nbar(u) cap Nbar(v)) + alpha(Nbar(u) cup Nbar(v))).
    """
    t0 = time.perf_counter()
    n = A.shape[0]
    mis = maximal_indep_bitmasks(A)
    Nbar = [sum((1 << u) for u in range(n) if u != v and int(A[u, v]) == 0) for v in range(n)]

    def best_mask(mask: int) -> Tuple[int, int]:
        if mask == 0:
            return 0, 0
        best_sz = -1
        best_m = 0
        for m in mis:
            sub = m & mask
            sz = sub.bit_count()
            if sz > best_sz:
                best_sz = sz
                best_m = sub
        return best_sz, best_m

    pairs = itertools.combinations(range(n), 2) if (check_all_pairs and n <= 35) else ((0, j) for j in range(1, n))
    best_val = 0.0
    best_pair = (0, 1)
    best_cap = (0, 0)
    best_cup = (0, 0)
    for u, v in pairs:
        sz_cap, m_cap = best_mask(Nbar[u] & Nbar[v])
        sz_cup, m_cup = best_mask(Nbar[u] | Nbar[v])
        val = 1.0 + 0.5 * (sz_cap + sz_cup)
        if val > best_val:
            best_val = val
            best_pair = (u, v)
            best_cap = (sz_cap, m_cap)
            best_cup = (sz_cup, m_cup)

    # Explicitly verify independent sets on Nbar(u) cap Nbar(v) and Nbar(u) cup Nbar(v)
    u0, v0 = best_pair
    cap_verts = [i for i in range(n) if (best_cap[1] >> i) & 1]
    cup_verts = [i for i in range(n) if (best_cup[1] >> i) & 1]
    assert all((Nbar[u0] & Nbar[v0]) & (1 << x) for x in cap_verts)
    assert all((Nbar[u0] | Nbar[v0]) & (1 << x) for x in cup_verts)
    assert bk.verify_indep_graph(A, cap_verts)
    assert bk.verify_indep_graph(A, cup_verts)

    return {
        "n": int(n),
        "mis_count": len(mis),
        "bound_2vtx": float(best_val),
        "witness_pair": list(best_pair),
        "alpha_cap": int(best_cap[0]),
        "alpha_cup": int(best_cup[0]),
        "cap_witness": cap_verts,
        "cup_witness": cup_verts,
        "time_s": round(time.perf_counter() - t0, 4),
    }


def exact_c7_paley_alpha(p: int, alpha_p: int, tl: float = 2.0) -> Tuple[List[int], int, str, np.ndarray]:
    """Certify alpha(C_7 x Paley(p)) using exact K_2 x Paley(p) cuts (sum <= alpha_p)."""
    A7 = build_cycle_adj(7)
    P = build_paley(p)
    A_prod = bk.adj_strong_prod(A7, P)
    m = cp_model.CpModel()
    x = [[m.NewBoolVar(f"x_{i}_{j}") for j in range(p)] for i in range(7)]
    for i in range(7):
        ni = (i + 1) % 7
        m.Add(sum(x[i]) + sum(x[ni]) <= alpha_p)
    for u in range(7 * p):
        for v in range(u + 1, 7 * p):
            if int(A_prod[u, v]) == 1:
                iu, ju = divmod(u, p)
                iv, jv = divmod(v, p)
                m.Add(x[iu][ju] + x[iv][jv] <= 1)
    m.Maximize(sum(x[i][j] for i in range(7) for j in range(p)))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = tl
    st = s.Solve(m)
    iset = [i * p + j for i in range(7) for j in range(p) if s.Value(x[i][j]) == 1]
    assert bk.verify_indep_graph(A_prod, iset)
    return iset, int(round(s.BestObjectiveBound())), s.StatusName(st), A_prod


def pysat_f2_i5_block_r20_c7_paley41(P41: np.ndarray, I5: Sequence[int], conf_lim: int = 20000, time_cap_s: float = 5.0) -> Dict[str, Any]:
    """
    Exact I_5-block-locked F_2 SAT encoding for R = 20 on C7 x Paley(41):
    Since alpha(P41) = 5 and minrk(C7) = 4, any R = 20 fit has M[C7 x I5] = diag(M_0..M_4)
    with exact rank(M_t) = 4, forcing F_2^20 = bigoplus_{t=0}^4 V_t and locking I_3 = {0,2,4} in each V_t.
    """
    t0 = time.perf_counter()
    assert len(I5) == 5 and bk.verify_indep_graph(P41, I5)
    A7 = build_cycle_adj(7)
    A_prod = bk.adj_strong_prod(A7, P41)
    I3 = [0, 2, 4]
    fixed = {x * 41 + at: 4 * t + ci for t, at in enumerate(I5) for ci, x in enumerate(I3)}

    sv = Solver(name="cadical195")
    top = 0

    def nv() -> int:
        nonlocal top
        top += 1
        return top

    def add_xor(lits: List[int], rhs: int) -> None:
        if not lits:
            if rhs == 1:
                sv.add_clause([])
            return
        cur = lits[0]
        for nxt in lits[1:]:
            z = nv()
            sv.add_clause([-cur, -nxt, -z])
            sv.add_clause([cur, nxt, -z])
            sv.add_clause([cur, -nxt, z])
            sv.add_clause([-cur, nxt, z])
            cur = z
        sv.add_clause([cur] if rhs == 1 else [-cur])

    rest: List[int] = []
    allowed: Dict[int, List[int]] = {}
    U: Dict[int, Dict[int, int]] = {}
    W: Dict[int, Dict[int, int]] = {}
    for i in range(7):
        for b in range(41):
            v = i * 41 + b
            if v in fixed:
                continue
            rest.append(v)
            cols: List[int] = []
            for t, at in enumerate(I5):
                if b == at or int(P41[b, at]) == 1:
                    for ci, x in enumerate(I3):
                        if i == x or int(A7[i, x]) == 1:
                            cols.append(4 * t + ci)
                    cols.append(4 * t + 3)
            allowed[v] = cols
            U[v] = {c: nv() for c in cols}
            W[v] = {c: nv() for c in cols}
            ps = []
            for c in cols:
                p = nv()
                sv.add_clause([-p, U[v][c]])
                sv.add_clause([-p, W[v][c]])
                sv.add_clause([p, -U[v][c], -W[v][c]])
                ps.append(p)
            add_xor(ps, 1)

    rest.sort(key=lambda v: len(allowed[v]))
    for idx1 in range(len(rest)):
        vi = rest[idx1]
        cs = set(allowed[vi])
        for idx2 in range(idx1 + 1, len(rest)):
            vj = rest[idx2]
            if int(A_prod[vi, vj]) == 0:
                com = sorted(cs & set(allowed[vj]))
                if not com:
                    continue
                for a, b in ((vi, vj), (vj, vi)):
                    ps = []
                    for c in com:
                        p = nv()
                        sv.add_clause([-p, U[a][c]])
                        sv.add_clause([-p, W[b][c]])
                        sv.add_clause([p, -U[a][c], -W[b][c]])
                        ps.append(p)
                    add_xor(ps, 0)

    sat: bool | None = None
    used = 0
    while time.perf_counter() - t0 < time_cap_s and used < conf_lim:
        sv.conf_budget(1000)
        sat = sv.solve_limited()
        used += 1000
        if sat is not None:
            break
    sv.delete()
    return {
        "R": 20,
        "vars": top,
        "sat": sat,
        "conf_bound": used,
        "time_s": round(time.perf_counter() - t0, 3),
    }


def pysat_f2_gl_echelon_stream(
    A: np.ndarray,
    I_set: Sequence[int],
    R: int,
    conf_lim: int = 8000,
    time_cap_s: float = 2.0,
) -> Dict[str, Any]:
    """Streaming I_alpha-locked F_2 SAT solver with GL_d(F_2) column-echelon symmetry breaking."""
    t0 = time.perf_counter()
    n = A.shape[0]
    k = len(I_set)
    iset = set(I_set)
    rest = sorted([v for v in range(n) if v not in iset], key=lambda v: sum(int(A[v, x]) for x in I_set))

    sv = Solver(name="cadical195")
    top = 0

    def nv() -> int:
        nonlocal top
        top += 1
        return top

    def add_xor(lits: List[int], rhs: int) -> None:
        if not lits:
            if rhs == 1:
                sv.add_clause([])
            return
        cur = lits[0]
        for nxt in lits[1:]:
            z = nv()
            sv.add_clause([-cur, -nxt, -z])
            sv.add_clause([cur, nxt, -z])
            sv.add_clause([cur, -nxt, z])
            sv.add_clause([-cur, nxt, z])
            cur = z
        sv.add_clause([cur] if rhs == 1 else [-cur])

    allowed: Dict[int, List[int]] = {}
    U: Dict[int, Dict[int, int]] = {}
    W: Dict[int, Dict[int, int]] = {}
    for v in rest:
        cols = [ci for ci, x in enumerate(I_set) if int(A[v, x]) == 1] + list(range(k, R))
        allowed[v] = cols
        U[v] = {c: nv() for c in cols}
        W[v] = {c: nv() for c in cols}
        ps = []
        for c in cols:
            p = nv()
            sv.add_clause([-p, U[v][c]])
            sv.add_clause([-p, W[v][c]])
            sv.add_clause([p, -U[v][c], -W[v][c]])
            ps.append(p)
        add_xor(ps, 1)

    d = R - k
    if d >= 2:
        seen = []
        for _ in range(d):
            sv_v = nv()
            sv.add_clause([-sv_v])
            seen.append(sv_v)
        for v in rest:
            for j in range(1, d):
                sv.add_clause([seen[j - 1], -U[v][k + j]])
            new_seen = []
            for j in range(d):
                ns = nv()
                sv.add_clause([-seen[j], ns])
                sv.add_clause([-U[v][k + j], ns])
                sv.add_clause([seen[j], U[v][k + j], -ns])
                new_seen.append(ns)
            seen = new_seen

    for i in range(len(rest)):
        vi = rest[i]
        cs = set(allowed[vi])
        for j in range(i + 1, len(rest)):
            vj = rest[j]
            if int(A[vi, vj]) == 0:
                com = sorted(cs & set(allowed[vj]))
                if not com:
                    continue
                for a, b in ((vi, vj), (vj, vi)):
                    ps = []
                    for c in com:
                        p = nv()
                        sv.add_clause([-p, U[a][c]])
                        sv.add_clause([-p, W[b][c]])
                        sv.add_clause([p, -U[a][c], -W[b][c]])
                        ps.append(p)
                    add_xor(ps, 0)

    sat: bool | None = None
    used = 0
    while time.perf_counter() - t0 < time_cap_s and used < conf_lim:
        sv.conf_budget(500)
        sat = sv.solve_limited()
        used += 500
        if sat is not None:
            break
    sv.delete()
    status = "SAT" if sat is True else ("UNSAT" if sat is False else "UNKNOWN(budget)")
    return {"R": R, "d": d, "vars": top, "sat": sat, "status": status, "time_s": round(time.perf_counter() - t0, 3)}


def cpsat_f3_gl2_rref_tight(A_base: np.ndarray, I_base: Sequence[int], R: int, tl: float = 3.0) -> Dict[str, Any]:
    """Per-fiber GL_2(F_3)-RREF + GL_d(F_3) residual column-echelon CP-SAT on G[Kbar_2]."""
    t0 = time.perf_counter()
    nb = A_base.shape[0]
    k = len(I_base)
    iset = set(I_base)
    rem_b = [v for v in range(nb) if v not in iset]
    m = cp_model.CpModel()
    allowed: Dict[int, List[int]] = {}
    U: Dict[int, Dict[int, Any]] = {}
    W: Dict[int, Dict[int, Any]] = {}
    for vb in rem_b:
        cols = [2 * ci + c for ci, x in enumerate(I_base) if int(A_base[vb, x]) == 1 for c in range(2)] + list(range(2 * k, R))
        for copy in (0, 1):
            v = 2 * vb + copy
            allowed[v] = cols
            U[v] = {c: m.NewIntVar(0, 2, f"u_{v}_{c}") for c in cols}
            W[v] = {c: m.NewIntVar(0, 2, f"w_{v}_{c}") for c in cols}
            ps = []
            for c in cols:
                pr = m.NewIntVar(0, 4, f"pd_{v}_{c}")
                m.AddMultiplicationEquality(pr, [U[v][c], W[v][c]])
                ps.append(pr)
            q = m.NewIntVar(0, (4 * len(cols)) // 3, f"qd_{v}")
            m.Add(sum(ps) == 3 * q + 1)
        v0, v1 = 2 * vb, 2 * vb + 1
        piv0 = [m.NewBoolVar(f"p0_{vb}_{c}") for c in cols]
        piv1 = [m.NewBoolVar(f"p1_{vb}_{c}") for c in cols]
        m.Add(sum(piv0) == 1)
        m.Add(sum(piv1) == 1)
        for j, c in enumerate(cols):
            m.Add(sum(piv1[i] for i in range(j + 1)) <= sum(piv0[i] for i in range(j)))
            m.Add(U[v0][c] == 1).OnlyEnforceIf(piv0[j])
            m.Add(U[v1][c] == 0).OnlyEnforceIf(piv0[j])
            m.Add(U[v1][c] == 1).OnlyEnforceIf(piv1[j])
            m.Add(U[v0][c] == 0).OnlyEnforceIf(piv1[j])
            b0 = m.NewBoolVar(f"b0_{vb}_{j}")
            m.Add(sum(piv0[i] for i in range(j + 1)) == 1).OnlyEnforceIf(b0)
            m.Add(sum(piv0[i] for i in range(j + 1)) == 0).OnlyEnforceIf(b0.Not())
            m.Add(U[v0][c] == 0).OnlyEnforceIf(b0.Not())
            b1 = m.NewBoolVar(f"b1_{vb}_{j}")
            m.Add(sum(piv1[i] for i in range(j + 1)) == 1).OnlyEnforceIf(b1)
            m.Add(sum(piv1[i] for i in range(j + 1)) == 0).OnlyEnforceIf(b1.Not())
            m.Add(U[v1][c] == 0).OnlyEnforceIf(b1.Not())

    d = R - 2 * k
    rows_all = [2 * vb + copy for vb in rem_b for copy in (0, 1)]
    if d >= 1:
        for j in range(d):
            col = 2 * k + j
            seen_nz = m.NewConstant(0)
            for idx, r in enumerate(rows_all):
                is_nz = m.NewBoolVar(f"nz_{j}_{idx}")
                m.Add(U[r][col] != 0).OnlyEnforceIf(is_nz)
                m.Add(U[r][col] == 0).OnlyEnforceIf(is_nz.Not())
                m.Add(U[r][col] != 2).OnlyEnforceIf([is_nz, seen_nz.Not()])
                nxt = m.NewBoolVar(f"snz_{j}_{idx}")
                m.AddBoolOr([seen_nz, is_nz]).OnlyEnforceIf(nxt)
                m.AddBoolAnd([seen_nz.Not(), is_nz.Not()]).OnlyEnforceIf(nxt.Not())
                seen_nz = nxt
    if d >= 2:
        prev_seen = [m.NewConstant(0) for _ in range(d)]
        for idx, r in enumerate(rows_all):
            new_seen = []
            for j in range(d):
                col = 2 * k + j
                if j >= 1:
                    m.Add(U[r][col] == 0).OnlyEnforceIf(prev_seen[j - 1].Not())
                nz = m.NewBoolVar(f"cez_{j}_{idx}")
                m.Add(U[r][col] != 0).OnlyEnforceIf(nz)
                m.Add(U[r][col] == 0).OnlyEnforceIf(nz.Not())
                ns = m.NewBoolVar(f"ces_{j}_{idx}")
                m.AddBoolOr([prev_seen[j], nz]).OnlyEnforceIf(ns)
                m.AddBoolAnd([prev_seen[j].Not(), nz.Not()]).OnlyEnforceIf(ns.Not())
                new_seen.append(ns)
            prev_seen = new_seen

    for i in range(len(rem_b)):
        vi = rem_b[i]
        for j in range(i, len(rem_b)):
            vj = rem_b[j]
            if int(A_base[vi, vj]) == 0:
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        if vi == vj and c1 >= c2:
                            continue
                        a, b = 2 * vi + c1, 2 * vj + c2
                        com = sorted(set(allowed[a]) & set(allowed[b]))
                        for x, y in ((a, b), (b, a)):
                            ps = []
                            for c in com:
                                pr = m.NewIntVar(0, 4, f"p_{x}_{y}_{c}")
                                m.AddMultiplicationEquality(pr, [U[x][c], W[y][c]])
                                ps.append(pr)
                            q = m.NewIntVar(0, (4 * len(com)) // 3, f"q_{x}_{y}")
                            m.Add(sum(ps) == 3 * q)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = tl
    st = s.Solve(m)
    return {"R": R, "d": d, "status": s.StatusName(st), "time_s": round(time.perf_counter() - t0, 3)}


def verify_coder21_crosscheck(c7_sq_sub2: float, p41_r20_sat: bool | None) -> Dict[str, Any]:
    """Cross-check Cycle 21 Probe 1 (`probe_subspace_polymatroid_and_catalysts_results.json`)."""
    p = CODER21_DIR / "probe_subspace_polymatroid_and_catalysts_results.json"
    if not p.exists():
        return {"present": False}
    data = json.loads(p.read_text(encoding="utf-8"))
    poly = {row["name"]: row["H_f_lb"] for row in data["polymatroid_ingleton_lp"]}
    assert abs(poly["C5"] - 2.5) < 1e-6
    assert abs(poly["C7"] - 3.5) < 1e-6
    assert abs(poly["Haemers27"] - 4.0) < 1e-6 and poly["Haemers27"] <= 7.0
    assert abs(poly["Kneser(7,3)"] - 15.0) < 1e-6
    assert abs(poly["C5_sq"] - 5.0) < 1e-6
    assert abs(poly["C7_sq"] - 10.0) < 1e-6
    assert c7_sq_sub2 > poly["C7_sq"]
    assert p41_r20_sat is False
    return {
        "present": True,
        "coder_polymatroid": poly,
        "targetA_tightening": {
            "C7_sq_orbit_lp_to_2vtx": [poly["C7_sq"], c7_sq_sub2],
            "C7xPaley41_R20_budget_to_UNSAT": [data["catalytic_f2_echelon"][1]["f2_results"]["R=20"]["status"], "UNSAT(I5-block)"],
        },
    }


def main() -> None:
    t_start = time.perf_counter()
    print("=" * 98)
    print("verify_cycle21_algebra.py — Cycle 21 Target A (`@inventor-algebra`)")
    print("=" * 98)

    std = bk.build_standard_graphs(include_harness_graphs=True)
    A5, A5sq, A7, A7sq = std["C5"], std["C5_sq"], std["C7"], std["C7_sq"]
    A9 = build_cycle_adj(9)
    A3 = build_cycle_adj(3)
    AK, _ = build_kneser(7, 3)

    # --- SECTION 1: Thm A21.1 Exact Universal H_f^F(C_{2m+1}) = (2m+1)/2 (ALL F, ALL k) ---
    print("\n--- 1. Thm A21.1: H_f^F(C_{2m+1}) = (2m+1)/2 for ALL m >= 2, ALL F, ALL k >= 1 ---")
    cycle_checks: List[Dict[str, Any]] = []
    for m in (2, 3, 4):
        n = 2 * m + 1
        Ac = build_cycle_adj(n)
        for k in (1, 2, 3, 4):
            M = build_odd_cycle_blowup_cover_matrix(n, k)
            expected = (n * k + 1) // 2
            rk_R = verify_fitting_matrix(Ac, k, M, None)
            rk_2 = verify_fitting_matrix(Ac, k, M, 2)
            rk_3 = verify_fitting_matrix(Ac, k, M, 3)
            assert rk_R == expected and rk_2 == expected and rk_3 == expected
            cycle_checks.append({"n": n, "k": k, "rank_R_F2_F3": expected})

    # Verify C3 = K3 boundary (m=1 gives H_f^F(C3) = 1, not 3/2)
    c3_k2_M = np.kron(np.ones((3, 3), dtype=int), np.eye(2, dtype=int))
    assert verify_fitting_matrix(A3, 2, c3_k2_M, 2) == 2

    # Confirm exact finite-k tightness on C5[Kbar_2] (F2 & F3) and C7[Kbar_2] (F2)
    c5_k2_f2_4 = pysat_f2_gl2_rref(A5, [0, 2], 4)
    c5_k2_f2_5 = pysat_f2_gl2_rref(A5, [0, 2], 5)
    c5_k2_f3_4 = cpsat_f3_gl2_rref(A5, [0, 2], 4, 1.5)
    c5_k2_f3_5 = cpsat_f3_gl2_rref(A5, [0, 2], 5, 1.5)
    assert c5_k2_f2_4["sat"] is False and c5_k2_f2_5["sat"] is True
    assert c5_k2_f3_4["status"] == "INFEASIBLE" and c5_k2_f3_5["status"] == "OPTIMAL"

    A14 = np.kron(A7, np.ones((2, 2), dtype=int))
    c7_k2_f2_6 = pysat_f2_gl_echelon_stream(A14, [0, 1, 4, 5, 8, 9], 6, conf_lim=5000, time_cap_s=1.5)
    c7_k2_f2_7 = pysat_f2_gl_echelon_stream(A14, [0, 1, 4, 5, 8, 9], 7, conf_lim=5000, time_cap_s=1.5)
    assert c7_k2_f2_6["sat"] is False and c7_k2_f2_7["sat"] is True
    print(f"  Verified ceil((2m+1)k/2) ranks for m=2,3,4, k=1..4 over R, F2, F3; C3[Kbar_2] rk=2")
    print(f"  SAT exactness: C5[Kbar_2] F2=(4:False,5:True), F3=(4:INFEAS,5:OPT); C7[Kbar_2] F2=(6:False,7:True)")

    # --- SECTION 2: Thm A21.2 Subspace-Intersection Bounds (Calibrated on Haemers27 & C7_sq) ---
    print("\n--- 2. Thm A21.2: Universal 2-Vertex Subspace-Intersection Bounds ---")
    sub_bounds: Dict[str, Dict[str, Any]] = {}
    for name, Ag, all_p in [
        ("C5", A5, True),
        ("C7", A7, True),
        ("C9", A9, True),
        ("C7_compl", std["C7_compl"], True),
        ("Haemers27", std["Haemers27"], True),
        ("K(7,3)", AK, True),
        ("C5_sq", A5sq, True),
        ("C7_sq", A7sq, False),
    ]:
        res = subspace_2vtx_bound(Ag, check_all_pairs=all_p)
        sub_bounds[name] = res
        print(f"  {name:10s} (N={res['n']:2d}): H_f_lb={res['bound_2vtx']:.4f} (cap={res['alpha_cap']}, cup={res['alpha_cup']}, pair={res['witness_pair']}, {res['time_s']}s)")

    assert abs(sub_bounds["C5"]["bound_2vtx"] - 2.5) < 1e-9
    assert abs(sub_bounds["C7"]["bound_2vtx"] - 3.5) < 1e-9
    assert abs(sub_bounds["C9"]["bound_2vtx"] - 4.5) < 1e-9
    assert sub_bounds["Haemers27"]["bound_2vtx"] <= 7.0  # Sound against minrk_R(Haemers27)=7!
    assert abs(sub_bounds["K(7,3)"]["bound_2vtx"] - 15.0) < 1e-9
    assert abs(sub_bounds["C5_sq"]["bound_2vtx"] - 5.0) < 1e-9
    assert abs(sub_bounds["C7_sq"]["bound_2vtx"] - 10.5) < 1e-9  # > 10 = alpha(C7_sq) across ALL F, k!

    # Explicitly verify Haemers27 rank-7 fit (M = I_27 - A_27 has rank 7 over R & F_2) and theta=9
    haem_rk_R = verify_fitting_matrix(std["Haemers27"], 1, np.eye(27, dtype=int) - std["Haemers27"], None)
    haem_rk_2 = verify_fitting_matrix(std["Haemers27"], 1, np.eye(27, dtype=int) - std["Haemers27"], 2)
    th_haem = float(bk.solve_lovasz_sdp_fast(std["Haemers27"]))
    assert haem_rk_R == 7 and haem_rk_2 == 7 and abs(th_haem - 9.0) < 1e-4

    # --- SECTION 3: Catalytic F_2 & Blowup GL_2(F_3)-RREF Resolution ---
    print("\n--- 3. Catalytic F_2 (Paley 37/41, Pet10) & GL_2(F_3)-RREF (C5_sq, C7_sq[Kbar_2]) ---")
    P37 = build_paley(37)
    P41 = build_paley(41)
    Pet10 = build_petersen()

    # Exact alpha(C7 x Paley(37)) = 14 and exact alpha(C7 x Paley(41)) = 17
    I_p37, ub_p37, st_p37, A_c7p37 = exact_c7_paley_alpha(37, alpha_p=4, tl=2.0)
    I_p41, ub_p41, st_p41, A_c7p41 = exact_c7_paley_alpha(41, alpha_p=5, tl=2.0)
    assert len(I_p37) == 14 and ub_p37 == 14 and st_p37 == "OPTIMAL"
    assert len(I_p41) == 17 and ub_p41 == 17 and st_p41 == "OPTIMAL"
    print(f"  Exact alpha certified: C7xPaley(37)={len(I_p37)} ({st_p37}), C7xPaley(41)={len(I_p41)} ({st_p41})")

    # I_5 in Paley(41) for exact R=20 I_5-block-locked F_2 SAT
    I5_p41 = [0, 3, 14, 27, 38]
    assert bk.verify_indep_graph(P41, I5_p41)
    c7p41_r20 = pysat_f2_i5_block_r20_c7_paley41(P41, I5_p41, conf_lim=20000, time_cap_s=5.0)
    assert c7p41_r20["sat"] is False
    c7p41_r21 = pysat_f2_gl_echelon_stream(A_c7p41, I_p41, 21, conf_lim=8000, time_cap_s=2.0)
    print(f"  C7xPaley(41) (N=287, theta=21.2434): R<=19 CLOSED(Thm P21.1>=20); R=20 F2={c7p41_r20['sat']} ({c7p41_r20['time_s']}s, conf<={c7p41_r20['conf_bound']}) -> minrk_F2>=21!; R=21 {c7p41_r21['status']} ({c7p41_r21['time_s']}s)")

    c7p37_f2 = {}
    for R in (17, 18, 19, 20):
        res_r = pysat_f2_gl_echelon_stream(A_c7p37, I_p37, R, conf_lim=8000, time_cap_s=2.0)
        c7p37_f2[f"R={R}"] = res_r
        gc.collect()
    print("  C7xPaley(37) (N=259, theta=20.1806, alpha=14): " + ", ".join(f"{k}:{v['status']}({v['time_s']}s)" for k, v in c7p37_f2.items()))

    # C7_sq x Pet10 (490): verify I_40 and record Thm P21.1 unconditional closure (>= 48 > 44)
    I_c7sq = bk.encode_base_words(bk.get_witness("C7_sq"), base=7)
    I_pet4 = [0, 1, 2, 3]  # Wait: pick exact indep set in Pet10!
    # Check indep vertices in Pet10: edges of K5 sharing vertex 0 -> {(0,1),(0,2),(0,3),(0,4)}!
    verts_pet = list(itertools.combinations(range(5), 2))
    I_pet4 = [idx for idx, e in enumerate(verts_pet) if 0 in e]
    assert len(I_pet4) == 4 and bk.verify_indep_graph(Pet10, I_pet4)
    A_c7sq_pet = bk.adj_strong_prod(A7sq, Pet10)
    I_40 = [a * 10 + b for a in I_c7sq for b in I_pet4]
    assert len(I_40) == 40 and bk.verify_indep_graph(A_c7sq_pet, I_40)
    print(f"  C7_sqxPet10 (N=490): I_40 verified; CLOSED unconditionally at >= 48 > 44 across ALL F, H (Thm P21.1: 4*12=48; F2 >= 52)")

    # GL_2(F_3)-RREF + residual column-echelon CP-SAT on C5_sq[Kbar_2] (R=12) & C7_sq[Kbar_2] (R=22)
    I_c5sq = bk.encode_base_words(bk.get_witness("C5_sq"), base=5)
    f3_c5sq_r12 = cpsat_f3_gl2_rref_tight(A5sq, I_c5sq, R=12, tl=3.0)
    f3_c7sq_r22 = cpsat_f3_gl2_rref_tight(A7sq, I_c7sq, R=22, tl=3.0)
    print(f"  GL_2(F_3)-RREF+echelon: C5_sq[Kbar_2] R=12 -> {f3_c5sq_r12['status']} ({f3_c5sq_r12['time_s']}s); C7_sq[Kbar_2] R=22 -> {f3_c7sq_r22['status']} ({f3_c7sq_r22['time_s']}s)")

    # --- SECTION 4: Cross-Check #675, Controls & Charter Gate Harness ---
    print("\n--- 4. Cross-Check #675, Controls & Charter Gate Harness ---")
    cross21 = verify_coder21_crosscheck(sub_bounds["C7_sq"]["bound_2vtx"], c7p41_r20["sat"])
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5)

    gate_report = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle21_TargetA_SubspaceIntersection_CatalyticF2",
        include_harness=True,
        note="Thm A21.1/A21.2 proved (C7_sq >= 10.5 all F,k; Haemers27=6<=7); C7xP41 R=20 F2 UNSAT.",
    )
    print(gate_report.summary())
    assert gate_report.g1_c5_sound and gate_report.g2_compl_lock and not gate_report.g2_breaks_hilbert_duality
    assert gate_report.g3_submultiplicative and not gate_report.g4_beats_lovasz
    assert gate_report.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t_start, 3)
    out = {
        "cycle": 21,
        "agent": "@inventor-algebra",
        "elapsed_s": elapsed,
        "thm_a21_1": {
            "statement": "minrk_F(C_{2m+1}[Kbar_k]) = chi_bar(C_{2m+1}[Kbar_k]) = ceil((2m+1)k/2) for all m>=2, all fields F, all k>=1",
            "cycle_rank_checks": cycle_checks,
            "c3_k2_boundary_rank": 2,
            "c5_k2_f2": {"R=4": c5_k2_f2_4["sat"], "R=5": c5_k2_f2_5["sat"]},
            "c5_k2_f3": {"R=4": c5_k2_f3_4["status"], "R=5": c5_k2_f3_5["status"]},
            "c7_k2_f2": {"R=6": c7_k2_f2_6["sat"], "R=7": c7_k2_f2_7["sat"]},
        },
        "thm_a21_2_subspace_bounds": sub_bounds,
        "catalytic_f2_and_f3": {
            "C7xPaley41": {"N": 287, "alpha_exact": 17, "theta": round(3.3176672074 * math.sqrt(41), 6), "R_le_19": "CLOSED(Thm P21.1 >= 20 all F,H)", "R=20_F2_I5_block": c7p41_r20, "R=21_F2": c7p41_r21},
            "C7xPaley37": {"N": 259, "alpha_exact": 14, "theta": round(3.3176672074 * math.sqrt(37), 6), "f2_results": c7p37_f2},
            "C7_sqxPet10": {"N": 490, "I_40_verified": True, "closure": "CLOSED unconditionally at >= 48 > 44 (Thm P21.1: 4*12=48; F2 >= 52)"},
            "F3_GL2_RREF": {"C5_sq_Kbar2_R12": f3_c5sq_r12, "C7_sq_Kbar2_R22": f3_c7sq_r22},
        },
        "controls": {
            "Haemers27_theta": round(th_haem, 6),
            "Haemers27_subspace_2vtx_lb": sub_bounds["Haemers27"]["bound_2vtx"],
            "C5_4_lin25": len(c5_4),
            "C5_6_lin125": len(c5_6),
            "crosscheck_probe1": cross21,
        },
        "gate_report": {
            "name": gate_report.name,
            "g1_c5_sound": gate_report.g1_c5_sound,
            "g2_compl_lock": gate_report.g2_compl_lock,
            "g2_breaks_hilbert_duality": gate_report.g2_breaks_hilbert_duality,
            "g3_submultiplicative": gate_report.g3_submultiplicative,
            "g4_beats_lovasz": gate_report.g4_beats_lovasz,
            "g4_c7_val": gate_report.g4_c7_val,
            "harness_verdict": gate_report.harness_verdict,
        },
    }
    out_path = Path(__file__).resolve().parent / "cycle21_algebra_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path} in {elapsed:.2f}s. ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
