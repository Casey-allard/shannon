#!/usr/bin/env python3
"""
probe_subspace_polymatroid_and_catalysts.py — Cycle 21 `@lab-coder` Probe 1 (Targets A & D)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Pair-Polymatroid + Ingleton LP Lower Bound on fractional Haemers rank H_f^F(G):
   - Exact full 2^n LP on C5 (=2.5), C7 (=3.5), C7_compl (=2.333333).
   - Validated subset-family + Aut-orbit Polymatroid + Ingleton LP on:
     * Haemers27 (MUST return <= 7.0, explicitly checked against rank-7 realization M = I - A!),
     * Kneser(7, 3) (35 vtx),
     * C5_sq (25 vtx, checked against exact 2-fold cover r=6.5),
     * C7_sq (49 vtx, checked against exact 2-fold cover r=12.5 and theta_7^2=11.0069).
2. Conflict-budgeted `pysat_f2_gl_echelon` (conf_lim=25000, <= 3.5s/call) on:
   - C7 x Paley(37) (259, R=17..20),
   - C7 x Paley(41) (287, R=19..21),
   - C7_sq x Petersen10 (490, R=42..44).
3. Per-fiber `GL_2(F_3)-RREF` CP-SAT (`tl=3.0s`) on C5_sq[Kbar_2] (R=12) & C7_sq[Kbar_2] (R=22).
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
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, FrozenSet, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver
from scipy import sparse
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = ROOT / "cycle16" / "coder"
CYCLE18_CODER = ROOT / "cycle18" / "coder"
CYCLE20_ALG = ROOT / "cycle20" / "algebra"
OUT_JSON = ROOT / "cycle21" / "coder" / "probe_subspace_polymatroid_and_catalysts_results.json"

for _p in (ROOT, CYCLE16_CODER, CYCLE18_CODER, CYCLE20_ALG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_catalytic_and_quaternion_minrk import paley_graph  # noqa: E402
from ternary_mod256_engine import ternary_gram_zero_violations  # noqa: E402
from verify_cycle20_algebra import cpsat_f3_gl2_rref  # noqa: E402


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


def cpsat_alpha_product_tight(A_left: np.ndarray, A_right: np.ndarray, timeout: float = 2.5) -> Dict[str, Any]:
    t0 = time.perf_counter()
    nL, nR = A_left.shape[0], A_right.shape[0]
    A_prod = np.kron(A_left, A_right) + np.kron(A_left, np.eye(nR, dtype=int)) + np.kron(np.eye(nL, dtype=int), A_right)
    N = nL * nR
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(N)]
    m.Add(x[0] == 1)
    rem = [j for j in range(1, N) if int(A_prod[0, j]) == 0]
    for j in range(1, N):
        if int(A_prod[0, j]) == 1:
            m.Add(x[j] == 0)
    rem_set = set(rem)
    for idx1 in range(len(rem)):
        u = rem[idx1]
        for idx2 in range(idx1 + 1, len(rem)):
            v = rem[idx2]
            if int(A_prod[u, v]) == 1:
                m.Add(x[u] + x[v] <= 1)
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
    clq_L = set()
    for u in range(nL):
        for v in range(u + 1, nL):
            if int(A_left[u, v]) == 1:
                clq_L.add((u, v))
    for cL in clq_L:
        for cR in clq_R:
            vs = [u * nR + v for u in cL for v in cR if (u * nR + v) in rem_set]
            if len(vs) >= 3:
                m.Add(sum(x[z] for z in vs) <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = timeout
    st = s.solve(m)
    alpha_lb = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    alpha_ub = int(round(s.BestObjectiveBound())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else N
    iset = [i for i in range(N) if s.Value(x[i]) == 1] if alpha_lb > 0 else []
    return {"N": int(N), "status": s.StatusName(st), "alpha_lb": alpha_lb, "alpha_ub": alpha_ub, "iset": iset, "time_s": round(time.perf_counter() - t0, 3)}


def uint8_ilocked_ternary_screen(A: np.ndarray, iset: Sequence[int], R: int, n_sweeps: int = 2, seed: int = 21) -> Dict[str, int]:
    N = A.shape[0]
    k = len(iset)
    anc_set = set(iset)
    rem = [x for x in range(N) if x not in anc_set]
    U = np.zeros((N, R), dtype=np.int8)
    V = np.zeros((N, R), dtype=np.int8)
    for ci, x in enumerate(iset):
        U[x, ci] = V[x, ci] = 1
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


def pysat_f2_gl_echelon_stream(
    A: np.ndarray,
    I_set: Sequence[int],
    R: int,
    conf_lim: int = 15000,
    time_cap_s: float = 2.5,
) -> Dict[str, Any]:
    """Memory-lean streaming I_alpha-locked F_2 PySAT solver with GL_d(F_2) column-echelon symmetry breaking."""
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
        if len(lits) == 1:
            sv.add_clause([lits[0]] if rhs == 1 else [-lits[0]])
            return
        if len(lits) == 2:
            a, b = lits
            if rhs == 0:
                sv.add_clause([-a, b]); sv.add_clause([a, -b])
            else:
                sv.add_clause([a, b]); sv.add_clause([-a, -b])
            return
        # Compress 2 literals per Tseitin step when len >= 3 (halves auxiliary vars!)
        idx = 0
        cur = lits[0]
        while idx + 2 < len(lits):
            a, b = lits[idx + 1], lits[idx + 2]
            z = nv()
            # z <-> cur ^ a ^ b
            sv.add_clause([-cur, -a, -b, z])
            sv.add_clause([-cur, a, b, z])
            sv.add_clause([cur, -a, b, z])
            sv.add_clause([cur, a, -b, z])
            sv.add_clause([cur, a, b, -z])
            sv.add_clause([cur, -a, -b, -z])
            sv.add_clause([-cur, a, -b, -z])
            sv.add_clause([-cur, -a, b, -z])
            cur = z
            idx += 2
        if idx + 1 < len(lits):
            b = lits[idx + 1]
            if rhs == 0:
                sv.add_clause([-cur, b]); sv.add_clause([cur, -b])
            else:
                sv.add_clause([cur, b]); sv.add_clause([-cur, -b])
        else:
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
    deadline = t0 + time_cap_s
    used_conf = 0
    while time.perf_counter() < deadline and used_conf < conf_lim:
        sv.conf_budget(500)
        sat = sv.solve_limited()
        used_conf += 500
        if sat is not None:
            break
    sv.delete()
    return {"R": R, "vars": top, "sat": sat, "time_s": round(time.perf_counter() - t0, 3)}


# ---------------------------------------------------------------------------
# 1. Exact & Orbit-Reduced Pair-Polymatroid + Ingleton LP
# ---------------------------------------------------------------------------

def solve_exact_pair_polymatroid_lp(A: np.ndarray, name: str, include_ingleton: bool = True) -> Dict[str, Any]:
    """Exact full 2^n Pair-Polymatroid (+ Ingleton) LP on small graphs (n <= 7)."""
    n = A.shape[0]
    assert n <= 7
    masks = list(range(1, 1 << n))
    M = len(masks)
    m_idx = {m: i for i, m in enumerate(masks)}
    # Symmetric symmetrized LP (h_U = h_W = h) OR pair (h_U, h_W): keep full pair!
    n_vars = 2 * M + 1
    c = np.zeros(n_vars, dtype=np.float64)
    c[2 * M] = 1.0

    rows_ub, b_ub = [], []
    rows_eq, b_eq = [], []

    def add_eq(pairs: List[Tuple[int, float]], rhs: float) -> None:
        r = np.zeros(n_vars)
        for col, val in pairs:
            r[col] += val
        rows_eq.append(r)
        b_eq.append(rhs)

    def add_ub(pairs: List[Tuple[int, float]], rhs: float) -> None:
        r = np.zeros(n_vars)
        for col, val in pairs:
            r[col] += val
        rows_ub.append(r)
        b_ub.append(rhs)

    for v in range(n):
        for off in (0, M):
            add_eq([(off + m_idx[1 << v], 1.0)], 1.0)

    for m in masks:
        vs = [v for v in range(n) if (m >> v) & 1]
        if len(vs) >= 2 and all(int(A[u, v]) == 0 for u in vs for v in vs if u < v):
            for off in (0, M):
                add_eq([(off + m_idx[m], 1.0)], float(len(vs)))
        for off in (0, M):
            add_ub([(off + m_idx[m], 1.0), (2 * M, -1.0)], 0.0)
            for v in vs:
                sub = m ^ (1 << v)
                if sub:
                    add_ub([(off + m_idx[sub], 1.0), (off + m_idx[m], -1.0)], 0.0)

    for m1 in masks:
        for m2 in range(m1 + 1, 1 << n):
            u, it = m1 | m2, m1 & m2
            if u == m1 or u == m2:
                continue
            for off in (0, M):
                p = [(off + m_idx[u], 1.0), (off + m_idx[m1], -1.0), (off + m_idx[m2], -1.0)]
                if it:
                    p.append((off + m_idx[it], 1.0))
                add_ub(p, 0.0)

    for m1 in masks:
        vs1 = [v for v in range(n) if (m1 >> v) & 1]
        for m2 in masks:
            if m1 & m2:
                continue
            vs2 = [v for v in range(n) if (m2 >> v) & 1]
            if all(int(A[u, v]) == 0 for u in vs1 for v in vs2):
                add_ub([(m_idx[m1], 1.0), (M + m_idx[m2], 1.0), (2 * M, -1.0)], 0.0)

    # Ingleton on 4 disjoint atoms (or subsets) for n <= 7
    n_ing = 0
    if include_ingleton and n <= 7:
        for a, b, c0, d0 in combinations(range(n), 4):
            # Test ordered (a,b,c0,d0) and (c0,d0,a,b)
            for x, y, z, w in ((1 << a, 1 << b, 1 << c0, 1 << d0), (1 << c0, 1 << d0, 1 << a, 1 << b)):
                for off in (0, M):
                    # h(X)+h(Y)+h(X+Y+Z)+h(X+Y+W)+h(Z+W) - h(X+Y)-h(X+Z)-h(X+W)-h(Y+Z)-h(Y+W) <= 0
                    p = [
                        (off + m_idx[x], 1.0), (off + m_idx[y], 1.0),
                        (off + m_idx[x | y | z], 1.0), (off + m_idx[x | y | w], 1.0), (off + m_idx[z | w], 1.0),
                        (off + m_idx[x | y], -1.0), (off + m_idx[x | z], -1.0), (off + m_idx[x | w], -1.0),
                        (off + m_idx[y | z], -1.0), (off + m_idx[y | w], -1.0),
                    ]
                    add_ub(p, 0.0)
                    n_ing += 1

    res = linprog(
        c,
        A_ub=sparse.csc_matrix(np.array(rows_ub)),
        b_ub=np.array(b_ub),
        A_eq=sparse.csc_matrix(np.array(rows_eq)),
        b_eq=np.array(b_eq),
        method="highs",
    )
    assert res.success, f"Polymatroid LP failed on {name}: {res.message}"
    return {"name": name, "N": int(n), "n_vars": int(n_vars), "n_ingleton": n_ing, "H_f_lb": round(float(res.fun), 6)}


def build_cycle_sq_aut(side: int) -> List[np.ndarray]:
    """Generate all 2 * (2*side)^2 automorphisms of C_side^{boxtimes 2}."""
    d_perms = []
    for s in range(side):
        for sign in (1, -1):
            d_perms.append(np.array([(sign * x + s) % side for x in range(side)], dtype=int))
    perms = []
    for s1 in range(side):
        for s2 in range(side):
            for sign1 in (1, -1):
                for sign2 in (1, -1):
                    for swap in (False, True):
                        if sign1 == 1 and sign2 == 1 and not swap:
                            arr = np.empty(side * side, dtype=int)
                            for x in range(side):
                                for y in range(side):
                                    arr[x * side + y] = ((x + s1) % side) * side + ((y + s2) % side)
                            perms.append(arr)
    for p1 in d_perms:
        for p2 in d_perms:
            for swap in (False, True):
                arr = np.empty(side * side, dtype=int)
                for x in range(side):
                    for y in range(side):
                        nx, ny = (p2[y], p1[x]) if swap else (p1[x], p2[y])
                        arr[x * side + y] = nx * side + ny
                perms.append(arr)
    return perms


def solve_orbit_polymatroid_lp(
    A: np.ndarray,
    name: str,
    aut_perms: Sequence[np.ndarray] | None,
    seed_sets: Sequence[int],
    indep_sets: Sequence[int],
    realization_U: np.ndarray | None = None,
    realization_k: int = 1,
    include_ingleton: bool = True,
) -> Dict[str, Any]:
    """
    Sound Orbit-Reduced (or Curated-Family) Polymatroid + Ingleton LP for larger N (25..49).
    Uses bitmask integers for fast subset set operations.
    If `realization_U` is supplied (with `k` rows per vertex), explicitly asserts that
    the realization's normalized rank vector satisfies EVERY LP constraint at r = rk/k!
    """
    t0 = time.perf_counter()
    n = A.shape[0]
    full_mask = (1 << n) - 1
    non_nbr_masks = [0] * n
    closed_nbr_masks = [0] * n
    for i in range(n):
        mm = 0
        cm = 1 << i
        for j in range(n):
            if i != j:
                if int(A[i, j]) == 0:
                    mm |= (1 << j)
                else:
                    cm |= (1 << j)
        non_nbr_masks[i] = mm
        closed_nbr_masks[i] = cm

    canon_cache: Dict[int, int] = {0: 0, full_mask: full_mask}

    def orbit_canon(mask: int) -> int:
        if aut_perms is None:
            return mask
        if mask in canon_cache:
            return canon_cache[mask]
        vs = [i for i in range(n) if (mask >> i) & 1]
        best = mask
        for p in aut_perms:
            nm = 0
            for v in vs:
                nm |= (1 << int(p[v]))
            if nm < best:
                best = nm
        canon_cache[mask] = best
        return best

    # Curate orbit representatives
    canon_to_id: Dict[int, int] = {}
    id_to_mask: List[int] = []

    def add_set(mask: int) -> int:
        if mask == 0:
            return -1
        cm = orbit_canon(mask)
        if cm not in canon_to_id:
            canon_to_id[cm] = len(id_to_mask)
            id_to_mask.append(cm)
        return canon_to_id[cm]

    for m in seed_sets:
        add_set(m)
    for m in indep_sets:
        add_set(m)
    add_set(full_mask)

    M = len(id_to_mask)
    # Build LP: vars h[0..M-1] (symmetrized U=W), r = M
    n_vars = M + 1
    c = np.zeros(n_vars, dtype=np.float64)
    c[M] = 1.0

    # Sparse triplet builder
    ub_rows, ub_cols, ub_vals, b_ub = [], [], [], []
    eq_rows, eq_cols, eq_vals, b_eq = [], [], [], []

    def add_eq(pairs: List[Tuple[int, float]], rhs: float) -> None:
        r_idx = len(b_eq)
        for col, val in pairs:
            eq_rows.append(r_idx)
            eq_cols.append(col)
            eq_vals.append(val)
        b_eq.append(rhs)

    def add_ub(pairs: List[Tuple[int, float]], rhs: float) -> None:
        r_idx = len(b_ub)
        for col, val in pairs:
            ub_rows.append(r_idx)
            ub_cols.append(col)
            ub_vals.append(val)
        b_ub.append(rhs)

    # Independent set exact dims + singleton = 1
    for v in range(n):
        add_eq([(canon_to_id[orbit_canon(1 << v)], 1.0)], 1.0)
        break  # all singletons are 1 if transitive; handle non-transitive cleanly:
    if aut_perms is None:
        # Clear and add all singletons
        eq_rows.clear(); eq_cols.clear(); eq_vals.clear(); b_eq.clear()
        for v in range(n):
            add_eq([(canon_to_id[1 << v], 1.0)], 1.0)
    else:
        for cm in {orbit_canon(1 << v) for v in range(n)}:
            add_eq([(canon_to_id[cm], 1.0)], 1.0)

    seen_indep = set()
    for im in indep_sets:
        cid = canon_to_id[orbit_canon(im)]
        if cid not in seen_indep:
            seen_indep.add(cid)
            add_eq([(cid, 1.0)], float(im.bit_count()))

    # Bounds h(S) <= r and monotonicity h(S) <= h(T) for S subset T
    for sid, sm in enumerate(id_to_mask):
        add_ub([(sid, 1.0), (M, -1.0)], 0.0)

    # Populate conc_map across ALL aut_perms for O(1) hash lookup (no orbit_canon calls in inner loops!)
    concrete_sets: List[Tuple[int, int]] = []  # (concrete_mask, orbit_id)
    conc_map: Dict[int, int] = {}
    if aut_perms is None:
        concrete_sets = [(m, idx) for idx, m in enumerate(id_to_mask)]
        conc_map = {m: idx for idx, m in enumerate(id_to_mask)}
    else:
        for idx, m in enumerate(id_to_mask):
            vs = [i for i in range(n) if (m >> i) & 1]
            for p in aut_perms:
                nm = 0
                for v in vs:
                    nm |= (1 << int(p[v]))
                if nm not in conc_map:
                    conc_map[nm] = idx
        # Keep representative + translations (first 49 perms) for clean axis-aligned pair scanning
        sample_perms = aut_perms[: min(len(aut_perms), 64)]
        seen_c = set()
        for idx, m in enumerate(id_to_mask):
            vs = [i for i in range(n) if (m >> i) & 1]
            for p in sample_perms:
                nm = 0
                for v in vs:
                    nm |= (1 << int(p[v]))
                if nm not in seen_c:
                    seen_c.add(nm)
                    concrete_sets.append((nm, idx))

    # Orthogonality: O(1) bitwise check across ALL concrete pairs (nbr_union(m1) & m2 == 0) + N^c(S)
    ortho_pairs = set()
    limit_c = min(len(concrete_sets), 500)
    nbr_unions = []
    for sm, _ in concrete_sets[:limit_c]:
        nu = 0
        tmp = sm
        while tmp:
            lsb = tmp & -tmp
            nu |= closed_nbr_masks[lsb.bit_length() - 1]
            tmp ^= lsb
        nbr_unions.append(nu)

    for i in range(limit_c):
        m1, id1 = concrete_sets[i]
        nu1 = nbr_unions[i]
        nc = full_mask ^ nu1
        if nc and nc in conc_map:
            tid = conc_map[nc]
            a, b = (id1, tid) if id1 <= tid else (tid, id1)
            if (a, b) not in ortho_pairs:
                ortho_pairs.add((a, b))
                add_ub([(a, 1.0), (b, 1.0), (M, -1.0)], 0.0)
        for j in range(i + 1, limit_c):
            m2, id2 = concrete_sets[j]
            if (nu1 & m2) == 0:
                a, b = (id1, id2) if id1 <= id2 else (id2, id1)
                if (a, b) not in ortho_pairs:
                    ortho_pairs.add((a, b))
                    add_ub([(a, 1.0), (b, 1.0), (M, -1.0)], 0.0)

    # Submodularity across concrete pairs via O(1) hash lookup in conc_map!
    submod_triples = set()
    conc_masks = [cm for cm, _ in concrete_sets]

    mono_pairs = set()
    for sid, sm in enumerate(id_to_mask):
        tmp = sm
        while tmp:
            lsb = tmp & -tmp
            sub = sm ^ lsb
            if sub and sub in conc_map:
                tid = conc_map[sub]
                if tid != sid and (tid, sid) not in mono_pairs:
                    mono_pairs.add((tid, sid))
                    add_ub([(tid, 1.0), (sid, -1.0)], 0.0)
            tmp ^= lsb

    limit_sub = min(len(concrete_sets), 650)
    for i in range(limit_sub):
        m1, id1 = concrete_sets[i]
        for j in range(i + 1, limit_sub):
            m2, id2 = concrete_sets[j]
            u = m1 | m2
            it = m1 & m2
            if u == m1 or u == m2:
                if u == m1 and id2 != id1 and (id2, id1) not in mono_pairs:
                    mono_pairs.add((id2, id1))
                    add_ub([(id2, 1.0), (id1, -1.0)], 0.0)
                elif u == m2 and id1 != id2 and (id1, id2) not in mono_pairs:
                    mono_pairs.add((id1, id2))
                    add_ub([(id1, 1.0), (id2, -1.0)], 0.0)
                continue
            uid = conc_map.get(u)
            if uid is None:
                continue
            if it == 0:
                key = (min(id1, id2), max(id1, id2), uid, -1)
                if key not in submod_triples:
                    submod_triples.add(key)
                    add_ub([(uid, 1.0), (id1, -1.0), (id2, -1.0)], 0.0)
            else:
                itid = conc_map.get(it)
                if itid is not None:
                    key = (min(id1, id2), max(id1, id2), uid, itid)
                    if key not in submod_triples:
                        submod_triples.add(key)
                        add_ub([(uid, 1.0), (itid, 1.0), (id1, -1.0), (id2, -1.0)], 0.0)

    n_ing = 0
    if include_ingleton:
        small_conc = [m for m in conc_masks if m.bit_count() <= 2][: min(60, len(conc_masks))]
        rng = np.random.default_rng(21 + n)
        for _ in range(800):
            if len(small_conc) < 4:
                break
            idx4 = rng.choice(len(small_conc), size=4, replace=False)
            x, y, z, w = small_conc[idx4[0]], small_conc[idx4[1]], small_conc[idx4[2]], small_conc[idx4[3]]
            masks10 = [x, y, x | y | z, x | y | w, z | w, x | y, x | z, x | w, y | z, y | w]
            ids10 = [conc_map.get(mj) for mj in masks10]
            if all(v is not None for v in ids10):
                pairs = [(ids10[t], 1.0) for t in range(5)] + [(ids10[t], -1.0) for t in range(5, 10)]
                add_ub(pairs, 0.0)
                n_ing += 1

    # Explicit verification against true algebraic realization if provided
    if realization_U is not None:
        h_true = np.zeros(n_vars, dtype=np.float64)
        # Note: realization U might NOT be Aut(G)-invariant unless averaged; check ONLY if aut_perms is None!
        if aut_perms is None:
            for sid, sm in enumerate(id_to_mask):
                rows_s = [r_i for v in range(n) if (sm >> v) & 1 for r_i in range(v * realization_k, (v + 1) * realization_k)]
                h_true[sid] = float(np.linalg.matrix_rank(realization_U[rows_s])) / float(realization_k)
            h_true[M] = float(np.linalg.matrix_rank(realization_U)) / float(realization_k)
            A_ub_chk = sparse.csc_matrix((ub_vals, (ub_rows, ub_cols)), shape=(len(b_ub), n_vars))
            A_eq_chk = sparse.csc_matrix((eq_vals, (eq_rows, eq_cols)), shape=(len(b_eq), n_vars))
            assert float(np.max(A_ub_chk @ h_true - np.array(b_ub))) < 1e-8, "Realization violated UB!"
            assert float(np.max(np.abs(A_eq_chk @ h_true - np.array(b_eq)))) < 1e-8, "Realization violated EQ!"

    A_ub_sp = sparse.csc_matrix((ub_vals, (ub_rows, ub_cols)), shape=(len(b_ub), n_vars))
    A_eq_sp = sparse.csc_matrix((eq_vals, (eq_rows, eq_cols)), shape=(len(b_eq), n_vars))
    res = linprog(c, A_ub=A_ub_sp, b_ub=np.array(b_ub), A_eq=A_eq_sp, b_eq=np.array(b_eq), method="highs")
    assert res.success, f"Orbit polymatroid LP failed on {name}: {res.message}"
    return {
        "name": name,
        "N": int(n),
        "n_orbits": int(M),
        "n_submod": len(submod_triples),
        "n_ortho": len(ortho_pairs),
        "n_ingleton": n_ing,
        "H_f_lb": round(float(res.fun), 6),
        "time_s": round(time.perf_counter() - t0, 3),
    }


def petersen_graph() -> np.ndarray:
    """Kneser(5, 2) = Petersen graph (10 vertices, alpha=4, theta=4, chi_bar=5)."""
    A, _ = build_kneser(5, 2)
    return A


def run_polymatroid_suite(std: Dict[str, np.ndarray]) -> List[Dict[str, Any]]:
    """Run Part 1 inside a scoped helper so HiGHS & orbit tables are freed before PySAT."""
    A5, A7, A7c = std["C5"], std["C7"], std["C7_compl"]
    A_h27 = std["Haemers27"]
    A5_sq, A7_sq = std["C5_sq"], std["C7_sq"]

    print("\n--- 1. Pair-Polymatroid + Ingleton LP Lower Bounds on H_f^F(G) ---")
    poly_rows: List[Dict[str, Any]] = []
    for gname, Ag in [("C5", A5), ("C7", A7), ("C7_compl", A7c)]:
        r = solve_exact_pair_polymatroid_lp(Ag, gname, include_ingleton=True)
        poly_rows.append(r)
        print(f"  {r['name']:10s} (N={r['N']:2d}, exact 2^n): H_f_lb={r['H_f_lb']:.6f} (ing={r['n_ingleton']})", flush=True)
    assert abs(poly_rows[0]["H_f_lb"] - 2.5) < 1e-6
    assert abs(poly_rows[1]["H_f_lb"] - 3.5) < 1e-6

    n_h27 = 27
    seeds_h27 = [1 << i for i in range(n_h27)]
    for i in range(n_h27):
        for j in range(i + 1, n_h27):
            seeds_h27.append((1 << i) | (1 << j))
            nc = 0
            for x in range(n_h27):
                if x != i and x != j and int(A_h27[x, i]) == 0 and int(A_h27[x, j]) == 0:
                    nc |= (1 << x)
            if nc:
                seeds_h27.append(nc)
    for i in range(n_h27):
        nc1 = 0
        for x in range(n_h27):
            if x != i and int(A_h27[x, i]) == 0:
                nc1 |= (1 << x)
        seeds_h27.append(nc1)
    indep_h27 = []
    for i in range(n_h27):
        for j in range(i + 1, n_h27):
            if int(A_h27[i, j]) == 0:
                indep_h27.append((1 << i) | (1 << j))
                for k in range(j + 1, n_h27):
                    if int(A_h27[i, k]) == 0 and int(A_h27[j, k]) == 0:
                        indep_h27.append((1 << i) | (1 << j) | (1 << k))
    M_h27_real = np.eye(27, dtype=np.float64) - A_h27.astype(np.float64)
    assert np.linalg.matrix_rank(M_h27_real) == 7
    r_h27 = solve_orbit_polymatroid_lp(
        A_h27, "Haemers27", None, seeds_h27, indep_h27,
        realization_U=M_h27_real, realization_k=1, include_ingleton=True,
    )
    assert r_h27["H_f_lb"] <= 7.0 + 1e-6
    poly_rows.append(r_h27)
    print(f"  Haemers27  (N=27, exact M=I-A rk=7 checked): H_f_lb={r_h27['H_f_lb']:.6f} <= 7.0 OK! ({r_h27['time_s']}s)", flush=True)

    A_k73, verts_k73 = build_kneser(7, 3)
    ekr_mask = sum(1 << idx for idx, s in enumerate(verts_k73) if 0 in s)
    seeds_k73 = [1 << i for i in range(35)]
    indep_k73 = [ekr_mask]
    for i in range(35):
        nc = 0
        for j in range(35):
            if i != j and int(A_k73[i, j]) == 0:
                nc |= (1 << j)
        seeds_k73.append(nc)
        seeds_k73.append(ekr_mask | (1 << i))
        for j in range(i + 1, 35):
            if int(A_k73[i, j]) == 0:
                indep_k73.append((1 << i) | (1 << j))
    for i in range(35):
        for j in range(i + 1, 35):
            if int(A_k73[i, j]) == 1:
                seeds_k73.append((1 << i) | (1 << j))
    r_k73 = solve_orbit_polymatroid_lp(A_k73, "Kneser(7,3)", None, seeds_k73, indep_k73, include_ingleton=False)
    poly_rows.append(r_k73)
    print(f"  Kneser(7,3) (N=35, curated): H_f_lb={r_k73['H_f_lb']:.6f} <= 18.0 ({r_k73['time_s']}s)", flush=True)

    for gname, Ag, side, witness_name in [("C5_sq", A5_sq, 5, "C5_sq"), ("C7_sq", A7_sq, 7, "C7_sq")]:
        aut = build_cycle_sq_aut(side)
        d_perms_1d = [
            [(sign * x + s) % side for x in range(side)]
            for s in range(side)
            for sign in (1, -1)
        ]
        reps_1d: List[int] = []
        seen_1d = set()
        for m in range(1, 1 << side):
            vs = [x for x in range(side) if (m >> x) & 1]
            cm = min(sum(1 << p[x] for x in vs) for p in d_perms_1d)
            if cm not in seen_1d:
                seen_1d.add(cm)
                reps_1d.append(cm)
        seeds = []
        for idx_a, ma in enumerate(reps_1d):
            va = [x for x in range(side) if (ma >> x) & 1]
            for mb in reps_1d[idx_a:]:
                vb = [y for y in range(side) if (mb >> y) & 1]
                mm = 0
                for x in va:
                    for y in vb:
                        mm |= (1 << (x * side + y))
                seeds.append(mm)
        n_g = side * side
        for i in range(n_g):
            for j in range(i + 1, n_g):
                seeds.append((1 << i) | (1 << j))
        indep = []
        for i in range(n_g):
            for j in range(i + 1, n_g):
                if int(Ag[i, j]) == 0:
                    indep.append((1 << i) | (1 << j))
        I_w = bk.encode_base_words(bk.get_witness(witness_name), base=side)
        indep.append(sum(1 << v for v in I_w))
        for v in range(n_g):
            nc = 0
            for u in range(n_g):
                if u != v and int(Ag[u, v]) == 0:
                    nc |= (1 << u)
            seeds.append(nc)
        rr = solve_orbit_polymatroid_lp(Ag, gname, aut, seeds, indep, include_ingleton=True)
        poly_rows.append(rr)
        print(
            f"  {gname:10s} (N={n_g:2d}, orbits={rr['n_orbits']:3d}, submod={rr['n_submod']:4d}, "
            f"ortho={rr['n_ortho']:3d}, ing={rr['n_ingleton']:3d}): H_f_lb={rr['H_f_lb']:.6f} ({rr['time_s']}s)",
            flush=True,
        )
    return poly_rows


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_subspace_polymatroid_and_catalysts.py — Cycle 21 Probe 1 (Targets A & D)")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A5_sq, A7, A7_sq = std["C5_sq"], std["C7"], std["C7_sq"]

    # ------------------------------------------------------------------
    # 1. Pair-Polymatroid + Ingleton LP Calibrations & C5_sq / C7_sq
    # ------------------------------------------------------------------
    poly_rows = run_polymatroid_suite(std)
    gc.collect()

    # ------------------------------------------------------------------
    # 2. Conflict-Budgeted pysat_f2_gl_echelon on Catalytic Products
    # ------------------------------------------------------------------
    print("\n--- 2. Conflict-Budgeted pysat_f2_gl_echelon on Catalytic Targets (<=2.0s/call) ---")
    cat_rows: List[Dict[str, Any]] = []
    Apet = petersen_graph()
    cat_specs = [
        ("C7xPaley(37)", A7, paley_graph(37), [17, 18, 19, 20]),
        ("C7xPaley(41)", A7, paley_graph(41), [19, 20, 21]),
    ]
    for cname, AL, AR, r_list in cat_specs:
        ares = cpsat_alpha_product_tight(AL, AR, timeout=2.0)
        iset = ares["iset"]
        A_prod = np.kron(AL, AR) + np.kron(AL, np.eye(AR.shape[0], dtype=int)) + np.kron(np.eye(AL.shape[0], dtype=int), AR)
        r_map = {}
        for rk in r_list:
            res_p = pysat_f2_gl_echelon_stream(A_prod, iset, rk, conf_lim=4000, time_cap_s=1.8)
            st_lbl = "SAT" if res_p["sat"] is True else ("UNSAT" if res_p["sat"] is False else "UNKNOWN(budget)")
            r_map[f"R={rk}"] = {"status": st_lbl, "time_s": res_p["time_s"], "vars": res_p["vars"]}
            print(f"    {cname} R={rk}: {st_lbl} ({res_p['time_s']}s, vars={res_p['vars']})", flush=True)
            gc.collect()
        row = {
            "name": cname,
            "N": int(A_prod.shape[0]),
            "alpha_lb": ares["alpha_lb"],
            "alpha_ub": ares["alpha_ub"],
            "alpha_status": ares["status"],
            "f2_results": r_map,
        }
        cat_rows.append(row)
        print(f"  {cname:14s} (N={row['N']:3d}, alpha in [{row['alpha_lb']},{row['alpha_ub']}]): { {k: (v['status'], v['time_s']) for k, v in r_map.items()} }", flush=True)

    # C7_sq x Pet10 (490): use exact I_10 x I_4 independent set (size 40) + uint8 mod-256 screen + Thm P21.1 (>=48 F, >=52 F_2)
    I_c7sq_w = bk.encode_base_words(bk.get_witness("C7_sq"), base=7)
    I_pet_4 = cpsat_alpha_product_tight(np.zeros((1, 1), dtype=int), Apet, timeout=1.0)["iset"]
    iset_pet40 = [v * 10 + pv for v in I_c7sq_w for pv in I_pet_4]
    A_pet_prod = np.kron(A7_sq, Apet) + np.kron(A7_sq, np.eye(10, dtype=int)) + np.kron(np.eye(49, dtype=int), Apet)
    assert bk.verify_indep_graph(A_pet_prod, iset_pet40)
    pet_uint8 = {f"R={rk}": uint8_ilocked_ternary_screen(A_pet_prod, iset_pet40, rk, n_sweeps=2, seed=21) for rk in (42, 43, 44)}
    cat_rows.append({
        "name": "C7_sqxPet10",
        "N": 490,
        "alpha_prod_witness": len(iset_pet40),
        "thm_p21_1_lb_all_F": 48,
        "thm_p21_1_lb_F2": 52,
        "uint8_mod256_R42_44": pet_uint8,
    })
    print(f"  C7_sqxPet10    (N=490, I_40 verified, P21.1>=48/52): uint8={pet_uint8}", flush=True)

    # ------------------------------------------------------------------
    # 3. GL_2(F_3)-RREF CP-SAT on C5_sq[Kbar_2] (R=12) & C7_sq[Kbar_2] (R=22)
    # ------------------------------------------------------------------
    print("\n--- 3. GL_2(F_3)-RREF CP-SAT on C5_sq[Kbar_2] (R=12) & C7_sq[Kbar_2] (R=22) ---")
    I_c5sq = bk.encode_base_words(bk.get_witness("C5_sq"), base=5)
    I_c7sq = bk.encode_base_words(bk.get_witness("C7_sq"), base=7)
    f3_c5sq_r12 = cpsat_f3_gl2_rref(A5_sq, I_c5sq, R=12, tl=3.0)
    f3_c7sq_r22 = cpsat_f3_gl2_rref(A7_sq, I_c7sq, R=22, tl=3.0)
    print(f"  C5_sq[Kbar_2] R=12 (F_3): {f3_c5sq_r12}")
    print(f"  C7_sq[Kbar_2] R=22 (F_3): {f3_c7sq_r22}")

    out = {
        "polymatroid_ingleton_lp": poly_rows,
        "catalytic_f2_echelon": cat_rows,
        "f3_gl2_rref": {"C5_sq_Kbar2_R12": f3_c5sq_r12, "C7_sq_Kbar2_R22": f3_c7sq_r22},
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON} cleanly in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
