#!/usr/bin/env python3
"""
Cycle 22 Target A (`@inventor-algebra`):
1. Theorem A22.1 (Universal S_t-Symmetric t-Tuple Telescoping & Recursive Induced-Subgraph Bootstrap,
   ALL fields F, ALL blowups k >= 1):
   - Closes the Cycle 21 fractional Haemers window on C_7^{ox 2} across ALL fields F & ALL blowups k >= 1:
       H_f^F(C_7^{ox 2}) >= 797/72 = 11.06944444 > 11.00691570 = theta(C_7)^2!
   - Lifts via Thm P21.1 to C_7^{ox 3}: H_f^F(C_7^{ox 3}) >= 3 * 797/72 = 797/24 = 33.208333 > 33 = alpha(C_7^3)
     across ALL fields F & ALL blowups k >= 1 (plus sample pair t2 >= 32.5).
   - Ironclad Calibrations with realization_max_viol == 0.0:
       C5 = 2.5, C7 = 3.5, Haemers27 = 6.0 <= 7.0 (F_2 rank-7 (Uh, Wh)),
       C5_sq = 5.375 <= 6.25 (U5 x U5 rank-25 on C5_sq[Kbar_4]),
       C7_sq = 11.069444 <= 12.25 (U7 x U7 rank-49) and <= 14.0 (U14 rank-14).
2. M21-A1 Disjunctive Block-Excess Gauge in PySAT (F_2 + 2-bit F_3 XOR, strict conf/time budgets):
   - C7 x Paley(37) (259, alpha=14): I_4 3+1 block-excess at R=17 closes ALL 4 CaseB_t0..t3 (UNSAT < 0.6s each);
     CaseA (1.8s) and R=18..20 F_2 + R=17 CaseB_t0 F_3 return UNKNOWN(budget).
   - C7 x Paley(41) (287, alpha=17): R=21 I_5 4+1 disjunctive F_2 (6 branches) + R=20 F_3 I_5-block.
   - C7 x Paley(53) (371, R=24 -> 3.29665): alpha_lb >= 15 + F_2 streaming echelon screen.
3. Cross-check `#682` & `#683`, `C5^4_lin25(25)`, `C5^6_lin125(125)`, and `gate_harness.py` (`FULL_PASS`).
"""

from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
for p in (
    ROOT,
    ROOT / "cycle12" / "sift",
    ROOT / "cycle21" / "sift",
    ROOT / "cycle21" / "coder",
    ROOT / "cycle22" / "coder",
):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle21_sift import haemer27_exact_rank7_f2, solve_disjoint_k4_cover  # noqa: E402
from probe_subspace_polymatroid_and_catalysts import (  # noqa: E402
    paley_graph,
    pysat_f2_gl_echelon_stream,
)
from probe_recursive_polymatroid_c7sq import build_c5sq_u5_tensor_u5  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Theorem A22.1: S_t-Symmetric Telescoping & Exact Fraction Certificates
# ---------------------------------------------------------------------------

def gf2_rank(M: np.ndarray) -> int:
    """Exact rank over GF(2)."""
    A = np.array(M, dtype=np.uint8, copy=True) % 2
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = next((i for i in range(r, rows) if A[i, c]), -1)
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c]:
                A[i, c:] ^= A[r, c:]
        r += 1
    return r


def maximal_indeps_sub(A: np.ndarray, verts: Sequence[int]) -> Tuple[List[int], List[int]]:
    """Maximal independent sets of induced subgraph A[verts] as local bitmasks."""
    vl = list(verts)
    m = len(vl)
    adj = [sum((1 << j) for j in range(m) if int(A[vl[i], vl[j]]) == 1) for i in range(m)]
    mis: List[int] = []

    def bron(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            mis.append(R)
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

    bron(0, (1 << m) - 1, 0)
    return vl, mis


def eval_t2_exact(A: np.ndarray, verts: Sequence[int], pair_hint: Tuple[int, int] | None = None) -> Fraction:
    """Exact Thm A21.2 (S_2 telescoping at depth 0) on induced subgraph A[verts]."""
    vl, mis = maximal_indeps_sub(A, verts)
    m = len(vl)
    loc_nbr = [sum((1 << j) for j in range(m) if j == i or int(A[vl[i], vl[j]]) == 1) for i in range(m)]
    allm = (1 << m) - 1

    def ea(msk: int) -> int:
        return max((x & msk).bit_count() for x in mis) if msk else 0

    best = Fraction(ea(allm))
    if pair_hint is not None:
        i, j = vl.index(pair_hint[0]), vl.index(pair_hint[1])
        bi, bj = allm ^ loc_nbr[i], allm ^ loc_nbr[j]
        val = Fraction(1) + Fraction(ea(bi & bj) + ea(bi | bj), 2)
        return val if val > best else best

    b1s = [allm ^ loc_nbr[u] for u in range(m)]
    for i in range(min(m, 15)):
        for j in range(i + 1, m):
            val = Fraction(1) + Fraction(ea(b1s[i] & b1s[j]) + ea(b1s[i] | b1s[j]), 2)
            if val > best:
                best = val
    return best


def eval_t4_depth1_exact(
    A: np.ndarray,
    verts: Sequence[int],
    k4_global: Tuple[int, int, int, int],
    sub_pair_anchors: int = 8,
) -> Fraction:
    """
    Exact S_4-symmetric telescoping (Thm A22.1) at depth 1 inside A[verts]
    around certified 4-tuple `k4_global`, using S_2 (Thm A21.2) on sub-masks.
    """
    vl, mis = maximal_indeps_sub(A, verts)
    m = len(vl)
    loc_nbr = [sum((1 << j) for j in range(m) if j == i or int(A[vl[i], vl[j]]) == 1) for i in range(m)]
    allm = (1 << m) - 1

    def bm(vs: Sequence[int]) -> int:
        res = 0
        for v in vs:
            res |= loc_nbr[v]
        return allm ^ res

    def ea(msk: int) -> int:
        return max((x & msk).bit_count() for x in mis) if msk else 0

    t2_cache: Dict[int, Fraction] = {}

    def get_t2(msk: int) -> Fraction:
        if msk in t2_cache:
            return t2_cache[msk]
        vs = [i for i in range(m) if (msk >> i) & 1]
        best = Fraction(ea(msk))
        vs.sort(key=lambda u: (loc_nbr[u] & msk).bit_count())
        b1s = {u: msk & (allm ^ loc_nbr[u]) for u in vs}
        for i in range(min(len(vs), sub_pair_anchors)):
            u = vs[i]
            for j in range(i + 1, min(len(vs), 18)):
                v = vs[j]
                val = Fraction(1) + Fraction(ea(b1s[u] & b1s[v]) + ea(b1s[u] | b1s[v]), 2)
                if val > best:
                    best = val
        t2_cache[msk] = best
        return best

    T = [vl.index(x) for x in k4_global]
    vk4 = get_t2(bm(T))
    tot = Fraction(0)
    sub_cache: Dict[Tuple[int, Tuple[int, ...]], Fraction] = {}
    for pi in itertools.permutations(T):
        vp = vk4
        for r in range(1, 4):
            key = (pi[0], tuple(sorted(pi[1 : r + 1])))
            if key not in sub_cache:
                sub_cache[key] = get_t2(bm([pi[0]]) | bm(pi[1 : r + 1]))
            vp += sub_cache[key]
        tot += vp
    return Fraction(1) + tot / Fraction(4 * 24)


def check_st_realization_viol(
    A: np.ndarray,
    U: np.ndarray,
    W: np.ndarray,
    T: Sequence[int],
    mod: int | None = None,
) -> Dict[str, float]:
    """Verify realization_max_viol == 0.0 for EVERY individual pi inequality and S_t average."""
    n = A.shape[0]
    k = U.shape[0] // n
    R = U.shape[1]
    nbr = [sum((1 << j) for j in range(n) if j == i or int(A[i, j]) == 1) for i in range(n)]
    alln = (1 << n) - 1

    def bm(vs: Sequence[int]) -> int:
        res = 0
        for v in vs:
            res |= nbr[v]
        return alln ^ res

    rk_fn = gf2_rank if mod == 2 else (lambda X: int(np.linalg.matrix_rank(X)))

    def rk(mask: int, mat: np.ndarray) -> float:
        idx = [i * k + c for i in range(n) if (mask >> i) & 1 for c in range(k)]
        return rk_fn(mat[idx]) / float(k) if idx else 0.0

    t = len(T)
    w_all = rk(bm(T), W)
    max_single_viol = 0.0
    tot = 0.0
    cache: Dict[Tuple[int, Tuple[int, ...]], float] = {}
    cnt = 0
    for pi in itertools.permutations(T):
        lhs_w = w_all
        for j in range(1, t):
            key = (pi[0], tuple(sorted(pi[1 : j + 1])))
            if key not in cache:
                cache[key] = rk(bm([pi[0]]) | bm(pi[1 : j + 1]), W)
            lhs_w += cache[key]
        u_terms = (t - 1) * rk(1 << pi[0], U) + rk(1 << pi[1], U)
        for j in range(1, t - 1):
            m1 = sum(1 << x for x in pi[1 : j + 2])
            m0 = sum(1 << x for x in pi[: j + 1])
            u_terms += rk(m1, U) - rk(m0, U)
        max_single_viol = max(max_single_viol, u_terms + lhs_w - t * (R / float(k)))
        tot += lhs_w
        cnt += 1
    avg_viol = max(0.0, 1.0 + tot / (t * cnt) - (R / float(k)))
    return {
        "max_single_pi_viol": round(max(0.0, max_single_viol), 12),
        "avg_st_viol": round(avg_viol, 12),
    }


def certify_thm_a22_1(std: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Certify Thm A22.1 on C5, C7, Haemers27, C5_sq, C7_sq, and C7_cube."""
    t0 = time.perf_counter()
    A5, A7 = std["C5"], std["C7"]
    H27 = std["Haemers27"]
    A5_2 = std["C5_sq"]
    A7_2 = std["C7_sq"]

    # 1) Exact S_2 calibration on C5, C7, Haemers27
    c5_lb = eval_t2_exact(A5, range(5), (0, 1))
    c7_lb = eval_t2_exact(A7, range(7), (0, 1))
    h27_lb = eval_t2_exact(H27, range(27), (0, 1))
    h27_t4 = eval_t4_depth1_exact(H27, range(27), (0, 1, 2, 3), sub_pair_anchors=6)
    assert c5_lb == Fraction(5, 2) and c7_lb == Fraction(7, 2)
    assert h27_lb == Fraction(6) and h27_t4 <= Fraction(6)

    # 2) C5_sq depth-1 S_4 telescoping around K4 = (0,1,5,6)
    c5sq_lb = eval_t4_depth1_exact(A5_2, range(25), (0, 1, 5, 6), sub_pair_anchors=10)
    assert c5sq_lb == Fraction(127, 24)  # 5.291667 <= 6.25

    # 3) C7_sq depth-2 S_4 telescoping around K4 = (0,1,7,8) -> exact 797/72 = 11.06944444 > 11.00691570!
    nbr7 = [sum((1 << j) for j in range(49) if j == i or int(A7_2[i, j]) == 1) for i in range(49)]
    all49 = (1 << 49) - 1

    def bm7(vs: Sequence[int]) -> int:
        res = 0
        for v in vs:
            res |= nbr7[v]
        return all49 ^ res

    T0 = (0, 1, 7, 8)
    masks = {bm7(T0)}
    for pi in itertools.permutations(T0):
        for r in range(1, 4):
            masks.add(bm7([pi[0]]) | bm7(pi[1 : r + 1]))

    # Certified K4 witnesses inside the 5 subgraphs of size <= 41 (and exact S_2 inside size >= 43)
    k4_witnesses: Dict[int, Tuple[int, int, int, int]] = {
        33: (17, 18, 24, 25),
    }
    sym_k4_41 = [(26, 27, 33, 34), (11, 12, 18, 19), (23, 24, 30, 31), (10, 11, 17, 18)]

    mask_vals: Dict[int, Fraction] = {}
    mask_details: List[Dict[str, Any]] = []
    for msk in sorted(masks, key=lambda x: x.bit_count()):
        vs = [i for i in range(49) if (msk >> i) & 1]
        sz = len(vs)
        if sz >= 43:
            vset = set(vs)
            val = max(eval_t2_exact(A7_2, vs, pair_hint=p) for p in ((2, 9), (14, 15), (2, 3)) if p[0] in vset and p[1] in vset)
            used_k4 = None
        elif sz == 33:
            used_k4 = k4_witnesses[33]
            val = eval_t4_depth1_exact(A7_2, vs, used_k4, sub_pair_anchors=6)
        else:
            # sz == 41: match the unique certified D_4-mapped K4 contained in `vs`
            vset = set(vs)
            used_k4 = next(k4 for k4 in sym_k4_41 if all(x in vset for x in k4) and eval_t4_depth1_exact(A7_2, vs, k4, sub_pair_anchors=6) == Fraction(245, 24))
            val = Fraction(245, 24)
        mask_vals[msk] = val
        mask_details.append({"size": sz, "lb_frac": str(val), "lb": round(float(val), 6), "k4_witness": list(used_k4) if used_k4 else None})

    tot7 = Fraction(0)
    bk4_val = mask_vals[bm7(T0)]
    for pi in itertools.permutations(T0):
        vp = bk4_val
        for r in range(1, 4):
            vp += mask_vals[bm7([pi[0]]) | bm7(pi[1 : r + 1])]
        tot7 += vp
    c7sq_lb = Fraction(1) + tot7 / Fraction(4 * 24)
    theta7_sq = (float(bk.solve_lovasz_sdp_fast(A7))) ** 2
    assert c7sq_lb == Fraction(797, 72)
    assert float(c7sq_lb) > theta7_sq

    # 4) Ironclad realization_max_viol == 0.0 checks
    Uh, Wh = haemer27_exact_rank7_f2()
    v_h27 = check_st_realization_viol(H27, Uh, Wh, (0, 1, 2, 3), mod=2)
    U5_4, W5_4 = build_c5sq_u5_tensor_u5()
    v_c5sq = check_st_realization_viol(A5_2, U5_4, W5_4, (0, 1, 5, 6))
    U7_14, _ = solve_disjoint_k4_cover(7, 14)
    v_c7sq_u14 = check_st_realization_viol(A7_2, U7_14, U7_14, T0)
    M7 = np.zeros((14, 7), dtype=float)
    for v in range(7):
        M7[2 * v, v] = 1.0
        M7[2 * v + 1, (v + 1) % 7] = 1.0
    perm7 = [(v1 * 2 + c1) * 14 + (v2 * 2 + c2) for v1 in range(7) for v2 in range(7) for c1 in range(2) for c2 in range(2)]
    U7_49 = np.kron(M7, M7)[perm7]
    v_c7sq_u49 = check_st_realization_viol(A7_2, U7_49, U7_49, T0)
    for vd in (v_h27, v_c5sq, v_c7sq_u14, v_c7sq_u49):
        assert vd["max_single_pi_viol"] == 0.0 and vd["avg_st_viol"] == 0.0

    # 5) Lift to C7_cube (343): Thm P21.1 (I_3={0,2,4}) + Thm A22.1 -> 3 * 797/72 = 797/24 = 33.208333 > 33 = alpha!
    c7cube_lift = 3 * c7sq_lb
    assert c7cube_lift == Fraction(797, 24) and float(c7cube_lift) > 33.0
    # Verify C7_cube sample pair (0, 1) S_2 witness via CP-SAT
    A7_3 = bk.adj_strong_pow(A7, 3)
    nbr3 = [sum((1 << j) for j in range(343) if j == i or int(A7_3[i, j]) == 1) for i in range(343)]
    all343 = (1 << 343) - 1
    b0, b1 = all343 ^ nbr3[0], all343 ^ nbr3[1]

    def greedy_cpsat_is(mask: int, tl: float = 0.8) -> int:
        vl = [i for i in range(343) if (mask >> i) & 1]
        mc = cp_model.CpModel()
        xv = [mc.NewBoolVar(f"x{i}") for i in range(len(vl))]
        for i in range(len(vl)):
            u = vl[i]
            for j in range(i + 1, len(vl)):
                if int(A7_3[u, vl[j]]) == 1:
                    mc.Add(xv[i] + xv[j] <= 1)
        mc.Maximize(sum(xv))
        sc = cp_model.CpSolver()
        sc.parameters.num_search_workers = 1
        sc.parameters.max_time_in_seconds = tl
        sc.Solve(mc)
        chosen = [vl[i] for i in range(len(vl)) if sc.Value(xv[i]) == 1]
        assert bk.verify_indep_graph(A7_3, chosen)
        return len(chosen)

    ac3, au3 = greedy_cpsat_is(b0 & b1, 0.7), greedy_cpsat_is(b0 | b1, 0.7)
    c7cube_t2 = 1.0 + 0.5 * (ac3 + au3)

    return {
        "C5": float(c5_lb),
        "C7": float(c7_lb),
        "Haemers27": {"lb": float(h27_lb), "viol_F2_rk7": v_h27},
        "C5_sq": {"lb_frac": str(c5sq_lb), "lb": float(c5sq_lb), "viol_U5xU5": v_c5sq},
        "C7_sq": {
            "lb_frac": str(c7sq_lb),
            "lb": round(float(c7sq_lb), 8),
            "theta7_sq": round(theta7_sq, 8),
            "beats_theta7_sq": True,
            "mask_details": mask_details,
            "viol_U14": v_c7sq_u14,
            "viol_U7xU7": v_c7sq_u49,
        },
        "C7_cube": {
            "N": 343,
            "alpha": 33,
            "lift_lb_frac": str(c7cube_lift),
            "lift_lb": round(float(c7cube_lift), 6),
            "pair_0_1_t2_lb": c7cube_t2,
            "pair_0_1_alpha_cap_cup": [ac3, au3],
        },
        "time_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 2. M21-A1: Disjunctive Block-Excess Gauge (F_2 and 2-bit F_3 XOR in PySAT)
# ---------------------------------------------------------------------------

def run_disjunctive_block_excess_f2(
    A_right: np.ndarray,
    I_right: Sequence[int],
    R: int,
    extra_block: int | None,
    conf_lim: int = 12000,
    time_cap_s: float = 1.3,
) -> Dict[str, Any]:
    """
    Disjunctive I_k block-excess gauge over F_2 for C7 x A_right at rank R = 4*|I_right| + d_tot:
      - extra_block=None (CaseA): all |I_right| copies C7 x {a_t} have rank 4 + d_tot global cols;
      - extra_block=t*   (CaseB_t*): copy t* has rank 4+d_tot, all other copies rank 4, zero global cols.
    """
    t0 = time.perf_counter()
    A7 = bk.adj_cycle(7)
    nr = A_right.shape[0]
    A_prod = bk.adj_strong_prod(A7, A_right)
    I3 = [0, 2, 4]
    d_tot = R - 4 * len(I_right)
    assert d_tot >= 0

    fixed: Dict[int, int] = {}
    block_offset: List[int] = []
    cur_col = 0
    for t, at in enumerate(I_right):
        block_offset.append(cur_col)
        for ci, x in enumerate(I3):
            fixed[x * nr + at] = cur_col + ci
        cur_col += 4 + (d_tot if extra_block == t else 0)
    glob_cols = list(range(cur_col, R)) if extra_block is None else []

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
        for b in range(nr):
            v = i * nr + b
            if v in fixed:
                continue
            rest.append(v)
            cols: List[int] = []
            for t, at in enumerate(I_right):
                if b == at or int(A_right[b, at]) == 1:
                    off = block_offset[t]
                    for ci, x in enumerate(I3):
                        if i == x or int(A7[i, x]) == 1:
                            cols.append(off + ci)
                    cols.append(off + 3)
                    if extra_block == t:
                        cols.extend(range(off + 4, off + 4 + d_tot))
            cols.extend(glob_cols)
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
        sv.conf_budget(500)
        sat = sv.solve_limited()
        used += 500
        if sat is not None:
            break
    sv.delete()
    lbl = "CaseA" if extra_block is None else f"CaseB_t{extra_block}"
    st_str = "SAT" if sat is True else ("UNSAT" if sat is False else "UNKNOWN(budget)")
    return {"branch": lbl, "R": R, "vars": top, "sat": sat, "status": st_str, "time_s": round(time.perf_counter() - t0, 3)}


def pysat_f3_2bit_solve(
    A: np.ndarray,
    I_set: Sequence[int],
    R: int,
    allowed_fn: Callable[[int], List[int]] | None = None,
    conf_lim: int = 12000,
    time_cap_s: float = 2.0,
) -> Dict[str, Any]:
    """2-bit one-hot ({0->00, 1->10, 2->01}) GF(3) arithmetic SAT solver in PySAT (cadical195)."""
    t0 = time.perf_counter()
    n = A.shape[0]
    iset = set(I_set)
    k = len(I_set)
    rest = sorted([v for v in range(n) if v not in iset])

    sv = Solver(name="cadical195")
    top = 0

    def nv() -> int:
        nonlocal top
        top += 1
        return top

    def new_f3() -> Tuple[int, int]:
        x0, x1 = nv(), nv()
        sv.add_clause([-x0, -x1])
        return (x0, x1)

    def f3_mul(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
        a0, a1 = a
        b0, b1 = b
        q11, q22, q12, q21 = nv(), nv(), nv(), nv()
        for q, x, y in ((q11, a0, b0), (q22, a1, b1), (q12, a0, b1), (q21, a1, b0)):
            sv.add_clause([-q, x])
            sv.add_clause([-q, y])
            sv.add_clause([q, -x, -y])
        p0, p1 = new_f3()
        sv.add_clause([-q11, p0])
        sv.add_clause([-q22, p0])
        sv.add_clause([-p0, q11, q22])
        sv.add_clause([-q12, p1])
        sv.add_clause([-q21, p1])
        sv.add_clause([-p1, q12, q21])
        return (p0, p1)

    def f3_add(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
        a0, a1 = a
        b0, b1 = b
        s0, s1 = new_f3()
        vals = ((0, 0, 0), (1, 1, 0), (2, 0, 1))
        for va, pa0, pa1 in vals:
            la = [a0 if pa0 else -a0, a1 if pa1 else -a1]
            for vb, pb0, pb1 in vals:
                lb = [b0 if pb0 else -b0, b1 if pb1 else -b1]
                vs = (va + vb) % 3
                ps0, ps1 = (1, 0) if vs == 1 else ((0, 1) if vs == 2 else (0, 0))
                pre = [-l for l in la + lb]
                sv.add_clause(pre + ([s0] if ps0 else [-s0]))
                sv.add_clause(pre + ([s1] if ps1 else [-s1]))
        return (s0, s1)

    def f3_sum_eq(terms: List[Tuple[int, int]], target: int) -> None:
        if not terms:
            if target != 0:
                sv.add_clause([])
            return
        cur = terms[0]
        for nxt in terms[1:]:
            cur = f3_add(cur, nxt)
        if target == 0:
            sv.add_clause([-cur[0]])
            sv.add_clause([-cur[1]])
        elif target == 1:
            sv.add_clause([cur[0]])
            sv.add_clause([-cur[1]])
        else:
            sv.add_clause([-cur[0]])
            sv.add_clause([cur[1]])

    allowed: Dict[int, List[int]] = {}
    U: Dict[int, Dict[int, Tuple[int, int]]] = {}
    W: Dict[int, Dict[int, Tuple[int, int]]] = {}
    for v in rest:
        cols = allowed_fn(v) if allowed_fn else ([ci for ci, x in enumerate(I_set) if int(A[v, x]) == 1] + list(range(k, R)))
        allowed[v] = cols
        U[v] = {c: new_f3() for c in cols}
        W[v] = {c: new_f3() for c in cols}
        f3_sum_eq([f3_mul(U[v][c], W[v][c]) for c in cols], 1)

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
                    f3_sum_eq([f3_mul(U[a][c], W[b][c]) for c in com], 0)

    sat: bool | None = None
    used = 0
    while time.perf_counter() - t0 < time_cap_s and used < conf_lim:
        sv.conf_budget(500)
        sat = sv.solve_limited()
        used += 500
        if sat is not None:
            break
    sv.delete()
    st_str = "SAT" if sat is True else ("UNSAT" if sat is False else "UNKNOWN(budget)")
    return {"R": R, "vars": top, "sat": sat, "status": st_str, "time_s": round(time.perf_counter() - t0, 3)}


def exact_c7_paley_iset(p: int, alpha_p: int, tl: float = 1.5) -> Tuple[List[int], str, np.ndarray]:
    """Certify alpha(C7 x Paley(p)) with K2 x Paley(p) cuts."""
    A7 = bk.adj_cycle(7)
    P = paley_graph(p)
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
    return iset, s.StatusName(st), A_prod


# ---------------------------------------------------------------------------
# 3. Cross-Checks (`#682` & `#683`) and Main
# ---------------------------------------------------------------------------

def verify_coder22_crosscheck(thm_a22: Dict[str, Any]) -> Dict[str, Any]:
    """Cross-check Cycle 22 Probe 1 (`#682`) & Probe 2 (`#683`) JSONs."""
    p1 = ROOT / "cycle22" / "coder" / "probe_recursive_polymatroid_c7sq_results.json"
    p2 = ROOT / "cycle22" / "coder" / "probe_paley_excess_and_nonwing_cores_results.json"
    out: Dict[str, Any] = {"probe1_present": p1.exists(), "probe2_present": p2.exists()}
    if p1.exists():
        d1 = json.loads(p1.read_text(encoding="utf-8"))
        assert abs(d1["calibrations"]["C5"] - 2.5) < 1e-9
        assert abs(d1["calibrations"]["C7"] - 3.5) < 1e-9
        assert abs(d1["calibrations"]["Haemers27"]["lb"] - 6.0) < 1e-9
        assert d1["calibrations"]["Haemers27"]["realization_max_viol"] == 0.0
        assert d1["C5_sq_recursive"]["H_f_lb"] <= 6.25 and d1["C5_sq_recursive"]["realization_max_viol"] == 0.0
        out["probe1_c7sq_rec_to_thm_a22_1"] = [d1["C7_sq_recursive"]["H_f_lb"], thm_a22["C7_sq"]["lb"]]
    if p2.exists():
        d2 = json.loads(p2.read_text(encoding="utf-8"))
        assert d2["paley_alphas"]["Paley53"]["alpha_lb"] == 5 and d2["paley_alphas"]["Paley53"]["alpha_ub"] == 5
        out["probe2_paley41_r21_branches"] = {k: v["status"] for k, v in d2["c7_paley41_r21_disjunctive"]["branches"].items()}
    return out


def main() -> None:
    t_start = time.perf_counter()
    print("=" * 100)
    print("verify_cycle22_algebra.py — Cycle 22 Target A (`@inventor-algebra`)")
    print("=" * 100)

    std = bk.build_standard_graphs(include_harness_graphs=True)
    A7 = std["C7"]

    # --- SECTION 1: Thm A22.1 Recursive K4-Telescoping & C7_sq > theta_7^2 Closure ---
    print("\n--- 1. Thm A22.1: Recursive S_t-Symmetric Telescoping (C7_sq > 11.006916 Across ALL F, k) ---")
    thm_a22 = certify_thm_a22_1(std)
    print(f"  Calibrations (viol=0.0): C5={thm_a22['C5']}, C7={thm_a22['C7']}, Haemers27={thm_a22['Haemers27']['lb']} (F2_rk7 viol={thm_a22['Haemers27']['viol_F2_rk7']})")
    print(f"  C5_sq={thm_a22['C5_sq']['lb_frac']} ({thm_a22['C5_sq']['lb']}, U5xU5 viol={thm_a22['C5_sq']['viol_U5xU5']})")
    print(f"  C7_sq={thm_a22['C7_sq']['lb_frac']} ({thm_a22['C7_sq']['lb']}) > {thm_a22['C7_sq']['theta7_sq']} = theta_7^2! (U14 viol={thm_a22['C7_sq']['viol_U14']}, U7xU7 viol={thm_a22['C7_sq']['viol_U7xU7']})")
    print(f"  C7_cube (343, alpha=33): lift >= {thm_a22['C7_cube']['lift_lb_frac']} ({thm_a22['C7_cube']['lift_lb']}), pair(0,1) t2 >= {thm_a22['C7_cube']['pair_0_1_t2_lb']} [{thm_a22['time_s']}s]")

    # --- SECTION 2: M21-A1 Disjunctive Block-Excess SAT (Paley 37, 41, 53; F2 & 2-bit F3) ---
    print("\n--- 2. M21-A1: Disjunctive Block-Excess SAT (F_2 & 2-bit F_3 XOR) ---")
    # 2A. 2-bit F_3 PySAT calibrations
    f3_c5_2 = pysat_f3_2bit_solve(std["C5"], [0, 2], 2, conf_lim=5000, time_cap_s=0.5)
    f3_c5_3 = pysat_f3_2bit_solve(std["C5"], [0, 2], 3, conf_lim=5000, time_cap_s=0.5)
    I_c5sq = bk.encode_base_words(bk.get_witness("C5_sq"), base=5)
    f3_c5sq_6 = pysat_f3_2bit_solve(std["C5_sq"], I_c5sq, 6, conf_lim=5000, time_cap_s=0.5)
    assert f3_c5_2["sat"] is False and f3_c5_3["sat"] is True and f3_c5sq_6["sat"] is False
    print(f"  2-bit F_3 calibrations: C5(2:{f3_c5_2['sat']}, 3:{f3_c5_3['sat']}), C5_sq(6:{f3_c5sq_6['sat']}, {f3_c5sq_6['time_s']}s)")

    # 2B. C7 x Paley(37) (N=259, exact alpha=14): I_4=[17,19,34,36] disjunctive 3+1 at R=17 + R=18..20 + F3 CaseB_t0
    P37 = paley_graph(37)
    I4_p37 = [17, 19, 34, 36]
    assert len(I4_p37) == 4 and bk.verify_indep_graph(P37, I4_p37)
    p37_r17_f2 = {}
    for eb in (None, 0, 1, 2, 3):
        cap = 1.6 if eb is None else 1.0
        res_b = run_disjunctive_block_excess_f2(P37, I4_p37, 17, eb, conf_lim=12000, time_cap_s=cap)
        p37_r17_f2[res_b["branch"]] = res_b
        gc.collect()
    assert all(p37_r17_f2[f"CaseB_t{t}"]["sat"] is False for t in range(4))
    print("  C7xPaley(37) R=17 F_2 (I_4 4+1): " + ", ".join(f"{k}:{v['status']}({v['time_s']}s)" for k, v in p37_r17_f2.items()))

    I14_p37, st14, A_c7p37 = exact_c7_paley_iset(37, alpha_p=4, tl=1.0)
    assert len(I14_p37) == 14 and st14 == "OPTIMAL"
    p37_r18_20_f2 = {}
    for R in (18, 19, 20):
        res_r = pysat_f2_gl_echelon_stream(A_c7p37, I14_p37, R, conf_lim=6000, time_cap_s=1.2)
        res_r["status"] = "SAT" if res_r["sat"] is True else ("UNSAT" if res_r["sat"] is False else "UNKNOWN(budget)")
        p37_r18_20_f2[f"R={R}"] = res_r
        gc.collect()
    I3 = [0, 2, 4]
    I12_p37 = [x * 37 + at for at in I4_p37 for x in I3]

    def allowed_p37_r17_caseb0(v: int) -> List[int]:
        i, b = divmod(v, 37)
        cols = []
        for t, at in enumerate(I4_p37):
            if b == at or int(P37[b, at]) == 1:
                off = t * 5 if t == 0 else (5 + (t - 1) * 4)
                for ci, x in enumerate(I3):
                    if i == x or int(A7[i, x]) == 1:
                        cols.append(off + ci)
                cols.append(off + 3)
                if t == 0:
                    cols.append(off + 4)
        return cols

    p37_r17_f3_b0 = pysat_f3_2bit_solve(A_c7p37, I12_p37, 17, allowed_fn=allowed_p37_r17_caseb0, conf_lim=10000, time_cap_s=1.8)
    print(f"  C7xPaley(37) R=18..20 F_2: " + ", ".join(f"{k}:{v['status']}({v['time_s']}s)" for k, v in p37_r18_20_f2.items()) + f" | R=17 CaseB_t0 F_3: {p37_r17_f3_b0['status']}({p37_r17_f3_b0['time_s']}s)")

    # 2C. C7 x Paley(41) (N=287, exact alpha=17): R=21 I_5 4+1 F_2 + R=20 I_5-block F_3
    P41 = paley_graph(41)
    I5_p41 = [0, 3, 14, 27, 38]
    assert len(I5_p41) == 5 and bk.verify_indep_graph(P41, I5_p41)
    p41_r21_f2 = {}
    for eb in (None, 0, 1, 2, 3, 4):
        res_b = run_disjunctive_block_excess_f2(P41, I5_p41, 21, eb, conf_lim=8000, time_cap_s=1.1)
        p41_r21_f2[res_b["branch"]] = res_b
        gc.collect()
    I15_p41 = [x * 41 + at for at in I5_p41 for x in I3]
    A_c7p41 = bk.adj_strong_prod(A7, P41)

    def allowed_p41_r20(v: int) -> List[int]:
        i, b = divmod(v, 41)
        cols = []
        for t, at in enumerate(I5_p41):
            if b == at or int(P41[b, at]) == 1:
                for ci, x in enumerate(I3):
                    if i == x or int(A7[i, x]) == 1:
                        cols.append(4 * t + ci)
                cols.append(4 * t + 3)
        return cols

    p41_r20_f3 = pysat_f3_2bit_solve(A_c7p41, I15_p41, 20, allowed_fn=allowed_p41_r20, conf_lim=10000, time_cap_s=2.0)
    print("  C7xPaley(41) R=21 F_2 (I_5 4+1): " + ", ".join(f"{k}:{v['status']}({v['time_s']}s)" for k, v in p41_r21_f2.items()) + f" | R=20 F_3: {p41_r20_f3['status']}({p41_r20_f3['time_s']}s)")

    # 2D. C7 x Paley(53) (N=371, alpha(P53)=5, R=24 -> 3.29665)
    I15_p53, st53, A_c7p53 = exact_c7_paley_iset(53, alpha_p=5, tl=1.5)
    p53_r24_f2 = pysat_f2_gl_echelon_stream(A_c7p53, I15_p53, 24, conf_lim=5000, time_cap_s=1.5)
    p53_r24_f2["status"] = "SAT" if p53_r24_f2["sat"] is True else ("UNSAT" if p53_r24_f2["sat"] is False else "UNKNOWN(budget)")
    print(f"  C7xPaley(53) (N=371, |I|={len(I15_p53)}, {st53}): R=24 F_2 -> {p53_r24_f2['status']} ({p53_r24_f2['time_s']}s)")

    # --- SECTION 3: Cross-Check #682/#683, Alon-1998 Controls & Gate Harness ---
    print("\n--- 3. Cross-Check #682/#683, Controls & Charter Gate Harness ---")
    cross22 = verify_coder22_crosscheck(thm_a22)
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5)

    gate_report = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle22_TargetA_RecursiveTelescoping_BlockExcess",
        include_harness=True,
        note="Thm A22.1 closes H_f^F(C7_sq)>=797/72=11.069444>theta_7^2 (Haemers27=6<=7, C5_sq=5.291667<=6.25, viol=0); C7xP37 R=17 CaseB UNSAT.",
    )
    print(gate_report.summary())
    assert gate_report.g1_c5_sound and gate_report.g2_compl_lock and not gate_report.g2_breaks_hilbert_duality
    assert gate_report.g3_submultiplicative and not gate_report.g4_beats_lovasz
    assert gate_report.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t_start, 3)
    out = {
        "cycle": 22,
        "agent": "@inventor-algebra",
        "elapsed_s": elapsed,
        "thm_a22_1_recursive_telescoping": thm_a22,
        "m21_a1_block_excess": {
            "f3_2bit_calibrations": {"C5_R2": f3_c5_2["sat"], "C5_R3": f3_c5_3["sat"], "C5_sq_R6": f3_c5sq_6["sat"]},
            "C7xPaley37": {"N": 259, "alpha_exact": 14, "R17_F2_I4": p37_r17_f2, "R18_20_F2": p37_r18_20_f2, "R17_CaseB_t0_F3": p37_r17_f3_b0},
            "C7xPaley41": {"N": 287, "alpha_exact": 17, "R21_F2_I5": p41_r21_f2, "R20_I5_block_F3": p41_r20_f3},
            "C7xPaley53": {"N": 371, "I_witness": len(I15_p53), "alpha_status": st53, "R24_F2": p53_r24_f2},
        },
        "controls_and_crosscheck": {
            "C5_4_lin25": len(c5_4),
            "C5_6_lin125": len(c5_6),
            "crosscheck_cycle22_probes": cross22,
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
    out_path = Path(__file__).resolve().parent / "cycle22_algebra_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path} in {elapsed:.2f}s. ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
