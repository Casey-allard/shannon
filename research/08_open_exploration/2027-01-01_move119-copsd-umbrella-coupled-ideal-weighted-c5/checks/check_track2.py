#!/usr/bin/env python3
"""Standalone verifier for Move 119 Track 2:
M100 RESET.md Selective Erasure (2) — 1-2 Word-Dependent Erasures on Incidence-Minimal Witnesses.

Single-threaded, zero multiprocessing, zero matmul > 500, pure bitwise + HiGHS MILP + exact Fraction.
Run with:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/checks/check_track2.py
"""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Run without -O (assertions required)")

import json
import math
import random
import time
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())

# Exact rational enclosure of vartheta(C_7) from M100 RESET.md
LO_X = Fraction("0.9009688679")
HI_X = Fraction("0.9009688680")
assert 8 * LO_X**3 - 4 * LO_X**2 - 4 * LO_X + 1 < 0 < 8 * HI_X**3 - 4 * HI_X**2 - 4 * HI_X + 1
T_LO = 7 * LO_X / (1 + LO_X)
T_HI = 7 * HI_X / (1 + HI_X)
T_FLOAT = float(T_LO)
assert 3.317667207 < float(T_LO) < float(T_HI) < 3.317667208

# Canonical witness sets
I_3 = [(0,), (2,), (4,)]
I_5 = [(i, (2 * i) % 5) for i in range(5)]
I_10 = [(i, int(j)) for i, row in enumerate(("02", "4", "02", "4", "16", "3", "5")) for j in row]
I_33 = [
    (0, 1, 1), (0, 4, 2), (0, 4, 4), (0, 6, 0), (0, 6, 5),
    (1, 1, 4), (1, 1, 6), (1, 3, 0), (1, 6, 3),
    (2, 1, 2), (2, 3, 3), (2, 3, 5), (2, 5, 6), (2, 6, 1),
    (3, 0, 4), (3, 0, 6), (3, 2, 0), (3, 4, 1), (3, 5, 4),
    (4, 0, 2), (4, 2, 5), (4, 3, 3), (4, 4, 6),
    (5, 0, 5), (5, 1, 0), (5, 3, 1), (5, 5, 2), (5, 5, 4), (5, 6, 0),
    (6, 0, 3), (6, 2, 3), (6, 2, 5), (6, 4, 6),
]
PTS30_VFREE_H1 = [
    (0, 0, 0), (0, 1, 4), (0, 3, 2), (0, 3, 4), (0, 6, 3),
    (1, 1, 2), (1, 2, 0), (1, 4, 6), (1, 5, 1), (1, 6, 5),
    (2, 0, 0), (2, 2, 4), (2, 4, 4), (3, 0, 5), (3, 1, 2),
    (3, 3, 1), (3, 5, 1), (3, 6, 3), (4, 2, 4), (4, 3, 6),
    (4, 5, 6), (5, 0, 5), (5, 1, 0), (5, 1, 2), (5, 3, 1),
    (5, 4, 3), (5, 6, 2), (6, 3, 6), (6, 5, 0), (6, 5, 5),
]
PTS32_GLOBAL_LIFT = [
    (0, 3, 6), (0, 5, 1), (0, 5, 6), (1, 0, 0), (1, 0, 2),
    (1, 2, 4), (1, 4, 4), (2, 0, 4), (2, 2, 0), (2, 2, 2),
    (2, 4, 0), (2, 4, 2), (3, 3, 5), (3, 5, 5), (3, 6, 0),
    (3, 6, 2), (4, 0, 4), (4, 1, 1), (4, 1, 6), (4, 2, 3),
    (4, 3, 1), (4, 4, 3), (5, 3, 6), (5, 5, 1), (5, 5, 6),
    (6, 0, 0), (6, 0, 5), (6, 1, 2), (6, 2, 4), (6, 3, 1),
    (6, 4, 4), (6, 6, 3),
]
I_108 = [
    tuple(w)
    for w in json.loads(
        (ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json").read_text(encoding="utf-8")
    )["vertices"]
]
I_367 = [
    tuple(w)
    for w in json.loads(
        (ROOT / "external/c7_proof_bundle/certificates/witness_k5_367.json").read_text(encoding="utf-8")
    )["words"]
]
assert len(I_3) == 3 and len(I_5) == 5 and len(I_10) == 10 and len(I_33) == 33
assert len(PTS30_VFREE_H1) == 30 and len(PTS32_GLOBAL_LIFT) == 32
assert len(I_108) == 108 and len(I_367) == 367


def build_recycle() -> list[tuple[int, ...]]:
    H = {pow(7, i, 29): i for i in range(7)}
    assert len(H) == 7 and pow(7, 7, 29) == 1
    return [tuple(H[(x - j) % 29] if (x - j) % 29 in H else -1 for j in range(29)) for x in range(29)]


def sep_matrix(words: list[tuple[int, ...]], q: int = 7) -> tuple[list[int], list[list[int]]]:
    M = len(words)
    n = len(words[0])
    fix = [sum(1 << j for j in range(n) if w[j] >= 0) for w in words]
    assert all(f != 0 for f in fix), "Word with 0 fixed sites"
    sep = [[0] * M for _ in range(M)]
    for i in range(M):
        wi = words[i]
        for j in range(i + 1, M):
            wj = words[j]
            m = 0
            for k in range(n):
                a, b = wi[k], wj[k]
                if a >= 0 and b >= 0:
                    d = (a - b) % q
                    if 2 <= d <= q - 2:
                        m |= 1 << k
            assert m != 0, f"Unseparated pair ({i}, {j})"
            sep[i][j] = sep[j][i] = m
    return fix, sep


def count_redundant_sites(words: list[tuple[int, ...]], fix: list[int], sep: list[list[int]]) -> int:
    M = len(words)
    n = len(words[0])
    red = 0
    for i in range(M):
        si = sep[i]
        fi = fix[i]
        for j in range(n):
            bit = 1 << j
            if (fi & bit) and all(k == i or (si[k] & ~bit) != 0 for k in range(M)):
                red += 1
    return red


def verify_selection_exact(
    words: list[tuple[int, ...]],
    fix: list[int],
    sep: list[list[int]],
    sel: list[tuple[int, int]],
    r_frac: Fraction,
) -> tuple[Fraction, Fraction, int, tuple[int, int]]:
    """Exact Fraction verification of RECORD.md / RESET.md inequality (2):
    w(partial S) <= sum_{x in S} (r^{|D_x|} - 1) w_x  <=>  w(S union partial S) <= sum_{x in S} r^{|D_x|} w_x.
    """
    assert len(sel) >= 1
    assert len({x for x, _ in sel}) == len(sel)
    for x, m in sel:
        assert m != 0 and (m & ~fix[x]) == 0
    for (x, mx), (y, my) in combinations(sel, 2):
        assert (sep[x][y] & ~(mx | my)) != 0, f"Incompatible selection pair ({x}, {y})"
    sel_set = {x for x, _ in sel}
    closed = set(sel_set)
    rhs_closed = Fraction(0)
    rhs_open = Fraction(0)
    k1 = k2 = 0
    for x, m in sel:
        dx = fix[x].bit_count()
        kx = m.bit_count()
        assert kx in (1, 2), f"Expected |D_x| in {{1,2}}, got {kx}"
        if kx == 1:
            k1 += 1
        else:
            k2 += 1
        wx = r_frac ** (-dx)
        rhs_closed += (r_frac ** kx) * wx
        rhs_open += (r_frac ** kx - 1) * wx
        sx = sep[x]
        for y in range(len(words)):
            if y != x and (sx[y] & ~m) == 0:
                closed.add(y)
    boundary = closed - sel_set
    lhs_closed = sum((r_frac ** (-fix[y].bit_count()) for y in closed), Fraction(0))
    lhs_open = sum((r_frac ** (-fix[y].bit_count()) for y in boundary), Fraction(0))
    assert rhs_closed - lhs_closed == rhs_open - lhs_open
    return lhs_closed, rhs_closed, len(closed), (k1, k2)


def solve_milp_fixed_r(
    words: list[tuple[int, ...]],
    fix: list[int],
    sep: list[list[int]],
    k_max: int,
    r: float,
    proper: bool = False,
    time_limit: float = 20.0,
) -> dict:
    M = len(words)
    n = len(words[0])
    moves: list[tuple[int, int, int, int]] = []
    wm: list[list[int]] = [[] for _ in range(M)]
    for x in range(M):
        sites = [j for j in range(n) if (fix[x] >> j) & 1]
        dx = len(sites)
        for k in range(1, min(k_max, dx) + 1):
            if proper and k >= dx:
                continue
            for comb in combinations(sites, k):
                m = 0
                for j in comb:
                    m |= 1 << j
                cl = 1 << x
                sx = sep[x]
                for y in range(M):
                    if y != x and (sx[y] & ~m) == 0:
                        cl |= 1 << y
                idx = len(moves)
                moves.append((x, m, k, cl))
                wm[x].append(idx)
    if not moves:
        return {"status": -1, "obj": None, "dual": None, "sel": []}
    nm = len(moves)
    w = [r ** (-fix[y].bit_count()) for y in range(M)]
    c = np.zeros(nm + M, dtype=np.float64)
    for a, (x, m, k, cl) in enumerate(moves):
        c[a] = -(r**k) * w[x]
    for y in range(M):
        c[nm + y] = w[y]
    rows, cols, vals, lbs, ubs = [], [], [], [], []
    rc = 0
    for a in range(nm):
        rows.append(rc); cols.append(a); vals.append(1.0)
    lbs.append(1.0); ubs.append(np.inf); rc += 1
    for x in range(M):
        if len(wm[x]) > 1:
            for a in wm[x]:
                rows.append(rc); cols.append(a); vals.append(1.0)
            lbs.append(-np.inf); ubs.append(1.0); rc += 1
    for a, (x, m, k, cl) in enumerate(moves):
        cm = cl
        while cm:
            lsb = cm & -cm
            y = lsb.bit_length() - 1
            rows.append(rc); cols.append(a); vals.append(1.0)
            rows.append(rc); cols.append(nm + y); vals.append(-1.0)
            lbs.append(-np.inf); ubs.append(0.0); rc += 1
            cm ^= lsb
    for x in range(M):
        if not wm[x]:
            continue
        for y in range(x + 1, M):
            if not wm[y]:
                continue
            sxy = sep[x][y]
            if sxy.bit_count() > 2 * k_max:
                continue
            for a in wm[x]:
                rem = sxy & ~moves[a][1]
                if rem.bit_count() > k_max:
                    continue
                for b in wm[y]:
                    if (rem & ~moves[b][1]) == 0:
                        rows.append(rc); cols.append(a); vals.append(1.0)
                        rows.append(rc); cols.append(b); vals.append(1.0)
                        lbs.append(-np.inf); ubs.append(1.0); rc += 1
    A = csc_matrix((vals, (rows, cols)), shape=(rc, nm + M))
    res = milp(
        c=c,
        integrality=np.ones(nm + M, dtype=np.int8),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, lbs, ubs),
        options={"mip_rel_gap": 0.0, "time_limit": time_limit, "presolve": True},
    )
    if res.x is None:
        return {"status": res.status, "obj": None, "dual": None, "sel": []}
    sel = [(moves[a][0], moves[a][1]) for a in range(nm) if res.x[a] > 0.5]
    dual = -res.mip_dual_bound if getattr(res, "mip_dual_bound", None) is not None else None
    return {"status": res.status, "obj": -res.fun, "dual": dual, "sel": sel}


def prove_exact_r_min(
    words: list[tuple[int, ...]],
    fix: list[int],
    sep: list[list[int]],
    k_max: int,
    r_exact_hi: Fraction,
    r_strict_lo: float,
    proper: bool = False,
) -> tuple[list[tuple[int, int]], float]:
    """Prove r_strict_lo < r_min <= r_exact_hi in 2 MILP calls + exact Fraction check."""
    # 1. Prove NO compatible selection beats r_strict_lo
    out_lo = solve_milp_fixed_r(words, fix, sep, k_max=k_max, r=r_strict_lo, proper=proper, time_limit=20.0)
    assert out_lo["status"] == 0 and out_lo["obj"] < -1e-9, (
        f"Failed lower bound proof at r={r_strict_lo}: status={out_lo['status']} obj={out_lo['obj']}"
    )
    # 2. Obtain and exactly verify a witness at r_exact_hi
    out_hi = solve_milp_fixed_r(words, fix, sep, k_max=k_max, r=float(r_exact_hi) + 1e-6, proper=proper, time_limit=20.0)
    assert out_hi["status"] == 0 and out_hi["sel"], f"Failed upper witness search: {out_hi}"
    lhs, rhs, _, _ = verify_selection_exact(words, fix, sep, out_hi["sel"], r_exact_hi)
    assert lhs <= rhs, f"Witness failed exact Fraction check at r={r_exact_hi}: {lhs} > {rhs}"
    return out_hi["sel"], out_lo["obj"]


def exact_single_site_milp(sep: list[list[int]], site: int, r: float, tlim: float = 15.0) -> dict:
    M = len(sep)
    bit = 1 << site
    adj = [[] for _ in range(M)]
    for i in range(M):
        si = sep[i]
        for j in range(i + 1, M):
            if si[j] == bit:
                adj[i].append(j)
                adj[j].append(i)
    c = np.zeros(2 * M, dtype=np.float64)
    c[:M] = -r
    c[M:] = 1.0
    rows, cols, vals, lbs, ubs = [], [], [], [], []
    rc = 0
    for i in range(M):
        rows.append(rc); cols.append(i); vals.append(1.0)
    lbs.append(1.0); ubs.append(np.inf); rc += 1
    for i in range(M):
        rows.append(rc); cols.append(i); vals.append(1.0)
        rows.append(rc); cols.append(M + i); vals.append(-1.0)
        lbs.append(-np.inf); ubs.append(0.0); rc += 1
        for j in adj[i]:
            rows.append(rc); cols.append(i); vals.append(1.0)
            rows.append(rc); cols.append(M + j); vals.append(-1.0)
            lbs.append(-np.inf); ubs.append(0.0); rc += 1
            if j > i:
                rows.append(rc); cols.append(i); vals.append(1.0)
                rows.append(rc); cols.append(j); vals.append(1.0)
                lbs.append(-np.inf); ubs.append(1.0); rc += 1
    A = csc_matrix((vals, (rows, cols)), shape=(rc, 2 * M))
    res = milp(
        c=c,
        integrality=np.ones(2 * M, dtype=np.int8),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, lbs, ubs),
        options={"time_limit": tlim, "mip_rel_gap": 0.0},
    )
    sel = [i for i in range(M) if res.x[i] > 0.5] if res.x is not None else []
    cl = set(sel)
    for i in sel:
        cl.update(adj[i])
    return {
        "status": res.status,
        "obj": -res.fun if res.x is not None else None,
        "dual": -res.mip_dual_bound if getattr(res, "mip_dual_bound", None) is not None else None,
        "n_sel": len(sel),
        "n_cl": len(cl),
    }


def exact_fixed_mask_max_is(sep: list[list[int]], mask: int, tlim: float = 15.0) -> tuple[list[int], int]:
    M = len(sep)
    rows, cols, vals = [], [], []
    rc = 0
    for i in range(M):
        si = sep[i]
        for j in range(i + 1, M):
            if (si[j] & ~mask) == 0:
                rows.append(rc); cols.append(i); vals.append(1.0)
                rows.append(rc); cols.append(j); vals.append(1.0)
                rc += 1
    A = csc_matrix((vals, (rows, cols)), shape=(rc, M))
    res = milp(
        c=-np.ones(M, dtype=np.float64),
        integrality=np.ones(M, dtype=np.int8),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, np.ones(rc)),
        options={"time_limit": tlim},
    )
    sel = [i for i in range(M) if res.x[i] > 0.5] if res.x is not None else []
    return sel, res.status


def greedy_sa_recycle(fix: list[int], sep: list[list[int]], k: int, target_s: int, seed: int) -> list[tuple[int, int]]:
    """Find a high-cardinality compatible k-site selection on RECYCLE (verified exactly)."""
    rng = random.Random(seed)
    M = len(fix)
    wm = []
    for x in range(M):
        sites = [j for j in range(29) if (fix[x] >> j) & 1]
        wm.append([sum(1 << j for j in comb) for comb in combinations(sites, k)])
    best: dict[int, int] = {}
    for _ in range(30):
        active: dict[int, int] = {}
        order = list(range(M))
        rng.shuffle(order)
        for x in order:
            cands = [m for m in wm[x] if all(sep[x][y] & ~(m | my) for y, my in active.items())]
            if cands:
                active[x] = rng.choice(cands)
        if len(active) > len(best):
            best = dict(active)
        if len(best) >= target_s:
            return sorted(best.items())
        # 2-for-1 local improvement
        for _ in range(4000):
            if len(active) >= target_s:
                return sorted(active.items())
            x = rng.randrange(M)
            if x in active:
                continue
            m = rng.choice(wm[x])
            confs = [y for y, my in active.items() if (sep[x][y] & ~(m | my)) == 0]
            if len(confs) == 0:
                active[x] = m
                if len(active) > len(best):
                    best = dict(active)
            elif len(confs) == 1 and rng.random() < 0.5:
                del active[confs[0]]
                active[x] = m
    return sorted(best.items())


def make_mixed_incidence_minimal(
    base: list[tuple[int, ...]], drop_k: int, seed: int
) -> tuple[list[tuple[int, ...]], int]:
    rng = random.Random(seed)
    pts = list(base)
    rng.shuffle(pts)
    cur = [list(w) for w in pts[drop_k:]]
    M = len(cur)
    n = len(cur[0])
    _, sep = sep_matrix([tuple(w) for w in cur], 7)
    pairs = [(i, j) for i in range(M) for j in range(n)]
    rng.shuffle(pairs)
    ndel = 0
    for i, j in pairs:
        bit = 1 << j
        if all(k == i or (sep[i][k] & ~bit) for k in range(M)):
            cur[i][j] = -1
            ndel += 1
            for k in range(M):
                if k != i:
                    sep[i][k] &= ~bit
                    sep[k][i] &= ~bit
    return [tuple(w) for w in cur], ndel


def main() -> None:
    t0 = time.time()
    print(f"=== M119 Track 2: 1-2-Site Selective Erasure Verifier ===")
    print(f"vartheta(C_7) enclosure: [{float(T_LO):.12f}, {float(T_HI):.12f}]")
    print(f"vartheta(C_7)^2 enclosure: [{float(T_LO**2):.12f}, {float(T_HI**2):.12f}]")

    # 1. Mandatory Exact Calibration
    print("\n--- 1. Exact Calibration ---")
    f5, s5 = sep_matrix(I_5, 5)
    assert count_redundant_sites(I_5, f5, s5) == 0
    sel5_1, _ = prove_exact_r_min(I_5, f5, s5, k_max=1, r_exact_hi=Fraction(5, 2), r_strict_lo=2.499)
    sel5_2, _ = prove_exact_r_min(I_5, f5, s5, k_max=2, r_exact_hi=Fraction(22360680, 10000000), r_strict_lo=2.235)
    lhs, rhs, csz, kc = verify_selection_exact(I_5, f5, s5, sel5_2, Fraction(22360679, 10000000))
    assert lhs > rhs and csz == 5 and kc == (0, 1)  # fails below sqrt(5)
    print(f"  [PROVED] I_5 (C_5, d=2, M=5): r_min^(1)=5/2=2.5 (|S|={len(sel5_1)},|N|=5), "
          f"r_min^(1,2)=sqrt(5) (|S|=1,|N|=5, exact eq 5=r^2, fails below sqrt(5))")

    f10, s10 = sep_matrix(I_10, 7)
    assert count_redundant_sites(I_10, f10, s10) == 0
    sel10_1, _ = prove_exact_r_min(I_10, f10, s10, k_max=1, r_exact_hi=Fraction(10, 3), r_strict_lo=3.332)
    sel10_2p, _ = prove_exact_r_min(I_10, f10, s10, k_max=2, r_exact_hi=Fraction(10, 3), r_strict_lo=3.332, proper=True)
    sel10_2, _ = prove_exact_r_min(I_10, f10, s10, k_max=2, r_exact_hi=Fraction(31622777, 10000000), r_strict_lo=3.161)
    lhs_ok, rhs_ok, csz10, kc10 = verify_selection_exact(I_10, f10, s10, sel10_2, T_LO)
    assert lhs_ok <= rhs_ok and csz10 == 10 and kc10 == (0, 1)
    lhs_fail, rhs_fail, _, _ = verify_selection_exact(I_10, f10, s10, sel10_2, Fraction(316, 100))
    assert lhs_fail > rhs_fail
    out10_p = solve_milp_fixed_r(I_10, f10, s10, k_max=2, r=float(T_HI), proper=True)
    assert out10_p["status"] == 0 and out10_p["obj"] < -0.004
    print(f"  [PROVED] I_10 (C_7^2, d=2, M=10): r_min^(1)=r_min^(proper)=10/3=3.333333 > T_HI "
          f"(|S|={len(sel10_1)}), r_min^(1,2)=sqrt(10)=3.162278 < T_LO (|S|=1, all-blank)")

    # RECYCLE exact calibration
    rec = build_recycle()
    frec, srec = sep_matrix(rec, 7)
    assert all(f.bit_count() == 7 for f in frec)
    assert count_redundant_sites(rec, frec, srec) == 0
    assert all(srec[i][j].bit_count() == 1 for i in range(29) for j in range(i + 1, 29))
    for site in range(29):
        occ = [x for x in range(29) if (frec[x] >> site) & 1]
        assert len(occ) == 7
        adj = {x: {x} | {y for y in occ if y != x and srec[x][y] == (1 << site)} for x in occ}
        for x in occ:
            assert len(adj[x]) == 5
        for x, y in combinations(occ, 2):
            if y not in adj[x]:
                assert len(adj[x] | adj[y]) == 7
    w4_rec = [(1, 1), (7, 1), (2, 2), (8, 2)]
    l4, r4, c4, k4 = verify_selection_exact(rec, frec, srec, w4_rec, Fraction(3, 1))
    assert l4 == r4 and c4 == 12 and k4 == (4, 0)
    l4t, r4t, _, _ = verify_selection_exact(rec, frec, srec, w4_rec, T_LO)
    assert l4t < r4t
    b0 = frec[0] & -frec[0]
    b1 = (frec[0] ^ b0) & -(frec[0] ^ b0)
    l12, r12, c12, k12 = verify_selection_exact(rec, frec, srec, [(0, b0 | b1)], Fraction(3, 1))
    assert l12 == r12 and c12 == 9 and k12 == (0, 1)
    rec_sel1 = greedy_sa_recycle(frec, srec, k=1, target_s=22, seed=42)
    l_r1, r_r1, c_r1, _ = verify_selection_exact(rec, frec, srec, rec_sel1, Fraction(29, len(rec_sel1)))
    assert l_r1 <= r_r1
    rec_sel2 = greedy_sa_recycle(frec, srec, k=2, target_s=20, seed=43)
    r_bound2 = Fraction(math.ceil(math.sqrt(29 / len(rec_sel2)) * 10000), 10000)
    l_r2, r_r2, c_r2, _ = verify_selection_exact(rec, frec, srec, rec_sel2, r_bound2)
    assert l_r2 <= r_r2
    print(f"  [PASS] RECYCLE (F_29, d=7, M=29): 4w eq@r=3 (|N|=12); 1w 2-site eq@r=3 (|N|=9); "
          f"word-dep k=1 |S|={len(rec_sel1)} (r<={c_r1/len(rec_sel1):.4f}), k=2 |S|={len(rec_sel2)} (r<={math.sqrt(c_r2/len(rec_sel2)):.4f})")

    # 2. Exact Uniform Small Benchmarks
    print("\n--- 2. Exact Small Benchmarks (MILP status=0, exact Fraction verified) ---")
    for name, w, r_frac, r_lo in [
        ("I_3", I_3, Fraction(3, 1), 2.999),
        ("PTS30_VFREE_H1", PTS30_VFREE_H1, Fraction(3, 1), 2.999),
        ("PTS32_GLOBAL_LIFT", PTS32_GLOBAL_LIFT, Fraction(3, 1), 2.999),
        ("I_33", I_33, Fraction(33, 10), 3.299),
    ]:
        fw, sw = sep_matrix(w, 7)
        red = count_redundant_sites(w, fw, sw)
        assert red == 0
        s1, _ = prove_exact_r_min(w, fw, sw, k_max=1, r_exact_hi=r_frac, r_strict_lo=r_lo)
        s2, _ = prove_exact_r_min(w, fw, sw, k_max=2, r_exact_hi=r_frac, r_strict_lo=r_lo)
        l_t, r_t, c_t, kc_t = verify_selection_exact(w, fw, sw, s2, T_LO)
        assert l_t < r_t
        wt = sum(float(T_LO) ** (-f.bit_count()) for f in fw)
        print(f"  [PROVED] {name:18s} (d={len(w[0])}, M={len(w):2d}, red=0, w@T={wt:.5f}): "
              f"r_min^(1)=r_min^(1,2)={float(r_frac):.6f} (proved > {r_lo:.3f}; |S|={len(s2)}, k={kc_t}, |N|={c_t})")

    # Verify exact fixed-mask punctures on I_33, PTS30, PTS32
    for name, w, exp_f1, exp_f2 in [("PTS30", PTS30_VFREE_H1, 10, 3), ("PTS32", PTS32_GLOBAL_LIFT, 10, 3), ("I_33", I_33, 10, 3)]:
        _, sw = sep_matrix(w, 7)
        b1 = max(len(exact_fixed_mask_max_is(sw, 1 << j)[0]) for j in range(3))
        b2 = max(len(exact_fixed_mask_max_is(sw, (1 << j) | (1 << k))[0]) for j, k in combinations(range(3), 2))
        assert b1 == exp_f1 and b2 == exp_f2

    # 3. I_108 (d=4, M=108): exact 1-site resistance vs 2-site collapse!
    print("\n--- 3. I_108 (d=4, M=108): 1-Site Resistance vs 2-Site Collapse ---")
    f108, s108 = sep_matrix(I_108, 7)
    assert count_redundant_sites(I_108, f108, s108) == 0
    wt108 = sum(float(T_LO) ** (-f.bit_count()) for f in f108)
    best_f1_108 = 0
    for j in range(4):
        sel_j, st_j = exact_fixed_mask_max_is(s108, 1 << j, tlim=15.0)
        assert st_j == 0, f"I_108 fix1 site {j} not optimal"
        best_f1_108 = max(best_f1_108, len(sel_j))
    assert best_f1_108 == 32
    assert Fraction(108, 32) > T_HI
    # Exact single-site H_i check on sites 0 and 1 (proved negative at T_LO!)
    for site in (0, 1):
        out_h = exact_single_site_milp(s108, site, float(T_LO), tlim=20.0)
        assert out_h["status"] == 0 and out_h["obj"] < -1.68 and out_h["dual"] < -1.68
        print(f"  [PROVED] I_108 H_{site}: st=0, obj=dual={out_h['obj']:+.5f} < 0 (|S|={out_h['n_sel']}, |N|={out_h['n_cl']})")
    # Exact fixed 2-site collapse!
    sel10_108, st_108 = exact_fixed_mask_max_is(s108, (1 << 2) | (1 << 3), tlim=15.0)
    assert st_108 == 0 and len(sel10_108) == 10
    l108, r108, c108, kc108 = verify_selection_exact(I_108, f108, s108, [(x, (1 << 2) | (1 << 3)) for x in sel10_108], T_LO)
    assert l108 < r108 and c108 == 108 and kc108 == (0, 10)
    print(f"  [PASS] I_108 (red=0, w@T={wt108:.5f}): fix1={best_f1_108} (108/32=3.3750 > T_HI), "
          f"fix2=10 (sqrt(10.8)={math.sqrt(10.8):.6f} < T_LO, exact margin={float(r108-l108):+.5e})")

    # 4. Mixed-length incidence-minimal partial families
    print("\n--- 4. Mixed-Length Incidence-Minimal Partial Families ---")
    for name, base, dk, check_milp in [("I_33", I_33, 9, True), ("I_33", I_33, 12, True), ("I_108", I_108, 40, False), ("I_108", I_108, 70, False)]:
        best_w, best_del = max((make_mixed_incidence_minimal(base, dk, sd) for sd in range(10)), key=lambda t: t[1])
        fw, sw = sep_matrix(best_w, 7)
        assert count_redundant_sites(best_w, fw, sw) == 0
        dhist = dict(sorted(Counter(f.bit_count() for f in fw).items()))
        wt = sum(float(T_LO) ** (-f.bit_count()) for f in fw)
        if check_milp:
            o1 = solve_milp_fixed_r(best_w, fw, sw, k_max=1, r=float(T_LO), time_limit=15.0)
            o2 = solve_milp_fixed_r(best_w, fw, sw, k_max=2, r=float(T_LO), time_limit=15.0)
            assert o1["status"] == 0 and o2["status"] == 0
            l1, r1, c1, kc1 = verify_selection_exact(best_w, fw, sw, o1["sel"], T_LO)
            l2, r2, c2, kc2 = verify_selection_exact(best_w, fw, sw, o2["sel"], T_LO)
            assert l1 < r1 and l2 < r2
            print(f"  [PASS] {name}-drop{dk} (M={len(best_w)}, del={best_del}, d={dhist}, w@T={wt:.4f}): "
                  f"k1 margin={float(r1-l1):+.4f} (|S|={len(o1['sel'])}), k2 margin={float(r2-l2):+.4f} (|S|={len(o2['sel'])})")
        else:
            o1 = solve_milp_fixed_r(best_w, fw, sw, k_max=1, r=float(T_LO), time_limit=15.0) if len(best_w) <= 40 else None
            if o1 and o1["sel"]:
                l1, r1, c1, _ = verify_selection_exact(best_w, fw, sw, o1["sel"], T_LO)
                assert l1 < r1
                print(f"  [PASS] {name}-drop{dk} (M={len(best_w)}, del={best_del}, d={dhist}, w@T={wt:.4f}): "
                      f"k1 st={o1['status']} margin={float(r1-l1):+.4f} (|S|={len(o1['sel'])})")
            else:
                print(f"  [INFO] {name}-drop{dk} (M={len(best_w)}, del={best_del}, d={dhist}, w@T={wt:.4f}) constructed (red=0)")

    # 5. I_367 (d=5, M=367): ONLY small power surviving fixed 2-site puncture!
    print("\n--- 5. I_367 (d=5, M=367): Candidate 2-Site-Resistant Witness ---")
    f367, s367 = sep_matrix(I_367, 7)
    assert count_redundant_sites(I_367, f367, s367) == 0
    wt367 = sum(float(T_LO) ** (-f.bit_count()) for f in f367)
    assert Fraction(367, 33) > T_HI * T_HI  # Exact proof using Lean alpha(C_7^3) = 33
    assert Fraction(367, 108) > T_HI
    min_cl1 = min(sum(1 for y in range(367) if y == x or (s367[x][y] & ~(1 << j)) == 0) for x in range(367) for j in range(5))
    min_cl2 = min(
        sum(1 for y in range(367) if y == x or (s367[x][y] & ~((1 << j) | (1 << k))) == 0)
        for x in range(367) for j, k in combinations(range(5), 2)
    )
    assert min_cl1 == 6 and min_cl2 == 23
    # Perturbation check around fixed-mask 33-word subcode {3,4} (mask=24)
    m_base = (1 << 3) | (1 << 4)
    s33, st33 = exact_fixed_mask_max_is(s367, m_base, tlim=20.0)
    assert len(s33) == 33
    all_masks = [(1 << j, 1) for j in range(5)] + [((1 << j) | (1 << k), 2) for j, k in combinations(range(5), 2)]
    pos33 = {y: i for i, y in enumerate(s33)}
    # Direct additions (0 drops)
    add0 = [
        (x, mm) for x in range(367) if x not in pos33
        for mm, _ in all_masks if all(s367[x][y] & ~(mm | m_base) for y in s33)
    ]
    assert len(add0) == 0
    # Drop 1 -> add 2 (k=2) must be 0; drop 1 -> add 2 (k=1) must keep |N[S]| > 32*T^2 + 2*T
    by_cb = []
    for x in range(367):
        sx = s367[x]
        for mm, mk in all_masks:
            if x in pos33 and mm == m_base:
                continue
            cb = 0
            for i, y in enumerate(s33):
                if y == x or (sx[y] & ~(mm | m_base)) == 0:
                    cb |= 1 << i
            if cb.bit_count() <= 2:
                by_cb.append((x, mm, mk, cb))
    drop1_k2 = 0
    drop1_other_best_margin = -1e9
    for i, d1 in enumerate(s33):
        dm = 1 << i
        cands = [(x, mm, mk) for (x, mm, mk, cb) in by_cb if (cb & ~dm) == 0]
        for a_i in range(len(cands)):
            xa, ma, ka = cands[a_i]
            for b_i in range(a_i + 1, len(cands)):
                xb, mb, kb = cands[b_i]
                if xa != xb and (s367[xa][xb] & ~(ma | mb)):
                    if ka == 2 and kb == 2:
                        drop1_k2 += 1
                    else:
                        sel = [(y, m_base) for y in s33 if y != d1] + [(xa, ma), (xb, mb)]
                        l_s, r_s, c_s, _ = verify_selection_exact(I_367, f367, s367, sel, T_LO)
                        # multiply by T_LO^5 for readable margin
                        margin = float((r_s - l_s) * (T_LO ** 5))
                        assert margin < 0
                        drop1_other_best_margin = max(drop1_other_best_margin, margin)
    assert drop1_k2 == 0
    # Drop 2 -> add 3 (k=2) must be 0
    by_cb2: dict[int, list[int]] = {}
    for idx, (x, mm, mk, cb) in enumerate(by_cb):
        if mk == 2:
            by_cb2.setdefault(cb, []).append(idx)
    drop2_k2 = 0
    for i, j in combinations(range(33), 2):
        dm = (1 << i) | (1 << j)
        pool = [idx for cb, idxs in by_cb2.items() if (cb & ~dm) == 0 for idx in idxs]
        if len(pool) >= 3:
            for a_i in range(len(pool)):
                xa, ma, _, _ = by_cb[pool[a_i]]
                for b_i in range(a_i + 1, len(pool)):
                    xb, mb, _, _ = by_cb[pool[b_i]]
                    if xa == xb or not (s367[xa][xb] & ~(ma | mb)):
                        continue
                    for c_i in range(b_i + 1, len(pool)):
                        xc, mc, _, _ = by_cb[pool[c_i]]
                        if xc != xa and xc != xb and (s367[xa][xc] & ~(ma | mc)) and (s367[xb][xc] & ~(mb | mc)):
                            drop2_k2 += 1
    assert drop2_k2 == 0
    print(f"  [PROVED] I_367 (red=0, w@T={wt367:.5f}): fixed-2-site sqrt(367/33)={math.sqrt(367/33):.6f} > T_HI "
          f"(alpha(C_7^3)=33 exact); min|N1|={min_cl1}, min|N2|={min_cl2}")
    print(f"  [CHECKED] I_367 around mask-{{3,4}} s33 (st={st33}): add0=0, drop1->add2(k=2)=0, "
          f"drop2->add3(k=2)=0, best drop1->add2(k=1) margin={drop1_other_best_margin:+.3f} (all < 0)")

    print(f"\nALL CHECKS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
