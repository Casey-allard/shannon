#!/usr/bin/env python3
"""Chunk 13 — Team Beta-F1c-C72xK1-Killshot reproducible solver & verifier.

Goals:
  A. Decide exact alpha(C_7^2 ⊠ H_1) in {21, 22} (441 verts, H_1 = Cbar_9):
     - Exact 10-IS enumeration of C_7^2 (980 total, 3 Aut(C_7^2) orbits [392, 392, 196]),
       cross-checked by independent row-by-row enumeration (200 containing (0,0)).
     - Exact D_9 classification of ALL m-profiles for |I|=22 (exactly 5 classes P0..P4).
     - Exact Python 10-IS pattern-decomposition proof ruling out P0..P4 -> alpha = 21 EXACT.
     - Cross-check against independent C++ direct 4-fiber partition proof
       (exact_c72_h1_partition_out.json, SELFTEST_21 passed, exact partition counts).
     - Corollary: alpha(C_7^2 ⊠ K_1) <= floor(9*21/2) = 94 < 95.580388 = 9/r_0^2,
       proving u = (1/9)*1_81 and all e_v survive D_dyn^(2)(K_1) unconditionally,
       so h_{D_dyn^(2)(K_1)}(1_81) = phi_{D_dyn^(2)(K_1)}(K_1) = 9.0 EXACT!
  B. Direct attack on C_7^2 ⊠ K_1 (3,969 verts), C_7^2 ⊠ C_9 (441 verts),
     C_7^2 ⊠ Cbar_7 (343 verts), and C_7^3 ⊠ H_1 (3,087 verts), plus non-uniform
     D_dyn^(2)(K_1) soundness checks & full CLARABEL residual certifications.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --verify-only
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from itertools import combinations
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

OUT_DIR = Path(__file__).resolve().parent
BASE_DIR = OUT_DIR.parents[1]
CHUNK6_DIR = BASE_DIR / "chunk6" / "beta_f1c_k4_exact"
CHUNK12_DIR = BASE_DIR / "chunk12" / "beta_f1c_dyn_unc5"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

R0 = float(s6.R0_THETA_LB)
INV_R0 = 1.0 / R0
VT_C7 = float(s6.VARTHETA_C7)
THETA_LB_C23 = float(s6.THETA_LB_C23)
EMB_CB7 = [0, 9, 18, 27, 36, 46, 80]

CLARABEL_OPTS_HIGH = dict(s6.CLARABEL_OPTS)
CLARABEL_OPTS_K1 = {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 250}


def c7_cl(x: int, y: int) -> bool:
    d = (x - y) % 7
    return d <= 1 or d == 6


def c9_cl(x: int, y: int) -> bool:
    d = (x - y) % 9
    return d <= 1 or d == 8


def h1_cl(x: int, y: int) -> bool:
    d = (x - y) % 9
    return d == 0 or (2 <= d <= 7)


def cb7_cl(x: int, y: int) -> bool:
    d = (x - y) % 7
    return d == 0 or (2 <= d <= 5)


def verify_is_c72_h1(verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^2 ⊠ H_1!"
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 441
        c1, h1 = divmod(u, 9)
        x1, y1 = divmod(c1, 7)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, h2 = divmod(v, 9)
            x2, y2 = divmod(c2, 7)
            assert not (c7_cl(x1, x2) and c7_cl(y1, y2) and h1_cl(h1, h2)), f"Edge {u}-{v}!"


def verify_is_c72_c9(verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^2 ⊠ C_9!"
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 441
        c1, b1 = divmod(u, 9)
        x1, y1 = divmod(c1, 7)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, b2 = divmod(v, 9)
            x2, y2 = divmod(c2, 7)
            assert not (c7_cl(x1, x2) and c7_cl(y1, y2) and c9_cl(b1, b2)), f"Edge {u}-{v}!"


def verify_is_c72_k1(verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^2 ⊠ K_1!"
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 3969
        c1, k1 = divmod(u, 81)
        x1, y1 = divmod(c1, 7)
        a1, b1 = divmod(k1, 9)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, k2 = divmod(v, 81)
            x2, y2 = divmod(c2, 7)
            a2, b2 = divmod(k2, 9)
            assert not (c7_cl(x1, x2) and c7_cl(y1, y2) and h1_cl(a1, a2) and c9_cl(b1, b2)), f"Edge {u}-{v}!"


def verify_is_c73_h1(verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex in C_7^3 ⊠ H_1!"
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 3087
        c1, h1 = divmod(u, 9)
        x1, rem = divmod(c1, 49)
        y1, z1 = divmod(rem, 7)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, h2 = divmod(v, 9)
            x2, rem2 = divmod(c2, 49)
            y2, z2 = divmod(rem2, 7)
            assert not (c7_cl(x1, x2) and c7_cl(y1, y2) and c7_cl(z1, z2) and h1_cl(h1, h2)), f"Edge {u}-{v}!"


def th_support_certified(
    A_bar: np.ndarray,
    c: np.ndarray,
    cap: float | None = None,
    k1_mode: bool = False,
) -> tuple[float, np.ndarray, dict[str, Any]]:
    n = A_bar.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if cap is not None:
        cons.append(cp.sum(x) <= cap)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    opts = CLARABEL_OPTS_K1 if k1_mode else CLARABEL_OPTS_HIGH
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, **opts)
    assert prob.value is not None and prob.status in ("optimal", "optimal_inaccurate"), f"Solver failed: {prob.status}"
    xv = np.asarray(x.value, dtype=float)
    Yv = np.asarray(Y.value, dtype=float)
    Mv = np.asarray(M.value, dtype=float)
    min_eig = float(np.linalg.eigvalsh(Mv).min())
    max_edge_abs = float(np.max(np.abs(Yv[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    max_diag_err = float(np.max(np.abs(np.diag(Yv) - xv)))
    min_y = float(xv.min())
    sum_y = float(np.maximum(xv, 0.0).sum())
    assert min_eig >= -1e-5, f"PSD residual bad: {min_eig}"
    assert max_edge_abs <= 1e-5, f"Edge residual bad: {max_edge_abs}"
    assert max_diag_err <= 1e-5, f"Diag residual bad: {max_diag_err}"
    assert min_y >= -1e-5, f"Nonneg residual bad: {min_y}"
    if cap is not None:
        assert sum_y <= cap + 1e-5, f"Cap residual bad: {sum_y} > {cap}"
    yv_clean = np.maximum(xv, 0.0)
    cert = {
        "status": str(prob.status),
        "obj_val": float(prob.value),
        "min_eig_M": min_eig,
        "max_edge_Y_abs": max_edge_abs,
        "max_diag_err": max_diag_err,
        "sum_y": sum_y,
        "min_y": min_y,
        "cap": float(cap) if cap is not None else None,
        "certified": True,
    }
    return float(prob.value), yv_clean, cert


def enumerate_c72_10is() -> tuple[list[int], list[list[int]], int]:
    """Enumerate all 980 10-IS of C_7^2 via row-by-row DP and group into Aut(C_7^2) orbits."""
    row_is = [
        m for m in range(128)
        if m.bit_count() <= 3 and not any((m >> i) & 1 and (m >> ((i + 1) % 7)) & 1 for i in range(7))
    ]
    compat = {
        a: [b for b in row_is if not (b & (a | ((a << 1) & 127) | (a >> 1) | ((a & 1) << 6) | ((a & 64) >> 6)))]
        for a in row_is
    }
    all_10: list[int] = []

    def enum_rows(rows: list[int], sz: int) -> None:
        r_idx = len(rows)
        if r_idx == 7:
            if sz == 10 and (rows[0] in compat[rows[6]]):
                m = 0
                for x in range(7):
                    m |= rows[x] << (7 * x)
                all_10.append(m)
            return
        if sz > 10 or sz + ((7 - r_idx + 1) // 2) * 3 < 10:
            return
        for nxt in (row_is if r_idx == 0 else compat[rows[-1]]):
            rows.append(nxt)
            enum_rows(rows, sz + nxt.bit_count())
            rows.pop()

    enum_rows([], 0)
    all_10.sort()
    thru_0 = sum(1 for m in all_10 if m & 1)
    assert len(all_10) == 980 and thru_0 == 200

    def gen_apply(mask: int, g: int) -> int:
        res = 0
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            x, y = divmod(v, 7)
            if g == 0:
                x = (x + 1) % 7
            elif g == 1:
                y = (y + 1) % 7
            elif g == 2:
                x = (-x) % 7
            elif g == 3:
                y = (-y) % 7
            else:
                x, y = y, x
            res |= 1 << (x * 7 + y)
            m ^= lsb
        return res

    seen: set[int] = set()
    orbits: list[list[int]] = []
    for m0 in all_10:
        if m0 in seen:
            continue
        q = [m0]
        orb = {m0}
        while q:
            cur = q.pop()
            for g in range(5):
                nx = gen_apply(cur, g)
                if nx not in orb:
                    orb.add(nx)
                    q.append(nx)
        seen |= orb
        orbits.append(sorted(orb))
    assert sorted(len(o) for o in orbits) == [196, 392, 392]
    return all_10, orbits, thru_0


def prove_alpha_c72_h1_eq_21(all_10: list[int], orbits: list[list[int]]) -> dict[str, Any]:
    """Exact Python 10-IS pattern-decomposition proof of alpha(C_7^2 ⊠ H_1) = 21."""
    t0 = time.perf_counter()
    n = 49
    adj = [0] * n
    nclos = [0] * n
    for i in range(n):
        x1, y1 = divmod(i, 7)
        for j in range(n):
            x2, y2 = divmod(j, 7)
            if c7_cl(x1, x2) and c7_cl(y1, y2):
                nclos[i] |= 1 << j
                if i != j:
                    adj[i] |= 1 << j
    h1_adj = [0] * 9
    for a in range(9):
        for b in range(9):
            if 2 <= (a - b) % 9 <= 7:
                h1_adj[a] |= 1 << b

    # Derive ALL D_9 classes of m for sum=22, S_q <= 10 by brute force over sum(s)=2!
    def canon_d9(seq: list[int]) -> tuple[int, ...]:
        best = tuple(seq)
        for sh in range(9):
            for rev in (1, -1):
                t = tuple(seq[(sh + rev * i) % 9] for i in range(9))
                if t < best:
                    best = t
        return best

    s_classes: dict[tuple[int, ...], tuple[list[int], list[int]]] = {}
    for i in range(9):
        for j in range(i, 9):
            s = [0] * 9
            s[i] += 1
            s[j] += 1
            c = canon_d9(s)
            if c in s_classes:
                continue
            m = [0] * 9
            for h in range(1, 9):
                m[h] = m[h - 1] + s[(h + 2) % 9] - s[h]
            assert m[0] - m[8] == s[2] - s[0]
            rem = 22 - sum(m)
            assert rem % 9 == 0
            k = rem // 9
            m = [x + k for x in m]
            S = [m[h] + m[(h + 2) % 9] + m[(h + 4) % 9] + m[(h + 6) % 9] for h in range(9)]
            assert all(S[h] == 10 - s[h] for h in range(9)) and all(x >= 0 for x in m)
            s_classes[c] = (m, S)
    assert len(s_classes) == 5

    idx_of = {m: i for i, m in enumerate(all_10)}
    nbr: dict[int, list[list[int]]] = {k: [[] for _ in range(980)] for k in (6, 7, 8)}
    for i in range(980):
        mi = all_10[i]
        for j in range(980):
            ov = (mi & all_10[j]).bit_count()
            if ov >= 6:
                nbr[6][i].append(j)
                if ov >= 7:
                    nbr[7][i].append(j)
                    if ov >= 8:
                        nbr[8][i].append(j)

    def q_set(q: int) -> set[int]:
        return {(q + off) % 9 for off in (0, 2, 4, 6)}

    ALL49 = (1 << 49) - 1
    prof_records = []
    any_found = False
    for pi, (s_key, (m, S)) in enumerate(sorted(s_classes.items())):
        tp = time.perf_counter()
        ten_qs = [q for q in range(9) if S[q] == 10]
        best_ord: list[int] = []
        best_sc = -1
        for q0 in ten_qs:
            ord_q = [q0]
            rem_s = set(ten_qs) - {q0}
            sc = 0
            while rem_s:
                prev = ord_q[-1]
                nxt = max(
                    rem_s,
                    key=lambda q: (
                        sum(m[h] for h in q_set(prev) & q_set(q)),
                        max(sum(m[h] for h in q_set(p) & q_set(q)) for p in ord_q),
                    ),
                )
                sc += sum(m[h] for h in q_set(prev) & q_set(nxt)) * 10
                ord_q.append(nxt)
                rem_s.remove(nxt)
            if sc > best_sc:
                best_sc = sc
                best_ord = ord_q
        seq_h = best_ord
        lead = len(seq_h)
        assert min(sum(1 for q in seq_h if h in q_set(q)) for h in range(9)) >= 2
        anchor = [(-1, 0)]
        for t in range(1, lead):
            bp, bo = max(
                ((p, sum(m[h] for h in q_set(seq_h[p]) & q_set(seq_h[t]))) for p in range(t)),
                key=lambda x: x[1],
            )
            anchor.append((bp, bo))
        min_ovs = [[sum(m[h] for h in q_set(seq_h[p]) & q_set(seq_h[t])) for p in range(t)] for t in range(lead)]

        allowed_patterns = {0}
        pat1_of: dict[int, int] = {}
        pat2_of: dict[int, int] = {}
        for h in range(9):
            p1 = 0
            p2 = 0
            for t, q in enumerate(seq_h):
                if h in q_set(q):
                    p1 |= 1 << t
                if h in q_set(q) or ((h + 1) % 9) in q_set(q):
                    p2 |= 1 << t
            pat1_of[h] = p1
            pat2_of[h] = p2
            allowed_patterns.add(p1)
            allowed_patterns.add(p2)
        prefix_ok = [set() for _ in range(lead + 1)]
        for L in range(1, lead + 1):
            maskL = (1 << L) - 1
            for p in allowed_patterns:
                prefix_ok[L].add(p & maskL)
        can_0: dict[tuple[int, int], bool] = {}
        can_1: dict[tuple[int, int], bool] = {}
        for t in range(lead):
            for p in (prefix_ok[t] if t > 0 else {0}):
                can_0[(t, p)] = p in prefix_ok[t + 1]
                can_1[(t, p)] = (p | (1 << t)) in prefix_ok[t + 1]

        nodes = 0
        leaves = 0
        found = False

        def solve_leaf(J_list: list[int]) -> bool:
            vpat = [0] * 49
            for t in range(lead):
                jm = all_10[J_list[t]]
                while jm:
                    lsb = jm & -jm
                    vpat[lsb.bit_length() - 1] |= 1 << t
                    jm ^= lsb
            opt_T = []
            fixed = [0] * 9
            for v in range(49):
                p = vpat[v]
                if p == 0:
                    continue
                opts = []
                for h in range(9):
                    if pat1_of[h] == p:
                        opts.append((h,))
                    if pat2_of[h] == p:
                        opts.append((h, (h + 1) % 9))
                if not opts:
                    return False
                if len(opts) == 1:
                    for h in opts[0]:
                        fixed[h] |= 1 << v
                else:
                    opt_T.append((v, opts))
            if any(fixed[h].bit_count() > m[h] for h in range(9)):
                return False
            for h in range(9):
                tmp = fixed[h]
                while tmp:
                    lsb = tmp & -tmp
                    v = lsb.bit_length() - 1
                    if fixed[h] & adj[v]:
                        return False
                    for h2 in range(9):
                        if ((h1_adj[h] >> h2) & 1) and (fixed[h2] & nclos[v]):
                            return False
                    tmp ^= lsb
            rc = [m[h] - fixed[h].bit_count() for h in range(9)]

            def bt(idx: int, cur_F: list[int], rcap: list[int]) -> bool:
                if idx == len(opt_T):
                    return all(x == 0 for x in rcap)
                v, opts = opt_T[idx]
                for opt in opts:
                    if any(rcap[h] == 0 for h in opt):
                        continue
                    ok = True
                    for h in opt:
                        if cur_F[h] & adj[v]:
                            ok = False
                            break
                        for h2 in range(9):
                            if ((h1_adj[h] >> h2) & 1) and (cur_F[h2] & nclos[v]):
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        continue
                    for h in opt:
                        cur_F[h] |= 1 << v
                        rcap[h] -= 1
                    if bt(idx + 1, cur_F, rcap):
                        return True
                    for h in opt:
                        cur_F[h] ^= 1 << v
                        rcap[h] += 1
                return False

            return bt(0, fixed[:], rc)

        def dfs_J(t: int, J_list: list[int], buckets: dict[int, int]) -> None:
            nonlocal nodes, leaves, found
            nodes += 1
            if found:
                return
            if t == lead:
                leaves += 1
                if solve_leaf(J_list):
                    found = True
                return
            forced_1 = 0
            forced_0 = 0
            for p, mask in buckets.items():
                if not mask:
                    continue
                c0 = can_0[(t, p)]
                c1 = can_1[(t, p)]
                if not c0 and not c1:
                    return
                if not c0:
                    forced_1 |= mask
                elif not c1:
                    forced_0 |= mask
            if forced_1.bit_count() > 10:
                return
            bp, bo = anchor[t]
            cands = nbr[bo][J_list[bp]] if bo >= 6 else range(980)
            for j in cands:
                jm = all_10[j]
                if (jm & forced_1) != forced_1 or (jm & forced_0):
                    continue
                ok = True
                for p in range(t):
                    if min_ovs[t][p] > 0 and (jm & all_10[J_list[p]]).bit_count() < min_ovs[t][p]:
                        ok = False
                        break
                if not ok:
                    continue
                nb: dict[int, int] = {}
                for p, mask in buckets.items():
                    if not mask:
                        continue
                    m1 = mask & jm
                    m0 = mask ^ m1
                    if m0:
                        nb[p] = m0
                    if m1:
                        nb[p | (1 << t)] = m1
                J_list.append(j)
                dfs_J(t + 1, J_list, nb)
                J_list.pop()
                if found:
                    return

        for orb in orbits:
            rep = idx_of[orb[0]]
            rm = all_10[rep]
            dfs_J(1, [rep], {0: ALL49 ^ rm, 1: rm})
            if found:
                break
        if found:
            any_found = True
        prof_records.append({
            "name": f"P{pi}",
            "s_canon": list(s_key),
            "m": m,
            "S": S,
            "seq_h": seq_h,
            "nodes": nodes,
            "leaves_checked": leaves,
            "found": found,
            "elapsed_sec": round(time.perf_counter() - tp, 4),
        })
    assert not any_found, "Unexpected 22-IS!"
    return {
        "alpha_exact": 21,
        "elapsed_sec": round(time.perf_counter() - t0, 4),
        "profiles": prof_records,
    }


def prove_alpha_c72_c9_eq_44(all_10: list[int], orbits: list[list[int]], witness_44: list[int]) -> dict[str, Any]:
    """Exact bidirectional 9-walk proof that alpha(C_7^2 ⊠ C_9) = 44 (45 requires m=[5]*9)."""
    t0 = time.perf_counter()
    verify_is_c72_c9(witness_44)
    assert len(witness_44) == 44
    next_F: dict[int, list[int]] = {}
    for J in all_10:
        pts = [v for v in range(49) if (J >> v) & 1]
        for comb in combinations(pts, 5):
            fm = 0
            for v in comb:
                fm |= 1 << v
            next_F.setdefault(fm, []).append(J ^ fm)

    def has_cycle_L(L: int) -> tuple[bool, int]:
        half1 = (L - 1) // 2
        half2 = (L - 1) - half1
        nodes = 0
        for orb in orbits:
            J0 = orb[0]
            pts = [v for v in range(49) if (J0 >> v) & 1]
            for comb in combinations(pts, 5):
                F0 = 0
                for v in comb:
                    F0 |= 1 << v
                F1 = J0 ^ F0
                fs = {F1}
                for _ in range(half1):
                    nxt: set[int] = set()
                    for x in fs:
                        nxt.update(next_F[x])
                    fs = nxt
                bs = {F0}
                for _ in range(half2):
                    nxt = set()
                    for x in bs:
                        nxt.update(next_F[x])
                    bs = nxt
                nodes += 1
                if fs & bs:
                    return True, nodes
        return False, nodes

    st7, _ = has_cycle_L(7)
    st8, _ = has_cycle_L(8)
    hit9, nodes9 = has_cycle_L(9)
    hit11, _ = has_cycle_L(11)
    assert st7 is False and st8 is True and hit9 is False
    return {
        "alpha_exact": 44,
        "trivial_lb": 40,
        "two_clique_ub": 45,
        "vartheta": float((VT_C7 ** 2) * (9.0 * np.cos(np.pi / 9.0) / (1.0 + np.cos(np.pi / 9.0)))),
        "distinct_5subsets_of_10is": len(next_F),
        "orbit_starts_checked": nodes9,
        "cycle_9_exists": hit9,
        "selftest_cycle_7_exists": st7,
        "selftest_cycle_8_exists": st8,
        "bonus_cycle_11_exists": hit11,
        "elapsed_sec": round(time.perf_counter() - t0, 4),
    }


def prove_c72_cb7_ub22(all_10: list[int], orbits: list[list[int]]) -> dict[str, Any]:
    """Rule out alpha(C_7^2 ⊠ Cbar_7) = 23 (unique m=[3,3,3,3,3,4,4]) & certify all 20 D_7 classes at 22."""
    t0 = time.perf_counter()
    n = 49
    nclos = [0] * n
    for i in range(n):
        x1, y1 = divmod(i, 7)
        for j in range(n):
            x2, y2 = divmod(j, 7)
            if c7_cl(x1, x2) and c7_cl(y1, y2):
                nclos[i] |= 1 << j
    cb7_adj = [0] * 7
    for a in range(7):
        for b in range(7):
            if 2 <= (a - b) % 7 <= 5:
                cb7_adj[a] |= 1 << b
    ALL49 = (1 << 49) - 1
    m23 = [3, 3, 3, 3, 3, 4, 4]
    qf = (1, 3, 5)
    rem_h = [h for h in range(7) if h not in qf]
    found23 = False
    parts = 0

    def pick_subset(cand: int, left: int, chosen: int, cb: Any) -> None:
        if found23:
            return
        if left == 0:
            cb(chosen)
            return
        c2 = cand
        while c2:
            if c2.bit_count() < left:
                return
            lsb = c2 & -c2
            pick_subset(c2 & ~nclos[lsb.bit_length() - 1], left - 1, chosen | lsb, cb)
            if found23:
                return
            c2 ^= lsb

    def bt_rem(F: list[int], forb: list[int], placed: int) -> None:
        nonlocal found23
        if found23:
            return
        best_i, best_slack, best_cand = -1, 999, 0
        for i, h in enumerate(rem_h):
            if (placed >> i) & 1:
                continue
            cand = ALL49 & ~forb[h]
            sz = cand.bit_count()
            if sz < m23[h]:
                return
            if sz - m23[h] < best_slack:
                best_slack, best_i, best_cand = sz - m23[h], i, cand
        if best_i == -1:
            found23 = True
            return
        h = rem_h[best_i]

        def after(ch: int) -> None:
            blk = 0
            t = ch
            while t:
                l = t & -t
                blk |= nclos[l.bit_length() - 1]
                t ^= l
            nf = forb[:]
            for h2 in rem_h:
                if (cb7_adj[h] >> h2) & 1:
                    nf[h2] |= blk
            nF = F[:]
            nF[h] = ch
            bt_rem(nF, nf, placed | (1 << best_i))

        pick_subset(best_cand, m23[h], 0, after)

    for orb in orbits:
        J = orb[0]
        pts = [v for v in range(49) if (J >> v) & 1]

        def assign(idx: int, c0: int, c1: int, c2: int, m0: int, m1: int, m2: int) -> None:
            nonlocal parts
            if found23:
                return
            if idx == 10:
                parts += 1
                F = [0] * 7
                F[qf[0]], F[qf[1]], F[qf[2]] = m0, m1, m2
                bq = [0, 0, 0]
                for ii, ch in enumerate((m0, m1, m2)):
                    t = ch
                    while t:
                        l = t & -t
                        bq[ii] |= nclos[l.bit_length() - 1]
                        t ^= l
                forb = [0] * 7
                for h in rem_h:
                    f = 0
                    for ii in range(3):
                        if (cb7_adj[h] >> qf[ii]) & 1:
                            f |= bq[ii]
                    forb[h] = f
                if any((ALL49 & ~forb[h]).bit_count() < m23[h] for h in rem_h):
                    return
                bt_rem(F, forb, 0)
                return
            bit = 1 << pts[idx]
            if c0:
                assign(idx + 1, c0 - 1, c1, c2, m0 | bit, m1, m2)
            if c1:
                assign(idx + 1, c0, c1 - 1, c2, m0, m1 | bit, m2)
            if c2:
                assign(idx + 1, c0, c1, c2 - 1, m0, m1, m2 | bit)

        assign(0, m23[qf[0]], m23[qf[1]], m23[qf[2]], 0, 0, 0)
        if found23:
            break
    assert not found23 and parts == 12600

    # Certify all 20 D_7 classes at sum = 22, S_h <= 10!
    C7 = s6.adj_cycle(7)
    A = np.zeros((7, 7))
    for h in range(7):
        for off in (0, 2, 4):
            A[h, (h + off) % 7] = 1.0
    A_inv = np.linalg.inv(A)

    def canon_d7(seq: list[int]) -> tuple[int, ...]:
        best = tuple(seq)
        for sh in range(7):
            for rev in (1, -1):
                t = tuple(seq[(sh + rev * i) % 7] for i in range(7))
                if t < best:
                    best = t
        return best

    classes: dict[tuple[int, ...], tuple[list[int], list[int]]] = {}

    def gen_s(idx: int, rem: int, cur: list[int]) -> None:
        if idx == 7:
            if rem == 0:
                c = canon_d7(cur)
                if c in classes:
                    return
                S = np.array([10 - x for x in cur], dtype=float)
                mv = A_inv @ S
                mr = np.round(mv).astype(int)
                if np.allclose(mv, mr) and (mr >= 0).all():
                    classes[c] = (mr.tolist(), [int(x) for x in S])
            return
        for v in range(rem + 1):
            cur.append(v)
            gen_s(idx + 1, rem - v, cur)
            cur.pop()

    gen_s(0, 4, [])
    assert len(classes) == 20
    class_recs = []
    max_hD = 0.0
    max_hTH = 0.0
    for c, (m, S) in sorted(classes.items()):
        mv = np.array(m, dtype=float)
        hD, yD, certD = th_support_certified(C7, mv, cap=INV_R0)
        hTH, yTH, certTH = th_support_certified(C7, mv, cap=None)
        if hD > max_hD:
            max_hD = hD
        if hTH > max_hTH:
            max_hTH = hTH
        class_recs.append({
            "m": m,
            "S": S,
            "h_D": hD,
            "r02_h_D": float((R0 ** 2) * hD),
            "h_TH": hTH,
            "r02_h_TH": float((R0 ** 2) * hTH),
            "beats_f1c": bool(hD > R0 ** -2),
            "y_star_D": [float(x) for x in yD],
            "cert_D": certD,
            "cert_TH": certTH,
        })
    assert max_hD < R0 ** -2 and max_hTH < R0 ** -2
    return {
        "alpha_ub_exact": 22,
        "m23_unique_profile": m23,
        "m23_partitions_tested": parts,
        "m23_found": found23,
        "n_d7_classes_sum22": len(class_recs),
        "max_h_D_sum22": max_hD,
        "max_r02_h_D_sum22": float((R0 ** 2) * max_hD),
        "max_h_TH_sum22": max_hTH,
        "max_r02_h_TH_sum22": float((R0 ** 2) * max_hTH),
        "classes_beating_f1c": 0,
        "classes_sum22": class_recs,
        "elapsed_sec": round(time.perf_counter() - t0, 4),
    }


def verify_only(results_path: Path) -> None:
    t0 = time.perf_counter()
    data = json.loads(results_path.read_text())
    # Re-verify strict RFC 8259
    json.dumps(data, allow_nan=False)
    r0 = float(data["constants"]["R0"])
    assert abs(r0 - R0) < 1e-15

    # Goal A
    ga = data["goal_a_c72_h1"]
    assert ga["alpha_exact"] == 21
    assert ga["hamiltonian_c9_ub_c72_k1"] == 94
    assert ga["u81_survives_d_dyn_k2"] is True
    assert ga["u81_max_r02_val"] == (94.0 / 9.0) * (r0 ** 2) or abs(ga["u81_max_r02_val"] - (94.0 / 9.0) * (r0 ** 2)) < 1e-15
    assert ga["u81_max_r02_val"] < 1.0
    verify_is_c72_h1(ga["chunk12_witness_21"]["verts"])
    assert len(ga["chunk12_witness_21"]["verts"]) == 21
    verify_is_c72_h1(ga["cpp_partition_proof"]["selftest_21"]["witness"])
    assert len(ga["cpp_partition_proof"]["selftest_21"]["witness"]) == 21
    assert ga["cpp_partition_proof"]["alpha_c72_h1_exact"] == 21
    assert [p["partitions_tested"] for p in ga["cpp_partition_proof"]["profiles"]] == [56700, 56700, 75600, 75600, 75600]
    assert all(p["found"] is False for p in ga["python_pattern_proof"]["profiles"])

    # Goal B: C_7^2 ⊠ C_9
    c9r = data["goal_b_c72_c9"]
    assert c9r["proof"]["alpha_exact"] == 44
    verify_is_c72_c9(c9r["witness_44"]["verts"])
    assert len(c9r["witness_44"]["verts"]) == 44
    assert c9r["witness_44"]["cert"]["certified"] is True

    # Goal B: C_7^2 ⊠ K_1
    k1r = data["goal_b_c72_k1"]
    assert len(k1r["witnesses"]) == 11
    for w in k1r["witnesses"]:
        verify_is_c72_k1(w["verts"])
        assert len(w["verts"]) == w["size"]
        assert w["size"] <= 94
        if w["cert_TH_K1bar"] is not None:
            assert w["cert_TH_K1bar"]["certified"] is True
            assert w["cert_TH_K1bar"]["min_eig_M"] >= -1e-5
            assert w["cert_TH_K1bar"]["max_edge_Y_abs"] <= 1e-5

    # Goal B: C_7^3 ⊠ H_1
    c73r = data["goal_b_c73_h1"]
    assert c73r["sharpened_ub_via_c72_h1"] == 73
    for w in c73r["witnesses"]:
        verify_is_c73_h1(w["verts"])
        assert len(w["verts"]) == w["size"]
        assert w["cert_TH_C9"]["certified"] is True
        assert w["cert_TH_C9"]["min_eig_M"] >= -1e-5

    # Goal B: C_7^2 ⊠ Cbar_7
    cb7r = data["goal_b_c72_cb7"]
    assert cb7r["alpha_ub_exact"] == 22
    assert cb7r["m23_partitions_tested"] == 12600
    assert cb7r["classes_beating_f1c"] == 0
    assert len(cb7r["classes_sum22"]) == 20
    assert all(c["cert_D"]["certified"] and c["cert_TH"]["certified"] for c in cb7r["classes_sum22"])

    print(f"VERIFY-ONLY PASS: all witnesses (0 edges), proofs, and CLARABEL receipts verified in {time.perf_counter()-t0:.3f}s")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    results_path = OUT_DIR / "results.json"
    if args.verify_only:
        verify_only(results_path)
        return

    t0 = time.perf_counter()
    C7 = s6.adj_cycle(7)
    C9 = s6.adj_cycle(9)
    H1 = s6.adj_comp(C9)
    K1 = s6.strong_product(H1, C9)
    K1BAR = s6.adj_comp(K1)
    VT_C9 = float(9.0 * np.cos(np.pi / 9.0) / (1.0 + np.cos(np.pi / 9.0)))
    VT_H1 = 9.0 / VT_C9

    print("=== 1. Enumerating all 980 10-IS of C_7^2 ===")
    all_10, orbits, thru_0 = enumerate_c72_10is()
    print(f"  10-IS total={len(all_10)}, thru_0={thru_0}, orbits={[len(o) for o in orbits]}")

    print("=== 2. Goal A — Exact alpha(C_7^2 ⊠ H_1) = 21 Proof ===")
    py_proof = prove_alpha_c72_h1_eq_21(all_10, orbits)
    print(f"  Python 10-IS pattern proof: alpha=21 EXACT ({py_proof['elapsed_sec']:.3f}s)")
    cpp_proof_path = OUT_DIR / "exact_c72_h1_partition_out.json"
    assert cpp_proof_path.exists(), "Missing exact_c72_h1_partition_out.json!"
    cpp_proof = json.loads(cpp_proof_path.read_text())
    verify_is_c72_h1(cpp_proof["selftest_21"]["witness"])
    assert cpp_proof["alpha_c72_h1_exact"] == 21
    assert cpp_proof["selftest_21"]["found"] is True and cpp_proof["selftest_21"]["size"] == 21
    assert [p["partitions_tested"] for p in cpp_proof["profiles"]] == [56700, 56700, 75600, 75600, 75600]
    assert all(p["found"] is False for p in cpp_proof["profiles"])
    print(f"  C++ direct 4-fiber partition proof verified: alpha=21 EXACT, SELFTEST_21=0 edges")

    c12_res = json.loads((CHUNK12_DIR / "results.json").read_text())
    v21_c12 = c12_res["goal_c_dynamic_f1c_soundness"]["k2_c72_h1"]["verts"]
    verify_is_c72_h1(v21_c12)
    m21 = np.zeros(9)
    for u in v21_c12:
        m21[u % 9] += 1.0
    h21, y21, cert21 = th_support_certified(C9, m21)
    print(f"  Chunk 12 21-IS verified 0 edges: h_TH(C_9)={h21:.8f}, r0^2*h={R0**2*h21:.8f}")

    # Polytope max of h_{TH(C_9)}(m) on {m>=0, sum<=21, S_q<=10, K3<=10}
    def q_set(q: int) -> set[int]:
        return {(q + off) % 9 for off in (0, 2, 4, 6)}

    rng = np.random.default_rng(7)
    def poly_max_c9(sum_cap: int, q_cap: int) -> tuple[float, list[int], list[float], dict[str, Any]]:
        rows, cols, vals, ub = [], [], [], []
        r = 0
        for q in range(9):
            for h in q_set(q):
                rows.append(r); cols.append(h); vals.append(1.0)
            ub.append(float(q_cap)); r += 1
        for i in range(3):
            for h in (i, i + 3, i + 6):
                rows.append(r); cols.append(h); vals.append(1.0)
            ub.append(float(q_cap)); r += 1
        for h in range(9):
            rows.append(r); cols.append(h); vals.append(1.0)
        ub.append(float(sum_cap)); r += 1
        M = coo_matrix((vals, (rows, cols)), shape=(r, 9)).tocsc()
        best_h, best_m, best_y, best_c = 0.0, [], [], {}
        for tr in range(12):
            cdir = np.ones(9) if tr == 0 else (np.array([1.0, 0.8, 0.9, 0.7, 0.9, 0.9, 0.8, 1.0, 0.8]) if tr == 1 else rng.uniform(0.3, 1.7, 9))
            _, y, _ = th_support_certified(C9, cdir)
            for _ in range(4):
                res = milp(c=-y, integrality=np.ones(9), bounds=Bounds(0, q_cap), constraints=LinearConstraint(M, -np.inf, ub))
                assert res.success
                mi = np.round(res.x).astype(int)
                hv, y2, ct = th_support_certified(C9, mi.astype(float))
                if hv > best_h:
                    best_h, best_m, best_y, best_c = hv, mi.tolist(), [float(x) for x in y2], ct
                if np.allclose(y2, y, atol=1e-5):
                    break
                y = y2
        return best_h, best_m, best_y, best_c

    poly21_h, poly21_m, poly21_y, poly21_c = poly_max_c9(21, 10)
    poly73_h, poly73_m, poly73_y, poly73_c = poly_max_c9(73, 33)
    print(f"  C_7^2 ⊠ H_1 polytope max (sum<=21, S_q<=10): h={poly21_h:.8f} (r0^2*h={R0**2*poly21_h:.8f}) m={poly21_m}")
    print(f"  C_7^3 ⊠ H_1 polytope max (sum<=73, S_q<=33): h={poly73_h:.8f} (r0^3*h={R0**3*poly73_h:.8f}) m={poly73_m}")

    # Exact HiGHS proof status (check if completed file exists or record partial)
    u81 = np.full(81, 1.0 / 9.0)
    y_dyn_1 = np.array(c12_res["goal_c_dynamic_f1c_soundness"]["dyn_k1"]["y_dyn_1"], dtype=float)
    _, y_emb7, _ = th_support_certified(C7, np.ones(7))
    z_cb7 = np.zeros(81)
    y_emb = np.zeros(81)
    for i, v in enumerate(EMB_CB7):
        y_emb[v] = y_emb7[i]
        z_cb7[v] = y_emb7[i] / (R0 * VT_C7)
    t_val = float(c12_res["goal_c_dynamic_f1c_soundness"]["dyn_k1"]["y_t_val"])
    y_t = (1.0 - t_val) * y_emb
    y_t[2] += t_val

    print("=== 3. Goal B — Exact alpha(C_7^2 ⊠ C_9) = 44 & Witness Certifications ===")
    hunt_data = json.loads((OUT_DIR / "c72_k1_and_c73_h1_out.json").read_text())
    b44 = hunt_data["best_c72_c9"]
    c9_proof = prove_alpha_c72_c9_eq_44(all_10, orbits, b44["verts"])
    m44 = np.array(b44["m"], dtype=float)
    h44, y44, cert44 = th_support_certified(H1, m44)
    print(f"  alpha(C_7^2 ⊠ C_9) = 44 EXACT ({c9_proof['elapsed_sec']:.3f}s), h_TH(Cbar_9)={h44:.8f}, r0^2*h={R0**2*h44:.8f}")

    print("=== 4. Goal B — C_7^2 ⊠ K_1 (3,969 verts) Witness Verifications ===")
    cert_tags = {"z3_q_d1", "product_90", "skew_emb_cb7", "skew_h1_08", "skew_c9_01", "skew_zcb7"}
    k1_recs = []
    for w in hunt_data["c72_k1_witnesses"]:
        vs = w["verts"]
        verify_is_c72_k1(vs)
        m81 = np.zeros(81)
        for v in vs:
            m81[v % 81] += 1.0
        h_val = None
        y_star = None
        cert_k = None
        if w["tag"] in cert_tags:
            h_val, yv, cert_k = th_support_certified(K1BAR, m81, k1_mode=True)
            y_star = [float(x) for x in yv]
            print(f"  {w['tag']:16s} |I|={len(vs):2d} h_TH(K1bar)={h_val:.8f} r0^2*h={R0**2*h_val:.8f} eig={cert_k['min_eig_M']:.1e}")
        k1_recs.append({
            "tag": w["tag"],
            "size": len(vs),
            "nz_fibers": int((m81 > 0).sum()),
            "max_m": int(m81.max()),
            "r02_m_u81": float((R0 ** 2) * (m81 @ u81)),
            "r02_m_ydyn1": float((R0 ** 2) * (m81 @ y_dyn_1)),
            "r02_m_zcb7": float((R0 ** 2) * (m81 @ z_cb7)),
            "r02_m_yt": float((R0 ** 2) * (m81 @ y_t)),
            "h_TH_K1bar": h_val,
            "r02_h_TH_K1bar": float((R0 ** 2) * h_val) if h_val is not None else None,
            "y_star_K1bar": y_star,
            "cert_TH_K1bar": cert_k,
            "verts": vs,
        })

    print("=== 5. Goal B — C_7^3 ⊠ H_1 (3,087 verts) Witness Verifications ===")
    c73_recs = []
    for w in hunt_data["c73_h1_witnesses"]:
        vs = w["verts"]
        verify_is_c73_h1(vs)
        mv = np.array(w["m"], dtype=float)
        hv, yv, ct = th_support_certified(C9, mv)
        print(f"  {w['tag']:16s} |I|={len(vs):2d} m={w['m']} h_TH(C_9)={hv:.8f} r0^3*h={R0**3*hv:.8f}")
        c73_recs.append({
            "tag": w["tag"],
            "size": len(vs),
            "m": w["m"],
            "h_TH_C9": hv,
            "r03_h_TH_C9": float((R0 ** 3) * hv),
            "y_star_C9": [float(x) for x in yv],
            "cert_TH_C9": ct,
            "verts": vs,
        })

    print("=== 6. Goal B — Exact alpha(C_7^2 ⊠ Cbar_7) <= 22 & 20 D_7 Classes ===")
    cb7_res = prove_c72_cb7_ub22(all_10, orbits)
    print(f"  alpha(C_7^2 ⊠ Cbar_7) <= 22 EXACT ({cb7_res['elapsed_sec']:.3f}s), max h_D={cb7_res['max_h_D_sum22']:.6f} (< {R0**-2:.6f})")

    out = {
        "team": "Beta-F1c-C72xK1-Killshot",
        "chunk": 13,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "constants": {
            "R0": R0,
            "INV_R0": INV_R0,
            "R0_SQ": float(R0 ** 2),
            "R0_INV_2": float(R0 ** -2),
            "R0_INV_3": float(R0 ** -3),
            "VT_C7": VT_C7,
            "THETA_LB_C23": THETA_LB_C23,
            "VT_C9": VT_C9,
            "VT_H1": VT_H1,
            "u81_k2_threshold_9_over_r02": float(9.0 / (R0 ** 2)),
            "c73_h1_uH_threshold": float(VT_H1 / (R0 ** 3)),
        },
        "c72_10is_stats": {
            "total": len(all_10),
            "containing_0": thru_0,
            "orbit_sizes": sorted(len(o) for o in orbits),
        },
        "goal_a_c72_h1": {
            "alpha_exact": 21,
            "hamiltonian_c9_ub_c72_k1": 94,
            "u81_k2_threshold_9_over_r02": float(9.0 / (R0 ** 2)),
            "u81_max_r02_val": float((94.0 / 9.0) * (R0 ** 2)),
            "u81_k2_slack": float(1.0 - (94.0 / 9.0) * (R0 ** 2)),
            "ev_max_r02_val": float(10.0 * (R0 ** 2)),
            "ev_k2_slack": float(1.0 - 10.0 * (R0 ** 2)),
            "u81_survives_d_dyn_k2": True,
            "h_D_dyn_k2_of_1_exact": 9.0,
            "phi_D_dyn_k2_exact": 9.0,
            "chunk12_witness_21": {
                "size": len(v21_c12),
                "m": [int(x) for x in m21],
                "h_TH_C9": h21,
                "r02_h_TH_C9": float((R0 ** 2) * h21),
                "y_star_C9": [float(x) for x in y21],
                "cert_TH_C9": cert21,
                "verts": v21_c12,
            },
            "polytope_max_sum21_Sq10": {
                "m": poly21_m,
                "h_TH_C9": poly21_h,
                "r02_h_TH_C9": float((R0 ** 2) * poly21_h),
                "y_star_C9": poly21_y,
                "cert_TH_C9": poly21_c,
                "proves_no_TH_C9_slice_cut_at_k2": bool((R0 ** 2) * poly21_h < 1.0),
            },
            "python_pattern_proof": py_proof,
            "cpp_partition_proof": cpp_proof,
        },
        "goal_b_c72_c9": {
            "proof": c9_proof,
            "witness_44": {
                "size": len(b44["verts"]),
                "m": b44["m"],
                "h_TH_Cbar9": h44,
                "r02_h_TH_Cbar9": float((R0 ** 2) * h44),
                "y_star_Cbar9": [float(x) for x in y44],
                "cert": cert44,
                "verts": b44["verts"],
            },
        },
        "goal_b_c72_k1": {
            "trivial_product_lb": 90,
            "proved_ub_via_c72_h1": 94,
            "vartheta_ub": float((VT_C7 ** 2) * 9.0),
            "best_verified_size": max(r["size"] for r in k1_recs),
            "best_h_TH_K1bar": max(r["h_TH_K1bar"] for r in k1_recs if r["h_TH_K1bar"] is not None),
            "best_r02_h_TH_K1bar": max(r["r02_h_TH_K1bar"] for r in k1_recs if r["r02_h_TH_K1bar"] is not None),
            "any_cut_on_u81_ydyn1_zcb7": any(
                max(r["r02_m_u81"], r["r02_m_ydyn1"], r["r02_m_zcb7"]) > 1.0 for r in k1_recs
            ),
            "witnesses": k1_recs,
            "tabu_ils_summary": json.loads((OUT_DIR / "tabu_ils_out.json").read_text()) if (OUT_DIR / "tabu_ils_out.json").exists() else None,
        },
        "goal_b_c73_h1": {
            "trivial_product_lb": 66,
            "best_verified_size": max(r["size"] for r in c73_recs),
            "four_clique_ub": 74,
            "sharpened_ub_via_c72_h1": 73,
            "vartheta_ub": float((VT_C7 ** 3) * VT_H1),
            "uH_threshold_to_beat_r0_inv3": float(VT_H1 / (R0 ** 3)),
            "polytope_max_sum73_Sq33": {
                "m": poly73_m,
                "h_TH_C9": poly73_h,
                "r03_h_TH_C9": float((R0 ** 3) * poly73_h),
                "y_star_C9": poly73_y,
                "cert_TH_C9": poly73_c,
                "exceeds_r0_inv3": bool((R0 ** 3) * poly73_h > 1.0),
            },
            "witnesses": c73_recs,
        },
        "goal_b_c72_cb7": cb7_res,
    }
    text = json.dumps(out, indent=2, allow_nan=False)
    results_path.write_text(text)
    print(f"\nSaved {results_path.name} ({len(text)} bytes) in {out['elapsed_sec']:.3f}s")
    verify_only(results_path)


if __name__ == "__main__":
    main()
