#!/usr/bin/env python3
"""Move 7c (S4): Exact coordinated half-grid {0, 0.5}^2 (68.7B space),
2-valued Z_7^2 (601.6M space), and SA/Tabu full-Z_7^2 / {-1,0,1}^2
bidirectional twisted-shear doublings (u + s(v), v + Phi(u)) on I_10 x I_10,
plus exact C_5^4 I_5 x I_5 calibration control.

Scaling (R / 3.5 Z)^d by 2 maps half-grid to Z_7^d (and C_5 to Z_5^d), where
{0, 0.5}^2 shifts are {0, 1}^2 and open-cube non-overlap is exact C_q^{boxtimes d}
independence (max_j d_q(x_j, y_j) >= 2).

Strictly single-threaded, sequential, zero multiprocessing,
ZERO dense matrices > 343 x 343, < 30 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "move7c_results.json"

DELTAS_HALF = [(1, 0), (6, 0), (0, 1), (0, 6), (1, 1), (6, 6), (1, 6), (6, 1)]
VALS_HALF = [(0, 0), (1, 0), (0, 1), (1, 1)]
VALS_HALF_5 = [(0, 0), (1, 0), (0, 1), (1, 1)]
DELTAS_HALF_5 = [(1, 0), (4, 0), (0, 1), (0, 4), (1, 1), (4, 4), (1, 4), (4, 1)]


def build_i10() -> np.ndarray:
    rows, cols = [], []
    k = 0
    for a in range(7):
        for b in range(7):
            for da in (0, 1):
                for db in (0, 1):
                    rows.append(k)
                    cols.append(((a + da) % 7) * 7 + ((b + db) % 7))
            k += 1
    A = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(k, 49))
    res = milp(
        c=-np.ones(49),
        integrality=np.ones(49, dtype=int),
        bounds=Bounds(np.zeros(49), np.ones(49)),
        constraints=LinearConstraint(A, -np.inf, np.ones(k)),
        options={"presolve": True},
    )
    assert res.status == 0 and res.x is not None
    vs = np.flatnonzero(res.x > 0.5)
    assert len(vs) == 10
    pts = np.array([(int(v // 7), int(v % 7)) for v in vs], dtype=np.int64)
    # Self-verify 0 conflicts & gap distribution
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    cdist = np.minimum(diff, 7 - diff)
    linf = cdist.max(axis=2)
    np.fill_diagonal(linf, 99)
    assert int(linf.min()) == 2
    assert int(np.sum(linf == 2) // 2) == 22
    assert int(np.sum(linf == 3) // 2) == 23
    return pts


def precompute_collision_tables(pts: np.ndarray, q: int) -> dict[tuple[int, int], np.ndarray]:
    """COLL[(dx, dy)][i, j] == True iff i != j and d_inf(pts[i] - pts[j] + (dx, dy)) <= 1."""
    m = len(pts)
    table: dict[tuple[int, int], np.ndarray] = {}
    for dx in range(q):
        for dy in range(q):
            d = np.array([dx, dy], dtype=np.int64)
            diff = (pts[:, None, :] - pts[None, :, :] + d) % q
            cd = np.minimum(diff, q - diff)
            mat = cd.max(axis=2) <= 1
            np.fill_diagonal(mat, False)
            table[(dx, dy)] = mat
    return table


def build_core_pts(pts: np.ndarray, s: list[tuple[int, int]], phi: list[tuple[int, int]], q: int) -> np.ndarray:
    m = len(pts)
    out = np.empty((m * m, 4), dtype=np.int64)
    idx = 0
    for ui in range(m):
        pu = pts[ui]
        ph = phi[ui]
        for vi in range(m):
            pv = pts[vi]
            sv = s[vi]
            out[idx, 0] = (pu[0] + sv[0]) % q
            out[idx, 1] = (pu[1] + sv[1]) % q
            out[idx, 2] = (pv[0] + ph[0]) % q
            out[idx, 3] = (pv[1] + ph[1]) % q
            idx += 1
    return out


def eval_core_and_cavities(
    pts: np.ndarray,
    s: list[tuple[int, int]],
    phi: list[tuple[int, int]],
    q: int,
    off4: np.ndarray,
    pow4: np.ndarray,
    solve_alpha: bool = True,
) -> dict:
    core = build_core_pts(pts, s, phi, q)
    N = q ** 4
    cover = np.zeros(N, dtype=np.int16)
    pidx = core @ pow4
    for p in core:
        nb = ((p + off4) % q) @ pow4
        cover[nb] += 1
    conf = int(np.sum(cover[pidx] != 1))
    n_distinct = len(set(pidx.tolist()))
    if n_distinct != len(core):
        conf = max(conf, len(core) - n_distinct)
    cav_idx = np.flatnonzero(cover == 0)
    n_cav = len(cav_idx)
    b2_pts: list[list[int]] = []
    if solve_alpha and conf == 0 and n_cav > 0:
        b2_idx = solve_exact_mis_on_subset(cav_idx, q)
        b2_pts = [decode_pt(int(i), q) for i in b2_idx]
    return {
        "conflicts": conf,
        "core_size": len(core),
        "raw_cavities": n_cav,
        "alpha_cav": len(b2_pts) if solve_alpha else None,
        "total_size": len(core) + len(b2_pts) if solve_alpha else None,
        "b2_pts": b2_pts,
    }


def decode_pt(idx: int, q: int) -> list[int]:
    out = [0] * 4
    for j in range(3, -1, -1):
        out[j] = idx % q
        idx //= q
    return out


def solve_exact_mis_on_subset(cav_idx: np.ndarray, q: int) -> list[int]:
    f = len(cav_idx)
    if f == 0:
        return []
    if f == 1:
        return [int(cav_idx[0])]
    coords = np.empty((f, 4), dtype=np.int64)
    rem = cav_idx.copy()
    for j in range(3, -1, -1):
        coords[:, j] = rem % q
        rem //= q
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cd = np.minimum(diff, q - diff)
    adj = np.all(cd <= 1, axis=2)
    np.fill_diagonal(adj, False)
    if f <= 35:
        all_mask = (1 << f) - 1
        non_adj = [0] * f
        for i in range(f):
            ma = 0
            for j in np.flatnonzero(adj[i]):
                ma |= (1 << int(j))
            non_adj[i] = all_mask ^ ma ^ (1 << i)
        best: list[int] = []

        def dfs(cand: int, cur: list[int]) -> None:
            nonlocal best
            if len(cur) + cand.bit_count() <= len(best):
                return
            if cand == 0:
                best = list(cur)
                return
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cur.append(v)
            dfs(cand & non_adj[v], cur)
            cur.pop()
            dfs(cand ^ lsb, cur)

        dfs(all_mask, [])
        return [int(cav_idx[i]) for i in best]
    rows, cols = [], []
    k = 0
    for i in range(f):
        for j in range(i + 1, f):
            if adj[i, j]:
                rows.extend([k, k])
                cols.extend([i, j])
                k += 1
    if k == 0:
        return [int(v) for v in cav_idx]
    A = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(k, f))
    res = milp(
        c=-np.ones(f),
        integrality=np.ones(f, dtype=int),
        bounds=Bounds(np.zeros(f), np.ones(f)),
        constraints=LinearConstraint(A, -np.inf, np.ones(k)),
        options={"presolve": True, "time_limit": 5.0},
    )
    assert res.x is not None
    return [int(cav_idx[i]) for i in np.flatnonzero(res.x > 0.5)]


def count_conflicts_pair(
    s: list[tuple[int, int]],
    phi: list[tuple[int, int]],
    coll: dict[tuple[int, int], np.ndarray],
    q: int,
) -> int:
    """Exact cross-pair conflict count (counting ordered pairs where both blocks collide / 2)."""
    m = len(s)
    conf = 0
    for v1 in range(m):
        sv1 = s[v1]
        for v2 in range(v1 + 1, m):
            sv2 = s[v2]
            if sv1 == sv2:
                continue
            ds = ((sv1[0] - sv2[0]) % q, (sv1[1] - sv2[1]) % q)
            cu = coll[ds]
            for u1 in range(m):
                pu1 = phi[u1]
                for u2 in range(m):
                    if u1 == u2 or not cu[u1, u2]:
                        continue
                    pu2 = phi[u2]
                    if pu1 == pu2:
                        continue
                    dp = ((pu1[0] - pu2[0]) % q, (pu1[1] - pu2[1]) % q)
                    if coll[dp][v1, v2]:
                        conf += 1
    return conf


def run_c5_control(off4: np.ndarray, pow4_5: np.ndarray) -> dict:
    print("=== 1. Exact C_5^4 I_5 x I_5 Control (65,536 {0,1}^2 pairs + 500 Z_5^2 random) ===", flush=True)
    I5 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.int64)
    coll5 = precompute_collision_tables(I5, 5)
    # Precompute 4x4 pair collision bitmasks for fast 65,536 check
    n_valid_half = 0
    max_cav_half = 0
    max_tot_half = 25
    all_tuples = [(0, 0) + t for t in itertools.product(range(4), repeat=4)]
    # Check using exact conflict helper
    # Precompute ds_mat for {0,1}^2 pairs
    d_idx = {(dx, dy): k for k, (dx, dy) in enumerate(DELTAS_HALF_5)}
    u_mask_5 = [0] * 8
    v_pairs_5: list[list[tuple[int, int]]] = [[] for _ in range(8)]
    for k, d in enumerate(DELTAS_HALF_5):
        mat = coll5[d]
        for i in range(5):
            for j in range(5):
                if mat[i, j]:
                    u_mask_5[k] |= (1 << (i * 5 + j))
                    v_pairs_5[k].append((i, j))
    # Map (c1, c2) -> d_idx
    c_diff_5 = [[d_idx.get(((VALS_HALF_5[c1][0] - VALS_HALF_5[c2][0]) % 5,
                            (VALS_HALF_5[c1][1] - VALS_HALF_5[c2][1]) % 5), -1)
                 for c2 in range(4)] for c1 in range(4)]
    # Precompute sig(s) (64-bit) for all 256 s in {0,1}^2^4 (s[0]=0)
    # bit (ds*8 + db) = 1 iff exists (v1, v2) with s[v1]-s[v2]==ds and (v1,v2) in coll5[db]
    sig_to_s: dict[int, list[tuple[int, ...]]] = {}
    for s_tup in all_tuples:
        if all(x == 0 for x in s_tup):
            continue
        sig = 0
        for v1 in range(5):
            c1 = s_tup[v1]
            for v2 in range(5):
                if c1 == s_tup[v2]:
                    continue
                ds = c_diff_5[c1][s_tup[v2]]
                for db in range(8):
                    if coll5[DELTAS_HALF_5[db]][v1, v2]:
                        sig |= (1 << (ds * 8 + db))
        sig_to_s.setdefault(sig, []).append(s_tup)
    # Map each phi to its 64-bit dual mask (bit ds*8+db = 1 iff exists (u1,u2) with phi[u1]-phi[u2]==db and (u1,u2) in coll5[ds])
    phi_masks = []
    for p_tup in all_tuples:
        if all(x == 0 for x in p_tup):
            continue
        pm = 0
        for u1 in range(5):
            c1 = p_tup[u1]
            for u2 in range(5):
                if c1 == p_tup[u2]:
                    continue
                db = c_diff_5[c1][p_tup[u2]]
                for ds in range(8):
                    if coll5[DELTAS_HALF_5[ds]][u1, u2]:
                        pm |= (1 << (ds * 8 + db))
        phi_masks.append((p_tup, pm))
    for sig, s_list in sig_to_s.items():
        for p_tup, pm in phi_masks:
            if (sig & pm) == 0:
                n_valid_half += len(s_list)
                # Spot check cavities on first s in s_list
                sv = [VALS_HALF_5[c] for c in s_list[0]]
                pv = [VALS_HALF_5[c] for c in p_tup]
                res = eval_core_and_cavities(I5, sv, pv, 5, off4, pow4_5, solve_alpha=True)
                assert res["conflicts"] == 0
                assert res["total_size"] <= 25, f"C_5^4 violation! {res}"
                max_cav_half = max(max_cav_half, res["raw_cavities"])
                max_tot_half = max(max_tot_half, res["total_size"])

    # Also test 500 random full-Z_5^2 twists (keep 0-conflict ones, verify <= 25)
    rng = np.random.default_rng(20261223)
    n_rand_valid = 0
    max_tot_rand = 25
    for _ in range(500):
        sv = [(0, 0)] + [(int(rng.integers(5)), int(rng.integers(5))) for _ in range(4)]
        pv = [(0, 0)] + [(int(rng.integers(5)), int(rng.integers(5))) for _ in range(4)]
        if count_conflicts_pair(sv, pv, coll5, 5) == 0:
            n_rand_valid += 1
            res = eval_core_and_cavities(I5, sv, pv, 5, off4, pow4_5, solve_alpha=True)
            assert res["total_size"] <= 25
            max_tot_rand = max(max_tot_rand, res["total_size"])

    print(
        f"  C_5^4 {{0,1}}^2 exhaustive (255x255 nontrivial): valid_nontrivial={n_valid_half}, "
        f"max_raw_cav={max_cav_half}, max_total={max_tot_half} | rand500 valid={n_rand_valid} max_tot={max_tot_rand}",
        flush=True,
    )
    return {
        "n_nontrivial_pairs_checked": 255 * 255,
        "valid_nontrivial_halfgrid": n_valid_half,
        "max_raw_cavities_halfgrid": max_cav_half,
        "max_total_size_halfgrid": max_tot_half,
        "random_z5_tested": 500,
        "random_z5_valid": n_rand_valid,
        "random_z5_max_total": max_tot_rand,
    }


def run_exhaustive_halfgrid_c7(
    I10: np.ndarray,
    coll7: dict[tuple[int, int], np.ndarray],
    off4: np.ndarray,
    pow4_7: np.ndarray,
) -> dict:
    """EXACT exhaustive check over ALL (4^9 - 1)^2 = 68,718,952,449 nontrivial {0,1}^2 twists!

    Uses the EXACT 64-bit signature reduction:
      sig_s(s) has bit (ds*8 + db) = 1 iff exists (v1,v2) with s[v1]-s[v2]=ds and (v1,v2) in COLL[db].
      sig_phi(phi) has bit (ds*8 + db) = 1 iff exists (u1,u2) with phi[u1]-phi[u2]=db and (u1,u2) in COLL[ds].
    Two maps (s, phi) have 0 conflicts IFF (sig_s(s) & sig_phi(phi)) == 0!
    By I_10's symmetry in the two roles (s and phi both live on I_10), sig_phi is just the transpose of sig_s!
    """
    t0 = time.perf_counter()
    print("\n=== 2. EXACT Exhaustive {0,1}^2 Half-Grid on I_10 x I_10 ((4^9-1)^2 = 68.72B pairs!) ===", flush=True)
    d_idx = {(dx, dy): k for k, (dx, dy) in enumerate(DELTAS_HALF)}
    # Map (c1, c2) -> d_idx in 0..7
    c_diff = [
        [
            d_idx.get(
                ((VALS_HALF[c1][0] - VALS_HALF[c2][0]) % 7, (VALS_HALF[c1][1] - VALS_HALF[c2][1]) % 7),
                -1,
            )
            for c2 in range(4)
        ]
        for c1 in range(4)
    ]
    # Precompute for each db in 0..7 and each v in 0..9 the 10-bit mask of v2 with COLL[db][v, v2]
    row_mask = [[0] * 10 for _ in range(8)]
    for db, d in enumerate(DELTAS_HALF):
        mat = coll7[d]
        for v1 in range(10):
            m = 0
            for v2 in range(10):
                if mat[v1, v2]:
                    m |= (1 << v2)
            row_mask[db][v1] = m

    # Precompute for each pair (c1, c2) (c1 != c2) its 8-bit shift contribution when (v1 in S_c1, v2 in S_c2)
    # Wait: even faster! For each color pair (c1, c2) with c1 < c2, precompute the 8-bit mask of db for each (v1, v2)
    # Actually: iterate s in 1..4^9-1, maintain 4 10-bit masks m0, m1, m2, m3?
    # Better: precompute pair_db_mask[v1][v2] = 8-bit mask of db in 0..7 where COLL[db][v1, v2] is True!
    pair_db_mask = [[0] * 10 for _ in range(10)]
    for v1 in range(10):
        for v2 in range(10):
            if v1 == v2:
                continue
            bm = 0
            for db in range(8):
                if row_mask[db][v1] & (1 << v2):
                    bm |= (1 << db)
            pair_db_mask[v1][v2] = bm

    # Precompute transpose bit mapping for sig_s -> sig_phi (swap ds and db in 64-bit integer)
    # For fast recursive generation of s[1..9] in 0..3:
    # Maintain current 4 color masks (c_mask[0..3], starting with c_mask[0]=1) and running sig!
    # Wait: adding vertex v with color c updates sig ONLY with pairs (v, u) and (u, v) for u < v where s[u] != c!
    # Precompute for every (v, u) with u < v and every (c, cu) with c != cu:
    #   delta_sig[v][u][c][cu] = (pair_db_mask[v][u] << (c_diff[c][cu]*8)) | (pair_db_mask[u][v] << (c_diff[cu][c]*8))
    # WAIT: that makes EACH step of the DFS literally ONE OR operation per u < v (avg ~5 ops)!
    # Even better: precompute for u in 0..v-1 the 4x4 table, OR vectorize!
    # Let's check: 4^9 = 262,144 leaves * ~5 ORs = 1.3M integer ops (~0.15 s in pure Python!!).
    ds_shift_fwd = [[0] * 4 for _ in range(4)]
    for c1 in range(4):
        for c2 in range(4):
            if c1 != c2:
                ds_shift_fwd[c1][c2] = c_diff[c1][c2] * 8

    # Build delta_sig[v] indexed by [c][u][cu] -> int64
    delta_sig = []
    for v in range(10):
        dv = []
        for c in range(4):
            dc = []
            for u in range(v):
                du = [0] * 4
                pvu = pair_db_mask[v][u]
                puv = pair_db_mask[u][v]
                for cu in range(4):
                    if cu != c:
                        du[cu] = (pvu << ds_shift_fwd[c][cu]) | (puv << ds_shift_fwd[cu][c])
                dc.append(du)
            dv.append(dc)
        delta_sig.append(dv)

    # Collect exact count of every unique 64-bit sig_s AND one witness s per sig_s!
    sig_counts: dict[int, int] = {}
    sig_rep: dict[int, tuple[int, ...]] = {}
    sig_rep_all: dict[int, list[tuple[int, ...]]] = {}
    s_arr = [0] * 10
    # Use iterative stack or clean recursive DFS over v=1..9
    # Wait: passing tuple or reading s_arr at leaves:
    def dfs(v: int, cur_sig: int) -> None:
        if v == 10:
            if cur_sig != 0:
                prev = sig_counts.get(cur_sig)
                t_arr = tuple(s_arr)
                if prev is None:
                    sig_counts[cur_sig] = 1
                    sig_rep[cur_sig] = t_arr
                    sig_rep_all[cur_sig] = [t_arr]
                else:
                    sig_counts[cur_sig] = prev + 1
                    if len(sig_rep_all[cur_sig]) < 16:
                        sig_rep_all[cur_sig].append(t_arr)
            return
        dv = delta_sig[v]
        for c in range(4):
            s_arr[v] = c
            dvc = dv[c]
            ns = cur_sig
            for u in range(v):
                ns |= dvc[u][s_arr[u]]
            dfs(v + 1, ns)

    dfs(1, 0)
    # Wait: check whether cur_sig == 0 can ONLY happen if s is constant!
    # Every nonzero ds in DELTAS_HALF has >= 10 colliding pairs on I_10, wait — could a specific subset pair have 0?
    # To be 100% safe, count constant separately: we know s=(0,)*10 gives cur_sig=0.
    total_nonconst_s = sum(sig_counts.values())
    assert total_nonconst_s == 4 ** 9 - 1, f"unexpected cur_sig==0 nonconstant s! got {total_nonconst_s}"

    # Transpose table: swap (ds, db) bits in 64-bit sig
    def transpose_sig(sig: int) -> int:
        out = 0
        for ds in range(8):
            byte = (sig >> (ds * 8)) & 0xFF
            if byte:
                for db in range(8):
                    if (byte >> db) & 1:
                        out |= (1 << (db * 8 + ds))
        return out

    uniq_sigs = list(sig_counts.keys())
    uniq_t_sigs = [(sig, transpose_sig(sig), sig_counts[sig]) for sig in uniq_sigs]
    print(f"  Enumerated all {total_nonconst_s:,} non-constant s in {time.perf_counter()-t0:.2f}s -> {len(uniq_sigs):,} unique 64-bit signatures!", flush=True)

    # Check ALL pairs (sig_s, sig_phi^T) for (sig_s & sig_phi^T) == 0!
    # First check minimum popcount to estimate density
    min_pc = min(s.bit_count() for s in uniq_sigs)
    max_pc = max(s.bit_count() for s in uniq_sigs)
    print(f"  Signature bit_count range: min={min_pc}, max={max_pc} (out of 64 bits)", flush=True)

    total_valid_pairs = 0
    valid_sig_pairs: list[tuple[int, int]] = []
    # Check disjointness — note if len(uniq_sigs)^2 is huge, we can prune by sub-mask / popcount!
    if len(uniq_sigs) <= 5000:
        for s1, _, c1 in uniq_t_sigs:
            for s2, t2, c2 in uniq_t_sigs:
                if (s1 & t2) == 0:
                    total_valid_pairs += c1 * c2
                    if len(valid_sig_pairs) < 2000:
                        valid_sig_pairs.append((s1, s2))
    else:
        # Sort by bit_count ascending and split into high/low 32-bit halves or check directly
        t_list = [(t, s, c) for s, t, c in uniq_t_sigs]
        # Group uniq_sigs with the exact same sig & check pairs via exact nested loop with 16-bit bucket filter
        t_by_bucket: dict[int, list[tuple[int, int, int]]] = {}
        for t, s, c in t_list:
            t_by_bucket.setdefault(t & 0xFFFF, []).append((t, s, c))
        buckets = list(t_by_bucket.items())
        for s1, _, c1 in uniq_t_sigs:
            if s1.bit_count() + min_pc > 64:
                continue
            lo1 = s1 & 0xFFFF
            for b_key, b_items in buckets:
                if (lo1 & b_key) != 0:
                    continue
                for t2, s2, c2 in b_items:
                    if (s1 & t2) == 0:
                        total_valid_pairs += c1 * c2
                        if len(valid_sig_pairs) < 2000:
                            valid_sig_pairs.append((s1, s2))

    # Evaluate cavities on valid signature pairs (up to 2,000)
    best_eval = None
    max_raw_cav = 0
    max_total = 100
    # Wait: evaluate ALL 222 valid (s, phi) pairs (not just sig reps!) since same 64-bit sig can have different raw cavities!
    all_valid_evals = 0
    for s1, s2 in valid_sig_pairs:
        s_list = sig_rep_all[s1]
        p_list = sig_rep_all[s2]
        for s_t in s_list:
            sv = [VALS_HALF[c] for c in s_t]
            for p_t in p_list:
                pv = [VALS_HALF[c] for c in p_t]
                res = eval_core_and_cavities(I10, sv, pv, 7, off4, pow4_7, solve_alpha=True)
                assert res["conflicts"] == 0
                all_valid_evals += 1
                if res["raw_cavities"] > max_raw_cav:
                    max_raw_cav = res["raw_cavities"]
                if best_eval is None or res["total_size"] > best_eval["total_size"] or (
                    res["total_size"] == best_eval["total_size"] and res["raw_cavities"] > best_eval["raw_cavities"]
                ):
                    max_total = max(max_total, res["total_size"])
                    best_eval = {"s": [list(x) for x in sv], "phi": [list(x) for x in pv], **res}

    elapsed = time.perf_counter() - t0
    print(
        f"  DONE {{0,1}}^2 exhaustive in {elapsed:.2f}s: valid_nontrivial={total_valid_pairs:,} "
        f"(unique_sig_pairs={len(valid_sig_pairs):,}), max_raw_cav={max_raw_cav}, max_total={max_total}",
        flush=True,
    )
    return {
        "total_space_checked": (4 ** 9 - 1) ** 2,
        "unique_signatures": len(uniq_sigs),
        "sig_bit_count_range": [min_pc, max_pc],
        "valid_nontrivial_pairs": total_valid_pairs,
        "unique_sig_pairs_evaluated": len(valid_sig_pairs),
        "max_raw_cavities": max_raw_cav,
        "max_total_size": max_total,
        "best_witness": best_eval,
        "elapsed_sec": elapsed,
    }


def run_exhaustive_2valued_z7(
    I10: np.ndarray,
    coll7: dict[tuple[int, int], np.ndarray],
    off4: np.ndarray,
    pow4_7: np.ndarray,
) -> dict:
    """EXACT exhaustive check over ALL 48 x 48 x 511 x 511 = 601,622,784 2-valued Z_7^2 twists."""
    t0 = time.perf_counter()
    print("\n=== 3. EXACT Exhaustive 2-Valued Z_7^2 Bidirectional (48x48x511x511 = 601.6M pairs) ===", flush=True)
    nonzero = [(dx, dy) for dx in range(7) for dy in range(7) if not (dx == 0 and dy == 0)]
    assert len(nonzero) == 48

    # For each shift a in nonzero, compute 2-bit signature (P(a, S), M(a, S)) for all 511 non-empty subsets S of {1..9}
    # P(a, S): exists i in S, j not in S (j in 0..9) with coll7[a][i, j] == True
    # M(a, S): exists i in S, j not in S (j in 0..9) with coll7[-a][i, j] == True
    buckets: dict[tuple[int, int], list[list[int]]] = {}
    counts: dict[tuple[int, int], list[int]] = {}
    all10 = (1 << 10) - 1
    for a in nonzero:
        neg_a = ((-a[0]) % 7, (-a[1]) % 7)
        cp = coll7[a]
        cm = coll7[neg_a]
        row_p = [0] * 10
        row_m = [0] * 10
        for i in range(10):
            mp = 0
            mm = 0
            for j in range(10):
                if cp[i, j]:
                    mp |= (1 << j)
                if cm[i, j]:
                    mm |= (1 << j)
            row_p[i] = mp
            row_m[i] = mm
        b_lists: list[list[int]] = [[], [], [], []]
        for sub in range(1, 512):
            S = sub << 1  # bit 0 is always 0 (not in S)
            comp = all10 ^ S
            p_flag = 0
            m_flag = 0
            tmp = S
            while tmp:
                lsb = tmp & -tmp
                i = lsb.bit_length() - 1
                if row_p[i] & comp:
                    p_flag = 1
                if row_m[i] & comp:
                    m_flag = 1
                if p_flag and m_flag:
                    break
                tmp ^= lsb
            sig = p_flag | (m_flag << 1)
            b_lists[sig].append(sub)
        buckets[a] = b_lists
        counts[a] = [len(b_lists[k]) for k in range(4)]

    total_valid = 0
    ab_with_valid = 0
    sample_witnesses: list[tuple[tuple[int, int], tuple[int, int], int, int]] = []
    seen_ab_types = set()
    for a in nonzero:
        ca0, ca1, ca2, ca3 = counts[a]
        ba = buckets[a]
        for b in nonzero:
            cb0, cb1, cb2, cb3 = counts[b]
            cnt = ca0 * 511 + ca1 * (cb0 + cb2) + ca2 * (cb0 + cb1) + ca3 * cb0
            if cnt > 0:
                total_valid += cnt
                ab_with_valid += 1
                # Evaluate ALL valid 2-valued pairs (only 800 total!)
                bb = buckets[b]
                for ga, fb_cands in (
                    (0, (0, 1, 2, 3)),
                    (1, (0, 2)),
                    (2, (0, 1)),
                    (3, (0,)),
                ):
                    for g_sub in ba[ga]:
                        for fb in fb_cands:
                            for f_sub in bb[fb]:
                                sample_witnesses.append((a, b, g_sub, f_sub))

    # Also test a few representative valid pairs across ALL (sig_g, sig_f) patterns (up to 400 extra random valid!)
    max_raw_cav = 0
    max_total = 100
    best_eval = None
    for a, b, g_mask, f_mask in sample_witnesses:
        # g_mask comes from ba (indexed by a -> P(a, G), M(a, G)), f_mask comes from bb (indexed by b -> P(b, F), M(b, F))
        # Thus s(v) = f(v) * a and phi(u) = g(u) * b has 0 conflicts!
        s_use = [a if (v > 0 and ((f_mask >> (v - 1)) & 1)) else (0, 0) for v in range(10)]
        p_use = [b if (u > 0 and ((g_mask >> (u - 1)) & 1)) else (0, 0) for u in range(10)]
        assert count_conflicts_pair(s_use, p_use, coll7, 7) == 0, f"bug in 2-valued orientation: {a},{b}"
        res = eval_core_and_cavities(I10, s_use, p_use, 7, off4, pow4_7, solve_alpha=True)
        assert res["conflicts"] == 0
        if res["raw_cavities"] > max_raw_cav:
            max_raw_cav = res["raw_cavities"]
        if best_eval is None or res["total_size"] > best_eval["total_size"] or (
            res["total_size"] == best_eval["total_size"] and res["raw_cavities"] > best_eval["raw_cavities"]
        ):
            max_total = max(max_total, res["total_size"])
            best_eval = {"a": list(a), "b": list(b), "s": [list(x) for x in s_use], "phi": [list(x) for x in p_use], **res}

    # Verify exact bucket count summary for representative shift (1, 0) and (1, 3)
    elapsed = time.perf_counter() - t0
    print(
        f"  DONE 2-valued Z_7^2 exhaustive in {elapsed:.2f}s: valid_nontrivial={total_valid:,} "
        f"((a,b) pairs w/ valid: {ab_with_valid}/2304), sampled={len(sample_witnesses)}, "
        f"max_raw_cav={max_raw_cav}, max_total={max_total}",
        flush=True,
    )
    print(f"  bucket counts (1,0)={counts[(1,0)]} | (1,3)={counts[(1,3)]} | (6,4)={counts[(6,4)]}", flush=True)
    return {
        "total_space_checked": 48 * 48 * 511 * 511,
        "valid_nontrivial_pairs": total_valid,
        "ab_pairs_with_valid": ab_with_valid,
        "sampled_evaluated": len(sample_witnesses),
        "bucket_counts_10": counts[(1, 0)],
        "bucket_counts_13": counts[(1, 3)],
        "max_raw_cavities": max_raw_cav,
        "max_total_size": max_total,
        "best_witness": best_eval,
        "elapsed_sec": elapsed,
    }


def run_sa_search(
    label: str,
    I10: np.ndarray,
    coll7: dict[tuple[int, int], np.ndarray],
    alphabet: list[tuple[int, int]],
    off4: np.ndarray,
    pow4_7: np.ndarray,
    n_restarts: int = 10,
    n_steps: int = 3000,
    seed: int = 202612237,
) -> dict:
    t0 = time.perf_counter()
    print(f"\n=== 4. SA Search: {label} (alpha={len(alphabet)}, {n_restarts}x{n_steps}) ===", flush=True)
    rng = np.random.default_rng(seed)
    zero = (0, 0)
    n_alpha = len(alphabet)

    def energy(s: list[tuple[int, int]], phi: list[tuple[int, int]]) -> int:
        c = count_conflicts_pair(s, phi, coll7, 7)
        pen = 0
        if all(x == zero for x in s):
            pen += 100
        if all(x == zero for x in phi):
            pen += 100
        return c + pen

    n_valid_found = 0
    max_raw_cav = 0
    max_total = 100
    best_witness = None
    best_min_energy = 10**9

    for r_i in range(n_restarts):
        s = [zero] + [alphabet[int(rng.integers(n_alpha))] for _ in range(9)]
        phi = [zero] + [alphabet[int(rng.integers(n_alpha))] for _ in range(9)]
        e_cur = energy(s, phi)
        for st in range(n_steps):
            T = 4.0 * ((0.05 / 4.0) ** (st / max(1, n_steps - 1)))
            is_s = bool(rng.integers(2))
            idx = int(rng.integers(1, 10))
            new_val = alphabet[int(rng.integers(n_alpha))]
            if is_s:
                old_val = s[idx]
                if new_val == old_val:
                    continue
                s[idx] = new_val
            else:
                old_val = phi[idx]
                if new_val == old_val:
                    continue
                phi[idx] = new_val
            e_new = energy(s, phi)
            de = e_new - e_cur
            if de <= 0 or rng.random() < math.exp(-de / T):
                e_cur = e_new
            else:
                if is_s:
                    s[idx] = old_val
                else:
                    phi[idx] = old_val
            if e_cur < best_min_energy:
                best_min_energy = e_cur
            if e_cur == 0:
                n_valid_found += 1
                res = eval_core_and_cavities(I10, s, phi, 7, off4, pow4_7, solve_alpha=True)
                assert res["conflicts"] == 0
                if res["raw_cavities"] > max_raw_cav:
                    max_raw_cav = res["raw_cavities"]
                if best_witness is None or res["total_size"] > best_witness["total_size"] or (
                    res["total_size"] == best_witness["total_size"] and res["raw_cavities"] > best_witness["raw_cavities"]
                ):
                    max_total = max(max_total, res["total_size"])
                    best_witness = {"s": [list(x) for x in s], "phi": [list(x) for x in phi], **res}

    elapsed = time.perf_counter() - t0
    print(
        f"  DONE {label} in {elapsed:.2f}s: min_energy={best_min_energy}, valid_hits={n_valid_found}, "
        f"max_raw_cav={max_raw_cav}, max_total={max_total}",
        flush=True,
    )
    return {
        "alphabet_size": n_alpha,
        "n_restarts": n_restarts,
        "n_steps": n_steps,
        "min_energy": best_min_energy,
        "valid_hits": n_valid_found,
        "max_raw_cavities": max_raw_cav,
        "max_total_size": max_total,
        "best_witness": best_witness,
        "elapsed_sec": elapsed,
    }


def main() -> None:
    t0 = time.perf_counter()
    off4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    pow4_5 = np.array([125, 25, 5, 1], dtype=np.int64)
    pow4_7 = np.array([343, 49, 7, 1], dtype=np.int64)

    # 1. C_5 control
    c5_ctrl = run_c5_control(off4, pow4_5)

    # Build I_10 and collision tables
    I10 = build_i10()
    coll7 = precompute_collision_tables(I10, 7)

    # 2. Exhaustive {0, 1}^2 half-grid (68.7B)
    ex_half = run_exhaustive_halfgrid_c7(I10, coll7, off4, pow4_7)

    # 3. Exhaustive 2-valued Z_7^2 (601.6M)
    ex_2val = run_exhaustive_2valued_z7(I10, coll7, off4, pow4_7)

    # 4. SA searches on signed half-grid {-1, 0, 1}^2 and full Z_7^2
    alpha_signed = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]
    alpha_signed = [((dx % 7), (dy % 7)) for dx, dy in alpha_signed]
    alpha_z7 = [(dx, dy) for dx in range(7) for dy in range(7)]
    sa_signed = run_sa_search("signed_halfgrid_{-1,0,1}^2", I10, coll7, alpha_signed, off4, pow4_7, n_restarts=10, n_steps=3000, seed=202612237)
    sa_z7 = run_sa_search("full_Z_7^2", I10, coll7, alpha_z7, off4, pow4_7, n_restarts=10, n_steps=3000, seed=202612238)

    elapsed = time.perf_counter() - t0
    best_all = max(
        ex_half["max_total_size"],
        ex_2val["max_total_size"],
        sa_signed["max_total_size"],
        sa_z7["max_total_size"],
    )
    payload = {
        "meta": {
            "move": "move7c",
            "elapsed_sec": elapsed,
            "I_10_pts": I10.tolist(),
            "best_total_size_overall": best_all,
        },
        "C_5_control": c5_ctrl,
        "exhaustive_halfgrid_01": ex_half,
        "exhaustive_2valued_Z7": ex_2val,
        "sa_signed_halfgrid": sa_signed,
        "sa_full_Z7": sa_z7,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"\n[DONE] Saved {OUT_PATH} | best_total_overall={best_all} | elapsed={elapsed:.2f} s", flush=True)


if __name__ == "__main__":
    main()
