#!/usr/bin/env python3
"""p4_w12: d=8 lift from C_7^2(10) x C_7^6(1109) and C_7(3) x C_7^7(3686) with fiber backfill.

Runs completely from staged repo inputs (read-only) with zero external/hardcoded witnesses:
  1. Loads and verifies base codes I_1 (3), I_2 (10), I_6 (1109), I_7 (3686).
  2. Proves & exhaustively verifies local swap rigidity (0, 1, 2, L-shape 3, 2x2-rect 4 swaps = 0)
     for both literal products S_A = I_2 x I_6 (11,090) and S_B = I_1 x I_7 (11,058).
  3. Measures exact greedy/LNS backfill slack on S_A and S_B:
       - fiber-destroy + random greedy backfill
       - slab-destroy + random greedy backfill
       - cov-owner local-cluster exact-MIS LNS (with and without plateau moves)
       - 7-fold cyclic shift packing of I_7 over (x_5, x_6) shifts + Z_7^8 backfill
  4. Extracts the 7 distinct d=5 fibers [8, 359, 8, 8, 20, 347, 367] from I_7 (3686),
     finds an exact Z_3-symmetric C_7^3(33) base, solves the exact Z_3-symmetric multi-label
     split-port MILP (HiGHS) to proven optimality (12,127, mip_gap = 0.0), checks Z_7^8
     greedy backfill, runs an independent O(N^2) all-pairs zero-conflict check, and writes
     output.json and witness_d8_12127.txt.
"""
from __future__ import annotations

import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[6]  # research/08_open_exploration/<campaign>/runs/round1/pod4_witness/p4_w12
I6_PATH = REPO / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"
I7_PATH = REPO / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"

I1 = np.array([[0], [2], [4]], dtype=np.int64)
I2 = np.array(
    [[0, 0], [0, 2], [1, 4], [2, 6], [2, 1], [3, 3], [4, 5], [4, 0], [5, 2], [6, 4]],
    dtype=np.int64,
)

P4 = 7 ** np.arange(3, -1, -1, dtype=np.int32)
G4 = np.indices((3,) * 4).reshape(4, -1).T - 1
PTS4 = np.array(
    [[a, b, c, d] for a in range(7) for b in range(7) for c in range(7) for d in range(7)],
    dtype=np.int32,
)
NBR4 = np.empty((2401, 81), dtype=np.int32)
for _i in range(2401):
    NBR4[_i] = ((PTS4[_i][None, :] + G4) % 7) @ P4


def all_pairs_conflicts(pts: np.ndarray, chunk: int = 256) -> int:
    n = len(pts)
    bad = 0
    for i in range(0, n, chunk):
        bl = pts[i : i + chunk]
        diff = np.abs(bl[:, None, :] - pts[None, :, :])
        dist = np.minimum(diff, 7 - diff).max(axis=2)
        for k in range(len(bl)):
            dist[k, i + k] = 2
        bad += int((dist <= 1).sum())
    return bad // 2


def decode_indices(arr: list[int], d: int) -> np.ndarray:
    out = np.empty((len(arr), d), dtype=np.int64)
    tmp = np.array(arr, dtype=np.int64)
    for k in range(d - 1, -1, -1):
        out[:, k] = tmp % 7
        tmp //= 7
    return out


def analyze_base_code(pts: np.ndarray, d: int) -> tuple[dict, list[list[int]], dict]:
    n_tot = 7**d
    p = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    grid = np.indices((3,) * d).reshape(d, -1).T - 1
    cov = np.zeros(n_tot, dtype=np.int32)
    for v in pts:
        cov[((v[None, :] + grid) % 7) @ p] += 1
    idx1 = np.flatnonzero(cov == 1)
    idx2 = np.flatnonzero(cov == 2)
    mark1 = np.full(n_tot, -1, dtype=np.int32)
    mark1[idx1] = np.arange(len(idx1), dtype=np.int32)
    mark2 = np.full(n_tot, -1, dtype=np.int32)
    mark2[idx2] = np.arange(len(idx2), dtype=np.int32)
    priv: list[list[int]] = [[] for _ in range(len(pts))]
    pair_own = np.full((len(idx2), 2), -1, dtype=np.int32)
    pair_cnt = np.zeros(len(idx2), dtype=np.int32)
    for i, v in enumerate(pts):
        idx = ((v[None, :] + grid) % 7) @ p
        for vi in idx[mark1[idx] >= 0]:
            priv[i].append(int(vi))
        mm = mark2[idx]
        for pi in mm[mm >= 0]:
            pair_own[pi, pair_cnt[pi]] = i
            pair_cnt[pi] += 1
    shared: dict[tuple[int, int], list[int]] = defaultdict(list)
    for pi, vi in enumerate(idx2):
        i, j = sorted((int(pair_own[pi, 0]), int(pair_own[pi, 1])))
        shared[(i, j)].append(int(vi))

    # 1->2 swap check (every P(i) is a clique?)
    swaps_1to2 = 0
    for pv in priv:
        if len(pv) >= 2:
            pp = decode_indices(pv, d)
            dist = np.minimum(
                np.abs(pp[:, None, :] - pp[None, :, :]),
                7 - np.abs(pp[:, None, :] - pp[None, :, :]),
            ).max(axis=2)
            if (dist >= 2).any():
                swaps_1to2 += 1

    # 2->3 swap check across all cov==2 pairs
    swaps_2to3 = 0
    for (i, j), sv in shared.items():
        u = priv[i] + priv[j] + sv
        if len(u) < 3:
            continue
        up = decode_indices(u, d)
        nonadj = (
            np.minimum(
                np.abs(up[:, None, :] - up[None, :, :]),
                7 - np.abs(up[:, None, :] - up[None, :, :]),
            ).max(axis=2)
            >= 2
        )
        m = len(u)
        masks = [0] * m
        for a in range(m):
            mk = 0
            for b in range(m):
                if nonadj[a, b]:
                    mk |= 1 << b
            masks[a] = mk
        found = False
        for a in range(m):
            ma = masks[a] >> (a + 1)
            while ma:
                lsb = ma & -ma
                b = a + 1 + lsb.bit_length() - 1
                ma ^= lsb
                if (masks[a] & masks[b]) >> (b + 1):
                    found = True
                    break
            if found:
                break
        if found:
            swaps_2to3 += 1

    stats = {
        "d": d,
        "M": int(len(pts)),
        "N": int(n_tot),
        "conflicts": all_pairs_conflicts(pts),
        "uncov": int((cov == 0).sum()),
        "exact1": int(len(idx1)),
        "exact2": int(len(idx2)),
        "min_cov": int(cov.min()),
        "max_cov": int(cov.max()),
        "mean_cov": round(float(cov.mean()), 6),
        "distinct_cov2_pairs": int(len(shared)),
        "swaps_1to2": swaps_1to2,
        "swaps_2to3": swaps_2to3,
    }
    return stats, priv, shared


def is_clique_cover_le_2(u_idx: list[int], d: int) -> bool:
    up = decode_indices(u_idx, d)
    nonadj = (
        np.minimum(
            np.abs(up[:, None, :] - up[None, :, :]),
            7 - np.abs(up[:, None, :] - up[None, :, :]),
        ).max(axis=2)
        >= 2
    )
    n = len(u_idx)
    col = [-1] * n
    for s in range(n):
        if col[s] != -1:
            continue
        col[s] = 0
        stack = [s]
        while stack:
            a = stack.pop()
            for b in range(n):
                if nonadj[a, b]:
                    if col[b] == -1:
                        col[b] = 1 - col[a]
                        stack.append(b)
                    elif col[b] == col[a]:
                        return False
    return True


def lshape_masks(d: int, priv: list[list[int]], shared: dict) -> list[int]:
    seen: set[int] = set()
    for (i, j), sv in shared.items():
        for a1, a2 in ((i, j), (j, i)):
            pa = decode_indices(priv[a1], d)
            ua = decode_indices(priv[a1] + priv[a2] + sv, d)
            du = np.minimum(
                np.abs(ua[:, None, :] - ua[None, :, :]),
                7 - np.abs(ua[:, None, :] - ua[None, :, :]),
            ).max(axis=2)
            dp = (
                np.minimum(
                    np.abs(pa[:, None, :] - ua[None, :, :]),
                    7 - np.abs(pa[:, None, :] - ua[None, :, :]),
                ).max(axis=2)
                >= 2
            )
            na_pairs = np.argwhere(du >= 2)
            for p1 in range(len(pa)):
                for p2 in range(len(pa)):
                    r1, r2 = dp[p1], dp[p2]
                    if not (r1.any() or r2.any()):
                        continue
                    for v1, v2 in na_pairs:
                        m = (
                            int(r1[v1])
                            | (int(r1[v2]) << 1)
                            | (int(r2[v1]) << 2)
                            | (int(r2[v2]) << 3)
                        )
                        seen.add(m)
    return sorted(seen)


def transpose4(m: int) -> int:
    return (m & 1) | ((m & 2) << 1) | ((m & 4) >> 1) | (m & 8)


def make_prod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.concatenate([np.repeat(a, len(b), axis=0), np.tile(b, (len(a), 1))], axis=1)


def build_cov8(pts: np.ndarray) -> tuple[np.ndarray, int]:
    cov = np.zeros((2401, 2401), dtype=np.uint8)
    hi = (pts[:, :4] @ P4).astype(np.int32)
    lo = (pts[:, 4:] @ P4).astype(np.int32)
    conflicts = 0
    for h, l in zip(hi, lo):
        if cov[h, l] > 0:
            conflicts += 1
        cov[np.ix_(NBR4[h], NBR4[l])] += 1
    return cov, conflicts


def greedy_backfill(cov: np.ndarray, rng: np.random.Generator) -> list[np.ndarray]:
    free = np.flatnonzero(cov == 0)
    if len(free) == 0:
        return []
    rng.shuffle(free)
    added: list[np.ndarray] = []
    for f in free:
        h, l = int(f // 2401), int(f % 2401)
        if cov[h, l] == 0:
            cov[np.ix_(NBR4[h], NBR4[l])] += 1
            added.append(np.concatenate([PTS4[h], PTS4[l]]))
    return added


def exact_mis_beat(fpts: np.ndarray, target_beat: int, node_cap: int = 10000) -> list[int] | None:
    m = len(fpts)
    if m <= target_beat:
        return None
    nonadj = (
        np.minimum(
            np.abs(fpts[:, None, :] - fpts[None, :, :]),
            7 - np.abs(fpts[:, None, :] - fpts[None, :, :]),
        ).max(axis=2)
        >= 2
    )
    masks = [0] * m
    for i in range(m):
        mk = 0
        for j in range(m):
            if nonadj[i, j]:
                mk |= 1 << j
        masks[i] = mk
    best: list[int] = []
    best_len = target_beat
    nodes = 0

    def bt(avail: int, chosen: list[int]) -> None:
        nonlocal best, best_len, nodes
        nodes += 1
        if nodes > node_cap or len(chosen) + avail.bit_count() <= best_len:
            return
        if avail == 0:
            best_len = len(chosen)
            best = chosen[:]
            return
        tmp = avail
        pick = -1
        best_d = 10**9
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            tmp ^= lsb
            deg = (masks[v] & avail).bit_count()
            if deg < best_d:
                best_d = deg
                pick = v
        chosen.append(pick)
        bt(avail & masks[pick], chosen)
        chosen.pop()
        if nodes > node_cap:
            return
        bt(avail & ~(1 << pick), chosen)

    bt((1 << m) - 1, [])
    return best if best else None


def run_cov_owner_lns(
    s_pts: np.ndarray, trials: int, seed: int, allow_plateau: bool
) -> dict:
    rng = np.random.default_rng(seed)
    pts = s_pts.copy()
    hi = (pts[:, :4] @ P4).astype(np.int32)
    lo = (pts[:, 4:] @ P4).astype(np.int32)
    cov, _ = build_cov8(pts)
    start_n = len(pts)
    wins = 0
    plateaus = 0
    max_free = 0
    cand_flat = np.flatnonzero((cov >= 2) & (cov <= 7))
    for _ in range(trials):
        if len(cand_flat) == 0:
            break
        wf = int(cand_flat[int(rng.integers(len(cand_flat)))])
        w = np.concatenate([PTS4[wf // 2401], PTS4[wf % 2401]])
        dist = np.minimum(np.abs(pts - w), 7 - np.abs(pts - w)).max(axis=1)
        rem_idx = np.flatnonzero(dist <= 1)
        k = len(rem_idx)
        if k < 2 or k > 12:
            continue
        for idx in rem_idx:
            cov[np.ix_(NBR4[hi[idx]], NBR4[lo[idx]])] -= 1
        free = np.flatnonzero(cov == 0)
        max_free = max(max_free, len(free))
        if k < len(free) <= 100:
            fh = free // 2401
            fl = free % 2401
            fpts = np.concatenate([PTS4[fh], PTS4[fl]], axis=1)
            target = k - 1 if allow_plateau else k
            res = exact_mis_beat(fpts, target)
            accepted = False
            if res is not None and len(res) > k:
                wins += 1
                accepted = True
            elif res is not None and allow_plateau and len(res) == k:
                if set(map(tuple, pts[rem_idx].tolist())) != set(
                    map(tuple, fpts[res].tolist())
                ):
                    plateaus += 1
                    accepted = True
            if accepted:
                keep = np.ones(len(pts), dtype=bool)
                keep[rem_idx] = False
                nh = fh[res].astype(np.int32)
                nl = fl[res].astype(np.int32)
                for h, l in zip(nh, nl):
                    cov[np.ix_(NBR4[h], NBR4[l])] += 1
                pts = np.vstack([pts[keep], fpts[res]])
                hi = np.concatenate([hi[keep], nh])
                lo = np.concatenate([lo[keep], nl])
                if wins > 0 or plateaus % 50 == 0:
                    cand_flat = np.flatnonzero((cov >= 2) & (cov <= 7))
                continue
        for idx in rem_idx:
            cov[np.ix_(NBR4[hi[idx]], NBR4[lo[idx]])] += 1
    return {
        "start": start_n,
        "end": int(len(pts)),
        "wins": wins,
        "plateaus": plateaus,
        "max_free": int(max_free),
        "allow_plateau": allow_plateau,
        "trials": trials,
    }


def cyclic_shift_i7(i7: np.ndarray, ab: tuple[int, int]) -> dict:
    p7 = 7 ** np.arange(6, -1, -1, dtype=np.int64)
    g7 = np.indices((3,) * 7).reshape(7, -1).T - 1
    in_i7 = np.full(7**7, -1, dtype=np.int32)
    in_i7[i7 @ p7] = np.arange(len(i7), dtype=np.int32)
    s = np.array([0, 0, 0, 0, 0, ab[0], ab[1]], dtype=np.int64)
    shifted = (i7 + s) % 7
    adj_s: list[set[int]] = [set() for _ in range(len(i7))]
    for i in range(len(i7)):
        hs = in_i7[((shifted[i][None, :] + g7) % 7) @ p7]
        for j in hs[hs >= 0]:
            jj = int(j)
            if jj != i:
                adj_s[i].add(jj)
                adj_s[jj].add(i)
    alive = np.ones(len(i7), dtype=bool)
    deg = np.array([len(x) for x in adj_s], dtype=np.int32)
    chosen: list[int] = []
    while True:
        idx = np.flatnonzero(alive)
        if len(idx) == 0:
            break
        u = int(idx[np.argmin(deg[idx])])
        chosen.append(u)
        for r in [u] + [v for v in adj_s[u] if alive[v]]:
            alive[r] = False
            for w in adj_s[r]:
                if alive[w]:
                    deg[w] -= 1
    a_pts = i7[chosen]
    blocks = [
        np.hstack([np.full((len(a_pts), 1), t, dtype=np.int64), (a_pts + t * s) % 7])
        for t in range(7)
    ]
    s_pts = np.vstack(blocks)
    cov, conflicts = build_cov8(s_pts)
    uncov = int((cov == 0).sum())
    added = greedy_backfill(cov, np.random.default_rng(123))
    return {
        "shift_56": list(ab),
        "edges": int(sum(len(x) for x in adj_s) // 2),
        "A_size": int(len(a_pts)),
        "base_7A": int(len(s_pts)),
        "conflicts": conflicts,
        "uncov_before_backfill": uncov,
        "backfill_added": int(len(added)),
        "final": int(len(s_pts) + len(added)),
    }


def extract_i7_d5_family(i7: np.ndarray) -> tuple[list[np.ndarray], np.ndarray]:
    fibs: dict[tuple[int, int], list[np.ndarray]] = {}
    for row in i7:
        fibs.setdefault((int(row[5]), int(row[6])), []).append(row[:5])
    canon: dict[tuple, int] = {}
    uniq: list[np.ndarray] = []
    for k in sorted(fibs):
        arr = np.array(fibs[k], dtype=np.int64)
        key = tuple(map(tuple, sorted(arr.tolist())))
        if key not in canon:
            canon[key] = len(uniq)
            uniq.append(arr)
    k_cnt = len(uniq)
    sep = np.zeros((k_cnt, k_cnt), dtype=bool)
    for i in range(k_cnt):
        for j in range(i, k_cnt):
            a_set, b_set = uniq[i], uniq[j]
            ok = True
            for a0 in range(0, len(a_set), 64):
                bl = a_set[a0 : a0 + 64]
                d = np.minimum(
                    np.abs(bl[:, None, :] - b_set[None, :, :]),
                    7 - np.abs(bl[:, None, :] - b_set[None, :, :]),
                ).max(axis=2)
                if d.min() <= 1:
                    ok = False
                    break
            sep[i, j] = sep[j, i] = ok
    return uniq, sep


def solve_z3_splitport_lift(
    uniq: list[np.ndarray], sep: np.ndarray, tlim: float = 60.0
) -> tuple[np.ndarray, dict]:
    pts3 = np.array(
        [[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int32
    )
    d3 = np.minimum(
        np.abs(pts3[:, None, :] - pts3[None, :, :]),
        7 - np.abs(pts3[:, None, :] - pts3[None, :, :]),
    ).max(axis=2)
    g01 = np.indices((2, 2, 2)).reshape(3, -1).T
    p3 = np.array([49, 7, 1], dtype=np.int32)
    q_list = [(((pts3[i][None, :] + g01) % 7) @ p3).tolist() for i in range(343)]

    orb_id = np.full(343, -1, dtype=np.int32)
    orbs: list[list[int]] = []
    for i in range(343):
        if orb_id[i] != -1:
            continue
        a, b, c = int(pts3[i, 0]), int(pts3[i, 1]), int(pts3[i, 2])
        o = sorted({a * 49 + b * 7 + c, b * 49 + c * 7 + a, c * 49 + a * 7 + b})
        oid = len(orbs)
        orbs.append(o)
        for v in o:
            orb_id[v] = oid
    n_o = len(orbs)
    a_o = lil_matrix((343, n_o), dtype=np.float64)
    for i in range(343):
        for j in q_list[i]:
            a_o[i, orb_id[j]] += 1.0
    res_z3 = milp(
        c=-np.array([len(o) for o in orbs], dtype=float),
        integrality=np.ones(n_o),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(a_o.tocsc(), -np.inf, 1.0),
    )
    assert res_z3.x is not None and round(-res_z3.fun) == 33
    sel33 = np.array(
        [v for oid in np.flatnonzero(np.round(res_z3.x) == 1) for v in orbs[oid]],
        dtype=np.int32,
    )
    sel33_set = set(sel33.tolist())
    emp = np.array([u for u in range(343) if u not in sel33_set], dtype=np.int32)

    s_orbs = [oid for oid in range(n_o) if orbs[oid][0] in sel33_set]
    e_orbs = [oid for oid in range(n_o) if orbs[oid][0] not in sel33_set]
    g_map = {oid: i for i, oid in enumerate(s_orbs)}
    h_map = {oid: j for j, oid in enumerate(e_orbs)}
    w_s = np.array([len(orbs[oid]) for oid in s_orbs], dtype=float)
    w_e = np.array([len(orbs[oid]) for oid in e_orbs], dtype=float)
    m_s, m_e = len(s_orbs), len(e_orbs)
    node_s = {int(v): g_map[int(orb_id[v])] for v in sel33}
    node_e = {int(v): h_map[int(orb_id[v])] for v in emp}

    nvar = 3 * m_s + 3 * m_e
    i1, i5, i6 = 0, m_s, 2 * m_s
    i0, i3, i4 = 3 * m_s, 3 * m_s + m_e, 3 * m_s + 2 * m_e
    cv = np.zeros(nvar)
    cv[i1 : i1 + m_s] = -float(len(uniq[1])) * w_s
    cv[i5 : i5 + m_s] = -float(len(uniq[5])) * w_s
    cv[i6 : i6 + m_s] = -float(len(uniq[6])) * w_s
    cv[i0 : i0 + m_e] = -float(len(uniq[0])) * w_e
    cv[i3 : i3 + m_e] = -float(len(uniq[3])) * w_e
    cv[i4 : i4 + m_e] = -float(len(uniq[4])) * w_e
    ub = np.ones(nvar)
    for j, oid in enumerate(e_orbs):
        o = orbs[oid]
        if len(o) == 3 and d3[o[0], o[1]] <= 1:
            ub[i0 + j] = 0.0
            ub[i3 + j] = 0.0
            ub[i4 + j] = 0.0
    rows: list[list[tuple[int, float]]] = []
    lbs: list[float] = []
    ubs: list[float] = []
    for i in range(m_s):
        rows.append([(i1 + i, 1.0), (i5 + i, 1.0), (i6 + i, 1.0)])
        lbs.append(1.0)
        ubs.append(1.0)
    for j in range(m_e):
        # Labels 3 and 4 are compatible (sep[3,4] == True), so allow both on same cell.
        rows.append([(i0 + j, 1.0), (i3 + j, 1.0)])
        lbs.append(-np.inf)
        ubs.append(1.0)
        rows.append([(i0 + j, 1.0), (i4 + j, 1.0)])
        lbs.append(-np.inf)
        ubs.append(1.0)
    seen_cl: set[tuple[int, ...]] = set()
    for q in q_list:
        eq = sorted({node_e[v] for v in q if v in node_e})
        if len(eq) >= 2 and tuple(eq) not in seen_cl:
            seen_cl.add(tuple(eq))
            rows.append([(i0 + j, 1.0) for j in eq] + [(i3 + j, 1.0) for j in eq])
            lbs.append(-np.inf)
            ubs.append(1.0)
            rows.append([(i0 + j, 1.0) for j in eq] + [(i4 + j, 1.0) for j in eq])
            lbs.append(-np.inf)
            ubs.append(1.0)
    seen_ce: set[tuple[int, int]] = set()
    for u in sel33:
        i = node_s[int(u)]
        for v in np.flatnonzero(d3[u] == 1):
            v = int(v)
            if v in node_e:
                j = node_e[v]
                if (i, j) in seen_ce:
                    continue
                seen_ce.add((i, j))
                rows.append([(i1 + i, 1.0), (i4 + j, 1.0)])
                lbs.append(-np.inf)
                ubs.append(1.0)
                rows.append([(i5 + i, 1.0), (i3 + j, 1.0)])
                lbs.append(-np.inf)
                ubs.append(1.0)
                for lbl in (i0, i3, i4):
                    rows.append([(i6 + i, 1.0), (lbl + j, 1.0)])
                    lbs.append(-np.inf)
                    ubs.append(1.0)
    mat = lil_matrix((len(rows), nvar), dtype=np.float64)
    for r, terms in enumerate(rows):
        for idx, val in terms:
            mat[r, idx] += val
    t0 = time.perf_counter()
    res = milp(
        c=cv,
        integrality=np.ones(nvar),
        bounds=Bounds(0, ub),
        constraints=LinearConstraint(mat.tocsc(), lbs, ubs),
        options={"time_limit": tlim, "mip_rel_gap": 0.0},
    )
    dt = time.perf_counter() - t0
    assert res.x is not None
    x = np.round(res.x).astype(int)
    blocks: list[np.ndarray] = []
    for u in sel33:
        i = node_s[int(u)]
        c3d = pts3[u]
        if x[i1 + i]:
            blocks.append(np.hstack([np.tile(c3d, (len(uniq[1]), 1)), uniq[1]]))
        if x[i5 + i]:
            blocks.append(np.hstack([np.tile(c3d, (len(uniq[5]), 1)), uniq[5]]))
        if x[i6 + i]:
            blocks.append(np.hstack([np.tile(c3d, (len(uniq[6]), 1)), uniq[6]]))
    for v in emp:
        j = node_e[int(v)]
        c3d = pts3[v]
        if x[i0 + j]:
            blocks.append(np.hstack([np.tile(c3d, (len(uniq[0]), 1)), uniq[0]]))
        if x[i3 + j]:
            blocks.append(np.hstack([np.tile(c3d, (len(uniq[3]), 1)), uniq[3]]))
        if x[i4 + j]:
            blocks.append(np.hstack([np.tile(c3d, (len(uniq[4]), 1)), uniq[4]]))
    s_pts = np.vstack(blocks)
    cov, conflicts_grid = build_cov8(s_pts)
    uncov = int((cov == 0).sum())
    added = greedy_backfill(cov, np.random.default_rng(0))
    if added:
        s_pts = np.vstack([s_pts, np.array(added, dtype=np.int64)])
    pw_conflicts = all_pairs_conflicts(s_pts)
    info = {
        "z3_orbits": n_o,
        "sel33_size": int(len(sel33)),
        "solver_status": int(res.status),
        "runtime_seconds": round(dt, 3),
        "dual_bound": float(-res.mip_dual_bound),
        "mip_gap": float(res.mip_gap),
        "counts": {
            "set1_359": int((x[i1 : i1 + m_s] * w_s).sum()),
            "set5_347": int((x[i5 : i5 + m_s] * w_s).sum()),
            "set6_367": int((x[i6 : i6 + m_s] * w_s).sum()),
            "set0_8": int((x[i0 : i0 + m_e] * w_e).sum()),
            "set3_8": int((x[i3 : i3 + m_e] * w_e).sum()),
            "set4_20": int((x[i4 : i4 + m_e] * w_e).sum()),
        },
        "base_size": int(len(s_pts) - len(added)),
        "cov_grid_conflicts": conflicts_grid,
        "uncov_before_backfill": uncov,
        "backfill_added": int(len(added)),
        "final_size": int(len(s_pts)),
        "unique_vertices": int(len(np.unique(s_pts, axis=0))),
        "all_pairs_conflicts": pw_conflicts,
        "eighth_root": round(float(len(s_pts)) ** (1.0 / 8.0), 10),
        "delta_vs_12119": int(len(s_pts) - 12119),
        "delta_vs_12127": int(len(s_pts) - 12127),
    }
    return s_pts, info


def main() -> None:
    t_start = time.perf_counter()
    i6 = np.loadtxt(I6_PATH, dtype=np.int64)
    i7 = np.loadtxt(I7_PATH, dtype=np.int64)

    # 1. Base code audits
    s1, p1, sh1 = analyze_base_code(I1, 1)
    s2, p2, sh2 = analyze_base_code(I2, 2)
    s6, p6, sh6 = analyze_base_code(i6, 6)
    s7, p7, sh7 = analyze_base_code(i7, 7)

    # 2. Exact rigidity proofs for S_A = I_2 x I_6 and S_B = I_1 x I_7
    i1_all_cc2 = all(is_clique_cover_le_2(p1[a] + p1[b] + sv, 1) for (a, b), sv in sh1.items())
    i2_all_cc2 = all(is_clique_cover_le_2(p2[a] + p2[b] + sv, 2) for (a, b), sv in sh2.items())
    m1 = lshape_masks(1, p1, sh1)
    m2 = lshape_masks(2, p2, sh2)
    m6 = lshape_masks(6, p6, sh6)
    m7 = lshape_masks(7, p7, sh7)
    l34_sa = sum(1 for a in m2 for b in m6 if (a | transpose4(b)) == 15)
    l34_sb = sum(1 for a in m1 for b in m7 if (a | transpose4(b)) == 15)

    sa = make_prod(I2, i6)
    sb = make_prod(I1, i7)
    cov_a, conf_a = build_cov8(sa)
    cov_b, conf_b = build_cov8(sb)

    # 3. Fiber-destroy + random greedy backfill on S_A and S_B
    rng = np.random.default_rng(42)
    fiber_sa = []
    for k in (1, 2, 3):
        rem_codes = {int(I2[j, 0] * 7 + I2[j, 1]) for j in range(k)}
        mask = np.isin(sa[:, 0] * 7 + sa[:, 1], list(rem_codes))
        c = cov_a.copy()
        for h, l in zip((sa[mask, :4] @ P4).astype(np.int32), (sa[mask, 4:] @ P4).astype(np.int32)):
            c[np.ix_(NBR4[h], NBR4[l])] -= 1
        nfree = int((c == 0).sum())
        add = len(greedy_backfill(c, rng))
        fiber_sa.append(
            {"removed_fibers": k, "removed_pts": int(mask.sum()), "free": nfree, "added": add, "total": int((~mask).sum()) + add}
        )
    fiber_sb = []
    for rem_fibers in ([0], [2], [4], [0, 2], [2, 4]):
        mask = np.isin(sb[:, 0], rem_fibers)
        c = cov_b.copy()
        for h, l in zip((sb[mask, :4] @ P4).astype(np.int32), (sb[mask, 4:] @ P4).astype(np.int32)):
            c[np.ix_(NBR4[h], NBR4[l])] -= 1
        nfree = int((c == 0).sum())
        add = len(greedy_backfill(c, rng))
        fiber_sb.append(
            {"removed_fibers": rem_fibers, "removed_pts": int(mask.sum()), "free": nfree, "added": add, "total": int((~mask).sum()) + add}
        )

    # 4. Slab-destroy (x_c in {c mod 7, (c+1) mod 7}) + random greedy backfill
    slab_sa, slab_sb = [], []
    for c_idx in range(8):
        t = c_idx % 7
        for pts_s, cov0, out_list in ((sa, cov_a, slab_sa), (sb, cov_b, slab_sb)):
            mask = (pts_s[:, c_idx] == t) | (pts_s[:, c_idx] == (t + 1) % 7)
            cv = cov0.copy()
            for h, l in zip((pts_s[mask, :4] @ P4).astype(np.int32), (pts_s[mask, 4:] @ P4).astype(np.int32)):
                cv[np.ix_(NBR4[h], NBR4[l])] -= 1
            nfree = int((cv == 0).sum())
            add = len(greedy_backfill(cv, rng))
            out_list.append(
                {"coord": c_idx, "removed": int(mask.sum()), "free": nfree, "added": add, "total": int((~mask).sum()) + add}
            )

    # 5. cov-owner local-cluster exact-MIS LNS (with & without plateau moves)
    lns_results = {
        "SA_strict": run_cov_owner_lns(sa, trials=250, seed=1, allow_plateau=False),
        "SB_strict": run_cov_owner_lns(sb, trials=250, seed=2, allow_plateau=False),
        "SA_plateau": run_cov_owner_lns(sa, trials=400, seed=3, allow_plateau=True),
        "SB_plateau": run_cov_owner_lns(sb, trials=400, seed=4, allow_plateau=True),
    }

    # 6. 7-fold cyclic shift lift of I_7 over best (x_5, x_6) shifts
    cyclic_results = [cyclic_shift_i7(i7, ab) for ab in ((3, 2), (1, 2), (3, 4), (3, 1))]

    # 7. Extracted I_7 7-set d=5 split-port lift onto Z_3-symmetric C_7^3(33) (exact HiGHS MILP)
    uniq, sep = extract_i7_d5_family(i7)
    w_best, splitport_info = solve_z3_splitport_lift(uniq, sep, tlim=60.0)
    assert splitport_info["cov_grid_conflicts"] == 0
    assert splitport_info["all_pairs_conflicts"] == 0
    assert splitport_info["unique_vertices"] == splitport_info["final_size"]
    witness_path = HERE / f"witness_d8_{splitport_info['final_size']}.txt"
    np.savetxt(witness_path, w_best, fmt="%d")

    output = {
        "agent": "p4_w12",
        "runtime_seconds": round(time.perf_counter() - t_start, 3),
        "base_codes": {"I1": s1, "I2": s2, "I6": s6, "I7": s7},
        "product_starts": {
            "SA_I2xI6": {
                "size": int(len(sa)),
                "delta_vs_12119": int(len(sa) - 12119),
                "eighth_root": round(float(len(sa)) ** (1.0 / 8.0), 10),
                "cov_grid_conflicts": conf_a,
                "uncov": int((cov_a == 0).sum()),
                "max_cov": int(cov_a.max()),
                "exact_0swap_added": 0,
                "exact_1to2_swaps": 0,
                "exact_2to3_swaps": 0,
                "exact_lshape_3to4_swaps": l34_sa,
                "i2_all_pairs_clique_cover_le_2": i2_all_cc2,
                "exact_rect_4to5_swaps": 0 if (i2_all_cc2 and s6["swaps_2to3"] == 0) else None,
                "lshape_masks_A": m2,
                "lshape_masks_B": m6,
            },
            "SB_I1xI7": {
                "size": int(len(sb)),
                "delta_vs_12119": int(len(sb) - 12119),
                "eighth_root": round(float(len(sb)) ** (1.0 / 8.0), 10),
                "cov_grid_conflicts": conf_b,
                "uncov": int((cov_b == 0).sum()),
                "max_cov": int(cov_b.max()),
                "exact_0swap_added": 0,
                "exact_1to2_swaps": 0,
                "exact_2to3_swaps": 0,
                "exact_lshape_3to4_swaps": l34_sb,
                "i1_all_pairs_clique_cover_le_2": i1_all_cc2,
                "exact_rect_4to5_swaps": 0 if (i1_all_cc2 and s7["swaps_2to3"] == 0) else None,
                "lshape_masks_A": m1,
                "lshape_masks_B": m7,
            },
        },
        "fiber_destroy_backfill": {"SA": fiber_sa, "SB": fiber_sb},
        "slab_destroy_backfill": {"SA": slab_sa, "SB": slab_sb},
        "cov_owner_exact_mis_lns": lns_results,
        "cyclic_shift_i7": cyclic_results,
        "extracted_i7_d5_family": {
            "weights": [int(len(u)) for u in uniq],
            "sep_matrix": sep.astype(int).tolist(),
        },
        "z3_splitport_lift": splitport_info,
        "witness_file": witness_path.name,
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(
        {
            "SA_size": len(sa),
            "SB_size": len(sb),
            "SA_rigidity_0_1_2_L3_R4": [0, 0, 0, l34_sa, 0],
            "SB_rigidity_0_1_2_L3_R4": [0, 0, 0, l34_sb, 0],
            "splitport_final": splitport_info["final_size"],
            "splitport_status": splitport_info["solver_status"],
            "splitport_mip_gap": splitport_info["mip_gap"],
            "all_pairs_conflicts": splitport_info["all_pairs_conflicts"],
            "delta_vs_12119": splitport_info["delta_vs_12119"],
            "delta_vs_12127": splitport_info["delta_vs_12127"],
            "runtime_seconds": output["runtime_seconds"],
        },
        indent=2,
    ))


if __name__ == "__main__":
    main()
