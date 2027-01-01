#!/usr/bin/env python3
"""Move 135 Track 2 (Door 3 — Seam S3 Direct k = 4 F1c Kill Shot on C_7^3 x Cbar_7 & C_7^3 x C_5):

  - Reproduces Chunk 5 exact CLARABEL F1c evaluator:
      D(Cbar_7) = TH(C_7) cap {y >= 0 : sum(y) <= 1/r_0}   (r_0 = 1/3.2588407547461085 = 0.30685752)
      D(C_5)    = TH(C_5)
    and verifies baseline witnesses (CB7: 71, r_0^3 h = 0.971638; C5: 69, h = 33.527625 & 73).
  - Attack 2A: C_7^3 x Cbar_7 (2,401v, 24-cliques) using:
      * Weighted BLS + exact HiGHS weighted induced-cavity MILP under y_unif AND y_asym2
        (optimal dual vector for [7,7,7,7,7,19,19] / [8,8,8,8,8,17,17]).
      * Exact Z_2-reflection quotient HiGHS weighted MILP ((a,b,c,w) -> (-a,-b,-c, (4-w)%7),
        preserving the adjacent heavy pair {5,6}!).
  - Attack 2B: C_7^3 x C_5 (1,715v, 16-cliques) using:
      * Weighted BLS + exact HiGHS weighted cavity-MILP under y_unif AND y_c5_asym
        (optimal dual vector for [9,9,24,9,24]).
      * Exact Z_2-reflection quotient HiGHS weighted MILP ((a,b,c,w) -> (-a,-b,-c, (1-w)%5),
        swapping heavy pair {2,4}?).
  - Every best witness passes raw pairwise zero-conflict check + exact CLARABEL F1c evaluation.
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, brentq, milp
from scipy.sparse import lil_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"

R0_C23 = 1.0 / 3.2588407547461085
R0_OCEAN = 1.0 / 3.258858884021
CLARABEL_OPTS = {"tol_gap_abs": 1e-8, "tol_gap_rel": 1e-8, "tol_feas": 1e-8, "max_iter": 400}

# Exact Chunk 5 baseline witnesses (verified directly below!)
WITNESS_CB7_71 = [
    2,26,34,59,92,165,182,247,263,280,361,378,443,500,533,516,524,598,631,614,
    622,696,729,761,769,802,819,891,926,982,1080,1137,1170,1233,1270,1252,1258,
    1341,1358,1349,1357,1439,1456,1496,1504,1570,1582,1607,1678,1714,1741,1749,
    1766,1774,1807,1882,1902,1987,1993,2020,2051,2125,2142,2182,2190,2210,2211,
    2273,2295,2362,2395,
]
WITNESS_CB7_71B = [
    26,34,56,95,125,131,149,155,192,264,286,400,437,504,529,566,572,590,655,672,
    749,774,762,768,835,890,927,990,1023,1006,1014,1080,1135,1172,1203,1209,1239,
    1264,1332,1367,1380,1417,1399,1405,1484,1509,1570,1625,1662,1644,1650,1717,
    1729,1754,1815,1840,1846,1870,1907,1974,1999,2115,2152,2219,2244,2281,2287,
    2308,2309,2372,2392,
]
WITNESS_C5_69 = [
    54,79,112,137,149,174,207,232,248,250,276,292,301,308,345,367,409,426,468,
    470,484,562,569,579,622,644,669,687,697,744,754,757,767,782,804,857,874,882,
    899,952,974,1052,1074,1077,1099,1147,1159,1169,1172,1242,1249,1264,1274,
    1334,1342,1367,1394,1437,1462,1512,1537,1562,1569,1594,1632,1657,1664,1689,
    1714,
]
WITNESS_C5_73 = [
    18,29,39,42,45,88,107,133,153,198,208,218,266,312,336,350,361,411,426,436,
    486,496,504,549,555,574,597,624,649,674,699,724,762,773,786,832,844,852,897,
    917,942,962,1005,1016,1069,1075,1086,1130,1144,1185,1195,1205,1233,1243,
    1271,1293,1304,1317,1342,1363,1387,1403,1413,1463,1491,1536,1560,1605,1615,
    1625,1670,1680,1690,
]


def th_support(A: np.ndarray, c: np.ndarray | list[float], cap_sum: float | None = None) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if cap_sum is not None:
        cons.append(cp.sum(x) <= cap_sum)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value), np.maximum(np.asarray(x.value, dtype=float), 0.0)


def eval_f1c_cb7(A_c7: np.ndarray, m_counts: list[int], r0: float = R0_C23) -> dict[str, object]:
    val, y = th_support(A_c7, m_counts, cap_sum=1.0 / r0)
    lhs = (r0 ** 3) * val
    # Exact crossing r0^* (if lhs at 0.3015 < 1 and at 0.33 > 1)
    r_cross = None
    f_lo = (0.3015 ** 3) * th_support(A_c7, m_counts, cap_sum=1.0 / 0.3015)[0] - 1.0
    f_hi = (0.3300 ** 3) * th_support(A_c7, m_counts, cap_sum=1.0 / 0.3300)[0] - 1.0
    if f_lo < 0.0 < f_hi:
        r_cross = float(brentq(lambda r: (r ** 3) * th_support(A_c7, m_counts, cap_sum=1.0 / r)[0] - 1.0, 0.3015, 0.3300, xtol=1e-6))
    return {
        "m_counts": m_counts,
        "sum_m": int(sum(m_counts)),
        "h_val": val,
        "r0_3_h_c23": lhs,
        "kills_f1c": lhs > 1.0 + 1e-6,
        "r_cross": r_cross,
        "y_opt": [float(v) for v in y],
    }


def eval_f1c_c5(A_c5: np.ndarray, m_counts: list[int], r0: float = R0_C23) -> dict[str, object]:
    # D(C_5) = TH(C_5bar), NOT TH(C_5) — vertices {2, 4} are non-adjacent in C_5 (edge in C_5bar)!
    A_c5_bar = cs.build_complement(A_c5)
    val, y = th_support(A_c5_bar, m_counts, cap_sum=None)
    lhs = (r0 ** 3) * val
    return {
        "m_counts": m_counts,
        "sum_m": int(sum(m_counts)),
        "h_val": val,
        "r0_3_h_c23": lhs,
        "kills_f1c": lhs > 1.0 + 1e-6,
        "r_cross": (1.0 / val) ** (1.0 / 3.0),
        "y_opt": [float(v) for v in y],
    }


def build_product_adj(A_w: np.ndarray) -> tuple[int, int, list[tuple[int, ...]], list[set[int]], np.ndarray]:
    """Build C_7^3 x W adjacency (vertex id = ((a*7 + b)*7 + c)*W + w)."""
    W = A_w.shape[0]
    N = 343 * W
    w_close = [[j for j in range(W) if j == i or A_w[i, j] == 1] for i in range(W)]
    c7_cl = [[(x + d) % 7 for d in (-1, 0, 1)] for x in range(7)]
    nb: list[tuple[int, ...]] = []
    nb_sets: list[set[int]] = []
    A_dense = np.zeros((1, 1), dtype=np.int8)  # unused placeholder; we use nb_sets for O(1) edge check
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for w in range(W):
                    v = ((a * 7 + b) * 7 + c) * W + w
                    lst = [
                        ((na * 7 + nb_ * 1) * 7 + nc) * W + nw
                        for na in c7_cl[a]
                        for nb_ in c7_cl[b]
                        for nc in c7_cl[c]
                        for nw in w_close[w]
                    ]
                    lst.remove(v)
                    nb.append(tuple(lst))
                    nb_sets.append(set(lst))
    return N, W, nb, nb_sets, A_dense


def verify_is_nb(nb_sets: list[set[int]], verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "duplicate vertex"
    for i in range(len(verts)):
        si = nb_sets[verts[i]]
        for j in range(i + 1, len(verts)):
            assert verts[j] not in si, f"edge ({verts[i]}, {verts[j]})"


def solve_weighted_cavity_milp(
    cands: list[int],
    weights: list[float],
    conflict_adj: list[int],
    time_limit: float = 0.35,
) -> tuple[list[int], int]:
    m = len(cands)
    if m == 0:
        return [], -1
    uncov: set[tuple[int, int]] = set()
    for i in range(m):
        bits = conflict_adj[i] >> (i + 1)
        j = i + 1
        while bits:
            lsb = bits & -bits
            sh = lsb.bit_length() - 1
            uncov.add((i, j + sh))
            bits >>= sh + 1
            j += sh + 1
    if not uncov:
        return list(cands), 0
    rows: list[list[int]] = []
    while uncov and len(rows) < 600:
        u, v = next(iter(uncov))
        clq = [u, v]
        common = conflict_adj[u] & conflict_adj[v]
        while common:
            lsb = common & -common
            x = lsb.bit_length() - 1
            clq.append(x)
            common &= conflict_adj[x] & ~lsb
        rows.append(clq)
        for a_i in range(len(clq)):
            for b_i in range(a_i + 1, len(clq)):
                ca, cb = clq[a_i], clq[b_i]
                uncov.discard((ca, cb) if ca < cb else (cb, ca))
    for u, v in uncov:
        rows.append([u, v])
    M = lil_matrix((len(rows), m), dtype=float)
    for ri, clq in enumerate(rows):
        for v in clq:
            M[ri, v] = 1.0
    res = milp(
        c=-np.asarray(weights, dtype=float),
        integrality=np.ones(m),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        return [], int(res.status)
    chosen = [i for i in range(m) if res.x[i] > 0.5]
    for a_i in range(len(chosen)):
        for b_i in range(a_i + 1, len(chosen)):
            assert not ((conflict_adj[chosen[a_i]] >> chosen[b_i]) & 1)
    return [cands[i] for i in chosen], int(res.status)


def weighted_bls_cavity(
    N: int,
    W: int,
    nb: list[tuple[int, ...]],
    nb_sets: list[set[int]],
    y_slice: list[float],
    init_set: list[int] | None,
    budget: float,
    seed: int,
) -> tuple[list[int], float, dict[str, int]]:
    """Weighted neutral BLS + exact HiGHS weighted induced-cavity MILP."""
    rng = random.Random(seed)
    t0 = time.perf_counter()
    vw = [y_slice[v % W] for v in range(N)]
    in_set = [False] * N
    blocked = [0] * N
    ind: list[int] = []

    def add_v(v: int) -> None:
        in_set[v] = True
        ind.append(v)
        for w in nb[v]:
            blocked[w] += 1

    def rem_v(u: int) -> None:
        in_set[u] = False
        ind.remove(u)
        for w in nb[u]:
            blocked[w] -= 1

    if init_set is not None:
        for v in init_set:
            add_v(v)
        for v in range(N):
            if not in_set[v] and blocked[v] == 0:
                add_v(v)
    else:
        order = sorted(range(N), key=lambda v: vw[v] + rng.uniform(0.0, 0.3), reverse=True)
        for v in order:
            if blocked[v] == 0:
                add_v(v)

    cur_wt = sum(vw[v] for v in ind)
    best_ind = list(ind)
    best_wt = cur_wt
    stats = {"swaps": 0, "milp_calls": 0, "milp_opt": 0, "bls_imp": 0, "milp_imp": 0}
    tabu = [0] * N

    while time.perf_counter() - t0 < budget:
        tight = [v for v in range(N) if not in_set[v] and blocked[v] == 1]
        for _ in range(50):
            if time.perf_counter() - t0 >= budget or not tight:
                break
            stats["swaps"] += 1
            best_mv = None
            best_gain = -1e9
            for _t in range(10):
                cand = tight[rng.randrange(len(tight))]
                if in_set[cand] or blocked[cand] != 1 or tabu[cand] > stats["swaps"]:
                    continue
                u = next(w for w in nb[cand] if in_set[w])
                gain = vw[cand] - vw[u] + rng.uniform(-0.02, 0.02)
                if gain > best_gain:
                    best_gain = gain
                    best_mv = (u, cand)
            if best_mv is None:
                valid = [c for c in tight if not in_set[c] and blocked[c] == 1]
                if not valid:
                    break
                cand = valid[rng.randrange(len(valid))]
                u = next(w for w in nb[cand] if in_set[w])
            else:
                u, cand = best_mv
            rem_v(u)
            add_v(cand)
            cur_wt += vw[cand] - vw[u]
            tabu[u] = stats["swaps"] + rng.randint(6, 16)
            free_c = [w for w in nb[u] if not in_set[w] and blocked[w] == 0]
            if free_c:
                free_c.sort(key=lambda w: vw[w], reverse=True)
                for w in free_c:
                    if not in_set[w] and blocked[w] == 0:
                        add_v(w)
                        cur_wt += vw[w]
                if cur_wt > best_wt + 1e-9:
                    best_wt = cur_wt
                    best_ind = list(ind)
                    stats["bls_imp"] += 1
                tight = [w for w in range(N) if not in_set[w] and blocked[w] == 1]
            else:
                if cur_wt > best_wt + 1e-9:
                    best_wt = cur_wt
                    best_ind = list(ind)
                    stats["bls_imp"] += 1
                tset = set(tight)
                tset.discard(cand)
                for w in nb[u]:
                    if not in_set[w] and blocked[w] == 1:
                        tset.add(w)
                    else:
                        tset.discard(w)
                for w in nb[cand]:
                    if blocked[w] != 1:
                        tset.discard(w)
                tight = list(tset)

        if time.perf_counter() - t0 >= budget:
            break
        # 1 exact HiGHS weighted cavity-MILP
        center = ind[rng.randrange(len(ind))]
        c_nb = nb_sets[center]
        pairs = sorted(((1 if u in c_nb else 0) * 5.0 + rng.random(), u) for u in ind)
        pairs.reverse()
        k_rem = min(len(ind), rng.randint(6, 10))
        removed = [u for _, u in pairs[:k_rem]]
        rem_wt = sum(vw[r] for r in removed)
        for r in removed:
            rem_v(r)
        free_pool = [w for w in range(N) if not in_set[w] and blocked[w] == 0]
        if len(free_pool) > 105:
            rem_set = set(removed)
            free_pool.sort(key=lambda w: (0 if w in rem_set else 1, -vw[w] + rng.uniform(0.0, 0.25)))
            cands = free_pool[:105]
        else:
            cands = free_pool
        mc = len(cands)
        c_adj = [0] * mc
        for i in range(mc):
            si = nb_sets[cands[i]]
            for j in range(i + 1, mc):
                if cands[j] in si:
                    c_adj[i] |= 1 << j
                    c_adj[j] |= 1 << i
        sol_c, st = solve_weighted_cavity_milp(cands, [vw[w] for w in cands], c_adj, time_limit=0.35)
        stats["milp_calls"] += 1
        if st == 0:
            stats["milp_opt"] += 1
        sol_wt = sum(vw[w] for w in sol_c)
        if sol_wt >= rem_wt - 1e-9:
            for w in sol_c:
                add_v(w)
            for w in free_pool:
                if not in_set[w] and blocked[w] == 0:
                    add_v(w)
            cur_wt = sum(vw[v] for v in ind)
            if cur_wt > best_wt + 1e-9:
                best_wt = cur_wt
                best_ind = list(ind)
                stats["milp_imp"] += 1
        else:
            for r in removed:
                add_v(r)
    verify_is_nb(nb_sets, best_ind)
    return best_ind, best_wt, stats


def z2_quotient_milp(
    W: int,
    nb_sets: list[set[int]],
    w_cliques: list[list[int]],
    y_slice: list[float],
    w_reflect_fn,
    time_limit: float = 10.0,
) -> tuple[list[int], int, int, int]:
    """Exact Z_2-reflection quotient MILP on C_7^3 x W: (a,b,c,w) -> (-a,-b,-c, w_reflect(w))."""
    N = 343 * W
    visited = [False] * N
    orbits: list[list[int]] = []
    v_to_orb = [-1] * N
    for v in range(N):
        if visited[v]:
            continue
        w = v % W
        abc = v // W
        c = abc % 7
        b = (abc // 7) % 7
        a = abc // 49
        rv = (((-a) % 7) * 49 + ((-b) % 7) * 7 + ((-c) % 7)) * W + w_reflect_fn(w)
        visited[v] = True
        visited[rv] = True
        orb = [v] if rv == v else [v, rv]
        # Internal independence
        if len(orb) == 2 and orb[1] in nb_sets[orb[0]]:
            continue
        oid = len(orbits)
        orbits.append(orb)
        for u in orb:
            v_to_orb[u] = oid
    n_orb = len(orbits)
    weights = np.array([sum(y_slice[u % W] for u in o) for o in orbits], dtype=float)
    # Maximal clique constraints: {a,a+1} x {b,b+1} x {c,c+1} x w_clq
    seen: set[tuple[tuple[int, float], ...]] = set()
    rows: list[dict[int, float]] = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                pts3 = [
                    (((a + da) % 7) * 49 + ((b + db) % 7) * 7 + ((c + dc) % 7)) * W
                    for da in (0, 1)
                    for db in (0, 1)
                    for dc in (0, 1)
                ]
                for clq in w_cliques:
                    cnt: dict[int, float] = {}
                    for base in pts3:
                        for w in clq:
                            oid = v_to_orb[base + w]
                            if oid >= 0:
                                cnt[oid] = cnt.get(oid, 0.0) + 1.0
                    if sum(cnt.values()) > 1.0:
                        key = tuple(sorted(cnt.items()))
                        if key not in seen:
                            seen.add(key)
                            rows.append(cnt)
    M = lil_matrix((len(rows), n_orb), dtype=float)
    for ri, r in enumerate(rows):
        for oid, val in r.items():
            M[ri, oid] = val
    res = milp(
        c=-weights,
        integrality=np.ones(n_orb),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        return [], int(res.status), n_orb, len(rows)
    chosen_orbs = [i for i in range(n_orb) if res.x[i] > 0.5]
    pts = [u for oid in chosen_orbs for u in orbits[oid]]
    verify_is_nb(nb_sets, pts)
    return pts, int(res.status), n_orb, len(rows)


def slice_hist(pts: list[int], W: int) -> list[int]:
    h = [0] * W
    for v in pts:
        h[v % W] += 1
    return h


def main() -> None:
    t0 = time.perf_counter()
    A_c7 = cs.build_cycle(7)
    A_cb7 = cs.build_complement(A_c7)
    A_c5 = cs.build_cycle(5)

    # 1. Verify Chunk 5 baseline witnesses + dual weights
    N_cb7, W_cb7, nb_cb7, nbs_cb7, _ = build_product_adj(A_cb7)
    verify_is_nb(nbs_cb7, WITNESS_CB7_71)
    verify_is_nb(nbs_cb7, WITNESS_CB7_71B)
    base_cb7_71 = eval_f1c_cb7(A_c7, slice_hist(WITNESS_CB7_71, 7))
    base_cb7_71b = eval_f1c_cb7(A_c7, slice_hist(WITNESS_CB7_71B, 7))
    assert base_cb7_71["sum_m"] == 71 and base_cb7_71b["sum_m"] == 71

    N_c5, W_c5, nb_c5, nbs_c5, _ = build_product_adj(A_c5)
    verify_is_nb(nbs_c5, WITNESS_C5_69)
    verify_is_nb(nbs_c5, WITNESS_C5_73)
    base_c5_69 = eval_f1c_c5(A_c5, slice_hist(WITNESS_C5_69, 5))
    base_c5_73 = eval_f1c_c5(A_c5, slice_hist(WITNESS_C5_73, 5))
    assert abs(base_c5_69["h_val"] - 33.527625) < 1e-4

    # Optimal dual target weights
    y_unif7 = [1.0 / 7.0] * 7
    tgt_cb7_asym = eval_f1c_cb7(A_c7, [7, 7, 7, 7, 7, 19, 19])
    y_asym2 = tgt_cb7_asym["y_opt"]
    y_unif5 = [1.0 / 5.0] * 5
    tgt_c5_asym = eval_f1c_c5(A_c5, [9, 9, 24, 9, 24])
    y_c5_asym = tgt_c5_asym["y_opt"]

    # Attack 2A: C_7^3 x Cbar_7
    cb7_candidates: list[tuple[str, list[int], dict[str, int]]] = []
    for label, y_w, init_s, bud, sd in [
        ("warm_71_unif", y_unif7, WITNESS_CB7_71, 10.0, 13521),
        ("warm_71_asym2", y_asym2, WITNESS_CB7_71, 10.0, 13522),
        ("cold_unif", y_unif7, None, 5.0, 13523),
        ("cold_asym2", y_asym2, None, 5.0, 13524),
    ]:
        pts, _, st = weighted_bls_cavity(N_cb7, W_cb7, nb_cb7, nbs_cb7, y_w, init_s, bud, sd)
        cb7_candidates.append((label, pts, st))

    # Z_2 reflection quotient on C_7^3 x Cbar_7: w -> (4-w)%7 preserves {5,6}!
    cb7_clq3 = [[i, (i + 2) % 7, (i + 4) % 7] for i in range(7)] + [[i, (i + 2) % 7, (i + 5) % 7] for i in range(7)]
    # Deduplicate sorted 3-cliques of Cbar_7 (maximal cliques are all 3-IS of C_7!)
    seen_c = set()
    cb7_clqs = []
    for i in range(7):
        for j in range(i + 1, 7):
            for k in range(j + 1, 7):
                if A_cb7[i, j] == 1 and A_cb7[i, k] == 1 and A_cb7[j, k] == 1:
                    t = (i, j, k)
                    if t not in seen_c:
                        seen_c.add(t)
                        cb7_clqs.append([i, j, k])
    assert len(cb7_clqs) == 7, f"expected 7 maximal K_3 in Cbar_7, got {len(cb7_clqs)}"

    z2_cb7_unif, st_zu7, orb_zu7, rows_zu7 = z2_quotient_milp(7, nbs_cb7, cb7_clqs, y_unif7, lambda w: (4 - w) % 7, time_limit=8.0)
    z2_cb7_asym, st_za7, orb_za7, rows_za7 = z2_quotient_milp(7, nbs_cb7, cb7_clqs, y_asym2, lambda w: (4 - w) % 7, time_limit=8.0)
    cb7_candidates.append(("z2_milp_unif", z2_cb7_unif, {"status": st_zu7, "orbits": orb_zu7, "rows": rows_zu7}))
    cb7_candidates.append(("z2_milp_asym2", z2_cb7_asym, {"status": st_za7, "orbits": orb_za7, "rows": rows_za7}))

    cb7_eval = []
    best_cb7_lhs = base_cb7_71["r0_3_h_c23"]
    best_cb7_info: dict[str, object] = {"label": "baseline_71", **base_cb7_71}
    for label, pts, st in cb7_candidates:
        if not pts:
            cb7_eval.append({"label": label, "size": 0, "stats": st})
            continue
        ev = eval_f1c_cb7(A_c7, slice_hist(pts, 7))
        rec: dict[str, object] = {"label": label, "stats": st, **ev}
        if ev["r0_3_h_c23"] > best_cb7_lhs:
            best_cb7_lhs = ev["r0_3_h_c23"]
            best_cb7_info = rec
            if ev["r0_3_h_c23"] > 1.0 or ev["sum_m"] > 71:
                rec["witness"] = pts
        cb7_eval.append(rec)

    # Attack 2B: C_7^3 x C_5
    c5_clqs = [[i, (i + 1) % 5] for i in range(5)]
    c5_candidates: list[tuple[str, list[int], dict[str, int]]] = []
    for label, y_w, init_s, bud, sd in [
        ("warm_73_unif", y_unif5, WITNESS_C5_73, 5.0, 13531),
        ("warm_69_asym", y_c5_asym, WITNESS_C5_69, 7.0, 13532),
    ]:
        pts, _, st = weighted_bls_cavity(N_c5, W_c5, nb_c5, nbs_c5, y_w, init_s, bud, sd)
        c5_candidates.append((label, pts, st))
    z2_c5_asym, st_za5, orb_za5, rows_za5 = z2_quotient_milp(5, nbs_c5, c5_clqs, y_c5_asym, lambda w: (1 - w) % 5, time_limit=6.0)
    c5_candidates.append(("z2_milp_asym", z2_c5_asym, {"status": st_za5, "orbits": orb_za5, "rows": rows_za5}))

    c5_eval = []
    best_c5_lhs = max(base_c5_69["r0_3_h_c23"], base_c5_73["r0_3_h_c23"])
    best_c5_info: dict[str, object] = {"label": "baseline_69", **base_c5_69}
    for label, pts, st in c5_candidates:
        if not pts:
            c5_eval.append({"label": label, "size": 0, "stats": st})
            continue
        ev = eval_f1c_c5(A_c5, slice_hist(pts, 5))
        rec = {"label": label, "stats": st, **ev}
        if ev["r0_3_h_c23"] > best_c5_lhs:
            best_c5_lhs = ev["r0_3_h_c23"]
            best_c5_info = rec
            if ev["r0_3_h_c23"] > 1.0 or ev["sum_m"] > 73:
                rec["witness"] = pts
        c5_eval.append(rec)

    any_kill = bool(best_cb7_info["kills_f1c"] or best_c5_info["kills_f1c"])
    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M135",
        "track": 2,
        "elapsed_s": elapsed,
        "r0_c23": R0_C23,
        "baselines": {"cb7_71": base_cb7_71, "cb7_71b": base_cb7_71b, "c5_69": base_c5_69, "c5_73": base_c5_73},
        "cb7_results": cb7_eval,
        "cb7_best": best_cb7_info,
        "c5_results": c5_eval,
        "c5_best": best_c5_info,
        "any_f1c_kill": any_kill,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 135 Track 2 PASS ({elapsed:.2f}s) | ANY_F1C_KILL={any_kill} ===")
    print("Baselines:")
    print(f"  CB7_71: h={base_cb7_71['h_val']:.5f} r0^3*h={base_cb7_71['r0_3_h_c23']:.6f} m={base_cb7_71['m_counts']}")
    print(f"  C5_69 : h={base_c5_69['h_val']:.5f} r0^3*h={base_c5_69['r0_3_h_c23']:.6f} m={base_c5_69['m_counts']}")
    print("C_7^3 x Cbar_7:")
    for r in cb7_eval:
        if r.get("sum_m", 0) > 0:
            print(f"  {r['label']:14s}: M={r['sum_m']:2d} h={r['h_val']:.5f} r0^3*h={r['r0_3_h_c23']:.6f} m={r['m_counts']} kill={r['kills_f1c']}")
    print("C_7^3 x C_5:")
    for r in c5_eval:
        if r.get("sum_m", 0) > 0:
            print(f"  {r['label']:14s}: M={r['sum_m']:2d} h={r['h_val']:.5f} r0^3*h={r['r0_3_h_c23']:.6f} m={r['m_counts']} kill={r['kills_f1c']}")


if __name__ == "__main__":
    main()
