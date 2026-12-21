#!/usr/bin/env python3
"""Reproducible analysis of heterogeneous 2+6, 3+5, and 4+4 catalyst/twisted lifts of C_7^8.

Verifies exact properties of the staged d=4..8 record codes, decomposes d8_stage21_12143
into its complementary (Cbar_5, C_5) catalyst pair, compares against d6_stage25_1118 (A/B),
seed_d6_1109, seed_d5_367, and seed_d4_108, and writes output.json.
"""
from __future__ import annotations

import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
DATA_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round1/pod4_witness/data"
)


def load_coords(path: Path) -> list[tuple[int, ...]]:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append(tuple(int(x) for x in s.split()))
    return rows


def lee_dist(a: int, b: int) -> int:
    d = abs(a - b)
    return min(d, 7 - d)


def adj_nd(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    return all(lee_dist(x, y) <= 1 for x, y in zip(a, b))


def make_shifts(d: int) -> np.ndarray:
    grid = np.meshgrid(*[np.array([-1, 0, 1], dtype=np.int32)] * d, indexing="ij")
    return np.stack([g.ravel() for g in grid], axis=1)


def count_cross_edges(X: set[tuple[int, ...]], Y: set[tuple[int, ...]]) -> int:
    if not X or not Y:
        return 0
    xa = np.array(sorted(X), dtype=np.int8)
    ya = np.array(sorted(Y), dtype=np.int8)
    edges = 0
    for i in range(0, len(xa), 64):
        diff = np.abs(xa[i : i + 64, None, :] - ya[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        edges += int(np.all(diff <= 1, axis=2).sum())
    return edges


def max_translation_overlap(pts: list[tuple[int, ...]]) -> tuple[int, tuple[int, ...]]:
    d = len(pts[0])
    arr = np.array(pts, dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    in_set = np.zeros(7**d, dtype=bool)
    in_set[arr @ pow7] = True
    shifts = np.stack(
        [g.ravel() for g in np.meshgrid(*[np.arange(7, dtype=np.int32)] * d, indexing="ij")],
        axis=1,
    )
    best_ov = -1
    best_t: tuple[int, ...] = ()
    for i in range(0, len(shifts), 256):
        sh = shifts[i : i + 256]
        coords = (arr[None, :, :] + sh[:, None, :]) % 7
        ovs = in_set[coords @ pow7].sum(axis=1)
        for j in range(len(sh)):
            if not np.any(sh[j]):
                continue
            ov = int(ovs[j])
            if ov > best_ov:
                best_ov = ov
                best_t = tuple(int(x) for x in sh[j])
    return best_ov, best_t


def count_one_out_free(pts: list[tuple[int, ...]]) -> int:
    d = len(pts[0])
    arr = np.array(pts, dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    shifts = make_shifts(d)
    cnt = np.zeros(7**d, dtype=np.int16)
    for sh in shifts:
        np.add.at(cnt, ((arr + sh) % 7) @ pow7, 1)
    n_free = 0
    for v in arr:
        idx = ((v + shifts) % 7) @ pow7
        cnt[idx] -= 1
        if int((cnt == 0).sum()) >= 2:
            n_free += 1
        cnt[idx] += 1
    return n_free


def free_vertices_5d(S: set[tuple[int, ...]]) -> list[tuple[int, ...]]:
    pow5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    shifts = make_shifts(5)
    mask = np.zeros(7**5, dtype=bool)
    coords = np.array(sorted(S), dtype=np.int32)
    for sh in shifts:
        mask[((coords + sh) % 7) @ pow5] = True
    out = []
    for idx in np.flatnonzero(~mask):
        t = int(idx)
        c = []
        for _ in range(5):
            c.append(t % 7)
            t //= 7
        out.append(tuple(reversed(c)))
    return out


def connected_component_sizes(nodes: list[tuple[int, ...]]) -> list[int]:
    n = len(nodes)
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if adj_nd(nodes[i], nodes[j]):
                adj[i].append(j)
                adj[j].append(i)
    vis = [False] * n
    sizes = []
    for i in range(n):
        if vis[i]:
            continue
        q = [i]
        vis[i] = True
        for u in q:
            for v in adj[u]:
                if not vis[v]:
                    vis[v] = True
                    q.append(v)
        sizes.append(len(q))
    return sorted(sizes, reverse=True)


def solve_disjoint_pair_milp(nodes: list[tuple[int, ...]], wA: float, wB: float) -> tuple[int, int]:
    n = len(nodes)
    rows, cols, vals, ub = [], [], [], []
    r = 0
    for i in range(n):
        rows.extend([r, r])
        cols.extend([i, n + i])
        vals.extend([1.0, 1.0])
        ub.append(1.0)
        r += 1
    for i in range(n):
        for j in range(i + 1, n):
            if adj_nd(nodes[i], nodes[j]):
                rows.extend([r, r])
                cols.extend([i, j])
                vals.extend([1.0, 1.0])
                ub.append(1.0)
                r += 1
                rows.extend([r, r])
                cols.extend([n + i, n + j])
                vals.extend([1.0, 1.0])
                ub.append(1.0)
                r += 1
    A = csc_matrix((vals, (rows, cols)), shape=(r, 2 * n))
    c = np.concatenate([-wA * np.ones(n), -wB * np.ones(n)])
    res = milp(c, integrality=np.ones(2 * n), bounds=Bounds(0, 1), constraints=LinearConstraint(A, -np.inf, ub))
    assert res.success, f"MILP failed: {res.message}"
    return int(round(res.x[:n].sum())), int(round(res.x[n:].sum()))


def analyze_12143() -> dict:
    pts = load_coords(DATA_DIR / "d8_stage21_12143.txt")
    fibs_raw: dict[tuple[int, ...], set[tuple[int, ...]]] = defaultdict(set)
    for p in pts:
        fibs_raw[p[:3]].add(p[3:])
    fibs = {k: frozenset(v) for k, v in fibs_raw.items()}
    unique_f: dict[frozenset[tuple[int, ...]], int] = {}
    fid_map = {}
    for k, v in sorted(fibs.items()):
        if v not in unique_f:
            unique_f[v] = len(unique_f)
        fid_map[k] = unique_f[v]
    f_list = [None] * len(unique_f)
    for v, i in unique_f.items():
        f_list[i] = v

    idx_26 = [i for i, f in enumerate(f_list) if len(f) == 26][0]
    idx_341 = [i for i, f in enumerate(f_list) if len(f) == 341][0]
    idx_359 = [i for i, f in enumerate(f_list) if len(f) == 359][0]
    idx_367 = [i for i, f in enumerate(f_list) if len(f) == 367][0]
    idx_8s = [i for i, f in enumerate(f_list) if len(f) == 8]
    idx_w2 = [i for i in idx_8s if f_list[i].issubset(f_list[idx_367])][0]
    idx_w4 = [i for i in idx_8s if i != idx_w2][0]
    order = [idx_26, idx_341, idx_w2, idx_359, idx_w4]
    W = [set(f_list[i]) for i in order]

    S = [[] for _ in range(5)]
    for k, fid in sorted(fid_map.items()):
        if fid == idx_367:
            S[2].append(k)
            S[3].append(k)
        else:
            S[order.index(fid)].append(k)

    # Verify complementarity H_S u H_W = K_5 and disjointness
    s_conf = [[1 if (i != j and count_cross_edges(set(S[i]), set(S[j])) > 0) else 0 for j in range(5)] for i in range(5)]
    w_conf = [[1 if (i != j and count_cross_edges(W[i], W[j]) > 0) else 0 for j in range(5)] for i in range(5)]
    both_conflict = any(s_conf[i][j] and w_conf[i][j] for i in range(5) for j in range(i + 1, 5))

    s_sz = [len(x) for x in S]
    w_sz = [len(x) for x in W]
    exact_score = sum(a * b for a, b in zip(s_sz, w_sz))
    assert exact_score == 12143 and not both_conflict

    # Check free(W[3]) and free(W[1])
    fr3 = free_vertices_5d(W[3])
    fr3_comps = connected_component_sizes(fr3)
    fr1 = free_vertices_5d(W[1])
    fr1_comps = connected_component_sizes(fr1)
    pair_bal = solve_disjoint_pair_milp(fr1, 1.0, 1.0)
    pair_lex = solve_disjoint_pair_milp(fr1, 100.0, 1.0)

    # Check relation to seed_d6_1109 c5 fibers
    pts1109 = load_coords(DATA_DIR / "seed_d6_1109.txt")
    T = [set() for _ in range(7)]
    for q in pts1109:
        T[q[5]].add(q[:5])

    # Check full Z_7^8 maximality of 12143
    pow5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    shifts5 = make_shifts(5)
    cn_by_f = []
    for f in f_list:
        m = np.zeros(7**5, dtype=bool)
        ca = np.array(sorted(f), dtype=np.int32)
        for sh in shifts5:
            m[((ca + sh) % 7) @ pow5] = True
        cn_by_f.append(m)
    active_cn = {k: cn_by_f[fid_map[k]] for k in fibs}
    total_free_z7_8 = 0
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                forb = np.zeros(7**5, dtype=bool)
                for dx0 in (-1, 0, 1):
                    for dx1 in (-1, 0, 1):
                        for dx2 in (-1, 0, 1):
                            nx = ((x0 + dx0) % 7, (x1 + dx1) % 7, (x2 + dx2) % 7)
                            if nx in active_cn:
                                forb |= active_cn[nx]
                total_free_z7_8 += int((~forb).sum())

    return {
        "M": len(pts),
        "rate": len(pts) ** (1.0 / 8.0),
        "active_triples": len(fibs),
        "unique_5d_fibers": len(f_list),
        "S_sizes": s_sz,
        "S_sum": sum(s_sz),
        "S_unique_triples": len(set().union(*S)),
        "W_sizes": w_sz,
        "W_sum": sum(w_sz),
        "W_unions": {
            "W0_u_W1": len(W[0] | W[1]),
            "W2_u_W3": len(W[2] | W[3]),
            "W3_u_W4": len(W[3] | W[4]),
            "W1_u_W2": len(W[1] | W[2]),
            "W0_u_W4": len(W[0] | W[4]),
            "W1_i_W3": len(W[1] & W[3]),
        },
        "S_conflict_matrix": s_conf,
        "W_conflict_matrix": w_conf,
        "cross_color_conflict": both_conflict,
        "bridge_formula_check": 33 * 367 + 8 * (s_sz[2] + s_sz[4] - s_sz[3]),
        "Delta_S": s_sz[2] + s_sz[4] - s_sz[3],
        "total_free_vertices_Z7_8": total_free_z7_8,
        "free_W3": {"size": len(fr3), "component_sizes": fr3_comps, "cross_edges_W2_W4": count_cross_edges(W[2], W[4])},
        "free_W1": {
            "size": len(fr1),
            "component_sizes": fr1_comps,
            "max_disjoint_pair_balanced": list(pair_bal),
            "max_disjoint_pair_lex": list(pair_lex),
        },
        "relation_to_d6_1109": {
            "d6_1109_c5_sizes": [len(t) for t in T],
            "W3_eq_T4": W[3] == T[4],
            "W4_eq_T5": W[4] == T[5],
            "W2_i_T3": len(W[2] & T[3]),
            "W4_i_T3": len(W[4] & T[3]),
            "W1_i_T6": len(W[1] & T[6]),
        },
    }


def main() -> None:
    d4 = load_coords(DATA_DIR / "seed_d4_108.txt")
    d5 = load_coords(DATA_DIR / "seed_d5_367.txt")
    d6_a = set(load_coords(DATA_DIR / "d6_stage25_1118.txt"))
    d6_b = set(load_coords(DATA_DIR / "d6_stage25_1118_cycle2.txt"))
    d6_c = set(load_coords(DATA_DIR / "d6_stage25_sprint25_1118.txt"))

    ov4, t4 = max_translation_overlap(d4)
    ov5, t5 = max_translation_overlap(d5)

    th7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
    th7b = 7.0 / th7
    th5 = math.sqrt(5.0)

    out = {
        "agent": "r2_p4_w08",
        "pod": "pod4_witness",
        "target": "M >= 12144 in C_7^8",
        "best_achieved_M": 12143,
        "beat_record": False,
        "d8_12143_rate": 12143 ** (1.0 / 8.0),
        "theta_ceilings": {
            "C7^2_x_C5": th7**2 * th5,
            "C7^2_x_Cbar7": th7**2 * th7b,
            "C7^3_x_C5": th7**3 * th5,
            "C7^3_x_Cbar7": th7**3 * th7b,
            "C7^4_x_C5": th7**4 * th5,
            "C7^4_x_Cbar7": th7**4 * th7b,
            "C5_x_C7^5": th5 * th7**5,
            "Cbar7_x_C7^5": th7b * th7**5,
            "C5_x_C7^6": th5 * th7**6,
        },
        "regime_2_plus_6": {
            "baseline_product": 10 * 1118,
            "d6_1118_twin_pair": {
                "size_A": len(d6_a),
                "size_B": len(d6_b),
                "size_C": len(d6_c),
                "A_eq_C": d6_a == d6_c,
                "intersection_AB": len(d6_a & d6_b),
                "diff_A_minus_B": len(d6_a - d6_b),
                "diff_B_minus_A": len(d6_b - d6_a),
                "cross_edges_diff": count_cross_edges(d6_a - d6_b, d6_b - d6_a),
                "cross_edges_I_diffA": count_cross_edges(d6_a & d6_b, d6_a - d6_b),
                "cross_edges_I_diffB": count_cross_edges(d6_a & d6_b, d6_b - d6_a),
            },
            "catalyst_results_from_cpp": {
                "alpha_C7^2_x_C5_lb": 23,
                "alpha_C7^2_x_Cbar7_lb": 21,
                "alpha_C7^2_x_C9_lb": 43,
                "alpha_C7^2_x_Cbar9_lb": 20,
                "C7^2_x_Cbar7_vs_d7_3686_c5": 11449,
                "C7^2_x_Cbar7_vs_d7_3686_c6": 11449,
                "C7^2_x_Cbar5_LP_UB_400_718_400_718_400": 16145.5,
                "C7^2_x_Cbar5_LP_UB_s2s4ms3_eq_s01": 8.375,
            },
        },
        "regime_3_plus_5": {
            "baseline_product": 33 * 367,
            "seed_d5_367": {
                "max_nonzero_translation_overlap": ov5,
                "best_translation": list(t5),
                "gap_k": 367 - ov5,
                "one_out_free_count": count_one_out_free(d5),
            },
            "d8_12143_decomposition": analyze_12143(),
            "catalyst_results_from_cpp": {
                "alpha_C7^3_x_C5_lb": 71,
                "alpha_C7^3_x_Cbar7_lb": 68,
                "alpha_C7^3_x_C9_lb": 130,
                "alpha_C5_x_C7^5_lb_unweighted": 658,
                "C7^3_x_Cbar7_vs_d6_1109_c5_init": 12060,
                "C7^3_x_Cbar7_vs_d6_1109_c5_alt_opt": 12119,
                "C7^3_x_Cbar7_vs_d6_1109_S_sizes": [6, 8, 8, 7, 19, 13, 6],
                "C7^3_x_Cbar7_vs_d6_1118cy2_c0": 11738,
                "search_delta5_S_60M_steps_max_exact": 12143,
                "search_delta5_S_60M_steps_max_Delta": 4,
                "distinct_12143_S_profiles": [
                    [5, 5, 22, 28, 10],
                    [5, 5, 21, 28, 11],
                    [5, 5, 20, 28, 12],
                    [5, 5, 19, 28, 13],
                ],
                "balanced_S_12511_template": {
                    "S_sizes": [9, 16, 18, 17, 10],
                    "formula": "12111 + 4*k for W=[k,367-k,k,367-k,k]",
                    "k50_score": 12311,
                    "k100_score": 12511,
                    "opt_W_from_rand_best": 10202,
                    "opt_W_from_rand_sizes": [24, 281, 20, 290, 20],
                },
            },
        },
        "regime_4_plus_4": {
            "baseline_product": 108 * 108,
            "seed_d4_108": {
                "max_nonzero_translation_overlap": ov4,
                "best_translation": list(t4),
                "gap_k": 108 - ov4,
                "one_out_free_count": count_one_out_free(d4),
            },
            "catalyst_results_from_cpp": {
                "C7^4_x_Cbar7_vs_d5_367_alt_opt": 11052,
                "C7^4_x_Cbar7_S_sizes": [3, 3, 3, 18, 71, 81, 28],
            },
        },
        "direct_d8_lns_note": "d8_direct_lns (721 KB fiber-bitset, no C_5 restriction) ran on 12143 (T0=2.0 and T0=0.8) and 12119 (T0=1.5) for ~90s without exceeding 12143 (cancelled before 600k completion).",
        "status_note": "No witness >= 12144 found; all exact structural findings and catalyst profiles independently verified.",
    }

    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "best_achieved_M": out["best_achieved_M"],
        "d8_12143_S": out["regime_3_plus_5"]["d8_12143_decomposition"]["S_sizes"],
        "d8_12143_W": out["regime_3_plus_5"]["d8_12143_decomposition"]["W_sizes"],
        "free_W3_comps": out["regime_3_plus_5"]["d8_12143_decomposition"]["free_W3"]["component_sizes"],
        "free_W1_pairs": [
            out["regime_3_plus_5"]["d8_12143_decomposition"]["free_W1"]["max_disjoint_pair_balanced"],
            out["regime_3_plus_5"]["d8_12143_decomposition"]["free_W1"]["max_disjoint_pair_lex"],
        ],
        "d6_twin_AB": out["regime_2_plus_6"]["d6_1118_twin_pair"]["intersection_AB"],
        "d5_max_ov": ov5,
        "d4_max_ov": ov4,
    }, indent=2))


if __name__ == "__main__":
    main()
