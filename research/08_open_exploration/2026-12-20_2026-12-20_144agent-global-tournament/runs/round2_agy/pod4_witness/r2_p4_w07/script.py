#!/usr/bin/env python3
"""Standalone exact verifier for r2_p4_w07 (d=8 record push >12143 + C5_bar x C7^3 catalyst checks).
Uses only Python stdlib; verifies explicit coordinates with big-int coordinate bitmasks.
"""
import collections
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[6]
DATA = REPO / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_pts(path: Path):
    pts = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(map(int, s.split())))
    return pts


def verify_c7d_bitmask(pts, d: int, q: int = 7):
    seen = set()
    dups = 0
    oor = 0
    uniq = []
    for p in pts:
        if len(p) != d or any(x < 0 or x >= q for x in p):
            oor += 1
            continue
        if p in seen:
            dups += 1
            continue
        seen.add(p)
        uniq.append(p)
    n = len(uniq)
    masks = [[0] * q for _ in range(d)]
    for i, p in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(p):
            masks[j][a] |= bit
    full = (1 << n) - 1
    bad_verts = 0
    bad_pairs_2x = 0
    for i, p in enumerate(uniq):
        m = full
        for j, a in enumerate(p):
            m &= masks[j][(a - 1) % q] | masks[j][a] | masks[j][(a + 1) % q]
        m &= ~(1 << i)
        if m:
            bad_verts += 1
            bad_pairs_2x += m.bit_count()
    return {
        "parsed": len(pts),
        "unique": n,
        "duplicates": dups,
        "out_of_range": oor,
        "conflicting_pairs": bad_pairs_2x // 2,
        "rate": n ** (1.0 / d) if n > 0 else 0.0,
        "pass": (dups == 0 and oor == 0 and bad_pairs_2x == 0),
    }


def verify_c5bar_x_c73(pts, weights=None):
    # (c1, x1, y1, z1) conflicts with (c2, x2, y2, z2) iff lee5(c1,c2) in {0,2} and linf7(p1,p2) <= 1
    def lee(a, b, q):
        d = abs(a - b)
        return min(d, q - d)
    uniq = list(dict.fromkeys(pts))
    bad = 0
    for i in range(len(uniq)):
        c1, x1, y1, z1 = uniq[i]
        for j in range(i + 1, len(uniq)):
            c2, x2, y2, z2 = uniq[j]
            if lee(c1, c2, 5) in (0, 2):
                if lee(x1, x2, 7) <= 1 and lee(y1, y2, 7) <= 1 and lee(z1, z2, 7) <= 1:
                    bad += 1
    cnt = collections.Counter(p[0] for p in uniq)
    cnt_vec = [cnt[c] for c in range(5)]
    res = {
        "parsed": len(pts),
        "unique": len(uniq),
        "duplicates": len(pts) - len(uniq),
        "conflicting_pairs": bad,
        "counts": cnt_vec,
        "pass": (bad == 0 and len(uniq) == len(pts)),
    }
    if weights is not None:
        res["weights"] = list(weights)
        res["weighted_value"] = sum(cnt_vec[c] * weights[c] for c in range(5))
    return res


def main():
    staged = {}
    for name in ["d8_WIT_STRIKE3_12111_coords.txt", "d8_venn_12119.txt", "d8_stage21_12143.txt"]:
        p = DATA / name
        pts = load_pts(p)
        ver = verify_c7d_bitmask(pts, 8, 7)
        ver["sha256"] = sha256_file(p)
        staged[name] = ver

    # Also verify d=7 3686 seed
    p7 = DATA / "seed_d7_3686.txt"
    pts7 = load_pts(p7)
    d7_ver = verify_c7d_bitmask(pts7, 7, 7)
    d7_ver["sha256"] = sha256_file(p7)

    # Verify exact C_5 fiber structure and cross-dimension match between d=8 12,143 and d=7 3,686
    pts8 = load_pts(DATA / "d8_stage21_12143.txt")
    f012 = collections.defaultdict(set)
    for p in pts8:
        f012[p[:3]].add(p[3:])
    u8 = {}
    for _, v in sorted(f012.items()):
        fv = frozenset(v)
        if fv not in u8:
            u8[fv] = len(u8)
    S8 = [None] * len(u8)
    for fv, i in u8.items():
        S8[i] = fv

    f56 = collections.defaultdict(set)
    for p in pts7:
        f56[p[5:]].add(p[:5])
    u7 = {}
    for _, v in sorted(f56.items()):
        fv = frozenset(v)
        if fv not in u7:
            u7[fv] = len(u7)
    S7 = [None] * len(u7)
    for fv, i in u7.items():
        S7[i] = fv

    # Identify sets by size and exact equality
    by_sz_8 = {i: len(s) for i, s in enumerate(S8)}
    F2 = next(s for s in S8 if len(s) == 359)
    G1 = next(s for s in S7 if len(s) == 359)
    eights8 = [s for s in S8 if len(s) == 8]
    eights7 = [s for s in S7 if len(s) == 8]
    shared_eights = sum(1 for s8 in eights8 if any(s8 == s7 for s7 in eights7))

    # Connected components of F3 U F4 in C_7^5
    def adj5(u, v):
        return all((u[j] - v[j]) % 7 in (0, 1, 6) for j in range(5))
    U34 = sorted(eights8[0] | eights8[1])
    seen = set()
    comp_sizes = []
    for v in U34:
        if v in seen:
            continue
        q = [v]
        seen.add(v)
        comp = []
        while q:
            x = q.pop()
            comp.append(x)
            for y in U34:
                if y not in seen and adj5(x, y):
                    seen.add(y)
                    q.append(y)
        c0 = sum(1 for x in comp if x in eights8[0])
        c1 = sum(1 for x in comp if x in eights8[1])
        comp_sizes.append([c0, c1])
    comp_sizes.sort(reverse=True)

    # Verify saved C5_bar x C7^3 catalysts
    catalysts = {
        "init_cat_12143.txt": verify_c5bar_x_c73(load_pts(HERE / "init_cat_12143.txt"), [26, 341, 8, 359, 8]),
        "cat2_uniform.txt": verify_c5bar_x_c73(load_pts(HERE / "cat2_uniform.txt"), [1, 1, 1, 1, 1]),
        "cat2_sym_b8.txt": verify_c5bar_x_c73(load_pts(HERE / "cat2_sym_b8.txt"), [359, 8, 8, 359, 8]),
    }

    out = {
        "agent": "r2_p4_w07",
        "target": "d=8 M >= 12144 in C_7^{boxtimes 8}",
        "best_d8_found": 12143,
        "beat_12143": False,
        "staged_d8_verified": staged,
        "staged_d7_3686_verified": d7_ver,
        "d8_12143_vs_d7_3686_fiber_structure": {
            "d8_distinct_3d_fibers": len(f012),
            "d8_fiber_sizes": by_sz_8,
            "d8_F2_equals_d7_G1_359": (F2 == G1),
            "d8_8sets_exact_in_d7": shared_eights,
            "F3_union_F4_swap_components": comp_sizes,
        },
        "catalysts_verified_c5bar_x_c73": catalysts,
        "cpp_search_summary": {
            "exact_scans_d8_solver_v1": {
                "d8_WIT_STRIKE3_12111_coords.txt": {
                    "M": 12111, "free0": 0, "sum_f1": 14134, "max_f1": 6,
                    "improve_1_2": 0, "close_pairs_d2": 5228235, "improve_2_3": 0, "time_s": 16.40
                },
                "d8_venn_12119.txt": {
                    "M": 12119, "free0": 0, "sum_f1": 14098, "max_f1": 6,
                    "improve_1_2": 0, "close_pairs_d2": 5248249, "improve_2_3": 0, "time_s": 18.31
                },
                "d8_stage21_12143.txt": {
                    "M": 12143, "free0": 0, "sum_f1": 14337, "max_f1": 4,
                    "improve_1_2": 0, "close_pairs_d2": 5235741, "improve_2_3": 0, "time_s": 19.19
                },
                "3x3686_backfill_4_configs": {
                    "raw": 11058, "skipped": 0, "bf_added": 0, "total_M": 11058
                },
            },
            "d8_solver_v1_from_seeds_45s": {
                "best_M": 12119, "best_tag": "12119_cluster", "exact_bad": 0,
                "total_moves": 23204, "total_improves": 0
            },
            "d8_solver_v1_push_12143_60s": {
                "best_M": 12143, "best_tag": "12143_cluster_s4", "exact_bad": 0,
                "total_moves": 17299, "total_improves": 0
            },
            "d8_solver_v2_bfs_55s": {
                "best_M": 12143, "best_tag": "12143_bfs_k3_6", "exact_bad": 0,
                "total_steps": 113552, "total_accepts": 37739, "total_improves": 220,
                "note": "all 220 improves recovered dropped 3x3686 (11032->11056, 10775->11015); 0 above 12143"
            },
            "z75_c5_opt_weights_5_5_22_28_10": {
                "seed_12143_best": 12143, "steps": 176830, "accepts": 60543,
                "scratch_best": 9489
            },
            "hk_c73_opt_15_nodes_from_scratch": {"best_M": 12112, "S_size": 181},
            "hk_c73_seed_15_nodes_from_12143": {"init_val": 12143, "S_size": 198, "free_addable": 0, "best_M": 12143},
            "z75_pair_opt_for_sym_b8_12159": {"target_pair_for_12144": 5817, "target_pair_for_12159": 5832, "best_pair": 5728, "implied_M": 12055},
        },
        "all_exact_checks_passed": (
            all(v["pass"] for v in staged.values())
            and d7_ver["pass"]
            and all(v["pass"] for v in catalysts.values())
        ),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
