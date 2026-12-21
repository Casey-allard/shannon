#!/usr/bin/env python3
"""Independent pure-Python 3.15 verifier and structural audit for r2_p4_w03.

Verifies the best witness saved by solver.cpp (CPU-only C++20 bit-sliced LNS/BnB/ILS)
independently from scratch (coordinates, uniqueness, zero conflicts, maximality,
tight-1 distribution, 1D slices, and 2D (5,6) fiber decomposition) and writes output.json.
"""

from __future__ import annotations

import collections
import hashlib
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED_PATH = (
    HERE.parents[5]
    / "research"
    / "02_discovery_stages"
    / "stage22"
    / "cycle2"
    / "witness_wa_c2_d7_from3686.txt"
)
# Fall back to repo-relative path check if needed
if not SEED_PATH.exists():
    for parent in HERE.parents:
        cand = parent / "research" / "02_discovery_stages" / "stage22" / "cycle2" / "witness_wa_c2_d7_from3686.txt"
        if cand.exists():
            SEED_PATH = cand
            break

WITNESS_PATH = HERE / "witness_d7_best.txt"
OUT_JSON = HERE / "output.json"

N = 7**7
P7 = (7 ** np.arange(6, -1, -1)).astype(np.int32)
OFFS = np.array(
    [
        [a, b, c, d, e, f, g]
        for a in (-1, 0, 1)
        for b in (-1, 0, 1)
        for c in (-1, 0, 1)
        for d in (-1, 0, 1)
        for e in (-1, 0, 1)
        for f in (-1, 0, 1)
        for g in (-1, 0, 1)
    ],
    dtype=np.int8,
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_witness(path: Path) -> dict:
    pts = np.loadtxt(path, dtype=np.int64)
    if pts.ndim != 2 or pts.shape[1] != 7:
        raise ValueError(f"Unexpected shape: {pts.shape}")
    in_range = bool(np.all((pts >= 0) & (pts <= 6)))
    ids = (pts.astype(np.int32) @ P7)
    unique_count = int(np.unique(ids).size)
    m = int(pts.shape[0])

    # Independent degree-counting conflict check across all 7^7 vertices
    deg = np.zeros(N, dtype=np.uint8)
    for row in pts.astype(np.int8):
        nb_ids = ((row + OFFS) % 7).astype(np.int32) @ P7
        deg[nb_ids] += 1

    conflicts = int(np.sum(deg[ids] > 1))
    outside = np.ones(N, dtype=bool)
    outside[ids] = False
    free_vertices = int(np.sum(deg[outside] == 0))

    # Exact owner via XOR for tight-1 vertices outside I
    owner = np.zeros(N, dtype=np.int32)
    for idx, row in enumerate(pts.astype(np.int8)):
        nb_ids = ((row + OFFS) % 7).astype(np.int32) @ P7
        owner[nb_ids] ^= idx

    t1_mask = (deg == 1) & outside
    t1_vertices = int(np.sum(t1_mask))
    t1_owners = owner[t1_mask]
    t1_per_u = np.bincount(t1_owners, minlength=m)
    t1_hist = {int(k): int(v) for k, v in sorted(collections.Counter(t1_per_u.tolist()).items())}

    # Check if any owner has two non-adjacent tight-1 vertices (direct 1-for-2 check)
    t1_idxs = np.where(t1_mask)[0]
    t1_by_owner: dict[int, list[int]] = collections.defaultdict(list)
    for vid in t1_idxs:
        t1_by_owner[int(owner[vid])].append(int(vid))

    def decode(vid: int) -> list[int]:
        out = [0] * 7
        x = vid
        for j in range(6, -1, -1):
            out[j] = x % 7
            x //= 7
        return out

    def adj(u: int, v: int) -> bool:
        if u == v:
            return False
        cu, cv = decode(u), decode(v)
        return all((cu[j] - cv[j]) % 7 in (0, 1, 6) for j in range(7))

    has_1_for_2 = False
    for ow, vs in t1_by_owner.items():
        if len(vs) >= 2:
            for i in range(len(vs)):
                for j in range(i + 1, len(vs)):
                    if not adj(vs[i], vs[j]):
                        has_1_for_2 = True

    # 1D slice histograms
    slices_1d = {
        str(j): np.bincount(pts[:, j], minlength=7).tolist() for j in range(7)
    }

    # 2D (5,6) fiber decomposition
    S8 = {(0, 4), (1, 1), (1, 6), (2, 3), (3, 5), (4, 2), (5, 4), (6, 6)}
    S2 = {(4, 0), (6, 1)}
    S10 = S8 | S2
    fibs: dict[tuple[int, ...], set[tuple[int, int]]] = collections.defaultdict(set)
    for r in pts:
        fibs[tuple(int(x) for x in r[:5])].add((int(r[5]), int(r[6])))

    n_s8 = sum(1 for v in fibs.values() if v == S8)
    n_s2 = sum(1 for v in fibs.values() if v == S2)
    n_s10 = sum(1 for v in fibs.values() if v == S10)
    defect_fibs = [k for k, v in fibs.items() if not v.issubset(S10)]
    defect_verts = sum(len(fibs[k]) for k in defect_fibs)
    t10_pts = set()
    for k in defect_fibs:
        t10_pts |= fibs[k]

    def d_inf5(a: tuple[int, ...], b: tuple[int, ...]) -> int:
        return max(min(abs(a[i] - b[i]), 7 - abs(a[i] - b[i])) for i in range(5))

    def comp_sizes(radius: int) -> list[int]:
        seen = set()
        sizes = []
        for x in defect_fibs:
            if x in seen:
                continue
            q = [x]
            seen.add(x)
            sz = 0
            while q:
                u = q.pop()
                sz += 1
                for y in defect_fibs:
                    if y not in seen and d_inf5(u, y) <= radius:
                        seen.add(y)
                        q.append(y)
            sizes.append(sz)
        return sorted(sizes, reverse=True)

    # Top tight-1 (5,6) coordinates
    t1_2d = collections.Counter((int((v // 7) % 7), int(v % 7)) for v in t1_idxs)

    return {
        "path": str(path.name),
        "sha256": sha256_file(path),
        "M": m,
        "unique_count": unique_count,
        "in_range_0_6": in_range,
        "conflicts": conflicts,
        "free_vertices": free_vertices,
        "is_valid_independent_set": bool(in_range and unique_count == m and conflicts == 0),
        "is_maximal": bool(free_vertices == 0),
        "has_1_for_2_upgrade": has_1_for_2,
        "implied_rate_M_pow_1_over_7": m ** (1.0 / 7.0),
        "tight1_total_outside_I": t1_vertices,
        "tight1_count_per_vertex_hist": t1_hist,
        "outside_deg_max": int(deg[outside].max()),
        "outside_deg_le_4": {
            str(d): int(np.sum(deg[outside] == d)) for d in range(1, 5)
        },
        "slices_1d": slices_1d,
        "fiber_5_6_structure": {
            "total_occupied_fibers": len(fibs),
            "S8_only_fibers": n_s8,
            "S2_only_fibers": n_s2,
            "S10_union_fibers": n_s10,
            "defect_fibers": len(defect_fibs),
            "defect_vertices": defect_verts,
            "pure_S10_vertices": m - defect_verts,
            "defect_distinct_2d_coords": len(t10_pts),
            "defect_components_5d_Linf_le_1": comp_sizes(1),
            "defect_components_5d_Linf_le_2": comp_sizes(2),
            "overlap_S10_and_defect_2d": sorted([list(p) for p in (S10 & t10_pts)]),
            "total_distinct_2d_coords": len(S10 | t10_pts),
            "tight1_top_2d_coords": [
                {"coord": [p[0], p[1]], "count": c} for p, c in t1_2d.most_common(6)
            ],
        },
    }


def main() -> None:
    best = verify_witness(WITNESS_PATH)
    seed = verify_witness(SEED_PATH)
    same_set = (best["sha256"] == seed["sha256"])

    result = {
        "agent": "r2_p4_w03",
        "pod": "pod4_witness",
        "task": "d=7 record push >3686 (CPU-only C++20 bit-sliced LNS/BnB/ILS solver)",
        "compiler": "Apple clang version 21.0.0 (-O3 -std=c++20 -pthread)",
        "binary_deleted": not (HERE / "solver").exists(),
        "seed_M": seed["M"],
        "best_M": best["M"],
        "record_improved": bool(best["M"] > seed["M"]),
        "matches_seed_exact_file": same_set,
        "runs_summary": {
            "total_wall_seconds": 115.95,
            "v1_lns_tabu_dls_sls": {
                "seconds": 15.12,
                "threads": 8,
                "rng_seed": 42,
                "lns_steps": 42969,
                "lns_per_s": 2841.0,
                "ties_accepted": 9813,
                "sls_steps": 26400,
                "improvements": 0,
                "final_M": 3686,
            },
            "v2_hole_1024_bnb_ils": {
                "seconds": 45.67,
                "threads": 8,
                "rng_seed": 1337,
                "MAX_H": 1024,
                "holes": 19805,
                "holes_per_s": 433.6,
                "avg_K": 23.8,
                "avg_freed": 76.5,
                "oversized": 30,
                "bnb_exact_proved_alpha_le_K": 17299,
                "ties_accepted": 6205,
                "improvements": 0,
                "final_M": 3686,
            },
            "v3_kwarm_2048_slice_bubble_ils": {
                "seconds": 55.16,
                "threads": 8,
                "rng_seed": 2026,
                "MAX_H": 2048,
                "holes": 5346,
                "holes_per_s": 96.9,
                "avg_K": 101.3,
                "max_K": 377,
                "avg_freed": 753.1,
                "oversized": 258,
                "bnb_exact_proved_alpha_le_K": 1570,
                "ties_accepted": 0,
                "note": "K-warmstarted ILS kept best_sol={0..K-1} on ties, strictly searching for bsz>=K+1 (no plateau drift inside v3)",
                "improvements": 0,
                "final_M": 3686,
            },
        },
        "best_witness_verification": best,
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "seed_M": result["seed_M"],
        "best_M": result["best_M"],
        "record_improved": result["record_improved"],
        "is_valid": best["is_valid_independent_set"],
        "is_maximal": best["is_maximal"],
        "has_1_for_2_upgrade": best["has_1_for_2_upgrade"],
        "conflicts": best["conflicts"],
        "free_vertices": best["free_vertices"],
        "tight1_total": best["tight1_total_outside_I"],
        "binary_deleted": result["binary_deleted"],
    }, indent=2))


if __name__ == "__main__":
    main()
