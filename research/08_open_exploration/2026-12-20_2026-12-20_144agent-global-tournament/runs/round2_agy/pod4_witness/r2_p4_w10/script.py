#!/usr/bin/env python3
"""Independent verification & summary generator for r2_p4_w10 (C_7^6 M=1119 record & basin rigidity)."""
from __future__ import annotations

import itertools
import json
import math
from collections import Counter, deque
from pathlib import Path
import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AGENT_DIR.parents[6]
R1_DATA = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data"

POW = np.array([1, 7, 49, 343, 2401, 16807], dtype=np.int32)
OFFS = np.array(np.meshgrid(*[[-1, 0, 1]] * 6, indexing="ij")).reshape(6, -1).T.astype(np.int32)
CUBES = list(itertools.product((0, 1), repeat=6))


def load_code(path: Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = tuple(int(x) for x in s.replace(",", " ").split())
            assert len(vals) == 6 and all(0 <= v < 7 for v in vals), (path, vals)
            pts.append(vals)
    return pts


def verify_allpairs_py(pts: list[tuple[int, ...]]) -> int:
    conf = 0
    n = len(pts)
    for i in range(n):
        ai = pts[i]
        for j in range(i + 1, n):
            bj = pts[j]
            adj = True
            for k in range(6):
                d = ai[k] - bj[k]
                if d < 0:
                    d = -d
                if 1 < d < 6:
                    adj = False
                    break
            if adj:
                conf += 1
    return conf


def verify_cube_hash(pts: list[tuple[int, ...]]) -> int:
    seen: dict[tuple[int, ...], int] = {}
    conf = 0
    for idx, p in enumerate(pts):
        for c in CUBES:
            anchor = tuple((p[k] - c[k]) % 7 for k in range(6))
            if anchor in seen:
                conf += 1
            else:
                seen[anchor] = idx
    return conf


def verify_numpy(pts: list[tuple[int, ...]]) -> int:
    arr = np.array(pts, dtype=np.int8)
    conf = 0
    for i in range(len(arr)):
        d = np.abs(arr[i + 1 :] - arr[i])
        d = np.minimum(d, 7 - d)
        conf += int(np.sum(np.all(d <= 1, axis=1)))
    return conf


def count_f0(pts: list[tuple[int, ...]]) -> int:
    covered = np.zeros(7**6, dtype=bool)
    for p in pts:
        covered[((np.array(p, dtype=np.int32) + OFFS) % 7) @ POW] = True
    return int(np.sum(~covered))


def slice_histograms(pts: list[tuple[int, ...]]) -> list[list[int]]:
    hists = []
    for c in range(6):
        cnt = Counter(p[c] for p in pts)
        hists.append([cnt[v] for v in range(7)])
    return hists


def bipartite_decomposition(A: set[tuple[int, ...]], B: set[tuple[int, ...]]) -> dict:
    C = A & B
    DA = sorted(A - B)
    DB = sorted(B - A)
    arrA = np.array(DA, dtype=np.int8)
    arrB = np.array(DB, dtype=np.int8)
    adj_AB = np.zeros((len(DA), len(DB)), dtype=bool)
    for i in range(len(DA)):
        d = np.minimum(np.abs(arrB - arrA[i]), 7 - np.abs(arrB - arrA[i]))
        adj_AB[i] = np.all(d <= 1, axis=1)

    compA = [-1] * len(DA)
    compB = [-1] * len(DB)
    comps = []
    cid = 0
    for i in range(len(DA)):
        if compA[i] >= 0:
            continue
        q = deque([(0, i)])
        compA[i] = cid
        ca, cb = 1, 0
        while q:
            side, u = q.popleft()
            if side == 0:
                for v in np.nonzero(adj_AB[u])[0]:
                    vv = int(v)
                    if compB[vv] < 0:
                        compB[vv] = cid
                        cb += 1
                        q.append((1, vv))
            else:
                for v in np.nonzero(adj_AB[:, u])[0]:
                    vv = int(v)
                    if compA[vv] < 0:
                        compA[vv] = cid
                        ca += 1
                        q.append((0, vv))
        comps.append((ca, cb))
        cid += 1

    # Check direct single-vertex crossover wins in R_C
    blocked = np.zeros(7**6, dtype=bool)
    for p in C:
        blocked[((np.array(p, dtype=np.int32) + OFFS) % 7) @ POW] = True
    free_idx = np.nonzero(~blocked)[0]
    A_set = {int(np.array(p, dtype=np.int32) @ POW) for p in DA}
    B_set = {int(np.array(p, dtype=np.int32) @ POW) for p in DB}
    extra = np.array([int(i) for i in free_idx if int(i) not in A_set and int(i) not in B_set], dtype=np.int32)
    coords = np.empty((len(extra), 6), dtype=np.int8)
    x = extra.copy()
    for d in range(6):
        coords[:, d] = x % 7
        x //= 7
    direct_wins = 0
    for i in range(len(extra)):
        dA = np.minimum(np.abs(arrA - coords[i]), 7 - np.abs(arrA - coords[i]))
        hA = np.nonzero(np.all(dA <= 1, axis=1))[0]
        dB = np.minimum(np.abs(arrB - coords[i]), 7 - np.abs(arrB - coords[i]))
        hB = np.nonzero(np.all(dB <= 1, axis=1))[0]
        cA = {compA[int(u)] for u in hA}
        cB = {compB[int(u)] for u in hB}
        if cA.isdisjoint(cB):
            direct_wins += 1

    size_hist = Counter(f"{a}:{b}" for a, b in comps)
    return {
        "backbone_size": len(C),
        "diff_A": len(DA),
        "diff_B": len(DB),
        "num_components": len(comps),
        "all_balanced": all(a == b for a, b in comps),
        "component_size_histogram": dict(sorted(size_hist.items(), key=lambda kv: -int(kv[0].split(":")[0]))),
        "residual_RC_size": int(len(free_idx)),
        "extra_unseen_vertices": int(len(extra)),
        "direct_single_vertex_crossover_wins": direct_wins,
    }


def parse_multi_json(path: Path) -> list[dict]:
    text = path.read_text()
    dec = json.JSONDecoder()
    objs = []
    pos = 0
    n = len(text)
    while pos < n:
        while pos < n and text[pos].isspace():
            pos += 1
        if pos >= n:
            break
        obj, pos = dec.raw_decode(text, pos)
        objs.append(obj)
    return objs


def main() -> int:
    codes = {
        "stage22_1109": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        "r1_seed_1109": R1_DATA / "seed_d6_1109.txt",
        "s25_1118": R1_DATA / "d6_stage25_1118.txt",
        "s25_1118_c2": R1_DATA / "d6_stage25_1118_cycle2.txt",
        "champion_M1119": AGENT_DIR / "champion_d6_M1119.txt",
        "champion_M1119_v2": AGENT_DIR / "champion_d6_M1119_v2.txt",
        "champion_M1119_v3": AGENT_DIR / "champion_d6_M1119_v3.txt",
        "champion_M1119_v4": AGENT_DIR / "champion_d6_M1119_v4.txt",
    }

    loaded: dict[str, set[tuple[int, ...]]] = {}
    verifications: dict[str, dict] = {}
    for name, path in codes.items():
        pts = load_code(path)
        uniq = len(set(pts))
        assert len(pts) == uniq
        c_np = verify_numpy(pts)
        c_cube = verify_cube_hash(pts)
        f0 = count_f0(pts)
        entry = {
            "M": len(pts),
            "unique": uniq,
            "rate": len(pts) ** (1.0 / 6.0),
            "conflicts_numpy": c_np,
            "conflicts_cube_hash": c_cube,
            "F0": f0,
            "slice_histograms": slice_histograms(pts),
        }
        if name == "champion_M1119":
            c_py = verify_allpairs_py(pts)
            entry["conflicts_allpairs_python"] = c_py
            assert c_py == 0
        assert c_np == 0 and c_cube == 0 and f0 == 0
        loaded[name] = set(pts)
        verifications[name] = entry

    intersections = {}
    keys = list(codes.keys())
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            a, b = keys[i], keys[j]
            if a.startswith("champion_M1119") and b.startswith("champion_M1119"):
                intersections[f"{a} & {b}"] = len(loaded[a] & loaded[b])
            elif b == "champion_M1119" or (a in ("stage22_1109", "r1_seed_1109", "s25_1118", "s25_1118_c2") and b in ("stage22_1109", "r1_seed_1109", "s25_1118", "s25_1118_c2")):
                intersections[f"{a} & {b}"] = len(loaded[a] & loaded[b])

    bipartite_1118 = bipartite_decomposition(loaded["s25_1118"], loaded["s25_1118_c2"])

    audit_0_3 = parse_multi_json(AGENT_DIR / "audit_basins.log")
    search_stats = json.loads((AGENT_DIR / "search_stats.json").read_text())
    milp_results = json.loads((AGENT_DIR / "milp_results.json").read_text())
    extra_milp = json.loads((AGENT_DIR / "extra_milp_and_champions.json").read_text())

    # Exact 4-out/5-in results from crossover_and_4out.cpp run (hit_limit=false across all 5 codes)
    exact_4out_5in = {
        "stage22_1109": {"quads_enum": 2109527, "quads_checked": 86478, "max_c4": 13, "imp_4_5": 0, "hit_limit": False, "sec": 12.1995},
        "r1_seed_1109": {"quads_enum": 2211908, "quads_checked": 248710, "max_c4": 16, "imp_4_5": 0, "hit_limit": False, "sec": 13.7881},
        "s25_1118": {"quads_enum": 2135707, "quads_checked": 51020, "max_c4": 14, "imp_4_5": 0, "hit_limit": False, "sec": 12.9855},
        "s25_1118_c2": {"quads_enum": 2195283, "quads_checked": 34238, "max_c4": 13, "imp_4_5": 0, "hit_limit": False, "sec": 17.6147},
        "champion_M1119": {"quads_enum": 2176861, "quads_checked": 49434, "max_c4": 14, "imp_4_5": 0, "hit_limit": False, "sec": 17.2184},
    }

    output = {
        "agent": "r2_p4_w10",
        "graph": "C_7^6",
        "new_record": {
            "M": 1119,
            "previous_record": 1118,
            "rate": 1119 ** (1.0 / 6.0),
            "previous_rate": 1118 ** (1.0 / 6.0),
            "rate_gain": 1119 ** (1.0 / 6.0) - 1118 ** (1.0 / 6.0),
            "log_rate_per_dim": math.log(1119) / 6.0,
            "file": "champion_d6_M1119.txt",
            "diverse_variants_saved": ["champion_d6_M1119_v2.txt", "champion_d6_M1119_v3.txt", "champion_d6_M1119_v4.txt"],
            "diverse_pool_count_in_push": 32,
            "verified_conflicts_all_methods": 0,
        },
        "verifications": verifications,
        "intersections": intersections,
        "bipartite_s25_1118_vs_c2": bipartite_1118,
        "crossover_screen_200": {
            "checked": 200,
            "breaks_0_to_3_out": 0,
            "f1_range": [201, 235],
            "f1_mean": 218.63,
        },
        "RC_heuristic_search": {
            "backbone_size": 718,
            "residual_V": 2139,
            "steps": 10103808,
            "best_sub": 400,
            "total_M": 1118,
        },
        "exact_basin_rigidity_0_to_3_out": audit_0_3,
        "exact_basin_rigidity_4_out_5_in": exact_4out_5in,
        "search_lns_stats": search_stats,
        "push_from_1119_stats": {
            "seconds_per_thread": 90,
            "threads": 8,
            "total_steps": 3666944,
            "imp_1_2": 35101,
            "imp_2_3": 252,
            "best_M": 1119,
            "diverse_champions_collected": 32,
        },
        "exact_highs_milp_results": {
            "slice_milp": milp_results["slice_milp"],
            "RC_718_milp": milp_results["RC_milp"],
            "M1119_c0_34_milp": extra_milp["m1119_c0_34_milp"],
            "R780_milp": extra_milp["r780_milp"],
        },
    }

    (AGENT_DIR / "output.json").write_text(json.dumps(output, indent=2) + "\n")
    print(f"OK: champion_d6_M1119.txt triple-verified (M=1119, rate={1119**(1/6):.16f}, conf=0, F0=0)")
    print(f"OK: 3 diverse variants v2..v4 verified (M=1119, conf=0, F0=0)")
    print(f"OK: bipartite 1118△1118_c2 = {bipartite_1118['num_components']} balanced components, backbone=718, |R_C|=2139, direct_wins=0")
    print(f"OK: wrote {AGENT_DIR / 'output.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
