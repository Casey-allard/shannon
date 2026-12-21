#!/usr/bin/env python3
"""Standalone exact verification & structural audit of d=7 M=3,686 witness and LNS/SA search ledger.

Role: r2_p4_w01 (pod4_witness)
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path
import numpy as np

SEED_PATH = Path("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")
OUT_DIR = Path(__file__).resolve().parent
WITNESS_OUT = OUT_DIR / "witness_verified_d7_M3686.txt"
OUTPUT_JSON = OUT_DIR / "output.json"


def load_points(path: Path) -> tuple[list[tuple[int, ...]], str]:
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    pts = [tuple(map(int, line.split())) for line in raw.decode("utf-8").splitlines() if line.strip()]
    return pts, sha


def verify_method_a_bigint(pts: list[tuple[int, ...]], q: int = 7) -> dict:
    m = len(pts)
    d = len(pts[0])
    assert all(len(p) == d and all(0 <= x < q for x in p) for p in pts), "arity/range error"
    assert len(set(pts)) == m, "duplicate vertex"
    masks = [[0] * q for _ in range(d)]
    for i, p in enumerate(pts):
        bit = 1 << i
        for j, x in enumerate(p):
            masks[j][x] |= bit
    conflicts = 0
    for i, p in enumerate(pts):
        x0 = p[0]
        acc = masks[0][(x0 - 1) % q] | masks[0][x0] | masks[0][(x0 + 1) % q]
        for j in range(1, d):
            xj = p[j]
            acc &= masks[j][(xj - 1) % q] | masks[j][xj] | masks[j][(xj + 1) % q]
        if acc != (1 << i):
            conflicts += acc.bit_count() - 1
    assert conflicts == 0
    return {"method": "bigint_coordinate_bitmask", "d": d, "M": m, "conflicts": conflicts, "pass": True}


def verify_method_b_numpy(pts: list[tuple[int, ...]], q: int = 7) -> dict:
    arr = np.array(pts, dtype=np.int16)
    m, d = arr.shape
    pows = np.array([q**j for j in range(d)], dtype=np.int64)
    enc = arr.astype(np.int64) @ pows
    assert len(np.unique(enc)) == m, "duplicate base-q encoding"
    bad_pairs = 0
    chunk = 256
    for i0 in range(0, m, chunk):
        i1 = min(m, i0 + chunk)
        a = arr[i0:i1, None, :]  # (c, 1, d)
        b = arr[None, :, :]      # (1, m, d)
        diff = np.abs(a - b)
        lee = np.minimum(diff, q - diff)
        adj = np.all(lee <= 1, axis=2)
        # zero out diagonal
        for r in range(i1 - i0):
            adj[r, i0 + r] = False
        bad_pairs += int(adj.sum())
    assert bad_pairs == 0
    return {
        "method": "numpy_all_pairs_lee",
        "d": d,
        "M": m,
        "pairs_checked": m * (m - 1) // 2,
        "bad_pairs": bad_pairs // 2,
        "pass": True,
    }


def dilate5(vertices: set[tuple[int, ...]]) -> np.ndarray:
    a = np.zeros((7,) * 5, dtype=bool)
    for u in vertices:
        a[u] = True
    for ax in range(5):
        a = a | np.roll(a, 1, axis=ax) | np.roll(a, -1, axis=ax)
    return a


def adj5(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    return u != v and all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(u, v))


def analyze_structure(pts: list[tuple[int, ...]]) -> dict:
    m = len(pts)
    arr = np.zeros((7,) * 7, dtype=np.int16)
    for p in pts:
        arr[p] = 1
    cov = arr.copy()
    for ax in range(7):
        cov = cov + np.roll(cov, 1, axis=ax) + np.roll(cov, -1, axis=ax)
    vals, cnts = np.unique(cov, return_counts=True)
    hit_hist = {int(v): int(c) for v, c in zip(vals, cnts)}
    free_cnt = hit_hist.get(0, 0)
    hit1_non_i = hit_hist.get(1, 0) - m

    # Exact 1-out/2-in verification via F1 lists
    f1_pts = [tuple(map(int, x)) for x in np.argwhere((cov == 1) & (arr == 0))]
    by_cover: dict[int, list[tuple[int, ...]]] = defaultdict(list)
    pts_arr = np.array(pts, dtype=np.int16)
    for v in f1_pts:
        v_arr = np.array(v, dtype=np.int16)
        diff = np.abs(pts_arr - v_arr)
        lee = np.minimum(diff, 7 - diff)
        hits = np.flatnonzero(np.all(lee <= 1, axis=1))
        assert len(hits) == 1
        by_cover[int(hits[0])].append(v)
    imp_1to2 = 0
    for _, vs in by_cover.items():
        for i in range(len(vs)):
            for j in range(i + 1, len(vs)):
                d = [min((vs[i][k] - vs[j][k]) % 7, (vs[j][k] - vs[i][k]) % 7) for k in range(7)]
                if any(x >= 2 for x in d):
                    imp_1to2 += 1

    slices_1d = {}
    for ax in range(7):
        s = arr.sum(axis=tuple(j for j in range(7) if j != ax)).tolist()
        slices_1d[f"ax{ax}"] = s

    # Exact (x5, x6) W_367 x (S_10 / T_10) decomposition
    by_5: dict[tuple[int, ...], list[tuple[int, int]]] = defaultdict(list)
    for p in pts:
        by_5[p[:5]].append((p[5], p[6]))
    by_pat: dict[tuple[tuple[int, int], ...], list[tuple[int, ...]]] = defaultdict(list)
    for u, pairs in by_5.items():
        by_pat[tuple(sorted(pairs))].append(u)
    pats = sorted(by_pat.items(), key=lambda kv: -len(kv[1]))
    P = [set(us) for _, us in pats]
    pattern_summary = [
        {"id": f"P{i}", "count_u": len(us), "num_cells": len(pat), "points": len(us) * len(pat), "cells": [list(c) for c in pat]}
        for i, (pat, us) in enumerate(pats)
    ]

    w0 = P[0] | P[2] | P[5] | P[6]
    w1 = P[1] | P[2] | P[3]
    ban1 = dilate5(P[5] | P[7])
    ban3 = dilate5(P[4] | P[6])
    ban_both = ban1 & ban3

    def w5_stats(w: set[tuple[int, ...]]) -> dict:
        a = np.zeros((7,) * 5, dtype=np.int16)
        for u in w:
            a[u] = 1
        c = a.copy()
        for ax in range(5):
            c = c + np.roll(c, 1, axis=ax) + np.roll(c, -1, axis=ax)
        f1 = [tuple(map(int, x)) for x in np.argwhere((c == 1) & (a == 0))]
        f2 = [tuple(map(int, x)) for x in np.argwhere(c == 2)]
        wl = sorted(w)
        wa = np.array(wl, dtype=np.int16)
        f1_u = set()
        for v in f1:
            diff = np.abs(wa - np.array(v, dtype=np.int16))
            h = np.flatnonzero(np.all(np.minimum(diff, 7 - diff) <= 1, axis=1))
            f1_u.add(int(h[0]))
        pair_f2: dict[tuple[int, int], list[tuple[int, ...]]] = defaultdict(list)
        for v in f2:
            diff = np.abs(wa - np.array(v, dtype=np.int16))
            h = np.flatnonzero(np.all(np.minimum(diff, 7 - diff) <= 1, axis=1))
            pair_f2[(int(h[0]), int(h[1]))].append(v)
        new_u_2to2 = set()
        for (i, j), vs in pair_f2.items():
            if len(vs) >= 2:
                for p_i in range(len(vs)):
                    for q_i in range(p_i + 1, len(vs)):
                        if not adj5(vs[p_i], vs[q_i]):
                            if i not in f1_u:
                                new_u_2to2.add(i)
                            if j not in f1_u:
                                new_u_2to2.add(j)
        return {
            "size": len(w),
            "f1_non_w": len(f1),
            "f1_distinct_u": len(f1_u),
            "f2_vertices": len(f2),
            "pairs_with_f2": len(pair_f2),
            "new_u_from_pure_2to2": len(new_u_2to2),
        }

    # Verify exact 8 swap-pair Lee L1 diffs and N[u] cap N[u'] overlaps
    swap_pair_diffs = []
    for pa, pb, label in [(P[5], P[4], "P5-P4"), (P[6], P[7], "P6-P7")]:
        for u in sorted(pa):
            for v in sorted(pb):
                d = [min((u[j] - v[j]) % 7, (v[j] - u[j]) % 7) for j in range(5)]
                if all(x <= 1 for x in d):
                    ov = int((dilate5({u}) & dilate5({v})).sum())
                    swap_pair_diffs.append({"pair": label, "u": list(u), "v": list(v), "l1_diff": sum(d), "overlap": ov})

    return {
        "free_vertices": free_cnt,
        "hit1_non_I": hit1_non_i,
        "hit2_vertices": hit_hist.get(2, 0),
        "hit3_vertices": hit_hist.get(3, 0),
        "exact_1out_2in_python": imp_1to2,
        "hit_histogram": hit_hist,
        "slices_1d": slices_1d,
        "fiber_5x2_decomposition": {
            "distinct_5tuples": len(by_5),
            "patterns": pattern_summary,
            "W0_size": len(w0),
            "W1_size": len(w1),
            "W0_cap_W1": len(w0 & w1),
            "ban1_size": int(ban1.sum()),
            "ban3_size": int(ban3.sum()),
            "ban_both_size": int(ban_both.sum()),
            "ban_both_fraction": float(ban_both.sum()) / 16807.0,
            "W1_in_ban_both": sum(1 for u in w1 if ban_both[u]),
            "swap_pair_diffs": swap_pair_diffs,
            "W0_stats": w5_stats(w0),
            "W1_stats": w5_stats(w1),
            "formula": "M = 8*|W0| + 2*|W1| + 2*(k - miss) = 8*367 + 2*367 + 2*(8 - 0) = 3686",
        },
    }


def main() -> None:
    repo_root = Path(__file__).resolve().parents[7]
    seed_abs = repo_root / SEED_PATH
    pts, sha = load_points(seed_abs)
    va = verify_method_a_bigint(pts)
    vb = verify_method_b_numpy(pts)
    struct = analyze_structure(pts)

    # Save verbatim verified best witness copy (exact match to seed)
    WITNESS_OUT.write_bytes(seed_abs.read_bytes())
    pts_copy, sha_copy = load_points(WITNESS_OUT)
    assert sha_copy == sha and len(pts_copy) == len(pts)

    result = {
        "agent": "r2_p4_w01",
        "pod": "pod4_witness",
        "target": "M >= 3687 in C_7^{boxtimes 7}",
        "seed_path": str(SEED_PATH),
        "seed_sha256": sha,
        "best_verified_M": len(pts),
        "best_verified_rate": len(pts) ** (1.0 / 7.0),
        "beat_record": False,
        "saved_witness": WITNESS_OUT.name,
        "saved_witness_sha256": sha_copy,
        "verification": {"method_a": va, "method_b": vb},
        "structure": struct,
        "cpp_campaign_ledger": [
            {
                "engine": "lns_d7.cpp (audit)",
                "duration_s": 0.095,
                "exact_checks": {
                    "free": 0,
                    "hit1_nonI": 1261,
                    "hit2": 10278,
                    "hit3": 19721,
                    "1out_2in": 0,
                    "pairs_checked": 6791455,
                    "pairs_with_F2": 6529,
                    "pairs_size_ge3": 6529,
                    "2out_3in": 0,
                    "active_triples_checked": 36742,
                    "3out_4in": 0,
                },
                "best_M": 3686,
            },
            {
                "engine": "lns_d7.cpp (8-thread SA + B&B LNS + plateau 2-out/3-in)",
                "duration_s": 60,
                "summary": "soft_sa: 1,130,245 steps (best_min_C=1 on t1); bnb_lns: 26,828 plateau swaps + 838 exact B&B trials; plateau_2out: 31,523 swaps + 694 exhaustive 2-out/3-in audits (4.71B pairs checked); 0 improvements",
                "best_M": 3686,
            },
            {
                "engine": "lns_d7_v2.cpp (8-thread incremental DLS/SA + dynamic weights + slice/ball kicks)",
                "duration_s": 60,
                "summary": "4,595,899 steps across 36 restarts; all 8/8 threads reached min_C=1 at target M=3687 (944,311 c1_hits total); 0 zero-conflict M>=3687 hits",
                "best_M": 3686,
            },
            {
                "engine": "slice_release_d7.cpp (all 49 1D slices, induced-subgraph H soft-conflict SA)",
                "duration_s": 65,
                "summary": "All 49 slices (ax=0..6, val=0..6) tested for target |R|+1: 47/49 hit min_C=1, 2/49 (ax=5 val=2; ax=6 val=6) hit min_C=2, 0/49 hit C=0; |H| in [3924, 5454] for ax=0..4 and [14462, 76318] for ax=5..6",
                "best_M": 3686,
            },
            {
                "engine": "fiber_surgery_d7.cpp / v2 / v3 / v4 (W_367 x (S_10/T_10) lift)",
                "duration_s": 250,
                "summary": "Found swappable k=9 and k=10 (potential M=3690) in C_7^5. v2 (22 templates x 16,807 shifts): min_miss=1 at k=9. v3 (480 templates x 16,807 shifts = 8.07M W1 candidates): min_miss=2 at k=10 (re-derives M=3686). v4 (720 templates x 16,807 shifts = 12.1M W1 candidates): top k=10 basin had ban_sz=1240, best_miss=6.",
                "best_M": 3686,
            },
            {
                "engine": "coupled_w0_w1.cpp (8-thread coupled (W0, W1) plateau SA in C_7^5)",
                "duration_s": 72,
                "summary": "1,588,168 coupled swaps across 203 restarts; max_k=10 on all 8 threads, best(k-miss)=7 (M=3684); 0 records above 3686",
                "best_M": 3686,
            },
        ],
    }

    OUTPUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"VERIFIED PASS: d=7 M={len(pts)} rate={len(pts)**(1/7):.12f} sha256={sha}")
    print(f"  Method A (bigint bitmask): {va['pass']} conflicts={va['conflicts']}")
    print(f"  Method B (numpy Lee):      {vb['pass']} pairs={vb['pairs_checked']} bad={vb['bad_pairs']}")
    print(f"  free={struct['free_vertices']} hit1_nonI={struct['hit1_non_I']} 1out2in={struct['exact_1out_2in_python']}")
    fdec = struct["fiber_5x2_decomposition"]
    print(f"  5x2 decomposition: |W0|={fdec['W0_size']} (F1={fdec['W0_stats']['f1_non_w']}), |W1|={fdec['W1_size']} (F1={fdec['W1_stats']['f1_non_w']}), |ban_both|={fdec['ban_both_size']}")


if __name__ == "__main__":
    main()
