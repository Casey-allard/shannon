"""Exact private-pair / blocker / projection-fiber structure of d6 M=1120."""
from __future__ import annotations

import json
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_r2 as L


def main():
    t0 = time.time()
    pts = L.load_points(L.BASE_WITNESS)
    M = len(pts)
    idxI = L.points_to_index(pts)
    inI = np.zeros(L.N, dtype=bool)
    inI[idxI] = True
    assert int(inI.sum()) == M
    cntA = L.neighbor_counts_separable(pts)
    cntB, first_center = L.neighbor_counts_direct(pts, first_center=True)
    assert np.array_equal(cntA, cntB), "integer methods disagree"
    self_ok = L.box_selfcheck(pts)
    direct_ok = L.direct_pairwise_check(pts)
    print("verification", self_ok, direct_ok, flush=True)

    other = ~inI
    co = cntA[other]
    maxc = int(co.max())
    hb = np.bincount(co, minlength=maxc + 1)
    hist = {str(k): int(hb[k]) for k in range(len(hb)) if hb[k] > 0}
    add_idx = np.flatnonzero(other & (cntA == 0))
    priv_idx = np.flatnonzero(other & (cntA == 1))
    priv_pts = L.index_to_points(priv_idx).tolist() if len(priv_idx) else []
    priv_centers = [int(first_center[q]) for q in priv_idx]
    # verify unique centres
    for q, c in zip(priv_pts, priv_centers):
        diff = np.abs(np.asarray(pts, dtype=np.int16) - np.asarray([q], dtype=np.int16))
        diff = np.minimum(diff, 7 - diff)
        nbr = np.flatnonzero(diff.max(axis=1) <= 1).tolist()
        assert nbr == [c]
    deg = np.bincount(np.asarray(priv_centers, dtype=np.int64), minlength=M) if M else np.zeros(0, int)
    deg_hist = {str(k): int(v) for k, v in enumerate(np.bincount(deg)) if v > 0}
    centers_w_priv = int(np.count_nonzero(deg > 0))
    max_matching = centers_w_priv
    by_center = defaultdict(list)
    for j, c in enumerate(priv_centers):
        by_center[c].append(j)
    nonconf_same_center = []
    for c, js in by_center.items():
        for ja, jb in combinations(js, 2):
            qa, qb = np.asarray(priv_pts[ja], dtype=np.int16), np.asarray(priv_pts[jb], dtype=np.int16)
            diff = np.abs(qa - qb)
            diff = np.minimum(diff, 7 - diff)
            if int(diff.max()) > 1:
                nonconf_same_center.append({"center_index": int(c), "center": list(pts[c]),
                                            "q1": priv_pts[ja], "q2": priv_pts[jb],
                                            "cheb_distance": int(diff.max())})
    print(f"M={M} addable={len(add_idx)} private={len(priv_idx)} centers_w_priv={centers_w_priv} "
          f"deg_hist={deg_hist} nonconf_same_center={len(nonconf_same_center)}", flush=True)

    # ---- build full blocker lists for every q not in I ----
    blockers = [[] for _ in range(L.N)]
    off = L.offsets()
    for ci, x in enumerate(pts):
        q = (np.asarray(x, dtype=np.int64)[None, :] + off) % 7   # (729,6)
        qi = np.zeros(q.shape[0], dtype=np.int64)
        for j in range(6):
            qi = qi * 7 + q[:, j]
        for qidx in qi.tolist():
            if not inI[qidx]:
                blockers[qidx].append(ci)
    # exact consistency check against convolution counts
    for qidx in np.flatnonzero(other):
        assert len(blockers[qidx]) == int(cntA[qidx]), (qidx, len(blockers[qidx]), cntA[qidx])
    print("full blocker lists verified against counts", flush=True)

    # ---- small blocker sets (n <= K) ----
    K = 4
    small_candidates = []
    set_freq = {k: Counter() for k in range(0, K + 1)}
    for qidx in np.flatnonzero(other & (cntA <= K)):
        bl = tuple(sorted(blockers[qidx]))
        set_freq[len(bl)][bl] += 1
        small_candidates.append({
            "q_index": int(qidx),
            "q": L.index_to_points([qidx])[0].tolist(),
            "n": len(bl),
            "blockers": list(bl),
            "blocker_points": [list(pts[c]) for c in bl],
        })
    blocker_set_stats = {}
    for k in range(1, K + 1):
        freq = set_freq[k]
        mult = Counter(freq.values())
        top = sorted(freq.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
        blocker_set_stats[str(k)] = {
            "candidates": int(sum(freq.values())),
            "distinct_blocker_sets": len(freq),
            "multiplicity_histogram": {str(a): int(b) for a, b in sorted(mult.items())},
            "unique_blocker_sets_count": int(mult.get(1, 0)),
            "top_blocker_sets": [
                {"blockers": list(bs), "count": int(c)} for bs, c in top
            ],
        }
    print("small blocker set stats", {k: (v["candidates"], v["distinct_blocker_sets"],
          v["unique_blocker_sets_count"]) for k, v in blocker_set_stats.items()}, flush=True)

    # ---- co-blocker graph on I (centres sharing at least one outside candidate) ----
    pair_weight = defaultdict(int)
    small_pair_weight = defaultdict(int)
    for qidx in np.flatnonzero(other):
        bl = blockers[qidx]
        if len(bl) < 2:
            continue
        for a, b in combinations(bl, 2):
            pair_weight[(a, b)] += 1
    for entry in small_candidates:
        bl = entry["blockers"]
        if len(bl) >= 2:
            for a, b in combinations(bl, 2):
                small_pair_weight[(a, b)] += 1
    deg_cob = np.zeros(M, dtype=np.int64)
    for (a, b) in pair_weight:
        deg_cob[a] += 1
        deg_cob[b] += 1
    deg_cob_hist = {str(k): int(v) for k, v in enumerate(np.bincount(deg_cob)) if v > 0}
    small_deg = np.zeros(M, dtype=np.int64)
    for (a, b) in small_pair_weight:
        small_deg[a] += 1
        small_deg[b] += 1
    top_pairs = sorted(pair_weight.items(), key=lambda kv: (-kv[1], kv[0]))[:20]
    co_blocker = {
        "vertices": M,
        "edges_unweighted": len(pair_weight),
        "edges_weighted_total": int(sum(pair_weight.values())),
        "degree_histogram": deg_cob_hist,
        "max_degree": int(deg_cob.max()),
        "min_degree": int(deg_cob.min()),
        "small_n_le_4_edges": len(small_pair_weight),
        "small_n_le_4_degree_histogram": {str(k): int(v) for k, v in enumerate(np.bincount(small_deg)) if v > 0},
        "top_weighted_edges": [
            {"centres": [int(a), int(b)], "common_candidates": int(w)} for (a, b), w in top_pairs
        ],
    }
    print("co-blocker graph", co_blocker["edges_unweighted"], "edges, maxdeg", co_blocker["max_degree"],
          "small edges", len(small_pair_weight), flush=True)

    # ---- candidate conflict graph for small candidates (n<=4) ----
    smallP = np.asarray([e["q"] for e in small_candidates], dtype=np.int16)
    ns = len(smallP)
    small_edges = 0
    deg_small = np.zeros(ns, dtype=np.int64)
    adj_small = [0] * ns
    for s in range(0, ns, 256):
        e = min(ns, s + 256)
        diff = np.abs(smallP[s:e, None, :] - smallP[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        A = diff.max(axis=2) <= 1
        A[np.arange(e - s), np.arange(s, e)] = False
        for a, b in zip(*np.nonzero(A)):
            ia, ib = s + int(a), int(b)
            if ia < ib:
                small_edges += 1
                deg_small[ia] += 1
                deg_small[ib] += 1
                adj_small[ia] |= 1 << ib
                adj_small[ib] |= 1 << ia
    small_conflict_graph = {
        "num_candidates_n_le_4": ns,
        "edges": small_edges,
        "degree_histogram": {str(k): int(v) for k, v in enumerate(np.bincount(deg_small)) if v > 0},
        "max_degree": int(deg_small.max()),
        "isolated": int(np.count_nonzero(deg_small == 0)),
    }
    print("small candidate conflict graph", small_conflict_graph, flush=True)

    # ---- fiber distributions over coordinate projections ----
    P = np.asarray(pts, dtype=np.int64)
    one_d = {}
    all_1d_sizes = []
    for i in range(6):
        c = np.bincount(P[:, i], minlength=7)
        one_d[str(i)] = [int(v) for v in c]
        all_1d_sizes += [int(v) for v in c]
    two_d = {}
    all_2d_sizes = []
    for i, j in combinations(range(6), 2):
        mat = np.zeros((7, 7), dtype=np.int64)
        np.add.at(mat, (P[:, i], P[:, j]), 1)
        key = f"{i},{j}"
        two_d[key] = mat.tolist()
        all_2d_sizes += [int(v) for v in mat.reshape(-1)]
    three_d_summary = {}
    all_3d = []
    for i, j, k in combinations(range(6), 3):
        mat = np.zeros((7, 7, 7), dtype=np.int64)
        np.add.at(mat, (P[:, i], P[:, j], P[:, k]), 1)
        all_3d += [int(v) for v in mat.reshape(-1)]
        three_d_summary[f"{i},{j},{k}"] = {"min": int(mat.min()), "max": int(mat.max()),
                                           "empty": int(np.count_nonzero(mat == 0))}
    def summarized(vals):
        a = np.asarray(vals)
        return {
            "count": int(len(a)),
            "min": int(a.min()),
            "max": int(a.max()),
            "mean": float(a.mean()),
            "std": float(a.std()),
            "zeros": int(np.count_nonzero(a == 0)),
            "histogram": {str(k): int(v) for k, v in zip(*np.unique(a, return_counts=True))},
        }
    fibers = {
        "one_dimensional": one_d,
        "one_d_summary": summarized(all_1d_sizes),
        "two_dimensional_matrices": two_d,
        "two_d_summary": summarized(all_2d_sizes),
        "three_d_summary_overall": summarized(all_3d),
        "three_d_per_projection": three_d_summary,
    }
    print("1D summary", fibers["one_d_summary"], flush=True)
    print("2D summary", fibers["two_d_summary"], flush=True)

    # ---- save ----
    out = {
        "M": M,
        "witness_id": "lq-p1-w09-d6-M1120-lns-v1",
        "two_method_verification": {
            "exact_integer_counts_agree": True,
            "box_self_check": self_ok,
            "direct_pairwise": direct_ok,
        },
        "addable_count": int(len(add_idx)),
        "addable_vertices": L.index_to_points(add_idx).tolist() if len(add_idx) <= 1000 else None,
        "neighbour_count_histogram_outside_I": hist,
        "max_neighbour_count": maxc,
        "private_neighbour_count": int(len(priv_idx)),
        "private_centers_with_degree_gt0": centers_w_priv,
        "private_degree_histogram_over_centers": deg_hist,
        "max_private_degree_of_center": int(deg.max()),
        "max_endpoint_disjoint_private_pairs": max_matching,
        "private_pairs": [
            {"q": q, "center_index": int(c), "center": list(pts[int(c)])}
            for q, c in zip(priv_pts, priv_centers)
        ],
        "nonconfusable_private_pairs_same_center": nonconf_same_center,
        "blocker_set_stats_n_le_4": blocker_set_stats,
        "co_blocker_graph": co_blocker,
        "small_candidate_conflict_graph": small_conflict_graph,
        "fiber_distributions": fibers,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    (L.AGENT_DIR / "d6_structure_output.json").write_text(json.dumps(out, indent=2))
    (L.AGENT_DIR / "d6_blockers.json").write_text(json.dumps({
        "M": M, "K": K,
        "small_candidates": small_candidates,
    }))
    print("wrote d6_structure_output.json, d6_blockers.json; elapsed", out["elapsed_sec"], flush=True)


if __name__ == "__main__":
    main()
