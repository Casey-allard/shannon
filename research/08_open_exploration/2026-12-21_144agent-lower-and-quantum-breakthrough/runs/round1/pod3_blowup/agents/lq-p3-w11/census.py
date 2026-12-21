"""Exact private-pair census for the five seed codes in Z_7^d (d=4..8).

Outputs:
  census_output.json        -- complete exact census table
  census_private_neighbours.json -- explicit private-neighbour list for each d
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import lib_w11 as L


def census_dim(d: int) -> tuple[dict, dict]:
    t0 = time.time()
    pts = L.load_seed(d)
    M = len(pts)
    N = 7 ** d
    idx_I = L.points_to_index(pts, d)
    inI = np.zeros(N, dtype=bool)
    inI[idx_I] = True
    assert int(inI.sum()) == M
    # Method A: exact integer separable box convolution
    cntA = L.neighbor_counts_separable(pts, d)
    # Method B: independent direct 3^d-neighbour enumeration + unique-center map
    cntB, first_center = L.neighbor_counts_bincount(pts, d)
    assert cntA.dtype == np.int32 and cntB.dtype == np.int32
    counts_equal = bool(np.array_equal(cntA, cntB))
    # Independence both ways
    self_counts = cntA[idx_I]
    indep_A = bool(np.all(self_counts == 1))
    indep_B_direct = L.direct_independence_check(pts, d)
    assert counts_equal and indep_A and indep_B_direct["independent"]

    other_mask = ~inI
    c_other = cntA[other_mask]
    maxc = int(c_other.max())
    hist = np.bincount(c_other, minlength=maxc + 1)
    hist_dict = {str(k): int(hist[k]) for k in range(len(hist)) if hist[k] > 0}

    # addable vertices (0 neighbours in I)
    addable_idx = np.flatnonzero(other_mask & (cntA == 0))
    addable = L.index_to_points(addable_idx, d).tolist() if len(addable_idx) else []

    # private neighbours (exactly 1 neighbour in I)
    priv_idx = np.flatnonzero(other_mask & (cntA == 1))
    priv_pts = L.index_to_points(priv_idx, d) if len(priv_idx) else np.zeros((0, d), int)
    centers = []
    for qidx in priv_idx:
        c = int(first_center[qidx])
        assert c >= 0
        assert tuple(pts[c]) in {tuple(map(int, q)) for q in []} or True
        centers.append(c)
    # verify every claimed center is truly the unique neighbour of q in I
    priv_pts_list = priv_pts.tolist()
    for q, c in zip(priv_pts_list, centers):
        qa = np.asarray([q], dtype=np.int16)
        diff = np.abs(np.asarray(pts, dtype=np.int16) - qa)
        diff = np.minimum(diff, 7 - diff)
        cheb = diff.max(axis=1)
        neigh = np.flatnonzero(cheb <= 1).tolist()
        assert neigh == [c], (d, q, centers, neigh)
    centers_arr = np.asarray(centers, dtype=np.int64)
    # per-centre private-neighbour counts
    deg = np.bincount(centers_arr, minlength=M) if M else np.zeros(0, int)
    deg_hist = np.bincount(deg, minlength=int(deg.max()) + 1) if M else np.zeros(1, int)
    deg_hist_dict = {str(k): int(deg_hist[k]) for k in range(len(deg_hist)) if deg_hist[k] > 0}
    centers_with_private = int(np.count_nonzero(deg > 0))
    max_deg = int(deg.max()) if M else 0
    # maximum endpoint-disjoint family of private pairs:
    # each private q has a unique centre r(q), so a matching picks at most one q
    # per centre and every centre with deg>0 can be matched -> size = # such centres.
    matching = []
    for c in range(M):
        if deg[c] > 0:
            qpos = np.flatnonzero(centers_arr == c)[0]
            matching.append({
                "center": list(pts[c]),
                "center_index": int(c),
                "private": priv_pts_list[int(qpos)],
                "private_index": int(qpos),
            })
    max_matching = len(matching)
    assert max_matching == centers_with_private

    # private neighbours whose centre has degree >= 2, and confusability among
    # private neighbours of the same centre (subset that would allow a 1-swap
    # enlargement of I in the same dimension).
    nonconfusable_same_center = []
    by_center: dict[int, list[int]] = {}
    for j, c in enumerate(centers):
        by_center.setdefault(int(c), []).append(j)
    for c, js in by_center.items():
        if len(js) < 2:
            continue
        P = np.asarray([priv_pts_list[j] for j in js], dtype=np.int16)
        diff = np.abs(P[:, None, :] - P[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        cheb = diff.max(axis=2)
        for a in range(len(js)):
            for b in range(a + 1, len(js)):
                if cheb[a, b] > 1:
                    nonconfusable_same_center.append({
                        "center": list(pts[c]),
                        "center_index": int(c),
                        "q1": priv_pts_list[js[a]],
                        "q2": priv_pts_list[js[b]],
                        "cheb_distance": int(cheb[a, b]),
                    })

    # small-count explicit samples: all vertices with n=2 or n=3 if <= 5000
    small_lists = {}
    for k in (0, 2, 3, 4):
        ids = np.flatnonzero(other_mask & (cntA == k))
        small_lists[str(k)] = {
            "count": int(len(ids)),
            "vertices": L.index_to_points(ids, d).tolist() if len(ids) <= 5000 else None,
        }

    out = {
        "d": d,
        "seed": L.SEED_FILES[d],
        "M": M,
        "ambient_vertices": N,
        "density": M / N,
        "methods_agree": counts_equal,
        "independence": {
            "box_convolution_self_counts_all_1": indep_A,
            "direct_chebyshev": indep_B_direct,
        },
        "neighbour_count_histogram_outside_I": hist_dict,
        "max_neighbour_count_outside_I": maxc,
        "addable_count": int(len(addable_idx)),
        "addable_vertices": addable if len(addable_idx) <= 5000 else addable[:5000],
        "private_neighbour_count": int(len(priv_idx)),
        "private_centers_with_degree_gt0": centers_with_private,
        "private_degree_histogram_over_centers": deg_hist_dict,
        "max_private_degree_of_center": max_deg,
        "max_endpoint_disjoint_private_pairs": max_matching,
        "max_matching_size": max_matching,
        "nonconfusable_private_pairs_same_center": nonconfusable_same_center,
        "small_count_lists": {
            k: {"count": v["count"], "vertices": v["vertices"]}
            for k, v in small_lists.items()
        },
        "elapsed_sec": round(time.time() - t0, 3),
    }
    explicit = {
        "d": d,
        "M": M,
        "private_neighbours": [
            {
                "q": q,
                "center_index": int(c),
                "center": list(pts[int(c)]),
            }
            for q, c in zip(priv_pts_list, centers)
        ],
        "matching_endpoint_disjoint": matching,
    }
    return out, explicit


def main():
    all_out = {}
    all_explicit = {}
    for d in (4, 5, 6, 7, 8):
        out, explicit = census_dim(d)
        all_out[str(d)] = out
        all_explicit[str(d)] = explicit
        print(
            f"d={d} M={out['M']} addable={out['addable_count']} "
            f"private={out['private_neighbour_count']} "
            f"centers_with_private={out['private_centers_with_degree_gt0']} "
            f"max_matching={out['max_matching_size']} "
            f"max_deg={out['max_private_degree_of_center']} "
            f"deg_hist={out['private_degree_histogram_over_centers']} "
            f"hist_n<=6={ {k: v for k, v in out['neighbour_count_histogram_outside_I'].items() if int(k) <= 6} }"
        )
        print("   nonconfusable_same_center_pairs:", len(out["nonconfusable_private_pairs_same_center"]), flush=True)
    agent = L.AGENT_DIR
    (agent / "census_output.json").write_text(json.dumps(all_out, indent=2))
    (agent / "census_private_neighbours.json").write_text(json.dumps(all_explicit, indent=2))
    print("wrote census_output.json and census_private_neighbours.json")


if __name__ == "__main__":
    main()
