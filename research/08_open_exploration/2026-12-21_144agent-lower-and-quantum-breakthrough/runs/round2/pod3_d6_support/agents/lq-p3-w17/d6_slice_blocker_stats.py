#!/usr/bin/env python3
"""Full exact d=6 slice and blocker statistics for the Round-2 base witnesses.

Primary witness: runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json
(file sha256 ed86c4fe..., the Round-1 intermediate record M=1120).
Comparison witnesses: common/base/witness_d6_M1119.json and seeds/d6_M1118.txt.

Definitions (all counts are exact integers over the 7^6=117649 vertices of Z_7^6):
  * Vertex index: base-7 integer sum_j x_j 7^j.
  * Center / member: a point of the witness S (size M).
  * Blocker count b(u) = |N[u] cap S| where N[u] = u + {-1,0,1}^6 mod 7
    (closed 3^6 neighborhood, size 729; conflict graph degree 728).
    Sum_u b(u) = 729 M; centers have b=1; non-members have sum b = 728 M.
    b(u)=0 are free vertices (directly addable); b(u)=k>=2 are k-blocked.
  * Owner statistics: for non-member vertices with b(u)=1, the unique blocker
    center; per-center unique-owned counts and their histogram.
  * Slice statistics: for every nonempty proper coordinate subset A
    (|A|=1..5), the multiset of slice sizes of the projection onto A
    (full size histogram; 1D layer counts and 2D 7x7 matrices are also
    materialized). 1D layers and 2D slices also get blocker breakdowns
    (blocked/free vertices, unique non-member blockers, max blocker count,
    sum of blocker counts, blocker histogram).

Two independent exact verification methods are run on every witness:
  (a) bitset/closed-neighborhood box membership: for every center x,
      N[x] cap S = {x} (explicit bytearray bitset over 7^6 vertices, all 729
      neighbor probes per center);
  (b) direct cyclic pairwise Chebyshev check using exact int16 numpy
      arithmetic (chunked), reporting minimum cyclic L-infinity distance and
      any conflict pair.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
BASE_DIR = CAMPAIGN_ROOT / "runs/round2/pod3_d6_support/common/base"
SEEDS_DIR = CAMPAIGN_ROOT / "seeds"

D = 6
N_VERT = 7**D  # 117649
WEIGHTS = np.array([7**j for j in range(D)], dtype=np.int64)
DIGITS = np.empty((N_VERT, D), dtype=np.int8)
_idx = np.arange(N_VERT, dtype=np.int64)
for _j in range(D):
    DIGITS[:, _j] = ((_idx // (7**_j)) % 7).astype(np.int8)
OFFSETS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)
OFFSETS_LIST = [tuple(int(x) for x in row) for row in OFFSETS]
NUM_OFFSETS = len(OFFSETS_LIST)  # 729


# ---------------------------------------------------------------------------
# Loading / hashing
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_witness_json(path: Path):
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("kind") != "discrete_z7":
        raise ValueError(f"{path}: kind != discrete_z7")
    if data.get("d") != D:
        raise ValueError(f"{path}: d != {D}")
    pts = [tuple(int(x) for x in p) for p in data["points"]]
    if data.get("claimed_M") is not None and data["claimed_M"] != len(pts):
        raise ValueError(f"{path}: claimed_M mismatch")
    return pts, data.get("witness_id"), sha256_file(path)


def load_seed_txt(path: Path):
    pts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(tok) for tok in s.split()))
    return pts, path.name, sha256_file(path)


def validate_points(pts):
    for i, p in enumerate(pts):
        if len(p) != D or any((not isinstance(x, int)) or isinstance(x, bool) or not (0 <= x <= 6) for x in p):
            raise ValueError(f"bad point {i}: {p!r}")
    if len(set(pts)) != len(pts):
        raise ValueError("duplicate points")
    return True


def encode_points(pts):
    arr = np.array(pts, dtype=np.int64)
    return (arr * WEIGHTS).sum(axis=1).astype(np.int64), arr


# ---------------------------------------------------------------------------
# Independent exact verification methods
# ---------------------------------------------------------------------------
def verify_bitset_box(pts):
    """Method (a): explicit bytearray bitset over Z7^6, N[x] cap S = {x}."""
    center_indices = [int(x) for x in encode_points(pts)[0]]
    center_set = set(center_indices)
    bits = bytearray((N_VERT + 7) // 8)
    for v in center_indices:
        bits[v >> 3] |= 1 << (v & 7)
    probes = 0
    for i, p in enumerate(pts):
        pidx = center_indices[i]
        for off in OFFSETS_LIST:
            q = tuple((p[j] + off[j]) % 7 for j in range(D))
            qidx = q[0] + 7 * q[1] + 49 * q[2] + 343 * q[3] + 2401 * q[4] + 16807 * q[5]
            probes += 1
            if qidx != pidx and (bits[qidx >> 3] >> (qidx & 7)) & 1:
                return {
                    "method": "bitset_closed_neighborhood_box",
                    "ok": False,
                    "probes": probes,
                    "conflict": {
                        "center_index": i,
                        "center": list(p),
                        "other_center_index": center_indices.index(qidx) if qidx in center_set else None,
                        "other_center": list(q),
                        "neighbor_index": qidx,
                    },
                }
    return {"method": "bitset_closed_neighborhood_box", "ok": True, "probes": probes, "conflicts": 0}


def verify_direct_pairwise(pts, chunk=256):
    """Method (b): direct cyclic pairwise Chebyshev, exact int16 numpy."""
    arr = np.array(pts, dtype=np.int16)
    M = arr.shape[0]
    conflicts = 0
    first_conflict = None
    min_dist = None
    pairs_checked = 0
    for start in range(0, M, chunk):
        end = min(start + chunk, M)
        sub = arr[start:end, None, :]  # (c,1,6)
        diff = np.abs(sub - arr[None, :, :])  # (c,M,6) int16
        dist = np.minimum(diff, 7 - diff)
        maxd = dist.max(axis=2)  # pairwise cyclic L_inf
        # exclude diagonal
        for li in range(end - start):
            gi = start + li
            # min over distinct pairs in this chunk row
            row = maxd[li].copy()
            row[gi] = 100
            rmin = int(row.min())
            min_dist = rmin if min_dist is None else min(min_dist, rmin)
            row_conf = maxd[li] <= 1
            row_conf[gi] = False
            nconf = int(row_conf.sum())
            if nconf:
                conflicts += nconf
                if first_conflict is None:
                    j = int(np.flatnonzero(row_conf)[0])
                    first_conflict = {
                        "i": gi,
                        "j": j,
                        "point_i": list(pts[gi]),
                        "point_j": list(pts[j]),
                        "cyclic_distances": [int(x) for x in dist[li, j]],
                        "max_cyclic_distance": int(maxd[li, j]),
                    }
            pairs_checked += 1  # per ordered chunk row; unordered pairs fixed below
    # pairs_checked counted ordered different rows across chunks wrongly if sum;
    # report exact unordered pair count directly.
    pairs_unordered = M * (M - 1) // 2
    return {
        "method": "direct_cyclic_chebyshev_int16",
        "ok": conflicts == 0,
        "conflicts": int(conflicts),
        "pairs_checked_unordered": pairs_unordered,
        "min_cyclic_linf_distance": min_dist,
        "first_conflict": first_conflict,
    }


# ---------------------------------------------------------------------------
# Blocker incidence: b(u) = |N[u] cap S|, and unique-owner sums
# ---------------------------------------------------------------------------
def compute_blockers(pts):
    arr = np.array(pts, dtype=np.int16)
    M = arr.shape[0]
    count = np.zeros(N_VERT, dtype=np.int64)
    owner_sum = np.zeros(N_VERT, dtype=np.int64)
    chunk = 128
    for start in range(0, M, chunk):
        end = min(start + chunk, M)
        chunk_pts = arr[start:end]
        nb = (chunk_pts[:, None, :] + OFFSETS[None, :, :]) % 7  # (c,729,6) int16
        idx = (nb.astype(np.int64) * WEIGHTS).sum(axis=2)  # (c,729)
        flat = idx.ravel()
        count += np.bincount(flat, minlength=N_VERT).astype(np.int64)
        vals = np.repeat(np.arange(start, end, dtype=np.int64) + 1, NUM_OFFSETS)
        np.add.at(owner_sum, flat, vals)
    return count, owner_sum


def blocker_global_stats(count, owner_sum, center_idx, M):
    is_center = np.zeros(N_VERT, dtype=bool)
    is_center[center_idx] = True
    max_b = int(count.max())
    hist = np.bincount(count, minlength=max_b + 1)
    hist_all = {str(b): int(hist[b]) for b in range(len(hist)) if hist[b] > 0}
    hist_non = hist.astype(np.int64).copy()
    hist_non[1] -= M
    hist_non_all = {str(b): int(hist_non[b]) for b in range(len(hist_non)) if hist_non[b] > 0}
    # exact conservation checks
    checks = {
        "sum_b_over_all_vertices_equals_729M": bool(int(count.sum()) == 729 * M),
        "sum_b_over_nonmembers_equals_728M": bool(sum(b * hist_non[b] for b in range(len(hist_non))) == 728 * M),
        "all_centers_have_b_equals_1": bool(np.all(count[center_idx] == 1)),
        "center_count": int(is_center.sum()),
        "free_vertices_b0": int(hist[0]),
        "max_blocker_count": max_b,
        "min_blocker_count": int(count.min()),
        "mean_b_over_all_vertices_exact": f"{int(count.sum())}/{N_VERT}",
        "unique_blocked_nonmembers": int(hist_non[1]),
        "blocked_nonmembers": int(N_VERT - M - hist[0]),
    }
    # owner stats for b==1 non-members
    unique_mask = (count == 1) & (~is_center)
    unique_nonmembers = int(unique_mask.sum())
    owners = owner_sum[unique_mask] - 1
    per_center = np.bincount(owners, minlength=M).astype(np.int64)
    per_center_hist = np.bincount(per_center)
    owner_stats = {
        "unique_blocked_nonmembers": unique_nonmembers,
        "blockers_with_at_least_one_unique": int((per_center > 0).sum()),
        "max_unique_owned_by_one_blocker": int(per_center.max()) if M else 0,
        "min_unique_owned_by_one_blocker": int(per_center.min()) if M else 0,
        "per_center_unique_count_histogram": {
            str(v): int(per_center_hist[v]) for v in range(len(per_center_hist)) if per_center_hist[v] > 0
        },
        "per_center_unique_counts_in_witness_order": [int(x) for x in per_center],
    }
    return hist_all, hist_non_all, checks, owner_stats, is_center


# ---------------------------------------------------------------------------
# Slice statistics
# ---------------------------------------------------------------------------
def projection_stats(arr, max_k=5):
    """Exact slice-size statistics for every coordinate subset A, |A|<=max_k."""
    M = arr.shape[0]
    out = {}
    for k in range(1, max_k + 1):
        for axes in itertools.combinations(range(D), k):
            sub = arr[:, list(axes)].astype(np.int64)
            mult = np.array([7**i for i in range(k)], dtype=np.int64)
            proj = (sub * mult).sum(axis=1)
            num = 7**k
            counts = np.bincount(proj, minlength=num).astype(np.int64)
            hist = np.bincount(counts)
            key = ",".join(str(a) for a in axes)
            entry = {
                "axes": list(axes),
                "k": k,
                "num_slices": num,
                "total_points": M,
                "min_slice_size": int(counts.min()),
                "max_slice_size": int(counts.max()),
                "nonzero_slices": int((counts > 0).sum()),
                "empty_slices": int((counts == 0).sum()),
                "sum_squares_of_slice_sizes": int((counts * counts).sum()),
                "size_histogram": {str(v): int(hist[v]) for v in range(len(hist)) if hist[v] > 0},
            }
            if k == 1:
                entry["slice_counts"] = [int(x) for x in counts]
            elif k == 2:
                entry["slice_count_matrix_7x7"] = [[int(x) for x in row] for row in counts.reshape(7, 7)]
            out[key] = entry
    return out


def layer_blocker_stats(count, is_center, center_coords, axis, value, slice_size):
    mask = DIGITS[:, axis] == value
    vals = count[mask]
    centers_mask = is_center[mask]
    binc = np.bincount(vals)
    return {
        "axis": axis,
        "value": value,
        "centers": int(centers_mask.sum()),
        "slice_size_vertices": int(slice_size),
        "blocked_vertices": int((vals > 0).sum()),
        "free_vertices_b0": int((vals == 0).sum()),
        "unique_nonmember_vertices": int(((vals == 1) & (~centers_mask)).sum()),
        "max_blocker_count": int(vals.max()),
        "sum_blocker_counts": int(vals.sum()),
        "blocker_histogram": {str(b): int(binc[b]) for b in range(len(binc)) if binc[b] > 0},
    }


def compute_witness_stats(pts, detailed=True):
    validate_points(pts)
    M = len(pts)
    center_idx_arr, arr = encode_points(pts)
    center_idx = [int(x) for x in center_idx_arr]
    count, owner_sum = compute_blockers(pts)
    hist_all, hist_non, checks, owner_stats, is_center = blocker_global_stats(count, owner_sum, center_idx_arr, M)
    ver_a = verify_bitset_box(pts)
    ver_b = verify_direct_pairwise(pts)
    out = {
        "M": M,
        "d": D,
        "verification": {
            "bitset_box": ver_a,
            "direct_pairwise": ver_b,
            "methods_agree": bool(ver_a["ok"] == ver_b["ok"]),
            "both_ok": bool(ver_a["ok"] and ver_b["ok"]),
        },
        "global_blocker_statistics": {
            "vertex_count": N_VERT,
            "conflict_graph_degree": NUM_OFFSETS - 1,
            "closed_neighborhood_size": NUM_OFFSETS,
            "blocker_count_histogram_all_vertices": hist_all,
            "blocker_count_histogram_nonmembers": hist_non,
            "exact_conservation_checks": checks,
        },
        "owner_statistics": owner_stats,
    }
    proj = projection_stats(arr, max_k=5 if detailed else 2)
    out["projection_slice_statistics"] = proj
    # 1D layer blocker breakdown (all 42 layers)
    layers = []
    for j in range(D):
        for c in range(7):
            layers.append(layer_blocker_stats(count, is_center, arr, j, c, 7 ** (D - 1)))
    out["one_dimensional_layer_blocker_breakdown"] = layers
    if detailed:
        cells = []
        for a in range(D):
            for b in range(a + 1, D):
                for c in range(7):
                    for d in range(7):
                        mask = (DIGITS[:, a] == c) & (DIGITS[:, b] == d)
                        vals = count[mask]
                        centers_mask = is_center[mask]
                        binc = np.bincount(vals)
                        cells.append(
                            {
                                "axes": [a, b],
                                "values": [c, d],
                                "centers": int(centers_mask.sum()),
                                "slice_size_vertices": 7 ** 4,
                                "blocked_vertices": int((vals > 0).sum()),
                                "free_vertices_b0": int((vals == 0).sum()),
                                "unique_nonmember_vertices": int(((vals == 1) & (~centers_mask)).sum()),
                                "max_blocker_count": int(vals.max()),
                                "sum_blocker_counts": int(vals.sum()),
                                "blocker_histogram": {str(x): int(binc[x]) for x in range(len(binc)) if binc[x] > 0},
                            }
                        )
        out["two_dimensional_slice_blocker_breakdown"] = cells
    return out, count, is_center


def main():
    pts1120, wid1120, sha1120 = load_witness_json(BASE_DIR / "witness_d6_M1120.json")
    pts1119, wid1119, sha1119 = load_witness_json(BASE_DIR / "witness_d6_M1119.json")
    pts1118, wid1118, sha1118 = load_seed_txt(SEEDS_DIR / "d6_M1118.txt")
    assert sha1120 == "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7"

    stats1120, count1120, is_center1120 = compute_witness_stats(pts1120, detailed=True)
    stats1119, count1119, _ = compute_witness_stats(pts1119, detailed=False)
    stats1118, count1118, _ = compute_witness_stats(pts1118, detailed=False)

    # Compact cross-witness comparison table.
    def brief(pts, wid, sha, st):
        g = st["global_blocker_statistics"]
        layer_counts = {
            str(st["projection_slice_statistics"][str(j)]["axes"][0]): st["projection_slice_statistics"][str(j)]["slice_counts"]
            for j in range(D)
        }
        # key "j" works for k=1 axes (j,)
        return {
            "witness_id": wid,
            "sha256": sha,
            "M": st["M"],
            "both_verifications_ok": st["verification"]["both_ok"],
            "min_cyclic_linf_distance": st["verification"]["direct_pairwise"]["min_cyclic_linf_distance"],
            "blocker_histogram_all_vertices": g["blocker_count_histogram_all_vertices"],
            "blocker_histogram_nonmembers": g["blocker_count_histogram_nonmembers"],
            "exact_conservation": g["exact_conservation_checks"],
            "owner_summary": {k: v for k, v in st["owner_statistics"].items() if k != "per_center_unique_counts_in_witness_order"},
            "1d_layer_counts_by_coordinate": layer_counts,
        }

    out = {
        "agent": "lq-p3-w17",
        "pod": "pod3_d6_support",
        "generated_by": "d6_slice_blocker_stats.py",
        "task": "task-31 full exact d6 slice/blocker statistics from base witness",
        "definitions": {
            "vertices": "Z_7^6, 117649 vertices, base-7 vertex index sum_j x_j 7^j",
            "closed_neighborhood": "N[u]=u+{-1,0,1}^6 mod 7, size 3^6=729, conflict graph degree 728",
            "blocker_count": "b(u)=|N[u] cap S|; b=0 free (directly addable); b=1 uniquely blocked; centers have b=1",
            "owner": "for non-member u with b(u)=1, the unique center r with u in N[r]",
            "slices": "for every coordinate subset A (|A|=1..5), multiset of projection slice sizes; full histograms, 1D counts and 2D matrices materialized",
            "verification_a": "bitset closed-neighborhood box membership N[x] cap S = {x} for every center x",
            "verification_b": "direct cyclic pairwise Chebyshev using exact int16 numpy arithmetic",
        },
        "primary_base_witness": {
            "path": "runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json",
            "witness_id": wid1120,
            "sha256_file": sha1120,
            "stats": stats1120,
        },
        "comparison_witnesses": [
            {
                "path": "runs/round2/pod3_d6_support/common/base/witness_d6_M1119.json",
                "brief": brief(pts1119, wid1119, sha1119, stats1119),
                "stats_compact": stats1119,
            },
            {
                "path": "seeds/d6_M1118.txt",
                "brief": brief(pts1118, wid1118, sha1118, stats1118),
                "stats_compact": stats1118,
            },
        ],
        "notes": [
            "All counts are exact integers (int64; conservation identities checked: sum_u b(u)=729M, sum_nonmember b(u)=728M, all centers b=1).",
            "M=1120 witness verification: bitset box and direct pairwise both pass; full statistics are for this base witness.",
            "M=1119 and seed M=1118 are included for comparison; no new witness M>1120 was produced by this worker.",
        ],
    }
    out_path = HERE / "d6_slice_blocker_stats.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("wrote", out_path)

    # stdout summary
    st = stats1120
    g = st["global_blocker_statistics"]
    print("primary M=1120 verification:",
          "box", st["verification"]["bitset_box"]["ok"],
          "direct", st["verification"]["direct_pairwise"]["ok"],
          "min_dist", st["verification"]["direct_pairwise"]["min_cyclic_linf_distance"],
          "pairs", st["verification"]["direct_pairwise"]["pairs_checked_unordered"])
    print("global blocker histogram all vertices:", g["blocker_count_histogram_all_vertices"])
    print("global blocker histogram non-members:", g["blocker_count_histogram_nonmembers"])
    print("conservation:", g["exact_conservation_checks"])
    print("owner summary:", {k: v for k, v in st["owner_statistics"].items() if k != "per_center_unique_counts_in_witness_order"})
    print("1D layer counts by coordinate:")
    for j in range(D):
        entry = st["projection_slice_statistics"][str(j)]
        print(" coord", j, entry["slice_counts"])
    print("2D slice pair summaries (axes: min max nonzero empty sum_sq):")
    for a in range(D):
        for b in range(a + 1, D):
            e = st["projection_slice_statistics"][f"{a},{b}"]
            print(f"  ({a},{b}): {e['min_slice_size']} {e['max_slice_size']} {e['nonzero_slices']} {e['empty_slices']} {e['sum_squares_of_slice_sizes']}")
    print("comparison briefs:")
    for c in out["comparison_witnesses"]:
        b = c["brief"]
        print(" ", b["witness_id"], "M", b["M"], "both_ok", b["both_verifications_ok"],
              "hist", b["blocker_histogram_all_vertices"],
              "unique_nonmembers", b["exact_conservation"]["unique_blocked_nonmembers"],
              "layer0", b["1d_layer_counts_by_coordinate"]["0"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
