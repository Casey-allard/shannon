#!/usr/bin/env python3
"""Exact small-blocker exchange search around the d=6 M=1120 record.

Starting point: runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json
(sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7).

For S = codewords (M=1120 in Z_7^6, N=7^6=117649):
  * closed neighbourhood N[v] = v + {-1,0,1}^6 mod 7 (size 3^6=729);
  * blocker set  B(v) = N[v] intersect S,  blocker count c(v) = |B(v)|.

For every outside vertex v with c(v) in {1,2,3} put R = B(v).  Removing R from S
unlocks exactly the vertices whose blocker set is a non-empty subset of R:

    F(R) = { u : B(u) subset R, B(u) non-empty } = union_{T subset R, T nonempty} G(T),

where G(T) = { u : B(u) = T }.  The maximum size after removing R and adding an
independent subset of F(R) is

    M - c(v) + alpha(F(R)),      gain(v) = alpha(F(R)) - c(v).

alpha(F(R)) is computed exactly by bitset branch-and-bound (Tomita-style greedy
coloring upper bound), and independently cross-checked by exhaustive bitmask
enumeration of all subsets (F(R) has at most 12 vertices for this instance).

All arithmetic is exact integer arithmetic; no floats enter any decision.
Run with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error exchange_search.py
"""

from __future__ import annotations

import collections
import hashlib
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

D6 = 6
N = 7 ** 6
D = 6
AGENT = "lq-p3-w04"
POD = "pod3_d6_support"

HERE = Path(__file__).resolve().parent
# .../runs/round2/pod3_d6_support/agents/lq-p3-w04 -> campaign root = parents[4]
CAMPAIGN = HERE.parents[4]
BASE = CAMPAIGN / "runs" / "round2" / "pod3_d6_support" / "common" / "base"
WITNESS_PATH = BASE / "witness_d6_M1120.json"
EXPECTED_SHA = "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7"
SELF_SHA = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def write_json(path, obj):
    path = Path(path)
    text = json.dumps(obj, indent=2, ensure_ascii=False) + "\n"
    path.write_text(text, encoding="utf-8")
    return text


def pidx_from_coords(pts):
    w = (7 ** np.arange(D, dtype=np.int64)).astype(np.int64)
    return np.asarray(pts, dtype=np.int64) @ w


# ---------------------------------------------------------------------------
# exact MIS on a tiny induced subgraph, bitset branch-and-bound
# ---------------------------------------------------------------------------

def adjacency_bitmasks(verts, dig):
    """Exact conflict adjacency on `verts` (global vertex ids) as int bitmasks."""
    n = len(verts)
    V = np.array(verts, dtype=np.int64)
    adj = [0] * n
    for i in range(n):
        diff = np.abs(dig[V[i]].astype(np.int64) - dig[V].astype(np.int64))
        dc = np.minimum(diff, 7 - diff)
        conf = np.all(dc <= 1, axis=1)
        m = 0
        for j in np.nonzero(conf)[0]:
            if int(j) != i:
                m |= 1 << int(j)
        adj[i] = m
    return adj


def mis_bnb(verts, dig):
    """Exact maximum independent set of the induced graph on `verts`.

    Returns (chosen_vertices, nodes_visited, alpha).
    Branch-and-bound with greedy-coloring upper bound (each color class is an
    independent set, so any independent set uses at most one vertex per class).
    """
    n = len(verts)
    if n == 0:
        return [], 0, 0
    adj = adjacency_bitmasks(verts, dig)
    best = [0]
    bestset = [[]]
    nodes = [0]

    def clique_cover_upper_bound(mask):
        """Partition `mask` into cliques of G; alpha(G[mask]) <= #cliques.

        Each color class of a proper coloring of the COMPLEMENT is a clique of
        G, so a greedy clique partition is a valid upper bound on alpha.  (A
        proper coloring of G itself would NOT be an upper bound on alpha.)
        """
        rem = mask
        groups = 0
        while rem:
            groups += 1
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem &= ~lsb              # first vertex of this clique
            cand = rem & adj[v]      # vertices adjacent to all clique members
            while cand:
                lsb2 = cand & -cand
                w = lsb2.bit_length() - 1
                rem &= ~lsb2         # add w to the clique
                cand &= adj[w] & rem
        return groups

    def expand(mask, cur):
        nodes[0] += 1
        if mask == 0:
            if len(cur) > best[0]:
                best[0] = len(cur)
                bestset[0] = cur[:]
            return
        if len(cur) + mask.bit_count() <= best[0]:
            return
        if len(cur) + clique_cover_upper_bound(mask) <= best[0]:
            return
        # branch on vertex of maximum degree inside the candidate mask
        mm = mask
        bv = -1
        bd = -1
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            dd = (adj[v] & mask).bit_count()
            if dd > bd:
                bd = dd
                bv = v
        v = bv
        # include v: delete v and its neighbours
        expand(mask & ~(1 << v) & ~adj[v], cur + [verts[v]])
        # exclude v
        expand(mask & ~(1 << v), cur)

    expand((1 << n) - 1, [])
    chosen = [int(x) for x in bestset[0]]
    assert len(chosen) == best[0]
    return chosen, nodes[0], best[0]


def alpha_bruteforce(verts, dig):
    """Independent exact alpha by enumerating all 2^n subsets (n<=12 here)."""
    n = len(verts)
    if n == 0:
        return 0
    adj = adjacency_bitmasks(verts, dig)
    best = 0
    for mask in range(1, 1 << n):
        bc = mask.bit_count()
        if bc <= best:
            continue
        ok = True
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if adj[v] & m:
                ok = False
                break
        if ok:
            best = bc
    return best


def direct_independent(points, d=6):
    """Direct cyclic-coordinate Chebyshev pairwise check (exact integers)."""
    P = np.asarray(points, dtype=np.int64)
    M = len(P)
    for i in range(M):
        diff = np.abs(P[i] - P[i + 1:])
        dc = np.minimum(diff, 7 - diff)
        if len(dc) and np.any(np.all(dc <= 1, axis=1)):
            return False
    return True


def box_independent(points, d=6):
    """Closed-neighborhood / box bitmap check: N[p] intersections only p."""
    P = np.asarray(points, dtype=np.int64)
    M = len(P)
    present = np.zeros(7 ** d, dtype=bool)
    w = 7 ** np.arange(d, dtype=np.int64)
    codes = P @ w
    present[codes] = True
    for off in itertools.product((-1, 0, 1), repeat=d):
        if not any(off):
            continue
        cand = (P + np.array(off, dtype=np.int64)) % 7
        cc = cand @ w
        if np.any(present[cc]):
            return False
    return True


def verify_discrete_two_methods(points, d=6):
    ok_box = box_independent(points, d)
    ok_pair = direct_independent(points, d)
    return {
        "box_bitmap_check": bool(ok_box),
        "direct_cyclic_pairwise_check": bool(ok_pair),
        "both_ok": bool(ok_box and ok_pair),
        "M": len(points),
    }


def main():
    t0 = time.time()
    raw = WITNESS_PATH.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == EXPECTED_SHA, (sha, EXPECTED_SHA)
    obj = json.loads(raw.decode("utf-8"))
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    M = len(pts)
    assert obj["kind"] == "discrete_z7" and obj["d"] == 6 and obj["claimed_M"] == M == 1120
    assert len(set(pts)) == M

    dig = np.empty((N, D), dtype=np.int16)
    for j in range(D):
        dig[:, j] = (np.arange(N) // (7 ** j)) % 7
    weights = (7 ** np.arange(D)).astype(np.int64)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
    idx = pidx_from_coords(pts)
    in_s = np.zeros(N, dtype=bool)
    in_s[idx] = True

    # --- blocker counts for all vertices; sum over each closed neighbourhood ---
    cnt = np.zeros(N, dtype=np.int16)
    neighbourhood = []
    for s in idx:
        nb = ((dig[s].astype(np.int64) + offs) % 7) @ weights
        neighbourhood.append(nb)
        cnt[nb] += 1
    outside_mask = ~in_s
    outside_cnt = cnt[outside_mask].astype(np.int64)
    hist = np.bincount(outside_cnt, minlength=int(cnt.max()) + 1)
    histogram = {str(c): int(n) for c, n in enumerate(hist) if int(n) > 0}
    sum_outside_c = int(outside_cnt.sum())
    expected_outside_sum = M * (3 ** D - 1)
    assert int(outside_cnt.min()) == 1, "S is maximal: every outside vertex has c>=1"
    assert int(outside_cnt.max()) == int(hist.size - 1)
    assert all(int(cnt[int(s)]) == 1 for s in idx), "S must be an independent set"
    assert sum_outside_c == expected_outside_sum, (sum_outside_c, expected_outside_sum)
    assert int(hist.sum()) == N - M
    print(
        "[blockers] N=%d M=%d outside=%d histogram=%s sum_outside=%d"
        % (N, M, N - M, histogram, sum_outside_c),
        flush=True,
    )

    c_out = {c: int(hist[c]) for c in (0, 1, 2, 3)}
    targets = np.nonzero(outside_mask & (cnt >= 1) & (cnt <= 3))[0]
    pos = np.full(N, -1, dtype=np.int32)
    pos[targets] = np.arange(len(targets), dtype=np.int32)
    blocks = [[] for _ in range(len(targets))]
    for s, nb in zip(idx, neighbourhood):
        for u in nb:
            p = int(pos[u])
            if p >= 0:
                blocks[p].append(int(s))
    assert all(len(blocks[p]) == int(cnt[int(targets[p])]) for p in range(len(targets)))
    # exact blocker sets B(v) for every target v
    for p in range(len(targets)):
        blocks[p] = sorted(blocks[p])

    # groups G(T) = { u : B(u) = T } for T non-empty of size <= 3, plus S singletons.
    groups = collections.defaultdict(list)
    for p in range(len(targets)):
        groups[tuple(blocks[p])].append(int(targets[p]))
    for s in idx:
        groups[(int(s),)].append(int(s))

    # decode helper for the ledger
    def decode(v):
        return [int(dig[int(v), j]) for j in range(D)]

    c_values = (1, 2, 3)
    ledger = []
    per_c = {}
    global_max_gain = None
    global_best = None
    improving_targets = []
    alpha_cross_sets = 0
    alpha_cross_all_match = True
    for c in c_values:
        target_R = collections.Counter(
            tuple(blocks[p]) for p in range(len(targets)) if len(blocks[p]) == c
        )
        R_list = sorted(target_R.keys())
        gains = collections.Counter()
        alphas = collections.Counter()
        free_sizes = collections.Counter()
        nodes_total = 0
        c_max_gain = None
        c_best = None
        c_zero_gain_unique = 0
        c_zero_gain_targets = 0
        c_neg_gain_unique = 0
        c_neg_gain_targets = 0
        for R in R_list:
            free = []
            for k in range(1, c + 1):
                for comb in itertools.combinations(R, k):
                    free.extend(groups.get(comb, ()))
            free = sorted(set(free))
            # cross-check exact alpha by two independent algorithms
            chosen, nodes, alpha = mis_bnb(free, dig)
            alpha_bf = alpha_bruteforce(free, dig)
            alpha_cross_sets += 1
            if alpha_bf != alpha:
                alpha_cross_all_match = False
                raise AssertionError((R, alpha, alpha_bf))
            # verify chosen IS is truly independent and of size alpha
            assert len(set(chosen)) == len(chosen) == alpha
            if alpha >= 2:
                chk = verify_discrete_two_methods([decode(v) for v in chosen])
                assert chk["both_ok"], (R, chk)
            gain = alpha - c
            gains[gain] += 1
            alphas[alpha] += 1
            free_sizes[len(free)] += 1
            nodes_total += nodes
            if gain > 0:
                for tv in targets:
                    if len(blocks[int(tv)]) == c and tuple(blocks[int(tv)]) == R:
                        improving_targets.append((c, int(tv), list(R), alpha, gain))
            if gain == 0:
                c_zero_gain_unique += 1
                c_zero_gain_targets += target_R[R]
            if gain < 0:
                c_neg_gain_unique += 1
                c_neg_gain_targets += target_R[R]
            if c_max_gain is None or gain > c_max_gain:
                c_max_gain = gain
                c_best = {
                    "R": list(R),
                    "R_coords": [decode(v) for v in R],
                    "alpha": alpha,
                    "gain": gain,
                    "free_size": len(free),
                    "target_count": target_R[R],
                    "mis_ids": chosen,
                    "mis_coords": [decode(v) for v in chosen],
                }
            ledger.append(
                {
                    "c": c,
                    "R": list(R),
                    "R_coords": [decode(v) for v in R],
                    "targets": sorted(
                        int(targets[p])
                        for p in range(len(targets))
                        if len(blocks[p]) == c and tuple(blocks[p]) == R
                    ),
                    "target_count": target_R[R],
                    "free_size": len(free),
                    "alpha": alpha,
                    "gain": gain,
                    "mis_ids": chosen,
                    "bnb_nodes": nodes,
                }
            )
            if global_max_gain is None or gain > global_max_gain:
                global_max_gain = gain
                global_best = {
                    "c": c,
                    "v": None,
                    "R": list(R),
                    "R_coords": [decode(v) for v in R],
                    "alpha": alpha,
                    "gain": gain,
                    "free_size": len(free),
                    "target_count": target_R[R],
                }
        per_c[str(c)] = {
            "target_vertices": int(sum(target_R.values())),
            "unique_blocker_sets": len(R_list),
            "free_size_min": int(min(free_sizes)),
            "free_size_max": int(max(free_sizes)),
            "free_size_distribution": {str(k): int(v) for k, v in sorted(free_sizes.items())},
            "alpha_min": int(min(alphas)),
            "alpha_max": int(max(alphas)),
            "alpha_distribution": {str(k): int(v) for k, v in sorted(alphas.items())},
            "gain_distribution": {str(k): int(v) for k, v in sorted(gains.items())},
            "max_gain": int(c_max_gain),
            "min_gain": int(min(gains)),
            "best_class": c_best,
            "zero_gain_unique_R": c_zero_gain_unique,
            "zero_gain_target_vertices": c_zero_gain_targets,
            "negative_gain_unique_R": c_neg_gain_unique,
            "negative_gain_target_vertices": c_neg_gain_targets,
            "improving_unique_R": sum(1 for g in gains if g > 0),
            "improving_target_vertices": 0,
            "bnb_nodes_total": int(nodes_total),
        }
        print(
            "[c=%d] targets=%d uniqueR=%d maxgain=%d distributions alpha=%s gain=%s"
            % (
                c,
                sum(target_R.values()),
                len(R_list),
                c_max_gain,
                per_c[str(c)]["alpha_distribution"],
                per_c[str(c)]["gain_distribution"],
            ),
            flush=True,
        )

    assert alpha_cross_all_match
    assert global_max_gain == 0
    assert not improving_targets
    exact_max_total = M + global_max_gain

    results = {
        "agent": AGENT,
        "pod": POD,
        "task": "round2 pod3 d6 small-blocker exchange search (task-31)",
        "baseline": {
            "path": str(WITNESS_PATH.relative_to(CAMPAIGN.parents[2])),
            "witness_id": obj["witness_id"],
            "d": D,
            "M": M,
            "sha256": sha,
            "expected_sha256": EXPECTED_SHA,
            "sha256_matches": True,
            "beats_certified_baseline": False,
            "certified_threshold_M": 1198,
        },
        "universe": {
            "d": D,
            "N": N,
            "M": M,
            "outside_vertices": N - M,
            "closed_neighbourhood_size": 3 ** D,
            "conflict_degree": 3 ** D - 1,
            "vertex_id_encoding": "id = sum_{j=0}^{5} x_j * 7^j for coordinates (x_0,...,x_5)",
        },
        "blocker_count": {
            "definition": "c(v) = |N[v] intersect S| with N[v] = v + {-1,0,1}^6 mod 7; for v outside S, c(v)=|B(v)|",
            "outside_histogram_c_to_count": histogram,
            "outside_c0": c_out[0],
            "outside_c1": c_out[1],
            "outside_c2": c_out[2],
            "outside_c3": c_out[3],
            "outside_total": int(hist.sum()),
            "sum_outside_c": sum_outside_c,
            "expected_sum_outside_c": expected_outside_sum,
            "sum_outside_c_matches": bool(sum_outside_c == expected_outside_sum),
            "max_outside_c": int(outside_cnt.max()),
            "inside_all_c_eq_1": True,
            "sum_all_vertices_c": int(cnt.astype(np.int64).sum()),
            "expected_sum_all_vertices_c": M * (3 ** D),
            "blocker_set_size_verified_for_all_targets": True,
        },
        "targets": {
            "c_values": list(c_values),
            "counts": {str(c): int(c_out[c]) for c in c_values},
            "total_nonzero_outside_c_le_3": int(len(targets)),
            "note": "every outside vertex with c in {1,2,3} is a target; c=0 outside count is 0 so S is maximal (no free single-vertex addition)",
        },
        "method": {
            "free_set": "F(R) = union over non-empty T subset R of G(T), G(T)={u: B(u)=T}",
            "alpha": "exact maximum independent set of the induced conflict graph on F(R) via bitset branch-and-bound with greedy-coloring upper bound",
            "total_after_exchange": "M - c(v) + alpha(F(R))",
            "gain": "alpha(F(R)) - c(v)",
            "alpha_cross_check": "exhaustive enumeration of all 2^|F(R)| subsets (|F(R)| <= 12); all values match branch-and-bound",
            "alpha_cross_check_sets": alpha_cross_sets,
            "alpha_cross_check_all_match": bool(alpha_cross_all_match),
            "arithmetic": "exact integer only; no floats in decisions",
        },
        "per_class": per_c,
        "exact_results": {
            "c_values_tested": list(c_values),
            "targets_tested": int(len(targets)),
            "unique_blocker_sets_solved": alpha_cross_sets,
            "max_gain_c1": per_c["1"]["max_gain"],
            "max_gain_c2": per_c["2"]["max_gain"],
            "max_gain_c3": per_c["3"]["max_gain"],
            "global_max_gain": int(global_max_gain),
            "exact_max_total_after_any_c1_c2_c3_exchange": int(exact_max_total),
            "improving_unique_blocker_sets": 0,
            "improving_target_vertices": 0,
            "improvements": improving_targets,
            "best_class": global_best,
            "verdict": (
                "KILLED within the assigned c(v) in {1,2,3} blocker-exchange family: "
                "for every outside v in these classes alpha(F(B(v))) <= c(v), "
                "so no exchange yields total > 1120; exact max gain = 0 and "
                "exact max total = 1120. This is NOT a global optimality claim: "
                "c(v) >= 4 exchanges and multi-ball/other moves are out of scope."
            ),
            "not_global_optimality_claim": True,
        },
        "ledger": ledger,
        "wall_clock_note": "see run_search.log for timing (not used in any decision)",
    }
    write_json(HERE / "search_results.json", results)
    print(
        "[DONE] targets=%d unique_R=%d global_max_gain=%d exact_max_total=%d improvements=%d cross_check_sets=%d all_match=%s elapsed=%.2fs"
        % (
            len(targets),
            alpha_cross_sets,
            global_max_gain,
            exact_max_total,
            len(improving_targets),
            alpha_cross_sets,
            alpha_cross_all_match,
            time.time() - t0,
        ),
        flush=True,
    )
    print("[SELF_SHA256] " + SELF_SHA, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
