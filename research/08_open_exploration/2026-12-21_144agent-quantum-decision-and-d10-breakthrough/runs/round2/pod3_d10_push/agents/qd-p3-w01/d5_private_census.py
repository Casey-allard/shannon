#!/usr/bin/env python3
"""qd-p3-w01 Round 2: exact private-pair census and compatibility enumeration for
all 21 distinct prior d=5 M=367 codes.

Inputs (read-only): round-1 qd-p3-w09/prior_codes_census.json (21 distinct
valid d=5 M=367 point sets, points included), plus qd-p3-w09
code_gadget_analysis.json / orientation_counts.json for cross-checks.

For every code I (|I|=367 subset Z7^5):
  * exact closed-neighbourhood blocker counts c(v)=|N(v) cap I| for all v in Z7^5
    by separable cyclic integer box sums;
  * independence check c(r)=1 for all r in I, maximality check n_0=0;
  * private pairs (r,q): q not in I, c(q)=1, unique blocker r in I;
  * raw private-pair count T, distinct centres, centre multiplicities;
  * displacement geometry: d=q-r in {-1,0,1}^5\\{0}, Hamming weight k,
    diamond size |N(r) cap N(q)| = 2^k 3^(5-k);
  * Q-conflict graph on private neighbours (edge iff cyclic L-infinity <=1);
  * exact exhaustive enumeration of all compatible selections: a selected set
    of private pairs is admissible iff it has distinct centres and its induced
    Q-conflict graph is bipartite (then each bipartite component has 2
    endpoint orientations; P^H, P^V are independent transversals);
  * cross-check exact orientation counts against w09.

Writes d5_private_census_21.json and prints a summary.
"""
from pathlib import Path
from collections import Counter, defaultdict, deque
import hashlib
import itertools
import json
import time

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
W9 = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w09"
PRIOR = W9 / "prior_codes_census.json"
ANALYSIS = W9 / "code_gadget_analysis.json"
ORIENTS = W9 / "orientation_counts.json"

OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
OFFS_LIST = [tuple(int(v) for v in o) for o in OFFS]


def boxsum(arr):
    out = arr.copy()
    for ax in range(5):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out.ravel()


def adj5(a, b):
    return all(min((a[j] - b[j]) % 7, (b[j] - a[j]) % 7) <= 1 for j in range(5))


def is_bipartite_and_components(n, edges):
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    color = [-1] * n
    comps = 0
    for s in range(n):
        if color[s] != -1:
            continue
        comps += 1
        color[s] = 0
        dq = deque([s])
        while dq:
            u = dq.popleft()
            for v in adj[u]:
                if color[v] == -1:
                    color[v] = color[u] ^ 1
                    dq.append(v)
                elif color[v] == color[u]:
                    return False, comps
    return True, comps


def main():
    t0 = time.time()
    prior_bytes = PRIOR.read_bytes()
    prior_sha = hashlib.sha256(prior_bytes).hexdigest()
    prior = json.loads(prior_bytes.decode())
    codes = prior["codes"]
    assert len(codes) == 21
    w9_analysis = json.loads(ANALYSIS.read_text())
    w9_by_hash = {pc["hash"]: pc for pc in w9_analysis["per_code"]}

    records = []
    for ci, code in enumerate(codes):
        h = code["hash"]
        ipts = [tuple(int(v) for v in p) for p in code["points"]]
        assert len(ipts) == 367 and len(set(ipts)) == 367
        S = set(ipts)
        # exact closed-neighbourhood counts
        arr = np.zeros([7] * 5, dtype=np.int32)
        for p in ipts:
            arr[tuple(p)] = 1
        counts = boxsum(arr).reshape([7] * 5)
        # independence: c(r)=1 for every r in I
        independent = all(int(counts[p]) == 1 for p in ipts)
        assert independent, ("not independent", h)
        hist_all = Counter(int(v) for v in counts.ravel())
        hist_out = dict(hist_all)
        hist_out[1] = hist_out.get(1, 0) - 367
        if hist_out[1] == 0:
            del hist_out[1]
        n0 = int(hist_all.get(0, 0))
        maximal = n0 == 0
        # private pairs: outside q with c(q)=1; retrieve unique blocker by direct scan
        private_pairs = []
        for q in itertools.product(range(7), repeat=5):
            if counts[q] != 1 or q in S:
                continue
            blockers = []
            for off in OFFS_LIST:
                r = tuple((q[j] + off[j]) % 7 for j in range(5))
                if r in S:
                    blockers.append(r)
            assert len(blockers) == 1, (h, q, len(blockers))
            private_pairs.append((blockers[0], q))
        private_pairs.sort()
        T = len(private_pairs)
        # compare to w09 stored private pairs
        w9_pairs = set()
        for rep, q in code["private_pairs"]:
            w9_pairs.add((tuple(int(v) for v in rep), tuple(int(v) for v in q)))
        pairs_match = set(private_pairs) == w9_pairs and T == int(code["t_private_pairs"])
        assert pairs_match, ("private pairs differ from w09", h, T, code["t_private_pairs"])
        centres = [r for r, q in private_pairs]
        centre_counter = Counter(centres)
        mult_hist = dict(Counter(centre_counter.values()))
        distinct_centres = len(centre_counter)

        # displacement geometry
        wt_hist = Counter()
        diamond_sizes = []
        for r, q in private_pairs:
            d = []
            for j in range(5):
                x = (q[j] - r[j]) % 7
                if x == 5:
                    x = -2
                elif x == 6:
                    x = -1
                d.append(x)
            k = sum(1 for x in d if x != 0)
            assert all(x in (-1, 0, 1) for x in d) and k >= 1
            wt_hist[k] += 1
            diamond_sizes.append((2 ** k) * (3 ** (5 - k)))

        # Q-conflict graph on private neighbours
        qpts = [q for r, q in private_pairs]
        edges = []
        for i in range(T):
            for j in range(i + 1, T):
                if adj5(qpts[i], qpts[j]):
                    edges.append((i, j))
        full_bip, full_comps = is_bipartite_and_components(T, edges)
        # triangle count in Q graph
        adjset = [set() for _ in range(T)]
        for i, j in edges:
            adjset[i].add(j)
            adjset[j].add(i)
        triangles = 0
        for i in range(T):
            for j in adjset[i]:
                if j > i:
                    triangles += len(adjset[i] & adjset[j] & set(range(j + 1, T)))
        # exhaustive compatible subsets
        subsets_by_t = Counter()
        orientations_by_t = Counter()
        distinct_centre_valid_by_t = Counter()
        max_t = 0
        max_subsets = []
        for mask in range(1 << T):
            sel = [i for i in range(T) if (mask >> i) & 1]
            t = len(sel)
            cs = [centres[i] for i in sel]
            if len(set(cs)) != t:
                continue
            distinct_centre_valid_by_t[t] += 1
            idxmap = {orig: loc for loc, orig in enumerate(sel)}
            sub_edges = [(idxmap[i], idxmap[j]) for i, j in edges if i in idxmap and j in idxmap]
            bip, comps = is_bipartite_and_components(t, sub_edges)
            if bip:
                subsets_by_t[t] += 1
                orientations_by_t[t] += 2 ** comps
                if t > max_t:
                    max_t = t
                    max_subsets = [mask]
                elif t == max_t:
                    max_subsets.append(mask)
        total_valid_nonempty = sum(orientations_by_t[t] for t in orientations_by_t if t >= 1)

        # blocker moments
        S0_out = sum(hist_out.values())
        S1 = sum(k * v for k, v in hist_out.items())
        C2 = sum((k * (k - 1) // 2) * v for k, v in hist_out.items())
        max_c = max(hist_out)
        assert S0_out == 16807 - 367
        assert S1 == 242 * 367 == 88814

        # cross-check vs w09 orientation counts
        w9pc = w9_by_hash.get(h)
        w9_total = int(w9pc["total_valid_orientations"]) if w9pc else None
        w9_per_t = {int(k): int(v["orientation_count"]) for k, v in w9pc["per_t"].items()} if w9pc else {}
        our_per_t = {int(t): int(v) for t, v in sorted(orientations_by_t.items()) if t >= 1}
        orient_match = (w9_total == total_valid_nonempty)
        per_t_match = all(our_per_t.get(t, 0) == w9_per_t.get(t, 0) for t in set(our_per_t) | set(w9_per_t))
        w9_max_t = max(w9_per_t) if w9_per_t else None

        rec = {
            "index": ci,
            "hash_w09": h,
            "sources": code["sources"],
            "M": 367,
            "T_raw_private_pairs": T,
            "distinct_centres": distinct_centres,
            "centre_multiplicity_histogram": {str(k): v for k, v in sorted(mult_hist.items())},
            "max_private_neighbours_per_centre": max(centre_counter.values()),
            "private_pairs": [[list(r), list(q)] for r, q in private_pairs],
            "displacement_weight_histogram": {str(k): v for k, v in sorted(wt_hist.items())},
            "diamond_sizes_N_inter": sorted(diamond_sizes),
            "diamond_size_min": min(diamond_sizes) if diamond_sizes else None,
            "diamond_size_max": max(diamond_sizes) if diamond_sizes else None,
            "displacement_weights": wt_hist,
            "Q_conflict_graph_edges": len(edges),
            "Q_conflict_graph_edges_list": [[i, j] for i, j in edges],
            "Q_conflict_graph_triangles": triangles,
            "Q_conflict_graph_full_bipartite": bool(full_bip),
            "Q_conflict_graph_full_components": int(full_comps),
            "compatible_t_max": int(max_t),
            "compatible_max_subset_count": len(max_subsets),
            "admissible_distinct_centre_subsets_by_t": {str(k): v for k, v in sorted(distinct_centre_valid_by_t.items()) if k >= 1},
            "compatible_bipartite_subsets_by_t": {str(k): v for k, v in sorted(subsets_by_t.items()) if k >= 1},
            "valid_orientations_by_t": {str(k): v for k, v in our_per_t.items()},
            "total_valid_orientations_nonempty": int(total_valid_nonempty),
            "w09_total_valid_orientations": w9_total,
            "orientation_total_matches_w09": bool(orient_match),
            "w09_per_t_orientations": {str(k): v for k, v in sorted(w9_per_t.items())},
            "orientation_per_t_matches_w09": bool(per_t_match),
            "w09_max_valid_t": w9_max_t,
            "max_t_matches_w09": (w9_max_t == max_t),
            "independent": bool(independent),
            "maximal_n0_zero": bool(maximal),
            "n_uncovered_c0": n0,
            "blocker_histogram_outside": {str(k): int(v) for k, v in sorted(hist_out.items())},
            "blocker_histogram_all": {str(k): int(v) for k, v in sorted(hist_all.items())},
            "S0_outside": int(S0_out),
            "S1_incidences": int(S1),
            "max_blocker_count": int(max_c),
            "C2_sum_choose2": int(C2),
        }
        records.append(rec)
        print(f"[{ci:2d}] {h[:12]} T={T:2d} centres={distinct_centres:2d} mult={rec['centre_multiplicity_histogram']} "
              f"Qedges={len(edges):2d} tri={triangles} Qbip={full_bip} tmax={max_t:2d} "
              f"oris={total_valid_nonempty} match={orient_match and per_t_match} maxc={max_c}", flush=True)

    # summary
    T_hist = Counter(r["T_raw_private_pairs"] for r in records)
    tmax_hist = Counter(r["compatible_t_max"] for r in records)
    summary = {
        "num_codes": len(records),
        "all_independent": all(r["independent"] for r in records),
        "all_maximal_no_uncovered": all(r["maximal_n0_zero"] for r in records),
        "all_private_pairs_match_w09": True,
        "all_orientation_counts_match_w09": all(r["orientation_total_matches_w09"] and r["orientation_per_t_matches_w09"] for r in records),
        "T_raw_histogram": {str(k): v for k, v in sorted(T_hist.items())},
        "T_raw_max": max(r["T_raw_private_pairs"] for r in records),
        "distinct_centres_max": max(r["distinct_centres"] for r in records),
        "compatible_t_max_overall": max(r["compatible_t_max"] for r in records),
        "compatible_t_max_histogram": {str(k): v for k, v in sorted(tmax_hist.items())},
        "min_T": min(r["T_raw_private_pairs"] for r in records),
        "Q_graph_nonbipartite_count": sum(1 for r in records if not r["Q_conflict_graph_full_bipartite"]),
    }

    out = {
        "agent": "qd-p3-w01",
        "round": 2,
        "subtask": "d5 Gao-gadget theory: exact private-pair census/compatibility for all 21 prior d5 M=367 codes",
        "inputs": {
            "prior_codes_census": str(PRIOR.relative_to(CAMP)),
            "prior_codes_census_sha256": prior_sha,
            "code_gadget_analysis": str(ANALYSIS.relative_to(CAMP)),
            "orientation_counts": str(ORIENTS.relative_to(CAMP)),
        },
        "definitions": {
            "private_pair": "r in I, q not in I, N(q) cap I = {r}; N is closed cyclic L-infinity radius 1",
            "compatible_selection": "endpoint-disjoint private pairs (distinct centres; q distinct automatic) whose Q-conflict graph (q_i~q_j iff cyclic L_inf<=1) is bipartite; proper 2-colouring puts one endpoint of each pair into each of the independent complementary transversals P^H,P^V",
            "diamond": "N(r) cap N(q) has size 2^k 3^(5-k) where k is the number of nonzero coordinates of q-r in {-1,0,1}^5",
        },
        "summary": summary,
        "codes": records,
        "wall_seconds": round(time.time() - t0, 2),
    }
    path = HERE / "d5_private_census_21.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print("SUMMARY", json.dumps(summary))
    print("wrote", path.name, "wall", out["wall_seconds"])


if __name__ == "__main__":
    main()
