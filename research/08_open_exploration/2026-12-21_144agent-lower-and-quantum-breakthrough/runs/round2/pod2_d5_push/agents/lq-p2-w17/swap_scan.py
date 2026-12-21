#!/usr/bin/env python3
"""Exact 2-swap scan: for each pair T={s1,s2} of seed vertices, C_T = vertices
whose closed conflict set with S is contained in T.  If alpha(C_T) >= 3 then
S - T + (independent triple in C_T) has size 368.  Also reports C_T sizes and
exact alpha for promising pairs.
"""
from __future__ import annotations
import json, sys, time, itertools
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import r2_common as C
import pod2_exact


def mis_small(labels):
    """Exact max independent set for tiny label lists via brute force / recursion."""
    n = len(labels)
    if n == 0:
        return []
    A = C.adj_matrix_rows(labels)
    best = []
    # branch and bound with simple recursion (n small)
    def rec(idx, chosen):
        nonlocal best
        if len(chosen) + (n - idx) <= len(best):
            return
        if idx == n:
            if len(chosen) > len(best):
                best = chosen[:]
            return
        # choose idx if nonadjacent to chosen
        if all(not A[idx, j] for j in chosen):
            chosen.append(idx)
            rec(idx + 1, chosen)
            chosen.pop()
        rec(idx + 1, chosen)
    rec(0, [])
    return [labels[i] for i in best]


def main():
    t0 = time.time()
    S = C.load_seed()
    Slab = C.labels_of(S)
    Sset = set(int(x) for x in Slab)
    cnt = np.zeros(C.N5, dtype=np.int16)
    for lab in Slab:
        cnt[C.neighbors_labels(lab)[0]] += 1
    # conflict lists (seed indices adjacent to v)
    conflicts = [[] for _ in range(C.N5)]
    for si, lab in enumerate(Slab):
        for v in C.neighbors_labels(lab)[0]:
            v = int(v)
            if v != int(lab):  # v not in S (S independent): exclude self
                conflicts[v].append(si)
    # sanity: for v in S, conflicts should describe adjacency to other S (none)
    # build pair -> vertices with exactly that conflict pair
    pairmap = {}
    cnt1_by_seed = {}
    for v in range(C.N5):
        if v in Sset:
            continue
        cf = conflicts[v]
        if len(cf) == 1:
            cnt1_by_seed.setdefault(cf[0], []).append(v)
        elif len(cf) == 2:
            key = (cf[0], cf[1]) if cf[0] < cf[1] else (cf[1], cf[0])
            pairmap.setdefault(key, []).append(v)
    print("t=%.1f cnt1 vertices %d over %d seeds; cnt2 pairs %d" %
          (time.time() - t0, sum(len(v) for v in cnt1_by_seed.values()),
           len(cnt1_by_seed), len(pairmap)), flush=True)
    # scan all pairs that have pairmap entries OR touch cnt1 seeds
    cand_pairs = set(pairmap.keys())
    cnt1_seeds = [s for s, v in cnt1_by_seed.items() if v]
    # pairs of cnt1 seeds
    for i in range(len(cnt1_seeds)):
        for j in range(i + 1, len(cnt1_seeds)):
            a, b = cnt1_seeds[i], cnt1_seeds[j]
            cand_pairs.add((a, b) if a < b else (b, a))
    # also pairs (cnt1 seed, any other seed) - there are at most 7*366
    allpairs_extra = set()
    if cnt1_seeds:
        for a in cnt1_seeds:
            for b in range(len(Slab)):
                if a == b:
                    continue
                allpairs_extra.add((a, b) if a < b else (b, a))
    cand_pairs |= allpairs_extra
    print("pairs to scan:", len(cand_pairs), "t=%.1f" % (time.time() - t0), flush=True)
    best_alpha = 0
    found = None
    stats = {}
    for (a, b) in sorted(cand_pairs):
        T = [int(Slab[a]), int(Slab[b])]
        Ct = list(T) + cnt1_by_seed.get(a, []) + cnt1_by_seed.get(b, []) + pairmap.get((a, b), [])
        Ct = sorted(set(int(x) for x in Ct))
        # quick upper: need alpha>=3 -> need at least 3 pairwise nonadjacent candidates
        if len(Ct) < 3:
            continue
        alpha = len(mis_small(Ct))
        stats[len(Ct)] = stats.get(len(Ct), 0) + 1
        if alpha > best_alpha:
            best_alpha = alpha
            if alpha >= 3 and found is None:
                found = (a, b, Ct, mis_small(Ct))
                print("FOUND 2-swap improvement pair", a, b, "Ct size", len(Ct),
                      "alpha", alpha, "t=%.1f" % (time.time() - t0), flush=True)
                break
    print("pair scan done: best_alpha", best_alpha, "C_T size histogram", stats,
          "t=%.1f" % (time.time() - t0), flush=True)
    out = {"pairs_scanned": len(cand_pairs), "best_alpha_pair": best_alpha,
           "Ct_size_hist": {str(k): v for k, v in sorted(stats.items())},
           "found_2swap": None}
    if found:
        a, b, Ct, tri = found
        tri = [int(x) for x in tri]
        assert len(tri) == 3
        Snew = [tuple(int(x) for x in row) for row in S]
        for idx in (a, b):
            Snew.remove(tuple(int(x) for x in S[idx]))
        for lab in tri:
            Snew.append(tuple(int(x) for x in C.decode([lab])[0]))
        Snew = sorted(set(Snew))
        print("new size", len(Snew))
        labs = C.labels_of(np.array(Snew))
        ok, bad = C.is_independent_labels(labs)
        print("independent:", ok, bad)
        if ok and len(Snew) == 368:
            pts = [[int(x) for x in r] for r in Snew]
            wit = {"witness_id": "lq-p2-w17-d5-M368-v1", "kind": "discrete_z7",
                   "d": 5, "claimed_M": 368, "points": pts,
                   "source": {"pod": "pod2_d5_push", "agent": "lq-p2-w17",
                              "method": "exact 2-swap MILP pre-screen: replace 2 seed points by "
                                        "an independent triple in C_T"},
                   "notes": "2-swap improvement of seeds/d5_M367.txt"}
            wp = HERE / "witness_d5_M368.json"
            wp.write_text(json.dumps(wit))
            r = pod2_exact.verify_witness_file(wp)
            print("verify:", r.get("ok"), r.get("bound"))
            out["found_2swap"] = {"pair": [a, b], "triple": tri,
                                  "witness": str(wp), "verify_ok": r.get("ok")}
    with open(HERE / "swap_scan_result.json", "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
