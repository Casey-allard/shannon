#!/usr/bin/env python3
"""Conflict-signature statistics of START M1120: for each outside vertex v, the
set sig(v) of current points that conflict with v. An independent S outside with
|N_I(S)| < |S| would improve; here we look at the smallest signature groups.
"""
import argparse
import itertools
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import d6common as C  # noqa: E402


def conflicts(a, b):
    for k in range(6):
        diff = (a[k] - b[k]) % 7
        if min(diff, 7 - diff) >= 2:
            return False
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    t0 = time.perf_counter()
    obj, pts = C.load_points_json(args.start)
    M = len(pts)
    idx = np.array([C.encode(p) for p in pts], dtype=np.int64)
    in_set = np.zeros(C.N, dtype=bool)
    in_set[idx] = True
    cover = np.zeros(C.N, dtype=np.int16)
    sig = [[] for _ in range(C.N)]
    for i in range(M):
        p = pts[i]
        nb = C.neigh_indices(p)
        cover[nb] += 1
        for v in nb.tolist():
            sig[v].append(i)

    outside = np.flatnonzero((~in_set) & (cover > 0))
    hist = np.bincount(cover[outside].astype(int)).tolist()
    out = {
        "M": M,
        "outside_vertices": int(len(outside)),
        "outside_cover_histogram_size0_to_max": hist,
        "n_cover_1": int(hist[1] if len(hist) > 1 else 0),
        "n_cover_2": int(hist[2] if len(hist) > 2 else 0),
        "n_cover_3": int(hist[3] if len(hist) > 3 else 0),
        "n_cover_4": int(hist[4] if len(hist) > 4 else 0),
    }
    groups = defaultdict(list)
    for v in outside.tolist():
        groups[tuple(sig[v])].append(v)
    out["num_distinct_signatures"] = len(groups)
    by_size = defaultdict(int)
    for kk, vs in groups.items():
        by_size[len(kk)] += 1
    out["distinct_signatures_by_size"] = {str(k): v for k, v in sorted(by_size.items())}
    # top groups by multiplicity per signature size
    top = {}
    for s in range(1, 7):
        arr = [(len(vs), list(kk), [list(C.decode(int(v))) for v in vs[:8]])
               for kk, vs in groups.items() if len(kk) == s]
        arr.sort(reverse=True)
        top[str(s)] = [{"count": c, "sig": k, "example_points": ex} for c, k, ex in arr[:10]]
    out["top_groups_by_sig_size"] = top

    # cover-1 groups per current point i: A_i = outside vertices with sig == {i}
    A = defaultdict(list)
    for kk, vs in groups.items():
        if len(kk) == 1:
            A[kk[0]].extend(vs)
    a_sizes = [len(A[i]) for i in range(M)]
    out["cover1_per_point"] = {
        "nonzero_groups": int(sum(1 for s in a_sizes if s > 0)),
        "max": int(max(a_sizes)),
        "hist": {str(k): int(v) for k, v in zip(*np.unique(a_sizes, return_counts=True))},
    }
    # Check for improvement with |F|=1: two non-conflicting vertices in same A_i
    findings = []
    for i in range(M):
        vs = A[i]
        if len(vs) >= 2:
            ptsv = [C.decode(int(v)) for v in vs]
            for a in range(len(vs)):
                for b in range(a + 1, len(vs)):
                    if not conflicts(ptsv[a], ptsv[b]):
                        findings.append({"kind": "cover1_pair_nonconflicting", "i": i,
                                         "v": [list(ptsv[a]), list(ptsv[b])]})
                        break
                if findings and findings[-1]["i"] == i:
                    break
    out["cover1_improvement_pairs"] = findings[:20]

    # size-2 signature groups: list all with multiplicity >=2 and check independent subsets
    s2 = []
    for kk, vs in groups.items():
        if len(kk) == 2 and len(vs) >= 2:
            ptsv = [C.decode(int(v)) for v in vs]
            # brute max independent among this group (small groups; cap count at 30)
            n = len(vs)
            best = 0
            if n <= 20:
                adj = [[conflicts(ptsv[a], ptsv[b]) for b in range(n)] for a in range(n)]
                for mask in range(1, 1 << n):
                    if mask.bit_count() <= best:
                        continue
                    ok = True
                    for a in range(n):
                        if mask >> a & 1:
                            for b in range(a + 1, n):
                                if (mask >> b & 1) and adj[a][b]:
                                    ok = False
                                    break
                        if not ok:
                            break
                    if ok:
                        best = mask.bit_count()
            s2.append({"sig": list(kk), "count": n, "best_independent": best,
                       "excess_if_any": best - 2 if best else None})
    s2.sort(key=lambda x: (-x["count"], x["sig"]))
    out["sig2_groups_count_ge2"] = len(s2)
    out["sig2_top"] = s2[:20]
    out["sig2_any_excess"] = [x for x in s2 if x["best_independent"] > 2]

    out["seconds"] = time.perf_counter() - t0
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("top_groups_by_sig_size", "sig2_top")},
                     indent=2, sort_keys=True)[:8000])


if __name__ == "__main__":
    sys.exit(main())
