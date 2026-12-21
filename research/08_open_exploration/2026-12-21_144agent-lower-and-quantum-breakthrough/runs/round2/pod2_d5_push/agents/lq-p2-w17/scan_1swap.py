#!/usr/bin/env python3
"""Verify seed d5 M367 and scan for 1-vertex private-neighbourhood improvements.

For each s in S, P_s = {v not in S : N(v) cap S = {s}} (v adjacent only to s
among S).  Any non-adjacent pair {u,v} in P_s gives S' = S - {s} + {u,v},
an independent set of size 368.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import r2_common as C
import pod2_exact


def main():
    t0 = time.time()
    S = C.load_seed()
    Slab = C.labels_of(S)
    print("seed points:", len(S), "unique labels:", len(set(int(x) for x in Slab)))
    ok, bad = C.is_independent_labels(Slab)
    print("exact pairwise independence:", ok, bad, "t=%.2f" % (time.time() - t0))
    vs = pod2_exact.verify_discrete(S.tolist(), 5, methods=("kdtree", "pair", "bitset"))
    print("pod2_exact.verify_discrete:", {k: vs[k] for k in ("ok", "n", "reason", "methods")},
          "t=%.2f" % (time.time() - t0))
    # cnt[v] = # closed seed neighbourhoods covering v
    cnt = np.zeros(C.N5, dtype=np.int16)
    for lab in Slab:
        nb = C.neighbors_labels(lab)[0]
        cnt[nb] += 1
    Sset = set(int(x) for x in Slab)
    print("cnt histogram:", dict(zip(*np.unique(cnt, return_counts=True))),
          "t=%.2f" % (time.time() - t0))
    improved = []
    sizes = []
    for si, lab in enumerate(Slab):
        nb = C.neighbors_labels(lab)[0]
        # exclude s itself and all vertices not covered exactly once by S
        cand = nb[(cnt[nb] == 1) & (nb != lab)]
        sizes.append(len(cand))
        if len(cand) < 2:
            continue
        A = C.adj_matrix_rows(cand)
        # find non-adjacent distinct pair
        n = len(cand)
        for i in range(n):
            for j in range(i + 1, n):
                if not A[i, j]:
                    improved.append((int(lab), int(cand[i]), int(cand[j])))
                    break
            if improved and improved[-1][0] == int(lab):
                break
        if improved:
            break
    print("P_s sizes: min", min(sizes), "mean %.2f" % (sum(sizes) / len(sizes)),
          "max", max(sizes), "t=%.2f" % (time.time() - t0))
    print("1-swap private-neighbourhood improvements found:", len(improved))
    out = {"seed_M": 367, "P_s_min": int(min(sizes)), "P_s_max": int(max(sizes)),
           "P_s_mean": float(sum(sizes) / len(sizes)),
           "improved": improved}
    if improved:
        s_lab, u, v = improved[0]
        # build new point set
        Snew = [tuple(int(x) for x in row) for row in S]
        slow = C.decode([s_lab])[0].tolist()
        Snew.remove(tuple(slow))
        Snew.append(C.decode([u])[0].tolist())
        Snew.append(C.decode([v])[0].tolist())
        Snew = sorted(set(Snew))
        assert len(Snew) == 368
        labs = C.labels_of(np.array(Snew))
        ok2, bad2 = C.is_independent_labels(labs)
        print("new set size", len(Snew), "independent:", ok2, bad2)
        if ok2:
            pts = [[int(x) for x in row] for row in Snew]
            wit = {
                "witness_id": "lq-p2-w17-d5-M368-v1",
                "kind": "discrete_z7", "d": 5, "claimed_M": len(pts), "points": pts,
                "source": {"pod": "pod2_d5_push", "agent": "lq-p2-w17",
                           "method": "1-vertex private-neighbourhood swap on seeds/d5_M367.txt "
                                     "(MILP pre-screen)"},
                "notes": "Independent set of size 368 in Z_7^5 found by MILP-guided 1-swap "
                         "(private neighbourhood P_s contains a non-edge pair).",
            }
            wp = HERE / "witness_d5_M368.json"
            wp.write_text(json.dumps(wit))
            r = pod2_exact.verify_witness_file(wp)
            print("verify_witness_file:", json.dumps(r)[:500])
            out["witness"] = str(wp)
    with open(HERE / "scan_1swap_result.json", "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
