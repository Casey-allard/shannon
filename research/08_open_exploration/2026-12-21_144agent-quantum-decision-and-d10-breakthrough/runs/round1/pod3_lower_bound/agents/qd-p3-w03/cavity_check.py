#!/usr/bin/env python3
"""Whole-coset cavity check for qd-p3-w03's own d10 M=134753 witness.

Z7^10 = Z7^5 (first-layer coset c) x Z7^5 (second-layer y).
For every c in Z7^5:
  F_c = { y : (c,y) is NOT confusable with any witness point }
      = Z7^5 \\ union_{c' in N(c)} (S_{c'} + {0,1,6}^5)
where S_{c'} = {y : (c',y) in witness}, N(c)=c+{0,1,6}^5.
|F_c| = single-point-addable points in coset c.  Exact integer packed bitsets.

If a cavity coset exists, compute a large independent subset of F_c by
randomized greedy (exact direct pairwise check) and optionally materialise an
extended witness, reporting the exact size.  Writes only to this directory.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error cavity_check.py
"""
import json
import time
import hashlib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 16807
W = (N + 63) // 64
POW = np.array([7 ** k for k in range(5)], dtype=np.int64)
WIT = HERE / "qd-p3-w03-discrete-d10-M134753-v1.json"


def dec(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7 ** k)) % 7 for k in range(5)], axis=-1)


def main():
    t0 = time.time()
    with open(WIT, "rb") as f:
        raw = f.read()
    doc = json.loads(raw)
    pts = np.array(doc["points"], dtype=np.int64)
    print("witness", WIT.name, "M", len(pts), "sha256", hashlib.sha256(raw).hexdigest())
    assert len(pts) == 134753 and pts.shape[1] == 10
    c_idx = (pts[:, :5] * POW).sum(axis=1)
    y_idx = (pts[:, 5:] * POW).sum(axis=1)
    used, scount = np.unique(c_idx, return_counts=True)
    hist = {}
    for v in scount:
        hist[int(v)] = hist.get(int(v), 0) + 1
    print("used first-layer cosets", len(used), "|S_c| min/max", int(scount.min()), int(scount.max()))
    print("|S_c| histogram:", dict(sorted(hist.items())))
    print("used cosets sorted-by-size top:", sorted(hist.items(), reverse=True)[:12])

    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int64)
    # B[c][y]=1 iff y in S_c + BOX  (confusable with some point in fiber c)
    B = np.zeros((N, W), dtype=np.uint64)
    CH = 20000
    for s in range(0, len(pts), CH):
        cc = c_idx[s:s + CH]
        yy = pts[s:s + CH, 5:]
        for o in offs:
            yo = (yy + o) % 7
            yi = (yo * POW).sum(axis=1)
            np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
    print("B built", round(time.time() - t0, 1), "s")
    digits = dec(np.arange(N)).astype(np.int64)
    mask_last = np.uint64((1 << (N - 64 * (W - 1))) - 1)
    forbidden = np.zeros((N, W), dtype=np.uint64)
    for o in offs:
        sd = (digits + o) % 7
        si = (sd * POW).sum(axis=1)
        forbidden |= B[si]
    forbidden[:, W - 1] &= mask_last
    pop = np.bitwise_count(forbidden).sum(axis=1).astype(np.int64)
    Fcnt = N - pop
    print("total single-point-addable points:", int(Fcnt.sum()))
    print("cosets with Fcnt>0:", int((Fcnt > 0).sum()), "max Fcnt", int(Fcnt.max()))
    for thr in (1, 10, 50, 100, 200, 300, 350, 367, 388, 400):
        print("  cosets with |F_c| >= %d: %d" % (thr, int((Fcnt >= thr).sum())))
    order = np.argsort(-Fcnt)
    sc_map = dict(zip(used.tolist(), scount.tolist()))
    top = [[int(idx), int(Fcnt[idx]), int(sc_map.get(int(idx), 0))] for idx in order[:40]]
    print("top cosets (idx, |F_c|, |S_c|):", top[:25])
    cavity = [int(i) for i in order if Fcnt[i] > 0]
    summary = {
        "witness": WIT.name,
        "witness_sha256": hashlib.sha256(raw).hexdigest(),
        "M": int(len(pts)),
        "used_first_layer_cosets": int(len(used)),
        "fiber_size_histogram": {str(k): v for k, v in sorted(hist.items())},
        "total_single_point_addable": int(Fcnt.sum()),
        "cosets_with_addable": int((Fcnt > 0).sum()),
        "max_Fcnt": int(Fcnt.max()),
        "thresholds": {str(t): int((Fcnt >= t).sum()) for t in (1, 10, 50, 100, 200, 300, 350, 367, 388, 400)},
        "top_cosets": top,
        "cavity_cosets": cavity,
        "Fcnt_of_cavity": {str(c): int(Fcnt[c]) for c in cavity},
        "cavity_fiber_size": {str(c): int(sc_map.get(int(c), 0)) for c in cavity},
        "seconds_to_build": round(time.time() - t0, 2),
    }

    # if any cavity, run randomized greedy on the largest cavity set
    if cavity:
        c = cavity[0]
        inv = ~forbidden[c]
        inv[W - 1] &= mask_last
        add = np.nonzero(np.unpackbits(inv.view(np.uint8), bitorder="little")[:N].astype(bool))[0].astype(np.int64)
        print("cavity coset", c, "addable count", len(add), "seed fiber size", int(sc_map.get(c, 0)))
        nbr = (((digits[:, None, :] + offs[None, :, :]) % 7) * POW).sum(axis=2).astype(np.int32)
        rng = np.random.default_rng(20261221)
        bestsel = []
        for p in range(80):
            ordr = add if p == 0 else add[rng.permutation(len(add))]
            forb = np.zeros(N, dtype=bool)
            sel = []
            for y in ordr.tolist():
                if not forb[y]:
                    sel.append(y)
                    forb[nbr[y]] = True
            if len(sel) > len(bestsel):
                bestsel = sel
                print("  pass", p, "greedy size", len(bestsel), round(time.time() - t0, 1), flush=True)
        # verify independence of bestsel directly (cyclic L_inf >=1)
        Da = dec(np.array(bestsel, dtype=np.int64))
        ok = True
        if len(Da):
            for i in range(len(Da)):
                df = np.abs(Da - Da[i])
                df = np.minimum(df, 7 - df)
                if np.all(df <= 1, axis=1).sum() > 1:
                    ok = False
                    break
        print("greedy subset size", len(bestsel), "independent", ok)
        summary["greedy_cavity_subset"] = {
            "coset": int(c), "addable_count": int(len(add)), "greedy_size": int(len(bestsel)),
            "independent": bool(ok), "M_if_added": int(len(pts) + len(bestsel)),
            "passes": 80, "seed": 20261221,
            "beats_135002": bool(len(pts) + len(bestsel) > 135002),
            "beats_baseline_threshold_135093": bool(len(pts) + len(bestsel) >= 135093),
        }
        if ok and len(bestsel) > 0:
            c5 = [(int(c) // (7 ** k)) % 7 for k in range(5)]
            newpts = []
            for y in bestsel:
                d5 = [(int(y) // (7 ** k)) % 7 for k in range(5)]
                newpts.append(c5 + d5)
            allpts = [list(map(int, p)) for p in pts.tolist()] + newpts
            Mnew = len(allpts)
            wid = "qd-p3-w03-d10-M%d-cavity-ext-v1" % Mnew
            wdoc = {
                "witness_id": wid, "kind": "discrete_z7", "d": 10, "claimed_M": Mnew,
                "points": allpts,
                "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w03",
                           "method": "whole-coset cavity extension of qd-p3-w03 M=134753 outer-code witness"},
            }
            wp = HERE / (wid + ".json")
            wp.write_text(json.dumps(wdoc, separators=(",", ":")) + "\n")
            sha = hashlib.sha256(wp.read_bytes()).hexdigest()
            summary["greedy_cavity_subset"].update({"witness": wp.name, "witness_sha256": sha, "Mnew": Mnew})
            print("saved extended witness", wp.name, "M", Mnew, "sha256", sha)
    (HERE / "cavity_check.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
