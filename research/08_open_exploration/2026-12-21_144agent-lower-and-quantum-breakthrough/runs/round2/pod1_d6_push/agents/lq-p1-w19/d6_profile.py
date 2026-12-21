"""d=6 M=1120 START probe: save working points, verify, profile slices/fibers,
uncovered vertices, cnt histogram, symmetry screen, single/two-slice pools.

Writes output_profile.json / output_profile.txt and start_points.txt.
"""
import hashlib
import json
import os
import sys
import time
from itertools import permutations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lns_engine as E  # noqa: E402
import common as C  # noqa: E402

START = os.path.join(HERE, "..", "..", "START_d6_M1120.json")
D = 6
N = 7 ** D


def load_start():
    with open(START) as fh:
        d = json.load(fh)
    P = np.array(d["points"], dtype=np.int64)
    return P, d


def main():
    t0 = time.time()
    P, d = load_start()
    M = P.shape[0]
    out = {"start_file": "../START_d6_M1120.json",
           "start_file_sha256": hashlib.sha256(open(START, "rb").read()).hexdigest(),
           "M": int(M), "d": D,
           "distinct": int(len({tuple(r) for r in P.tolist()})),
           "range_ok": bool(P.min() >= 0 and P.max() <= 6)}
    # save working coordinates
    with open(os.path.join(HERE, "start_points.txt"), "w") as fh:
        for r in P.tolist():
            fh.write(" ".join(map(str, r)) + "\n")
    out["points_sha256"] = hashlib.sha256(
        "\n".join(",".join(map(str, r)) for r in sorted(map(tuple, P.tolist()))).encode()
    ).hexdigest()
    st = E.State(P, D)
    out["cnt_hist"] = {str(k): int(v) for k, v in zip(*np.unique(st.cnt, return_counts=True))}
    out["cnt_mean"] = float(st.cnt.mean())
    out["cnt_on_I_all_1"] = bool(np.all(st.cnt[st.idx] == 1))
    # uncovered vertices
    unc = np.flatnonzero(st.cnt == 0)
    out["uncovered_count"] = int(unc.size)
    out["uncovered_first"] = [list(map(int, r)) for r in E.indices_to_points(unc[:50], D)]
    print("M", M, "uncovered", int(unc.size), "cnt hist", out["cnt_hist"], flush=True)
    # 1D fibers along each coordinate
    fiber_info = {}
    for c in range(D):
        counts = {}
        for row in P.tolist():
            key = tuple(row[:c] + row[c + 1:])
            counts[key] = counts.get(key, 0) + 1
        hist = {}
        for v in counts.values():
            hist[str(v)] = hist.get(str(v), 0) + 1
        fiber_info[str(c)] = {"occupied_fibers": len(counts), "size_hist": hist}
    out["fibers"] = fiber_info
    # slices per coordinate
    slices = {}
    for c in range(D):
        sizes = np.bincount(P[:, c], minlength=7).tolist()
        slices[str(c)] = sizes
    out["slices"] = slices
    print("slices", slices, flush=True)
    # single-slice and two-slice allowed pools in 7^5 / 7^6? Work directly: free
    # slice(s) c=v. For single slice: allowed 5-D pattern complement of dilation
    # of fixed slices c=v-1 and c=v+1.
    I = np.zeros(N, dtype=bool)
    I[st.idx] = True
    I6 = I.reshape((7,) * D)
    one = {}
    for c in range(D):
        parr = np.moveaxis(I6, c, 0)  # slice axis first
        rows = []
        for v in range(7):
            forb = np.zeros((7,) * (D - 1), dtype=bool)
            for dv in (-1, 1):
                forb |= C.dilate(parr[(v + dv) % 7])
            allowed = int((~forb).sum())
            rows.append({"v": v, "size": int(parr[v].sum()), "allowed": allowed})
        one[str(c)] = rows
        print("single-slice c", c, [(r["size"], r["allowed"]) for r in rows], flush=True)
    out["single_slice_pools"] = one
    two = {}
    for c in range(D):
        parr = np.moveaxis(I6, c, 0)
        rows = []
        for v in range(7):
            def allowed_for(fixed_v):
                return int((~C.dilate(parr[fixed_v])).sum())
            rows.append({"v": v, "current": [int(parr[v].sum()), int(parr[(v + 1) % 7].sum())],
                         "allowed": [allowed_for((v - 1) % 7), allowed_for((v + 2) % 7)]})
        two[str(c)] = rows
        print("two-slice c", c, [(r["current"], r["allowed"]) for r in rows], flush=True)
    out["two_slice_pools"] = two
    # symmetry screen
    Pset = set(map(tuple, P.tolist()))
    perms = []
    for perm in permutations(range(D)):
        Q = P[:, list(perm)]
        if all(tuple(r) in Pset for r in Q.tolist()):
            perms.append(list(perm))
    out["coord_perm_symmetries"] = perms
    scales = []
    for c in range(D):
        for u in (2, 3, 4, 5, 6):
            Q = P.copy()
            Q[:, c] = (Q[:, c] * u) % 7
            if all(tuple(r) in Pset for r in Q.tolist()):
                scales.append([c, u])
    out["single_axis_scalings"] = scales
    trans = []
    search = I
    for c in range(D):
        for a in range(1, 7):
            v = [0] * D
            v[c] = a
            Q = (P + np.array(v)) % 7
            if search[E.encode(Q, D)].all():
                trans.append(v)
    for c1 in range(D):
        for c2 in range(c1 + 1, D):
            for a in range(1, 7):
                for b in range(1, 7):
                    v = [0] * D
                    v[c1] = a
                    v[c2] = b
                    Q = (P + np.array(v)) % 7
                    if search[E.encode(Q, D)].all():
                        trans.append(v)
    out["translation_symmetries_weight_le_2"] = trans
    print("symmetries: perms", len(perms), "scales", len(scales), "trans", len(trans), flush=True)
    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, "output_profile.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("done", out["elapsed_s"])


if __name__ == "__main__":
    main()
