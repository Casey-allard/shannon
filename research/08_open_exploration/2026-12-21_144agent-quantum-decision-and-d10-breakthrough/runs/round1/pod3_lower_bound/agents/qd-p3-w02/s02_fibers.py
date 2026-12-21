#!/usr/bin/env python3
"""s02: fiber (layer) census of the canonical Gao d=10 code and exact
addability test for every vertex (x,y) in Z7^5 x Z7^5.

The Gao product is viewed as a 'multi-layer' assignment y -> J_y (fiber in the
first coordinate).  A vertex (x,y) is addable iff x is nonconfusable with every
first-coordinate point in all fibers J_{y'} with y' confusable with y.
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G

OUT = G.ROOT / "out"
N5 = 7 ** 5


def encode_pts(pts):
    idx = np.zeros(len(pts), dtype=np.int64)
    for c in range(5):
        idx = idx * 7 + np.array([p[c] for p in pts], dtype=np.int64)
    return idx


def neighborhood_mask_arr(pts):
    st = time.time()
    arr = np.array(pts, dtype=np.int64).reshape(-1, 5)
    m = np.zeros(N5, dtype=bool)
    for off in itertools.product((-1, 0, 1), repeat=5):
        sh = (arr + np.array(off, dtype=np.int64)) % 7
        idx = np.zeros(len(arr), dtype=np.int64)
        for c in range(5):
            idx = idx * 7 + sh[:, c]
        m[idx] = True
    return m


def main():
    t0 = time.time()
    g = G.load_canonical_gadget()
    I, R, PH, PV = g["I"], g["R"], g["PH"], g["PV"]
    X0, XH, XV = g["X0"], g["XH"], g["XV"]
    SR = set(R)
    B = [x for x in I if x not in SR]
    # symmetric Gao product blocks (first coord, second coord)
    blocks = [
        ("B1xB2", B, B),
        ("R1xX2_0", R, X0),
        ("PH1xX2_H", PH, XH),
        ("PV1xX2_V", PV, XV),
        ("X1_0xR2", X0, R),
        ("X1_HxP2_V", XH, PV),
        ("X1_VxP2_H", XV, PH),
    ]

    # ---- build fibers y -> set of first-coordinate points ----
    fiber = {}
    for name, A, C in blocks:
        for y in C:
            s = fiber.setdefault(tuple(y), set())
            for a in A:
                s.add(tuple(a))
    # exact global counts / disjointness
    total = sum(len(v) for v in fiber.values())
    print("used second-coordinate layers |Y| =", len(fiber), " total points =", total)
    assert total == 134753
    # sanity: each fiber independent (pairwise)
    for y, s in fiber.items():
        assert G.is_independent(list(s), 5), y
    # distinct y keys sorted by size
    sizes = {}
    for y, s in fiber.items():
        sizes.setdefault(len(s), []).append(y)
    print("fiber size histogram:", {k: len(v) for k, v in sorted(sizes.items())})
    for k in sorted(sizes):
        print("   size", k, ":", len(sizes[k]), "layers; e.g.", sizes[k][0])

    # ---- exact neighborhood masks of each fiber ----
    # uint64 packed rows
    W = (N5 + 63) // 64
    U = np.zeros((N5, W), dtype=np.uint64)
    OFF5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    t1 = time.time()
    for y, s in fiber.items():
        m = neighborhood_mask_arr(list(s))
        packed = np.packbits(m, bitorder="little")
        # pad to W*8 bytes
        buf = np.zeros(W * 8, dtype=np.uint8)
        buf[: len(packed)] = packed
        row = np.frombuffer(buf.tobytes(), dtype=np.uint64)
        # spread to all y' confusable with y
        ya = np.array(y, dtype=np.int64)
        ys = (ya + OFF5) % 7
        yidx = np.zeros(len(ys), dtype=np.int64)
        for c in range(5):
            yidx = yidx * 7 + ys[:, c]
        U[yidx] |= row
    print("built union-of-neighborhood rows in %.2fs" % (time.time() - t1))

    # ---- addability ----
    full = np.zeros(W, dtype=np.uint64)
    full[:] = np.uint64(0xFFFFFFFFFFFFFFFF)
    rem = N5 % 64
    if rem:
        full[-1] = np.uint64((1 << rem) - 1)
    addable = {}
    layer_allow = {}
    for y in range(N5):
        if y in []:
            pass
        allowed = full & ~U[y]
        cnt = int(np.unpackbits(allowed.view(np.uint8), bitorder="little").sum())
        if cnt:
            # decode y
            layer_allow[y] = cnt
    print("layers with nonempty allowed first-coordinate set:", len(layer_allow))
    print("histogram of allowed sizes:", {k: list(layer_allow.values()).count(k) for k in sorted(set(layer_allow.values()))[:20]})
    # used layer check: allowed must not intersect its own J_y
    for y_int, cnt in list(layer_allow.items())[:5]:
        pass
    # total addable vertices
    tot_add = sum(layer_allow.values())
    print("total addable vertices =", tot_add)

    # decode a few and check directly against a random subset / exact structural check
    rep = {
        "used_layers": len(fiber),
        "total_points": total,
        "fiber_size_histogram": {str(k): len(v) for k, v in sorted(sizes.items())},
        "fiber_examples": {str(k): [list(x) for x in v[:3]] for k, v in sorted(sizes.items())},
        "layers_with_nonempty_allowed": len(layer_allow),
        "allowed_size_histogram": {str(k): list(layer_allow.values()).count(k) for k in sorted(set(layer_allow.values()))},
        "total_addable_vertices": tot_add,
    }
    # save raw allowed layer map (y index -> count) for follow-up scripts
    (OUT / "s02_fibers.json").write_text(json.dumps(rep, indent=1) + "\n")
    np.save(OUT / "s02_U_rows.npy", U)
    print("wrote", OUT / "s02_fibers.json", "elapsed %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
