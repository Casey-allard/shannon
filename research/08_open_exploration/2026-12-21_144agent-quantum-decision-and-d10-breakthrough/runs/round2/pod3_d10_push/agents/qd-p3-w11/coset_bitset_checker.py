#!/usr/bin/env python3
"""Second fast exact independence checker for Z7^5 x Z7^5 (d=10),
via coset bitsets.

For each x in Z7^5 the fiber Y_x = {y : (x,y) in P} is stored as a bitset of
16807 bits (263 uint64 words).  Let N5(z) be the cyclic L_infinity-1
neighborhood in Z7^5 and R_x = union_{y in Y_x} N5(y).

P is independent in C7^boxtimes 10 iff for every x and every x' in N5(x):
    |Y_{x'} cap R_x| == |Y_x| if x' == x, else 0.
Reason: (x,y) ~ (x',y') iff y' in N5(y) and x' in N5(x).  For x'=x the
intersection is Y_x itself plus any y' in Y_x inside N5(y), y != y'.
All counts are exact integer popcounts; no floating point.
"""
import itertools
import numpy as np

N5 = 7 ** 5
WORDS = (N5 + 63) // 64  # 263
_POW7 = [7 ** i for i in range(6)]


def _digits5(keys):
    ks = np.asarray(keys, dtype=np.int64)
    return np.stack([(ks // 7 ** (4 - j)) % 7 for j in range(5)], axis=-1)


def neighbor_table_zygote():
    ks = np.arange(N5, dtype=np.int64)
    dg = _digits5(ks)
    outs = []
    for off in itertools.product((-1, 0, 1), repeat=5):
        sh = (dg + np.array(off, dtype=np.int64)) % 7
        k = sh[:, 0] * 7 ** 4 + sh[:, 1] * 7 ** 3 + sh[:, 2] * 7 ** 2 + sh[:, 3] * 7 + sh[:, 4]
        outs.append(k)
    return np.stack(outs, axis=1).astype(np.int32)   # (16807,243)


def _popcount_table():
    pc = np.zeros(256, dtype=np.uint8)
    for i in range(256):
        pc[i] = bin(i).count("1")
    return pc


def split_keys(points):
    pts = np.asarray(points, dtype=np.int64)
    if pts.size == 0:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    xk = np.zeros(len(pts), dtype=np.int64)
    yk = np.zeros(len(pts), dtype=np.int64)
    for j in range(5):
        xk = xk * 7 + pts[:, j]
        yk = yk * 7 + pts[:, j + 5]
    return xk, yk


def check_independent(points, verbose=False):
    pts = np.asarray(points, dtype=np.int64)
    M = int(pts.shape[0])
    if pts.size and (pts.min() < 0 or pts.max() > 6):
        raise ValueError("coordinates must be in 0..6")
    xk, yk = split_keys(pts)
    # duplicate check via sorted 10-digit keys
    keys10 = xk * N5 + yk
    uniq = np.unique(keys10)
    has_dups = bool(len(uniq) != M)
    # fiber bitsets
    Y = np.zeros((N5, WORDS), dtype=np.uint64)
    words = (yk >> 6).astype(np.int64)
    bits = (np.uint64(1) << (yk & 63).astype(np.uint64))
    np.bitwise_or.at(Y, (xk, words), bits)
    fiber_sizes = np.zeros(N5, dtype=np.int32)
    np.add.at(fiber_sizes, xk, 1)
    # neighbor bitsets
    n5 = neighbor_table_zygote()
    NB = np.zeros((N5, WORDS), dtype=np.uint64)
    for z in range(N5):
        nb = n5[z].astype(np.int64)
        np.bitwise_or.at(NB[z], nb >> 6, np.uint64(1) << (nb & 63).astype(np.uint64))
    # R_x = OR_{y in Y_x} NB[y]
    R = np.zeros((N5, WORDS), dtype=np.uint64)
    nz = np.flatnonzero(fiber_sizes)
    for x in nz:
        ys = yk[xk == x]
        # OR-reduce rows NB[ys]
        R[x] = np.bitwise_or.reduce(NB[ys], axis=0)
    pc = _popcount_table()
    bad = 0
    min_margin = None
    # check all x that have nonempty fiber OR any neighbor nonempty
    # (if all empty around x, no constraint)
    active = np.zeros(N5, dtype=bool)
    for x in range(N5):
        if fiber_sizes[x]:
            active[n5[x].astype(np.int64)] = True
    # Note: a conflict can only involve an x with nonempty fiber, so we only
    # need x with nonempty fiber; R_x empty otherwise.
    for x in nz:
        nbx = n5[x].astype(np.int64)
        tmp = np.bitwise_and(Y[nbx], R[x][None, :])
        cnt = pc[tmp.view(np.uint8)].sum(axis=1).astype(np.int64)
        # which neighbor is x itself?
        selfpos = int(np.flatnonzero(nbx == x)[0])
        exp = np.zeros(len(nbx), dtype=np.int64)
        exp[selfpos] = fiber_sizes[x]
        diff = cnt - exp
        if diff[selfpos] != 0 or np.any(np.delete(diff, selfpos) > 0):
            bad += 1
            if verbose and bad <= 5:
                print("bad fiber x", x, "selfdiff", diff[selfpos], "max cross", int(np.delete(diff, selfpos).max()))
    # Additionally: any x with empty fiber could still be inside R_x of neighbors?
    # no, conflict requires a point in Y_{x'}: handled by x' nonempty.
    independent = bool(bad == 0 and not has_dups)
    res = {"d": 10, "M": M, "distinct_points": int(len(uniq)), "has_duplicates": has_dups,
           "independent": independent, "bad_fibers": int(bad),
           "nonempty_cosets": int(len(nz)), "max_fiber_size": int(fiber_sizes.max()) if M else 0}
    return res, (xk, yk, fiber_sizes, Y, R, n5)


if __name__ == "__main__":
    import argparse, json, time, hashlib
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    with open(args.witness, "rb") as fh:
        raw = fh.read()
    w = json.loads(raw)
    t0 = time.time()
    res, _ = check_independent(w["points"])
    res["seconds"] = round(time.time() - t0, 2)
    res["witness"] = args.witness
    res["sha256_of_witness"] = hashlib.sha256(raw).hexdigest()
    txt = json.dumps(res, indent=1)
    print(txt)
    if args.json_out:
        with open(args.json_out, "w") as fh:
            fh.write(txt + "\n")
