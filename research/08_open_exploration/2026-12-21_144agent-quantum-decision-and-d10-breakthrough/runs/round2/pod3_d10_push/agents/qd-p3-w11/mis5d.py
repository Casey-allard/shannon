#!/usr/bin/env python3
"""Fast MIS heuristics for an allowed subset A of Z7^5 (the 5D confusability
graph C7^boxtimes 5 restricted to A).  Used for 'giant cavity' coset refills:
after dropping the whole fibre Y_x of coset x, every fibre point is addable and
the newly available points in coset x form exactly the allowed set
    A_x = { y : f_base(x,y) - |N5(y) cap Y_x| == 0 }.

Graph adjacency is stored as Python-int bitsets (closed neighbourhoods).  All
conflict checks are exact cyclic L-infinity-1 integer checks.
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm
AG = Path(__file__).resolve().parent
N5 = 16807


def build_adj(A, n5):
    """closed[i] = int bitmask of j with A[j] in N5(A[i]) (includes i)."""
    A = np.asarray(A, dtype=np.int64)
    m = len(A)
    pos = np.full(N5, -1, dtype=np.int32)
    pos[A] = np.arange(m, dtype=np.int32)
    closed = [0] * m
    t0 = time.time()
    for i in range(m):
        js = pos[n5[A[i]]]
        js = js[js >= 0]
        # build int from little-endian bytes (m bits)
        buf = np.zeros((m + 7) // 8, dtype=np.uint8)
        # vectorized bit set: may have duplicate bytes -> use np.bitwise_or.at
        np.bitwise_or.at(buf, js >> 3, (1 << (js & 7)).astype(np.uint8))
        buf[A[i] >> 3 if False else 0] = buf[0]  # no-op placeholder
        closed[i] = int.from_bytes(buf.tobytes(), "little")
    return closed, round(time.time() - t0, 2)


def build_adj_fast(A, n5):
    """Build closed bitsets via per-row np.packbits over boolean mask (m<=16807)."""
    A = np.asarray(A, dtype=np.int64)
    m = len(A)
    pos = np.full(N5, -1, dtype=np.int32)
    pos[A] = np.arange(m, dtype=np.int32)
    closed = [0] * m
    t0 = time.time()
    for i in range(m):
        js = pos[n5[A[i]]]
        js = js[js >= 0]
        mask = np.zeros(m, dtype=bool)
        mask[js] = True
        closed[i] = int.from_bytes(np.packbits(mask, bitorder="little").tobytes(), "little")
    return closed, round(time.time() - t0, 2)


def greedy_passes(m, closed, rng, passes, first_sorted=False):
    bestc = 0
    bestsel = 0
    orders = []
    if first_sorted:
        orders.append(np.arange(m))
    for _ in range(passes):
        orders.append(rng.permutation(m))
    for order in orders:
        sel = 0
        blocked = 0
        for v in order.tolist():
            if not ((blocked >> v) & 1):
                sel |= (1 << v)
                blocked |= closed[v]
        c = sel.bit_count()
        if c > bestc:
            bestc = c
            bestsel = sel
    return bestc, bestsel


def plateau_ils(m, closed, rng, init_sel, init_size, iters, log_every=0):
    cur = init_size
    cur_sel = init_sel
    best = init_size
    bestsel = init_sel
    for it in range(iters):
        # drop 1..3 random selected vertices
        bits = cur_sel
        idxs = []
        # sample random set bits via reservoir-ish: take first few after random rotate? use bit_length loops
        nb = cur.bit_count()
        if nb == 0:
            break
        # choose 1-3 random selected
        k = int(rng.integers(1, 4))
        # random bit positions: sample from list (costly); instead pick by random probing
        for _ in range(k):
            r = int(rng.integers(nb))
            b = cur_sel
            # find r-th set bit
            while r:
                lsb = b & -b
                # approximate skip using bit_count on chunks? simply iterate r times for small r; r may be large
                # faster: use random probe loop
                break
            # random probe for a set bit
            for _try in range(200):
                v = int(rng.integers(m))
                if (cur_sel >> v) & 1:
                    idxs.append(v)
                    break
        cur2 = cur_sel
        for v in idxs:
            cur2 &= ~(1 << v)
        # compute blocked by remaining selected
        blocked = 0
        b2 = cur2
        while b2:
            lsb = b2 & -b2
            blocked |= closed[lsb.bit_length() - 1]
            b2 ^= lsb
        full = (1 << m) - 1
        free = full & ~blocked
        order = rng.permutation(m)
        for v in order.tolist():
            if (free >> v) & 1:
                cur2 |= (1 << v)
                blocked |= closed[v]
                free &= ~closed[v]
        c2 = cur2.bit_count()
        if c2 >= cur or rng.random() < 0.02:
            cur = c2; cur_sel = cur2
            if c2 > best:
                best = c2; bestsel = cur2
                if log_every and best % 1 == 0:
                    print(f"  ILS it={it} new best {best}", flush=True)
    return best, bestsel


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--f-file", required=True)
    ap.add_argument("--keys-file", required=True)
    ap.add_argument("--coset", type=int, required=True)
    ap.add_argument("--passes", type=int, default=100)
    ap.add_argument("--plateau-iters", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    f_base = np.load(args.f_file).reshape(-1)
    state = np.load(args.keys_file).astype(np.int64)
    m = bm.BlockModel(with_f=False)
    n5 = m.n5
    xs = state // N5
    fib = state[xs == args.coset] - args.coset * N5
    fibre_size = len(fib)
    # own-fibre neighborhood counts via box5
    own = bm.box5(np.array([[(int(y) // 7 ** (4 - j)) % 7 for j in range(5)] for y in fib], dtype=np.int64), dtype=np.int32)
    f_slice = f_base[args.coset * N5:(args.coset + 1) * N5].astype(np.int32)
    A = np.flatnonzero(f_slice - own == 0).astype(np.int64)
    print(f"coset {args.coset} fibre {fibre_size} allowed {len(A)} (min residual {int((f_slice-own).min())})", flush=True)
    closed, build_s = build_adj_fast(A, n5)
    print("adj built", build_s, "s", flush=True)
    bestc, bestsel = greedy_passes(len(A), closed, rng, args.passes, first_sorted=True)
    print("greedy best", bestc, "vs fibre", fibre_size, "time", round(time.time() - t0, 1), flush=True)
    if args.plateau_iters > 0:
        b2, s2 = plateau_ils(len(A), closed, rng, bestsel, bestc, args.plateau_iters, log_every=1)
        if b2 > bestc:
            bestc, bestsel = b2, s2
        print("after plateau ILS", bestc, "time", round(time.time() - t0, 1), flush=True)
    sel = []
    b = bestsel
    while b:
        lsb = b & -b
        sel.append(int(A[lsb.bit_length() - 1]))
        b ^= lsb
    out = {"coset": args.coset, "fibre_size": int(fibre_size), "allowed_size": int(len(A)),
           "best_independent": int(bestc), "net_gain": int(bestc - fibre_size),
           "selected_y": sel, "seconds": round(time.time() - t0, 2),
           "passes": args.passes, "plateau_iters": args.plateau_iters, "seed": args.seed}
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(out, fh, indent=1)
    print("RESULT", {k: v for k, v in out.items() if k != "selected_y"}, flush=True)
