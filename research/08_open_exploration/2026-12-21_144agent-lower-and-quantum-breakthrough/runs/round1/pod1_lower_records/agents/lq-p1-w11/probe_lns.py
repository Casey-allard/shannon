"""Probe deep-void LNS opportunities: for deep void cells x, remove all
covering points R=N_I(x) (|R|=m(x)) and measure the freed insertable cell set
A(R) and its (greedy) independent-set size.  Any alpha(A(R))>|R| gives M+1."""
import json
import os
import time

import numpy as np

import common

BASE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(BASE, "../../../../../seeds/d7_M3686.txt"))


def cand_conflict_matrix(cand):
    # cand (L,7) ints; return bool (L,L) True if conflict (all cyclic dist <=1)
    L = len(cand)
    adj = np.ones((L, L), dtype=bool)
    for j in range(7):
        diff = np.abs(cand[:, None, j] - cand[None, :, j])
        cd = np.minimum(diff, 7 - diff)
        adj &= (cd <= 1)
    return adj


def greedy_mis(cand, rng, trials=30):
    L = len(cand)
    if L == 0:
        return []
    adj = cand_conflict_matrix(cand)
    deg = adj.sum(axis=1)
    best = []
    for t in range(trials):
        if t == 0:
            order = np.argsort(deg, kind="stable")
        elif t == 1:
            order = np.argsort(-deg, kind="stable")
        else:
            order = rng.permutation(L)
        blocked = np.zeros(L, dtype=bool)
        sel = []
        for i in order:
            if not blocked[i]:
                sel.append(int(i))
                blocked |= adj[i]
        if len(sel) > len(best):
            best = sel
    return best


def main():
    t0 = time.perf_counter()
    pts = common.read_seed(SEED)
    M = len(pts)
    p7 = common.pow7()
    C, m, phi = common.reconstruct(pts)
    occ = np.zeros(common.NGRID, dtype=bool)
    fl = common.flat_encode(pts)
    occ[fl] = True
    flat_to_idx = np.full(common.NGRID, -1, dtype=np.int32)
    flat_to_idx[fl] = np.arange(M, dtype=np.int32)
    offsK = np.concatenate(common.OFFS, axis=0)  # 2187 offsets (arbitrary order okay)

    # Sample deep voids: the lowest-Phi cells, plus a random sample of Phi<0.7
    order = np.argsort(phi)
    rng = np.random.default_rng(20261221)
    low = np.flatnonzero(phi < 0.7)
    sample = np.concatenate([order[:120], rng.choice(low, size=min(380, len(low)), replace=False)])
    sample = np.unique(sample)
    print("sampled deep voids:", len(sample), "m-hist:",
          {int(k): int(v) for k, v in zip(*np.unique(m[sample], return_counts=True))})

    records = []
    for count, xi in enumerate(sample.tolist()):
        x = common.decode_flat(np.array([xi]))[0]
        # cells in box(x): x - v for v in {-1,0,1}^7; covering points of x
        idx = (((x[None, :] - offsK) % 7) * p7[None, :]).sum(axis=1)
        cover = flat_to_idx[idx]
        cover = cover[cover >= 0]
        k = len(cover)
        assert k == int(m[xi]), (count, k, m[xi])
        # remove R: decrement m on boxes of each covering point
        # collect candidate cells = union of boxes of R
        allidx = []
        for ci in cover.tolist():
            bi = (((pts[ci][None, :] + offsK) % 7) * p7[None, :]).sum(axis=1)
            allidx.append(bi)
        allidx = np.unique(np.concatenate(allidx)) if allidx else np.array([], dtype=np.int64)
        # compute m_after on these cells: m(c) - #(r in R covers c)
        dec = np.zeros(len(allidx), dtype=np.int16)
        # we can count via each r's box: map allidx to sorted search
        pos = np.searchsorted(allidx, allidx)  # identity
        # easier: build temp dict via full m copy? use array alignment
        # index positions of each box element in allidx (all are present)
        for ci in cover.tolist():
            bi = (((pts[ci][None, :] + offsK) % 7) * p7[None, :]).sum(axis=1)
            dec[np.searchsorted(allidx, bi)] += 1
        m_after = m[allidx].astype(np.int16) - dec
        freed_idx = allidx[m_after == 0]
        cand = common.decode_flat(freed_idx)
        sel = greedy_mis(cand, rng, trials=20) if len(freed_idx) else []
        rec = {"xflat": int(xi), "x": x.tolist(), "phi": float(phi[xi]), "k": k,
               "freed": int(len(freed_idx)), "greedy_mis": len(sel), "gain": len(sel) - k}
        records.append(rec)
        if rec["gain"] > 0:
            print("POSITIVE GAIN:", rec)
            break
    records.sort(key=lambda r: -r["gain"])
    print("top gains:")
    for r in records[:20]:
        print(r)
    print("best gain:", records[0]["gain"] if records else None)
    # aggregate by k
    agg = {}
    for r in records:
        a = agg.setdefault(str(r["k"]), {"n": 0, "best_gain": -999, "max_freed": 0})
        a["n"] += 1
        a["best_gain"] = max(a["best_gain"], r["gain"])
        a["max_freed"] = max(a["max_freed"], r["freed"])
    print("aggregate by k:", agg)
    with open(os.path.join(BASE, "probe_lns_output.json"), "w", encoding="utf-8") as f:
        json.dump({"records": records, "aggregate": agg,
                   "seconds": time.perf_counter() - t0}, f, indent=1)
    print("seconds:", time.perf_counter() - t0)


if __name__ == "__main__":
    main()
