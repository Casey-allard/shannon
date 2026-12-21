#!/usr/bin/env python3
"""Round 2: independent-set LNS on the 4 open size-358 whole-coset allowed sets
of the d10 M=134705 seed (Gao blocks R1xX02 / X01xR2 fibers).

For each coset u with fiber S_u of size 358 (the 4 cosets u in R), the allowed
set A_u (size 14566) is the exact set of second-layer points compatible with all
other cosets.  Finding an independent T in C7^5[A_u] with |T| > 358 gives a
valid d10 witness of size 134705 + (|T|-358) by replacing S_u with T.

Neighbour table uses the CORRECT base-7 weights (p0*7^4 + ... + p4).
"""
import argparse
import itertools
import json
import time
from pathlib import Path
import numpy as np

R2 = Path(__file__).resolve().parent
CAMP = R2.parents[4]
R1 = CAMP / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w05"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--row", type=int, required=True)
    ap.add_argument("--seconds", type=float, default=40.0)
    ap.add_argument("--rng", type=int, default=1)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    rng = np.random.default_rng(args.rng)
    t0 = time.time()
    N = 16807
    # standard base-7 decode: digits[:,k] weight 7^(4-k)
    digits = np.zeros((N, 5), dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    for k in range(4, -1, -1):
        digits[:, k] = idx % 7
        idx //= 7
    POW = np.array([7 ** (4 - k) for k in range(5)], dtype=np.int64)
    NB = np.zeros((N, 243), dtype=np.int32)
    c = 0
    for dl in itertools.product((-1, 0, 1), repeat=5):
        NB[:, c] = (((digits + np.array(dl)) % 7) * POW).sum(axis=1)
        c += 1
    print("NB built", round(time.time() - t0, 1), flush=True)

    def enc5(p):
        return ((((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]) * 7 + p[4])

    data = np.load(R1 / "coset_allowed.npz")
    uidx = data["uidx"]; sizes = data["sizes"]; aw = data["allowed"]
    allowed_all = np.unpackbits(aw, axis=1, bitorder="little")[:, :N].astype(bool)
    row = args.row
    assert int(sizes[row]) == 358
    A = allowed_all[row]
    uenc = int(uidx[row])
    seed_doc = json.loads((CAMP / "seeds" / "d10_M134705.json").read_text())
    seedpts = [tuple(p) for p in seed_doc["points"]]
    su = [enc5(p[5:]) for p in seedpts if enc5(p[:5]) == uenc]
    assert len(su) == 358
    print("row", row, "u", uenc, "allowed", int(A.sum()), "fiber", len(su), flush=True)

    cnt = np.zeros(N, dtype=np.int16)
    S = np.zeros(N, dtype=bool)
    for v in su:
        S[v] = True
        cnt[NB[v]] += 1
    assert int(((cnt == 0) & A).sum()) == 0, "fiber not maximal in allowed"
    cur = len(su)
    best = cur
    bestset = list(su)

    def refill(S, cnt, rng):
        added = []
        while True:
            cand = np.flatnonzero(A & (cnt == 0) & (~S))
            if len(cand) == 0:
                break
            v = int(cand[rng.integers(len(cand))])
            S[v] = True
            cnt[NB[v]] += 1
            added.append(v)
        return added

    it = 0
    tstart = time.time()
    while time.time() - tstart < args.seconds:
        it += 1
        mode = it % 4
        if mode in (0, 1, 2):
            # destroy r random selected vertices
            hi = min(60, cur)
            r = int(rng.integers(2, hi + 1)) if hi >= 2 else 1
            sel = np.flatnonzero(S)
            rem = rng.choice(sel, size=min(r, cur), replace=False)
            for v in rem.tolist():
                S[v] = False
                cnt[NB[v]] -= 1
            baseS = S.copy(); basecnt = cnt.copy(); basecur = cur - len(rem)
            # 2 refill trials
            best_t = None
            for tr in range(2):
                S2 = baseS.copy(); c2 = basecnt.copy()
                added = refill(S2, c2, rng)
                newsz = basecur + len(added)
                if best_t is None or newsz > best_t[0]:
                    best_t = (newsz, S2, c2, added)
            newsz, S2, c2, added = best_t
            if newsz >= cur:
                S = S2; cnt = c2; cur = newsz
                if cur > best:
                    best = cur
                    bestset = np.flatnonzero(S).tolist()
                    print(f"row {row}: NEW BEST {best} iters {it} t={time.time()-tstart:.1f}", flush=True)
            else:
                # S/cnt are still at the post-removal base state (trials used
                # copies only); just restore the removed vertices.
                for v in rem.tolist():
                    S[v] = True
                    cnt[NB[v]] += 1
        else:
            # force-add a random non-selected vertex with small count
            free = np.flatnonzero((~S) & A)
            w = int(free[rng.integers(len(free))])
            conf = np.flatnonzero(S & np.isin(np.arange(N), NB[w], assume_unique=False))
            if len(conf) > 4 and rng.random() < 0.7:
                continue
            for v in conf.tolist():
                S[v] = False
                cnt[NB[v]] -= 1
            S[w] = True
            cnt[NB[w]] += 1
            added = refill(S, cnt, rng)
            newsz = cur - len(conf) + 1 + len(added)
            if newsz >= cur:
                cur = newsz
                if cur > best:
                    best = cur
                    bestset = np.flatnonzero(S).tolist()
                    print(f"row {row}: NEW BEST {best} (force) iters {it} t={time.time()-tstart:.1f}", flush=True)
            else:
                for v in added:
                    S[v] = False
                    cnt[NB[v]] -= 1
                S[w] = False
                cnt[NB[w]] -= 1
                for v in conf.tolist():
                    S[v] = True
                    cnt[NB[v]] += 1
    print("row", row, "done iters", it, "best", best, "seconds", round(time.time() - t0, 1), flush=True)
    # verify best set is independent in C7^5
    bs = np.array(sorted(bestset), dtype=np.int64)
    D = digits[bs]
    bad = 0
    for i in range(len(bs)):
        df = np.abs(D - D[i]); df = np.minimum(df, 7 - df)
        cnt_conf = int(np.all(df <= 1, axis=1).sum()) - 1
        bad += cnt_conf
    print("verify: size", len(bs), "conflict incidences", bad, "all allowed", bool(A[bs].all()))
    out = {"row": row, "u_idx": uenc, "seed_fiber": 358, "best": int(best),
           "gain": int(best - 358), "iters": it, "conflicts": bad,
           "selected_v_indices": [int(x) for x in bs],
           "selected_v_5d": D.tolist(),
           "seconds": time.time() - t0}
    outpath = R2 / (args.out or f"r2_refill358_row{row}.json")
    outpath.write_text(json.dumps(out, separators=(",", ":")))
    print("wrote", outpath.name)


if __name__ == "__main__":
    main()
