#!/usr/bin/env python3
"""Fast exact-integer LNS / plateau search for independent sets in Z_7^6
(conflict = all six cyclic coordinate differences in {0,1,6}).

Seeded from M1120 / M1119 / seed M1118 or any witness JSON.  Saves every new
best as WITNESS_FORMAT discrete_z7 JSON and exact-verifies it by two methods.

Usage:
 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
   d6_lns.py --start ../../common/base/witness_d6_M1120.json --seed 1 \
             --time 180 --tag w09s1
"""
import argparse
import itertools
import json
import os
import random
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D6 = 6
N = 7 ** D6
W = (7 ** np.arange(D6)).astype(np.int64)
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D6)), dtype=np.int16)  # 729 x 6
DIG = np.empty((N, D6), dtype=np.int8)
_ar = np.arange(N)
for _j in range(D6):
    DIG[:, _j] = (_ar // (7 ** _j)) % 7

_nb_cache = {}


def nbrs(v):
    arr = _nb_cache.get(v)
    if arr is not None:
        return arr
    arr = (((DIG[v].astype(np.int16) + OFFS) % 7).astype(np.int64) @ W).astype(np.int32)
    if len(_nb_cache) > 60000:
        _nb_cache.clear()
    _nb_cache[v] = arr
    return arr


def idx_to_pts(idxs):
    return DIG[np.array(list(idxs), dtype=np.int64)].astype(np.int64).tolist()


def encode_pts(pts):
    return [sum(int(p[k]) * (7 ** k) for k in range(6)) for p in pts]


def confusable_direct(p, q):
    for k in range(6):
        d = abs(p[k] - q[k]) % 7
        d = min(d, 7 - d)
        if d >= 2:
            return False
    return True


def verify_two_methods(idxs):
    idxs = sorted(int(x) for x in idxs)
    S = set(idxs)
    M = len(idxs)
    # Method (i): center bitset / box method: N[x] cap S = {x} for every x in S.
    occ = bytearray(N)
    for v in S:
        occ[v] = 1
    for v in idxs:
        hits = 0
        for q in nbrs(v):
            hits += occ[int(q)]
        if hits != 1:
            return False, ("box", v, hits), None
    # Method (ii): direct cyclic pairwise.
    pts = idx_to_pts(idxs)
    for i in range(M):
        pi = pts[i]
        for j in range(i + 1, M):
            if confusable_direct(pi, pts[j]):
                return False, ("pair", i, j), None
    return True, None, pts


def save_witness(idxs, tag, outdir, note):
    ok, info, pts = verify_two_methods(idxs)
    if not ok:
        raise RuntimeError(("verification failed", info))
    M = len(idxs)
    obj = {
        "witness_id": f"lq-p3-w09-d6-M{M}-{tag}-v1",
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": M,
        "points": [[int(x) for x in p] for p in pts],
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w09",
                   "method": "LNS/path-relinking reallocation from d6 M1120/M1119; " + note},
        "notes": "Intermediate integer record (certified baseline threshold M>=1198).",
    }
    path = os.path.join(outdir, f"witness_d6_M{M}_{tag}.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1)
    return path


def greedy_refill(cnt, rng, force=-1, tries=2):
    free = np.flatnonzero(cnt == 0)
    if len(free) == 0:
        return []
    best = []
    for t in range(tries):
        av = np.zeros(N, dtype=bool)
        av[free] = True
        I = []
        if force >= 0 and t == 0 and av[force]:
            I.append(int(force))
            av[nbrs(int(force))] = False
        order = rng.permutation(free)
        for v in order:
            v = int(v)
            if av[v]:
                I.append(v)
                av[nbrs(v)] = False
        if len(I) > len(best):
            best = I
        if tries == 1:
            break
    return best


class State:
    def __init__(self, idxs):
        self.cnt = np.zeros(N, dtype=np.int16)
        self.S = set(int(v) for v in idxs)
        for v in self.S:
            self.cnt[nbrs(v)] += 1

    def remove(self, R):
        for v in R:
            self.cnt[nbrs(v)] -= 1
            self.S.discard(v)

    def add(self, I):
        for v in I:
            self.cnt[nbrs(v)] += 1
            self.S.add(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--time", type=float, default=120.0)
    ap.add_argument("--iters", type=int, default=10 ** 9)
    ap.add_argument("--tag", default="lns")
    ap.add_argument("--outdir", default=HERE)
    ap.add_argument("--kmin", type=int, default=2)
    ap.add_argument("--kmax", type=int, default=40)
    ap.add_argument("--maxtries", type=int, default=2)
    ap.add_argument("--lossprob", type=float, default=0.02)
    args = ap.parse_args()
    with open(args.start, encoding="utf-8") as fh:
        obj = json.load(fh)
    idxs = encode_pts(obj["points"])
    assert len(set(idxs)) == len(idxs)
    rng = random.Random(args.seed)
    nprng = np.random.default_rng(args.seed)
    st = State(idxs)
    best_M = len(st.S)
    best_S = set(st.S)
    t0 = time.time()
    accepted = sideways = gains = losses = 0
    print(f"START tag={args.tag} M={best_M} seed={args.seed} time={args.time}", flush=True)

    for it in range(1, args.iters + 1):
        if it % 64 == 0 and time.time() - t0 > args.time:
            break
        u = rng.random()
        force = -1
        Sset = st.S
        if u < 0.55:
            # ball move around a low-blocker vertex
            v = -1
            for _ in range(40):
                cand = int(nprng.integers(0, N))
                c = int(st.cnt[cand])
                if 2 <= c <= 10:
                    v = cand
                    break
            if v < 0:
                continue
            nb = nbrs(v)
            R = [int(x) for x in nb if int(x) in Sset]
            if not R:
                continue
            if rng.random() < 0.55:
                force = v
        elif u < 0.86:
            k = rng.randint(args.kmin, args.kmax)
            k = min(k, len(Sset))
            if k <= 0:
                continue
            R = [int(x) for x in nprng.choice(np.fromiter(Sset, dtype=np.int64), size=k, replace=False)]
        else:
            # local move: blockers of low-count v + extra random
            v = -1
            for _ in range(30):
                cand = int(nprng.integers(0, N))
                c = int(st.cnt[cand])
                if 2 <= c <= 12:
                    v = cand
                    break
            if v < 0:
                continue
            R = [int(x) for x in nbrs(v) if int(x) in Sset]
            # add a few random extras
            extra = list(Sset - set(R))
            if extra:
                kk = min(rng.randint(1, max(2, args.kmax // 2)), len(extra))
                R += rng.sample(extra, kk)
        R = list(dict.fromkeys(R))
        if not R:
            continue
        rlen = len(R)
        st.remove(R)
        tries = args.maxtries if rng.random() < 0.3 else 1
        I = greedy_refill(st.cnt, nprng, force=force, tries=tries)
        ilen = len(I)
        if ilen >= rlen:
            st.add(I)
            accepted += 1
            if ilen > rlen:
                gains += 1
                cur = len(st.S)
                if cur > best_M:
                    best_M = cur
                    best_S = set(st.S)
                    path = save_witness(best_S, args.tag, args.outdir, "new best in LNS")
                    print(f"iter {it} GAIN {rlen}->{ilen} M={cur} t={time.time()-t0:.1f}s saved={os.path.basename(path)}", flush=True)
                elif it % 20 == 0:
                    print(f"iter {it} gain {rlen}->{ilen} M={cur} (equal best) t={time.time()-t0:.1f}s", flush=True)
            else:
                sideways += 1
        else:
            # accept a small loss occasionally (kick), otherwise rollback
            if ilen == rlen - 1 and rng.random() < args.lossprob:
                st.add(I)
                losses += 1
            else:
                st.add(R)
        if it % 500 == 0:
            print(f"iter {it} M={len(st.S)} best={best_M} acc={accepted} side={sideways} gain={gains} loss={losses} t={time.time()-t0:.1f}s", flush=True)
    print(f"DONE tag={args.tag} iters={it} best_M={best_M} acc={accepted} side={sideways} gain={gains} loss={losses} time={time.time()-t0:.1f}s", flush=True)
    # always save final best with tag best if improved over start
    if best_M > len(idxs):
        save_witness(best_S, args.tag, args.outdir, "final best in LNS")


if __name__ == "__main__":
    main()
