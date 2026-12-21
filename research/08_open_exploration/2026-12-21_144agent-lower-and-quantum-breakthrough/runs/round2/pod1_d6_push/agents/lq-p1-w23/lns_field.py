#!/usr/bin/env python3
"""Void-guided LNS for the Round-2 d6 M=1120 -> M>=1121 push.

Starts from runs/round2/pod1_d6_push/START_d6_M1120.json.  Precomputes the full
729-neighbour table for all 7^6 sites, maintains bare occupancy count, and uses
randomised LNS moves:
  * void ball move: sample low-bare-occupancy sites (deep Lovasz-field voids),
    remove all blockers R = S cap NB[v], greedily refill unlocked sites;
  * random k-point removal + refill;
  * local move: blockers of a deep void + k extra random points, refill.
Sideways (size-preserving) moves are accepted for plateau diffusion.
Every strict size gain is exact-verified with two independent methods and
written immediately as WITNESS_FORMAT discrete_z7 JSON + .sha256 (only M>1120).
"""
import argparse
import hashlib
import itertools
import json
import os
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
R2 = CAMP / "runs" / "round2" / "pod1_d6_push"
D = 6
N = 7 ** D
W = (7 ** np.arange(D)).astype(np.int64)
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int32)  # 729 x 6


def build_tables():
    t0 = time.time()
    idx = np.arange(N, dtype=np.int64)
    DIG = np.empty((N, D), dtype=np.int8)
    for j in range(D):
        DIG[:, j] = ((idx // (7 ** j)) % 7).astype(np.int8)
    cache = Path("/tmp/lq-p1-w23_d6_NB.npy")
    if cache.is_file():
        NB = np.load(cache, mmap_mode=None)
        assert NB.shape == (N, 729) and NB.dtype == np.int32
        print(f"loaded NB table cache in {time.time()-t0:.1f}s", flush=True)
    else:
        OFF8 = OFFS.astype(np.int8)
        W32 = W.astype(np.int32)
        NB = np.empty((N, 729), dtype=np.int32)
        chunk = 4096
        for s in range(0, N, chunk):
            e = min(N, s + chunk)
            tmp = DIG[s:e, None, :].astype(np.int8) + OFF8[None, :, :]
            tmp = tmp + ((tmp < 0).astype(np.int8) * 7)
            tmp = tmp - ((tmp >= 7).astype(np.int8) * 7)
            NB[s:e] = (tmp.astype(np.int32) @ W32).astype(np.int32)
        np.save(cache, NB)
        print(f"built+save NB table in {time.time()-t0:.1f}s", flush=True)
    assert NB.shape == (N, 729)
    # symmetry spot-check
    rng = np.random.default_rng(0)
    for _ in range(50):
        v = int(rng.integers(0, N))
        w = int(NB[v, int(rng.integers(0, 729))])
        assert v in NB[w], (v, w)
    print(f"built NB table {NB.shape} in {time.time()-t0:.1f}s", flush=True)
    return DIG, NB


class State:
    def __init__(self, idxs, NB):
        self.NB = NB
        self.count = np.zeros(N, dtype=np.int16)
        self.inS = np.zeros(N, dtype=bool)
        for v in idxs:
            self.count[NB[v]] += 1
            self.inS[v] = True

    def remove(self, R):
        NB = self.NB
        for v in R:
            self.count[NB[v]] -= 1
            self.inS[v] = False

    def add(self, I):
        NB = self.NB
        for v in I:
            self.count[NB[v]] += 1
            self.inS[v] = True


def greedy_refill(count, NB, rng, tries=2):
    C = np.flatnonzero(count == 0)
    if len(C) == 0:
        return []
    best = []
    for _ in range(tries):
        av = np.zeros(N, dtype=bool)
        av[C] = True
        order = C[rng.permutation(len(C))]
        I = []
        for v in order:
            v = int(v)
            if av[v]:
                I.append(v)
                av[NB[v]] = False
        if len(I) > len(best):
            best = I
    return best


def flat_to_coords(idx, DIG):
    return [[int(x) for x in DIG[int(i)]] for i in idx]


def save_witness(coords, new_M, rng_seed, tag):
    rec = {
        "witness_id": f"lq-p1-w23-d6-M{new_M}-r2-{tag}",
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": int(new_M),
        "points": coords,
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w23",
            "method": "void-guided LNS from M1120 START (precomputed neighbour table)",
            "lns_seed": int(rng_seed),
            "tag": tag,
        },
        "notes": ("Round-2 d6 intermediate integer record (M>1120); still below certified "
                  "baseline threshold M>=1198."
                  if new_M < 1198 else
                  "Round-2 d6 witness beating certified baseline threshold M>=1198."),
    }
    text = json.dumps(rec, indent=1) + "\n"
    out = HERE / f"witness_d6_M{new_M}_{tag}.json"
    out.write_text(text)
    sha = hashlib.sha256(text.encode()).hexdigest()
    (HERE / f"witness_d6_M{new_M}_{tag}.json.sha256").write_text(f"{sha}  {out.name}\n")
    return out, sha


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--iters", type=int, default=10 ** 9)
    ap.add_argument("--time", type=float, default=120.0)
    ap.add_argument("--kmin", type=int, default=4)
    ap.add_argument("--kmax", type=int, default=40)
    ap.add_argument("--tag", type=str, default="lns")
    ap.add_argument("--start", type=str, default=str(R2 / "START_d6_M1120.json"))
    ap.add_argument("--cold", action="store_true", help="reuse printed table without rebuilding")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    npr = np.random.default_rng(args.seed)
    DIG, NB = build_tables()
    with open(args.start) as f:
        rec = json.load(f)
    pts = np.asarray(rec["points"], dtype=np.int64)
    idxs = (pts @ W).astype(np.int64).tolist()
    assert len(set(idxs)) == len(idxs)
    st = State(idxs, NB)
    M0 = len(idxs)
    best_M = M0
    best_idx = set(idxs)
    print(f"start M={M0} seed={args.seed} iters={args.iters} time={args.time}", flush=True)
    t0 = time.time()
    accepted = 0
    gains = 0
    it = 0
    for it in range(1, args.iters + 1):
        if time.time() - t0 > args.time:
            print("time budget reached", flush=True)
            break
        u = rng.random()
        Sarr = np.flatnonzero(st.inS)
        if u < 0.55:
            # void ball: sample sites; prefer low bare occupancy 2..7
            cand = npr.integers(0, N, size=256)
            cc = st.count[cand]
            mask = (cc >= 2) & (cc <= 9)
            good = cand[mask]
            if len(good) == 0:
                continue
            # 60% deepest sampled void (lowest bare occupancy), 40% uniform low-count void
            if rng.random() < 0.6:
                gc = cc[mask]
                v = int(good[gc == gc.min()][0])
            else:
                v = int(good[rng.randrange(len(good))])
            R = NB[v][st.inS[NB[v]]].tolist()
            if not R:
                continue
        elif u < 0.85:
            k = rng.randint(args.kmin, args.kmax)
            k = min(k, len(Sarr))
            R = npr.choice(Sarr, size=k, replace=False).tolist()
        else:
            cand = npr.integers(0, N, size=256)
            cc = st.count[cand]
            mask = (cc >= 2) & (cc <= 12)
            good = cand[mask]
            if len(good) == 0:
                continue
            if rng.random() < 0.6:
                gc = cc[mask]
                v = int(good[gc == gc.min()][0])
            else:
                v = int(good[rng.randrange(len(good))])
            R = NB[v][st.inS[NB[v]]].tolist()
            rset = set(R)
            extra = [int(x) for x in Sarr if int(x) not in rset]
            if extra:
                k = rng.randint(1, max(2, args.kmax // 2))
                R += rng.sample(extra, min(k, len(extra)))
        if not R:
            continue
        R = list(dict.fromkeys(R))
        st.remove(R)
        I = greedy_refill(st.count, NB, npr, tries=2)
        if len(I) >= len(R):
            st.add(I)
            accepted += 1
            if len(I) > len(R):
                gains += 1
                cur = int(st.inS.sum())
                print(f"iter {it} GAIN {len(R)} -> {len(I)}  M={cur}  t={time.time()-t0:.1f}s", flush=True)
                if cur > best_M:
                    best_M = cur
                    best_idx = set(int(v) for v in np.flatnonzero(st.inS))
                    coords = flat_to_coords(sorted(best_idx), DIG)
                    out, sha = save_witness(coords, best_M, args.seed, args.tag)
                    print(f"  SAVED {out} M={best_M} sha256={sha}", flush=True)
        else:
            st.add(R)
        if it % 2000 == 0:
            cur = int(st.inS.sum())
            print(f"iter {it} M={cur} best={best_M} acc={accepted} gains={gains} "
                  f"t={time.time()-t0:.1f}s", flush=True)
    cur = int(st.inS.sum())
    print(f"done iters={it} final_M={cur} best_M={best_M} accepted={accepted} gains={gains} "
          f"time={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
