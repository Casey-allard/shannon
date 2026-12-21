#!/usr/bin/env python3
"""Fast exact conflict-count engine for LNS/tabu on d=5 Z7^5 packings."""
import json, sys, time
from pathlib import Path
import numpy as np
import conf_core as C

N = 7 ** 5
# NBR[v] = enc((v + b) mod 7), b in {-1,0,1}^5  (243 neighbors incl self)
def build_nbr():
    nbr = np.zeros((N, C.NB, 2), dtype=np.int16) if False else None
    out = np.zeros((N, 243), dtype=np.int16)
    for k, b in enumerate(C.B_OFFSETS_MOD):
        out[:, k] = C.enc((C.ALL_COORDS + b) % 7).astype(np.int16)
    return out

_NBR = None
def get_nbr():
    global _NBR
    if _NBR is None:
        _NBR = build_nbr()
    return _NBR


def counts_of(S_encs, NBR=None):
    if NBR is None: NBR = get_nbr()
    S_encs = np.asarray(S_encs, dtype=np.int64)
    return np.bincount(NBR[S_encs].ravel().astype(np.int64), minlength=N).astype(np.int16)


def fill_greedy(counts, rng, mode="impact", max_add=None):
    """Add zero-conflict vertices until maximal. Returns list added.
    mode impact: pick candidate minimizing number of currently-zero candidates it blocks."""
    NBR = get_nbr()
    added = []
    while True:
        cand = np.nonzero(counts == 0)[0]
        if len(cand) == 0:
            break
        if mode == "random" or len(cand) == 1:
            v = int(cand[rng.integers(len(cand))])
        else:
            # impact = count of zero-count vertices in NBR[v]
            nb = NBR[cand]                       # m x 243
            imp = (counts[nb] == 0).sum(axis=1)
            mn = imp.min()
            best = cand[imp == mn]
            v = int(best[rng.integers(len(best))])
        counts[NBR[v]] += 1
        added.append(v)
        if max_add is not None and len(added) >= max_add:
            break
    return added


def lns_iters(seed_encs, iters, seed=1, rmin=1, rmax=24, mode="impact", log_every=500):
    NBR = get_nbr()
    rng = np.random.default_rng(seed)
    best = np.array(seed_encs, dtype=np.int64)
    best_size = len(best)
    state = best.copy()
    hist = {}
    t0 = time.time()
    for it in range(iters):
        r = int(rng.integers(rmin, rmax + 1))
        r = min(r, len(state))
        S = state.copy()
        counts = counts_of(S, NBR)
        rem_idx = rng.choice(len(S), size=r, replace=False)
        removed = S[rem_idx]
        keep = np.ones(len(S), dtype=bool); keep[rem_idx] = False
        S = S[keep]
        # subtract neighborhood contributions of removed
        for v in removed:
            counts[NBR[int(v)]] -= 1
        add = fill_greedy(counts, rng, mode=mode)
        Snew = np.concatenate([S, np.array(add, dtype=np.int64)])
        size = len(Snew)
        hist[size] = hist.get(size, 0) + 1
        if size > best_size:
            best_size = size; best = Snew.copy()
            print(json.dumps({"it": it, "best_size": best_size, "r": r,
                              "elapsed": round(time.time()-t0, 1)}), flush=True)
            if best_size >= 368:
                return best, best_size, hist, it
        if size >= len(state):
            state = Snew
        else:
            state = best
        if log_every and it % log_every == 0:
            print(json.dumps({"it": it, "best": best_size, "state": len(state),
                              "rate": round((it+1)/(time.time()-t0+1e-9), 1)}), flush=True)
    return best, best_size, hist, iters


if __name__ == "__main__":
    iters = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rmax = int(sys.argv[3]) if len(sys.argv) > 3 else 24
    mode = sys.argv[4] if len(sys.argv) > 4 else "impact"
    S = C.load_seed()
    Se = C.enc(S)
    best, bs, hist, done = lns_iters(Se, iters, seed=seed, rmax=rmax, mode=mode,
                                     log_every=max(1, iters // 10))
    print("FINAL best", bs, "hist", dict(sorted(hist.items(), reverse=True)), "done", done)
    np.save(f"lns_best_seed{seed}.npy", best)
