"""Heuristic max independent set on F7 quotient Cayley graphs (gauge-reduced torus).
Uses max-degree greedy driven by group FFT convolution and LNS / plateau search.
"""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from f7quot import *

def fft_convolve_bad(qg, allowed):
    """For each v, count u in allowed with (v-u) in S (bad neighbours)."""
    m = qg.m; n = qg.n
    A = allowed.astype(np.float64).reshape((7,)*m)
    K = qg.S_bool.astype(np.float64).reshape((7,)*m)
    # S is symmetric, so convolution == correlation
    out = np.fft.ifftn(np.fft.fftn(A) * np.fft.fftn(K)).real
    return out.reshape(-1)

def greedy_maxdeg(qg, rng=None, T0=None, noise=0.0, allowed0=None):
    n = qg.n
    allowed = np.ones(n, dtype=bool) if allowed0 is None else allowed0.copy()
    T = list(T0) if T0 is not None else []
    for t in T:
        # restrict allowed to compatible with t, excluding t itself
        td = qg.digits[t]
        idx = ((qg.digits - td) % 7) @ qg.powers
        allowed &= ~qg.S_bool[idx]
        allowed[idx == 0] = False
    while True:
        cnt = int(allowed.sum())
        if cnt == 0:
            break
        bad = fft_convolve_bad(qg, allowed)
        score = bad + (rng.normal(0, noise * max(1.0, np.sqrt(qg.n)), size=n) if (rng is not None and noise > 0) else 0.0)
        score = np.where(allowed, score, np.inf)
        v = int(np.argmin(score))
        T.append(v)
        td = qg.digits[v]
        idx = ((qg.digits - td) % 7) @ qg.powers
        allowed &= ~qg.S_bool[idx]
        allowed[idx == 0] = False
    return T

def lns_search(qg, rng, T_init=None, seconds=20.0, max_drop=5, verbose=False):
    t0 = time.time()
    if T_init is None:
        T = greedy_maxdeg(qg, rng, noise=0.05)
    else:
        T = list(T_init)
    best = list(T)
    it = 0
    while time.time() - t0 < seconds:
        it += 1
        cur = list(best if rng.random() < 0.7 else T)
        r = int(rng.integers(1, max_drop + 1))
        r = min(r, len(cur))
        drop_idx = rng.choice(len(cur), size=r, replace=False)
        T2 = [cur[i] for i in range(len(cur)) if i not in set(drop_idx.tolist())]
        Tnew = greedy_maxdeg(qg, rng, T0=T2, noise=0.03)
        if len(Tnew) > len(T) or (len(Tnew) == len(T)):
            T = Tnew
        if len(Tnew) > len(best):
            best = list(Tnew)
            if verbose:
                print(f"  iter {it} best {len(best)} time {time.time()-t0:.1f}s", flush=True)
    return best, it

if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 7)
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')
    A = np.load(os.path.join(outdir,'bestA_k4.npy'))
    qg = QuotientGraph(A)
    print("A", A.tolist(), "n", qg.n, "|S|", len(qg.S), flush=True)
    T = greedy_maxdeg(qg, rng)
    print("maxdeg greedy:", len(T), flush=True)
    T2,it = lns_search(qg, rng, T_init=T, seconds=20.0, max_drop=4, verbose=True)
    print("after LNS 20s:", len(T2), "iters", it, flush=True)
    np.save(os.path.join(outdir,'T_best_lns.npy'), np.array(T2,dtype=np.int64))
