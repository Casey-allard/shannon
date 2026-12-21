#!/usr/bin/env python3
"""Basic structural exploration for d=10 RS / coset-partition seat.

Loads d5 M=367 seed and d10 M=134705 seed, computes:
 - difference set I-I and the set of shifts d for which I and I+d are
   cross-independent (i.e. d avoids (I-I)+{-1,0,1}^5);
 - fiber decomposition of the d10 seed by first block / second block;
 - line/slice structure of I.
Run with pinned python, CUDA hidden:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error explore_basic.py
"""
import json
import itertools

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
C = ROOT + "/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
W = C + "/runs/round1/pod3_lower_bound/agents/qd-p3-w04"


def load_d5():
    with open(C + "/seeds/d5_M367.txt") as f:
        toks = [int(x) for x in f.read().split()]
    assert len(toks) == 367 * 5, len(toks)
    return [tuple(toks[i:i + 5]) for i in range(0, len(toks), 5)]


def load_d10():
    with open(C + "/seeds/d10_M134705.json") as f:
        w = json.load(f)
    return [tuple(p) for p in w["points"]]


def enc5(v):
    r = 0
    for x in v:
        r = r * 7 + x
    return r


def main():
    I = load_d5()
    print("d5 seed size", len(I))
    Iset = set(I)
    # d5 basic check: independent?
    def conf(a, b):
        for i in range(len(a)):
            d = (a[i] - b[i]) % 7
            if d > 3:
                d = 7 - d
            if d > 1:
                return False
        return True

    # difference set I-I via convolution
    import numpy as np
    arr = np.zeros(7 ** 5, dtype=np.int64)
    for v in I:
        arr[enc5(v)] += 1
    # compute autocorrelation via FFT on cyclic group Z7^5 (use multidim fft)
    A = arr.reshape((7,) * 5)
    F = np.fft.fftn(A)
    corr = np.fft.ifftn(F * np.conj(F)).real
    corr = np.rint(corr).astype(np.int64)
    print("autocorr total", corr.sum(), "should be", len(I) ** 2)
    print("I-I distinct vectors", int((corr > 0).sum()), "of", 7 ** 5)
    # box B = {-1,0,1}^5 ; compute box sum of corr to see if I-I+B covers all
    B = list(itertools.product((-1, 0, 1), repeat=5))
    # total multiplicity-weighted: does for each d, (I-I) intersect d+B?
    cover = np.zeros(7 ** 5, dtype=np.int64)
    for b in B:
        cover += np.roll(corr.reshape((7,) * 5).flatten() if False else corr.reshape(-1), 0)
    # do it on tensor
    T = corr.reshape((7,) * 5)
    cov = np.zeros((7,) * 5, dtype=np.int64)
    for sh in B:
        cov += np.roll(T, sh, axis=(0, 1, 2, 3, 4))
    flat = cov.reshape(-1)
    print("shift cover counts: zero-count shifts =", int((flat == 0).sum()))
    # shifts d such that (I+d) cross-independent from I:  for all x,y in I, x-y-d notin B?
    # cross-confusable pair (x, y+d) iff x-(y+d) in B.  Need none: no x,y in I with x-y-d in B
    # i.e. no c in I-I with c-d in B  <=> d notin (I-I)+B.
    good = np.where(flat == 0)[0]
    print("good shift count", len(good))
    if len(good):
        dec = []
        for g in good:
            v = []
            x = int(g)
            for _ in range(5):
                v.append(x % 7)
                x //= 7
            dec.append(tuple(reversed(v)))
        print("first good shifts (decoded big-endian?)", dec[:20])
        # decode consistent with enc5: last coordinate is least significant
        goodd = []
        for g in good:
            x = int(g)
            v = [0] * 5
            for j in range(4, -1, -1):
                v[j] = x % 7
                x //= 7
            goodd.append(tuple(v))
        print("good shifts BE", goodd[:30])

    # check d10 seed fibers by first 5 and second 5
    D = load_d10()
    print("d10 seed", len(D))
    from collections import Counter
    first = Counter(p[:5] for p in D)
    second = Counter(p[5:] for p in D)
    print("distinct first blocks", len(first), "size histogram", Counter(first.values()))
    print("distinct second blocks", len(second), "size histogram", Counter(second.values()))
    print("I set first-coordinate subset of first blocks?", set(first) == Iset)
    print("second blocks equal I?", set(second) == Iset)
    # check d10 contains product I x I?
    prod = set((a + b) for a in I for b in I)
    Dset = set(D)
    print("D size", len(Dset), "product size", len(prod), "product within D", prod <= Dset,
          "extra", len(Dset - prod))
    # what are the extra 16 points
    extra = sorted(Dset - prod)
    print("extra count:", len(extra), "first 3:", extra[:3])


if __name__ == "__main__":
    main()
