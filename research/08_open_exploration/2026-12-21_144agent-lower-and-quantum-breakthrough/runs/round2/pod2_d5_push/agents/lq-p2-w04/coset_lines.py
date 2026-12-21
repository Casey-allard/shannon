#!/usr/bin/env python3
"""k=1 coset-quotient census in Z_7^5.

All 2801 projective lines H=<v> in F_7^5 (canonical rep: first nonzero coord =1).
Conflict set B = {-1,0,1}^5 = {0,1,6}^5 (243 vectors).
A line is valid (H cap B = {0}) iff no nonzero multiple of v lies in B.
For valid lines: pi: Z_7^5 -> F_7^4 (eliminate pivot coordinate using v),
D = pi(B), F = D minus {0}, N=2401, degree d=|F|.
Cayley graph on (Z_7)^4 with connection set F: independent sets I <-> unions of
H-cosets with M = 7|I| points in Z_7^5 that are zero-conflict.

Also computes all 2401 adjacency eigenvalues by 4D FFT and Hoffman bound
    alpha <= N*(-lam_min)/(d - lam_min)   (if lam_min<0).
"""
from __future__ import annotations

import itertools
import json
import sys
import time

import numpy as np

B = [tuple(x) for x in itertools.product((0, 1, 6), repeat=5)]


def canonical_lines():
    lines = []
    for v in itertools.product(range(7), repeat=5):
        if not any(v):
            continue
        j = next(i for i, x in enumerate(v) if x != 0)
        if v[j] != 1:
            continue
        lines.append(v)
    return lines


def quotient_map(v):
    """pi(x): eliminate coordinate j=first nonzero of v (v_j=1). returns 4-tuple."""
    j = next(i for i, x in enumerate(v) if x != 0)
    idx = [i for i in range(5) if i != j]
    vv = list(v)

    def pi(x):
        c = x[j] % 7
        y = [(x[i] - c * vv[i]) % 7 for i in range(5)]
        return tuple(y[i] for i in idx)

    return pi


def analyze_line(v):
    j = next(i for i, x in enumerate(v) if x != 0)
    # check H cap B = {0}
    ok = True
    for k in range(1, 7):
        w = tuple((k * x) % 7 for x in v)
        if all(t in (0, 1, 6) for t in w):
            ok = False
            break
    if not ok:
        return {"v": list(v), "valid": False}
    pi = quotient_map(v)
    D = set(pi(b) for b in B)
    F = sorted(x for x in D if x != (0, 0, 0, 0))
    d = len(F)
    # FFT eigenvalues
    A = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for f in F:
        A[f] = 1.0
    E = np.fft.fftn(A).real.reshape(-1)
    lam_min = float(E.min())
    lam_max_nonzero = float(np.sort(E)[-2])
    N = 2401
    hoff = N * (-lam_min) / (d - lam_min) if lam_min < 0 else float(N)
    return {"v": list(v), "valid": True, "deg": d, "lam_min": lam_min,
            "lam_max_nonzero": lam_max_nonzero, "hoffman": hoff,
            "F": [list(f) for f in F]}


if __name__ == "__main__":
    t0 = time.time()
    lines = canonical_lines()
    print("canonical lines", len(lines), flush=True)
    res = []
    for k, v in enumerate(lines):
        res.append(analyze_line(v))
        if (k + 1) % 400 == 0:
            print("done", k + 1, "valid so far", sum(1 for r in res if r["valid"]), flush=True)
    valid = [r for r in res if r["valid"]]
    print("valid lines", len(valid), "time %.1f" % (time.time() - t0))
    from collections import Counter
    cnt = Counter(r["deg"] for r in valid)
    print("degree distribution:", sorted(cnt.items()))
    # best by hoffman
    valid_sorted = sorted(valid, key=lambda r: (r["hoffman"], r["deg"]))
    print("top 25 by Hoffman bound:")
    for r in valid_sorted[:25]:
        print("v", r["v"], "deg", r["deg"], "lam_min %.3f" % r["lam_min"],
              "hoffman %.2f" % r["hoffman"])
    with open("line_stats.json", "w") as f:
        json.dump({"n_lines": len(lines), "n_valid": len(valid),
                   "degree_distribution": {str(k): v for k, v in sorted(cnt.items())},
                   "lines": res}, f)
    print("wrote line_stats.json")
