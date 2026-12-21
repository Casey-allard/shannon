#!/usr/bin/env python3
"""Exact exhaustive enumeration of cyclic-lattice packings in d=3.

Enumerates all sublattices B of Z^3 of index M in row HNF:
    [[a,b,c],[0,d,e],[0,0,f]],  a*d*f = M, 0<=b<d, 0<=c<f, 0<=e<f.
The order-M subgroup R = adj(B) Z^3 mod M gives centers x = 7*r/(2M).
Packing condition: for every nonzero r in R,
    max_i min(r_i, M - r_i) * 7 >= 2M.

Uses only integer arithmetic.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def divisors(n):
    small, large = [], []
    i = 1
    while i * i <= n:
        if n % i == 0:
            small.append(i)
            if i != n // i:
                large.append(n // i)
        i += 1
    return small + large[::-1]


def subgroup_from_cols(cols, M, d):
    """Generate subgroup of (Z/M)^d from columns; returns frozenset of tuples."""
    S = {tuple([0] * d)}
    for col in cols:
        col = tuple(x % M for x in col)
        # order of col
        g = M
        for x in col:
            g = math.gcd(g, x)
        order = M // g
        if order == 1:
            continue
        newS = set()
        for v in S:
            cur = v
            for _ in range(order):
                newS.add(cur)
                cur = tuple((cur[k] + col[k]) % M for k in range(d))
        S = newS
        if len(S) > M:
            # cannot happen for a genuine index-M sublattice lattice image
            break
    return S


def check_R(R, M, d, t):
    """Return (ok, worst_minmax) where worst is min over nonzero r of max_i cyc(r_i)."""
    worst = M
    for r in R:
        if not any(r):
            continue
        mx = 0
        for x in r:
            c = x if x <= M - x else M - x
            if c > mx:
                mx = c
        if mx < worst:
            worst = mx
        if 7 * mx < 2 * M:
            return False, mx
    return True, (0 if M == 1 else worst)


def enumerate_M(M, verbose=False):
    """Return list of all winning HNF parameter tuples (a,b,c,d,e,f)."""
    t2 = 2 * M
    wins = []
    total = 0
    for a in divisors(M):
        if M % a:
            continue
        rest = M // a
        for dd in divisors(rest):
            f = rest // dd
            for b in range(dd):
                for c in range(f):
                    for e in range(f):
                        total += 1
                        # adj(B) columns:
                        # col1 = (d*f, 0, 0)
                        # col2 = (-b*f, a*f, 0)
                        # col3 = (b*e - c*d, -a*e, a*d)
                        cols = [
                            (dd * f, 0, 0),
                            (-b * f, a * f, 0),
                            (b * e - c * dd, -a * e, a * dd),
                        ]
                        # quick necessary check: each generator itself must be allowed
                        # (or zero)
                        good = True
                        for col in cols:
                            mx = 0
                            for x in col:
                                xx = x % M
                                cc = xx if xx <= M - xx else M - xx
                                if cc > mx:
                                    mx = cc
                            if mx and 7 * mx < t2:
                                good = False
                                break
                        if not good:
                            continue
                        R = subgroup_from_cols(cols, M, 3)
                        if len(R) != M:
                            # should not happen; report
                            print(f"WARN M={M} subgroup size {len(R)} != M for {(a,b,c,dd,e,f)}")
                            continue
                        ok, worst = check_R(R, M, 3, 0)
                        if ok and (M == 1 or 7 * worst >= t2):
                            wins.append((a, b, c, dd, e, f))
    if verbose:
        print(f"M={M}: examined {total} HNF lattices, {len(wins)} packings", flush=True)
    return wins, total


def main():
    Ms = [int(x) for x in sys.argv[1:]]
    if not Ms:
        Ms = list(range(42, 0, -1))
    out = {}
    for M in Ms:
        t0 = time.time()
        wins, total = enumerate_M(M, verbose=True)
        out[str(M)] = {
            "M": M,
            "total_hnf": total,
            "num_packings": len(wins),
            "elapsed_s": round(time.time() - t0, 3),
            "examples": [list(w) for w in wins[:20]],
        }
    path = HERE / "d3_enum_results.json"
    path.write_text(json.dumps(out, indent=1))
    print("wrote", path)


if __name__ == "__main__":
    main()
