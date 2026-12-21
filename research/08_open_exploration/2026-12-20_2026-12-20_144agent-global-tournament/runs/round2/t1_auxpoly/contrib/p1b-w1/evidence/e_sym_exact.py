#!/usr/bin/env python3
"""Exact invariant-symmetric computation of E_p(m) used for m=4,5 in p1b-w1 Round 2.

For p=7: m=1..5 -> E=4,10,14,20,24.  For p=5: m=1..4 -> E=2,6,8,12.
(For m=1..3 the values are cross-checked against direct full-basis elimination
in ../script.py.)  Runtime: ~1s for m<=3, ~6s for p7 m=4, ~64s for p7 m=5.
This is a stored evidence script; the deliverable script.py reads its results
from ../exact_dmin_snapshot.json and does not rerun m=4,5.
"""
import itertools, sys, time
import numpy as np

def rank_mod(A, p):
    A = np.array(A, dtype=np.int64) % p
    if A.ndim == 1:
        A = A.reshape(1, -1)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        if r + 1 < rows:
            col = A[r + 1:, c].copy()
            nzr = np.nonzero(col)[0]
            if len(nzr):
                A[r + 1:][nzr] = (A[r + 1:][nzr] - col[nzr, None] * A[r]) % p
        r += 1
    return r

def basis_partitions(m, cap, D):
    out = set()
    def rec(pref, rem, last):
        if len(pref) == m:
            if sum(pref) % 2 == 0:
                out.add(tuple(sorted(pref, reverse=True)))
            return
        for e in range(min(last, cap, rem) + 1):
            rec(pref + [e], rem - e, e)
    rec([], D, min(cap, D))
    return sorted(out)

def mse(lam, x, p):
    perms = set(itertools.permutations(lam))
    s = 0
    for pi in perms:
        v = 1
        for xi, ei in zip(x, pi):
            if xi and ei:
                v = v * pow(xi, ei, p) % p
            elif ei and not xi:
                v = 0
                break
        s = (s + v) % p
    return s

def E_sym(m, p):
    cap = p - 1
    reps = [tuple(sorted(c, reverse=True)) for c in itertools.combinations_with_replacement(range(p), m)]
    def allowed(x):
        nz = set(v for v in x if v != 0)
        return nz <= {1} or nz <= {p - 1}
    bad = [x for x in reps if not allowed(x)]
    for D in range(0, m * cap + 1, 2):
        basis = basis_partitions(m, cap, D)
        if not basis:
            continue
        rows = [[mse(lam, x, p) for lam in basis] for x in bad]
        R0 = rank_mod(np.array(rows, dtype=np.int64), p) if rows else 0
        row0 = [mse(lam, tuple([0] * m), p) for lam in basis]
        R1 = rank_mod(np.array(rows + [row0], dtype=np.int64), p)
        if R1 > R0:
            return {"p": p, "m": m, "E": D, "basis_dim": len(basis),
                    "bad_orbits": len(bad), "rank_bad": R0, "rank_aug": R1}
    raise RuntimeError("not found")

if __name__ == "__main__":
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    ms = [int(x) for x in sys.argv[2:]] or (list(range(1, 6)) if p == 7 else list(range(1, 5)))
    for m in ms:
        t = time.time()
        print(E_sym(m, p), "time=%.2fs" % (time.time() - t), flush=True)
