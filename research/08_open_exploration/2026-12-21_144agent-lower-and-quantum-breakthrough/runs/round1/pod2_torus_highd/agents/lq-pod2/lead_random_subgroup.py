#!/usr/bin/env python3
"""Lead random search over finite subgroups R <= (Z/M)^d of order M.

Any such R gives a lattice torus packing with M points x = 7 r / (2M) in
(R/(7/2)Z)^d.  Zero-conflict iff for every nonzero r in R:
    max_i min(r_i, M - r_i) >= ceil(2M/7).
Subgroups are sampled prime-power by prime-power using random GL_d(Z/p^e)
conjugates of diagonal invariant-factor subgroups.
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def factorize(M):
    fac = {}
    x = M
    p = 2
    while p * p <= x:
        while x % p == 0:
            fac[p] = fac.get(p, 0) + 1
            x //= p
        p += 1
    if x > 1:
        fac[x] = fac.get(x, 0) + 1
    return fac


def partitions(n):
    out = []
    def rec(rem, mx, cur):
        if rem == 0:
            out.append(tuple(cur))
            return
        for a in range(min(rem, mx), 0, -1):
            rec(rem - a, a, cur + [a])
    rec(n, n, [])
    return out


def random_GL(d, pe, rng):
    """Random U in GL_d(Z/pe) via row operations on identity (numpy int64)."""
    U = np.eye(d, dtype=np.int64)
    # random row additions
    for _ in range(2 * d * d + 4):
        i = int(rng.integers(d))
        j = int(rng.integers(d - 1))
        if j >= i:
            j += 1
        c = int(rng.integers(pe))
        U[i] = (U[i] + c * U[j]) % pe
    # random row scaling by a unit
    for i in range(d):
        while True:
            u = int(rng.integers(1, pe))
            if np.gcd(u, pe) == 1:
                U[i] = (U[i] * u) % pe
                break
    return U


def sample_R_generators(M, d, rng):
    """Return list of generators g (int64 arrays length d) of a random
    subgroup R <= (Z/M)^d of order M (product over prime powers)."""
    fac = factorize(M)
    gens = []
    for p, e in fac.items():
        pe = p ** e
        # random invariant-factor type: partition of e, padded with zeros
        parts = partitions(e)
        # bias toward cyclic and (e-1,1) etc: uniform over partitions
        part = parts[int(rng.integers(len(parts)))]
        U = random_GL(d, pe, rng)
        for idx, a in enumerate(part):
            if idx >= d:
                break
            col = U[:, idx].copy()
            g = (col * (p ** (e - a))) % pe
            # embed into Z/M by CRT multiplier M/pe
            gg = (g * (M // pe)) % M
            gens.append(gg.astype(np.int64))
    return gens


def subgroup_elements_from_gens(M, d, gens):
    arr = np.zeros((1, d), dtype=np.int64)
    import math
    for g in gens:
        gm = int(M)
        for v in g.tolist():
            gm = math.gcd(gm, int(v))
        order = M // gm
        if order <= 1:
            continue
        t = np.arange(order, dtype=np.int64)[:, None]
        new = (arr[:, None, :] + (t * g[None, :])[None, :, :]).reshape(-1, d) % M
        arr = np.unique(new, axis=0)
    return arr


def check_R(R, M, D):
    cyc = np.minimum(R, M - R)
    mx = cyc.max(axis=1)
    mx[0] = M
    return int(mx.min())


def save_witness(M, d, R, min_cyc, tag="lead"):
    from fractions import Fraction
    D = (2 * M + 6) // 7
    # order points deterministically
    pts = sorted([tuple(int(v) for v in row) for row in R if any(int(v) for v in row)])
    out = {
        "witness_id": f"pod2-torus-d{d}-M{M}-{tag}-v1",
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": M,
        "points": [[str(Fraction(7 * r, 2 * M)) for r in row] for row in pts],
        "source": {"pod": "pod2_torus_highd", "agent": "lq-pod2",
                   "method": "exact subgroup lattice search R <= (Z/M)^d of order M"},
        "notes": f"subgroup R of order {M}; min cyc_M = {min_cyc} >= D={D}; x=7r/(2M)",
    }
    p = HERE / f"witness_torus_d{d}_M{M}.json"
    p.write_text(json.dumps(out))
    return p


def search(d, Ms, max_seconds_per_M=30.0, seed=0, verbose=True):
    rng = np.random.default_rng(seed)
    out = []
    for M in Ms:
        fac = factorize(M)
        D = (2 * M + 6) // 7
        t0 = time.time()
        best = (-1, None, None)
        n = 0
        hit = None
        while time.time() - t0 < max_seconds_per_M:
            for _ in range(20):
                gens = sample_R_generators(M, d, rng)
                R = subgroup_elements_from_gens(M, d, gens)
                n += 1
                if len(R) != M:
                    continue
                mn = check_R(R, M, D)
                if mn > best[0]:
                    best = (mn, R, gens)
                    if verbose:
                        print(f"  d={d} M={M} n={n} new best min_cyc={mn} need {D}", flush=True)
                if mn >= D:
                    hit = (mn, R, gens)
                    break
            if hit:
                break
        if hit:
            mn, R, gens = hit
            p = save_witness(M, d, R, mn)
            res = {"ok": True, "M": M, "d": d, "min_cyc": mn, "D": D,
                   "samples": n, "seconds": time.time() - t0, "witness": str(p),
                   "gens": [g.tolist() for g in gens], "factor": fac}
        else:
            res = {"ok": False, "M": M, "d": d, "best_min_cyc": best[0], "D": D,
                   "samples": n, "seconds": time.time() - t0, "factor": fac}
        out.append(res)
        print(json.dumps(res), flush=True)
    (HERE / f"lead_random_d{d}_{Ms[0]}_{Ms[-1]}.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    d = int(sys.argv[1])
    lo = int(sys.argv[2])
    hi = int(sys.argv[3])
    secs = float(sys.argv[4]) if len(sys.argv) > 4 else 15.0
    # only non-squarefree handled here too; but skip numbers whose all factorizations
    Ms = list(range(lo, hi + 1))
    search(d, Ms, max_seconds_per_M=secs)
