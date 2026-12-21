#!/usr/bin/env python3
"""Shared exact-arithmetic helpers for the C5-catalyst lift computations.

All claims are exact integer checks; numpy is used only as an exact integer
container (int16/int64 arithmetic, no floating point).
"""
import itertools
import json
import numpy as np

POW7 = {d: np.array([7 ** i for i in range(d)], dtype=np.int64) for d in range(0, 17)}
NEIGH_DELTAS = {}


def close7(a, b):
    """cyclic distance mod 7 is <= 1"""
    x = (a - b) % 7
    return x <= 1 or x >= 6


def close5(a, b):
    x = (a - b) % 5
    return x <= 1 or x >= 4


def c5_adj(a, b):
    return a != b and close5(a, b)


def deltas3(d):
    if d not in NEIGH_DELTAS:
        NEIGH_DELTAS[d] = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)
    return NEIGH_DELTAS[d]


def encode(points, d):
    """points: iterable of length-d integers -> linear index in [0,7^d) (base 7, coordinate 0 least significant)"""
    a = np.asarray(points, dtype=np.int64).reshape(-1, d)
    return a @ POW7[d]


def independent_bitset(points, d, chunk=64):
    """Method (i): exact closed-neighborhood membership count in a packed 7^d
    boolean bitset (byte array).  For an independent set, every point's closed
    neighbourhood (3^d points, including itself) contains exactly itself."""
    pts = np.asarray(points, dtype=np.int64).reshape(-1, d)
    m = len(pts)
    if m == 0:
        return {"ok": True, "M": 0, "max_neighbour_count": 0}
    sel = np.zeros(7 ** d, dtype=np.uint8)
    sel[encode(pts, d)] = 1
    assert int(sel.sum()) == m, "duplicate points"
    dl = deltas3(d)
    pw = POW7[d]
    bad = 0
    maxc = 0
    for s in range(0, m, chunk):
        block = pts[s:s + chunk]
        nb = (block[:, None, :] + dl[None, :, :]) % 7
        idx = nb @ pw
        counts = sel[idx].sum(axis=1)
        maxc = max(maxc, int(counts.max()))
        bad += int((counts != 1).sum())
    return {"ok": bad == 0, "M": m, "violations": bad, "max_neighbour_count": maxc}


def independent_direct(points, d, chunk=48):
    """Method (ii): direct cyclic-coordinate Chebyshev loop, vectorised in
    exact int16.  A pair conflicts iff every coordinate cyclic distance <= 1."""
    pts = np.asarray(points, dtype=np.int16).reshape(-1, d)
    m = len(pts)
    bad = 0
    for s in range(0, m, chunk):
        A = pts[s:s + chunk]
        diff = np.abs(A[:, None, :] - pts[None, :, :])
        cd = np.minimum(diff, 7 - diff)
        close = (cd <= 1).all(axis=2)
        bad += int(close.sum())
    bad -= m  # remove self pairs (distance 0)
    return {"ok": bad == 0, "M": m, "conflicts": bad}


def pairwise_conflict_count(points, d, chunk=48, same_set=True):
    """exact count of conflicting unordered pairs (or cross pairs if not same_set)."""
    pts = np.asarray(points, dtype=np.int16).reshape(-1, d)
    return independent_direct(pts, d, chunk) if same_set else None


def separate_direct(A, B, d, chunk=64):
    """exact check that no a in A, b in B are close in every coordinate."""
    A = np.asarray(A, dtype=np.int16).reshape(-1, d)
    B = np.asarray(B, dtype=np.int16).reshape(-1, d)
    if len(A) == 0 or len(B) == 0:
        return {"ok": True, "pairs": 0, "conflicts": 0}
    bad = 0
    for s in range(0, len(A), chunk):
        a = A[s:s + chunk]
        diff = np.abs(a[:, None, :] - B[None, :, :])
        cd = np.minimum(diff, 7 - diff)
        close = (cd <= 1).all(axis=2)
        bad += int(close.sum())
    return {"ok": bad == 0, "pairs": len(A) * len(B), "conflicts": bad}


def check_c5_independent(F, d, sep_edges=None):
    """F: dict x->list of (d-dim) points, independent set in C5 x C7^d.
    Returns list of per-fiber checks and adjacent-pair separation checks."""
    out = {"fiber_independent": {}, "edge_separation": {}}
    ok = True
    for x in sorted(F):
        r = independent_direct(F[x], d)
        out["fiber_independent"][str(x)] = r
        ok = ok and r["ok"]
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)] if sep_edges is None else sep_edges
    for (x, y) in edges:
        if x in F and y in F:
            r = separate_direct(F[x], F[y], d)
            out["edge_separation"][f"{x}-{y}"] = r
            ok = ok and r["ok"]
    out["ok"] = ok
    return out


def is_anti_automorphism_c5(tau):
    """tau: dict or list length 5 on Z5. True iff tau is a bijection and maps
    C5 edges exactly to non-edges (i.e. an isomorphism C5 -> complement C5)."""
    t = [tau[x] for x in range(5)] if not isinstance(tau, dict) else [tau[x] for x in range(5)]
    if sorted(t) != [0, 1, 2, 3, 4]:
        return False
    for x in range(5):
        for y in range(5):
            if x == y:
                continue
            adj = (x - y) % 5 in (1, 4)
            # non-edge in complement = adjacent in C5
            if adj == (close5(t[x], t[y])):
                return False
    return True


def tau_affine(c, b):
    return {x: (c * x + b) % 5 for x in range(5)}


def materialize_lift(F, G, tau, d, k):
    """S = union_x F[x] x G[tau(x)]  subset Z7^(d+k)."""
    out = []
    for x in range(5):
        tx = tau[x]
        for u in F[x]:
            for v in G[tx]:
                out.append(tuple(u) + tuple(v))
    return out


def lift_size(F, G, tau):
    return sum(len(F[x]) * len(G[tau[x]]) for x in range(5))


def beats_baseline(M, D):
    """exact integer inequality M*10^(16D) > 32588407547461085^D"""
    return M * (10 ** (16 * D)) > 32588407547461085 ** D


def root_float(M, D):
    return M ** (1.0 / D)


if __name__ == "__main__":
    # tiny self-tests
    assert independent_direct([(0, 0), (2, 2)], 2)["ok"]
    assert not independent_direct([(0, 0), (1, 1)], 2)["ok"]
    assert independent_bitset([(0, 0), (2, 2)], 2)["ok"]
    assert not independent_bitset([(0, 0), (1, 1)], 2)["ok"]
    assert is_anti_automorphism_c5(tau_affine(2, 0))
    assert is_anti_automorphism_c5(tau_affine(3, 4))
    assert not is_anti_automorphism_c5(tau_affine(1, 0))
    print("c5lib self-tests ok")
