#!/usr/bin/env python3
"""Exact d=5 tools for the Round-2 high-t d5-gadget / auxiliary-X attack.

Conventions: vertices x in Z_7^5 encoded little-endian flat = sum_j x_j 7^j.
Conflict (strong product C_7^{\\boxtimes 5}): x != y and |x_j-y_j|_cyc <= 1 all j.
Every translate of {b,b+1}^5 is a 32-clique; at most one selected per clique
is equivalent to pairwise independence.
"""
from __future__ import annotations
import itertools
import numpy as np

D = 5
N = 7 ** D
SHAPE = (7,) * D
BASE = np.array([7 ** j for j in range(D)], dtype=np.int64)
DELTA = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)  # (243,5)
CLIQUE = np.array(list(itertools.product((0, 1), repeat=D)), dtype=np.int64)     # (32,5)


def coords_all():
    idx = np.arange(N, dtype=np.int64)
    c = np.empty((N, D), dtype=np.int8)
    for j in range(D):
        c[:, j] = (idx // (7 ** j)) % 7
    return c


COORDS = coords_all()


def enc(p):
    return int(np.asarray(p, dtype=np.int64) @ BASE)


def enc_batch(pts):
    return np.asarray(pts, dtype=np.int64) @ BASE


def dec(idx):
    return COORDS[int(idx)].astype(np.int64)


def boxsum_int(arr_flat):
    a = arr_flat.reshape(SHAPE).astype(np.int32)
    for ax in range(D):
        a = np.roll(a, 1, axis=ax) + a + np.roll(a, -1, axis=ax)
    return a.ravel()


def independent(pts):
    pts = np.asarray(pts, dtype=np.int64)
    if len(pts) <= 1:
        return True
    M = len(pts)
    for i in range(M - 1):
        diff = np.abs(pts[i + 1:] - pts[i])
        diff = np.minimum(diff, 7 - diff)
        if bool(np.all(diff <= 1, axis=1).any()):
            return False
    return True


def find_conflict(pts):
    pts = np.asarray(pts, dtype=np.int64)
    if len(pts) <= 1:
        return True, None
    for i in range(len(pts) - 1):
        diff = np.abs(pts[i + 1:] - pts[i])
        diff = np.minimum(diff, 7 - diff)
        bad = np.all(diff <= 1, axis=1)
        if bool(bad.any()):
            j = i + 1 + int(np.argmax(bad))
            return False, (i, j)
    return True, None


def coverage(pts):
    occ = np.zeros(N, dtype=np.int32)
    occ[enc_batch(pts)] = 1
    c = boxsum_int(occ)
    return c, occ > 0


def private_pairs(pts):
    """Return list of (r_tuple, q_tuple): q outside I, N[q] cap I = {r}."""
    pts = np.asarray(pts, dtype=np.int64)
    c, occ = coverage(pts)
    qidx = np.flatnonzero((c == 1) & (~occ))
    pairs = []
    for q in qidx:
        qc = COORDS[int(q)].astype(np.int64)
        hits = []
        for r in pts:
            diff = np.abs(r - qc)
            diff = np.minimum(diff, 7 - diff)
            if np.all(diff <= 1):
                hits.append(tuple(int(x) for x in r))
        assert len(hits) == 1
        pairs.append((hits[0], tuple(int(x) for x in qc)))
    return pairs


def pair_census(pairs, sel):
    R = [pairs[i][0] for i in sel]
    Q = [pairs[i][1] for i in sel]
    return R, Q


def state_orientations(pairs):
    """Enumerate all valid partial orientations of `pairs`.

    state_i in {0,1,2}: 0 unused; 1 => PH gets r_i, PV gets q_i;
    2 => PH gets q_i, PV gets r_i.  Returns (states array (V,t) int8,
    by_t dict t->count, selected_valid list).  Vectorised over all 3^t states.
    """
    t = len(pairs)
    R = np.array([r for r, q in pairs], dtype=np.int64)
    Q = np.array([q for r, q in pairs], dtype=np.int64)

    def conf(a, b):
        diff = np.abs(np.asarray(a) - np.asarray(b))
        diff = np.minimum(diff, 7 - diff)
        return bool(np.all(diff <= 1))

    # PH endpoint for type 1 = R_i, type 2 = Q_i; PV endpoint opposite
    PHend = {1: R, 2: Q}
    PVend = {1: Q, 2: R}
    # conflict tables per pair i<j: table[a,b] (a,b in {0,1,2}, 0=unused->False)
    # build one combined invalid table per pair: invalid[i,j][a,b]
    pairs_ij = []
    for i in range(t):
        for j in range(i + 1, t):
            tab = np.zeros((3, 3), dtype=bool)
            for a in (1, 2):
                for b in (1, 2):
                    ci_ph = conf(PHend[a][i], PHend[b][j])
                    ci_pv = conf(PVend[a][i], PVend[b][j])
                    tab[a, b] = ci_ph or ci_pv
            pairs_ij.append((i, j, tab))
    nstates = 3 ** t
    # generate all states in base-3 order
    states = np.empty((nstates, t), dtype=np.int8)
    x = np.arange(nstates, dtype=np.int64)
    for k in range(t):
        states[:, k] = (x // (3 ** k)) % 3
    valid = np.ones(nstates, dtype=bool)
    for i, j, tab in pairs_ij:
        si = states[:, i]
        sj = states[:, j]
        valid &= ~tab[si, sj]
    vstates = states[valid]
    by_t = {}
    for s in vstates:
        k = int(np.count_nonzero(s))
        by_t[k] = by_t.get(k, 0) + 1
    return vstates, by_t


def orientation_endpoints(pairs, state):
    R = [pairs[i][0] for i in range(len(pairs))]
    Q = [pairs[i][1] for i in range(len(pairs))]
    PH, PV = [], []
    for i, a in enumerate(state):
        a = int(a)
        if a == 0:
            continue
        if a == 1:
            PH.append(R[i]); PV.append(Q[i])
        else:
            PH.append(Q[i]); PV.append(R[i])
    return PH, PV


def neighbourhood_mask(pts):
    m = np.zeros(N, dtype=bool)
    if len(pts) == 0:
        return m
    ids = []
    for p in pts:
        sh = (np.asarray(p, dtype=np.int64)[None, :] + DELTA) % 7
        ids.append(enc_batch(sh))
    m[np.concatenate(ids)] = True
    return m


def gadget_stats(I, pairs, state, X):
    """Exact verification + profile of a Gao gadget (I,t,PH,PV,X)."""
    I = np.asarray(I, dtype=np.int64)
    X = np.asarray(X, dtype=np.int64)
    PH, PV = orientation_endpoints(pairs, state)
    t = len(PH)
    NPH = neighbourhood_mask(PH)
    NPV = neighbourhood_mask(PV)
    Z = NPH & NPV
    assert independent(PH) and independent(PV) and independent(X)
    assert independent(I)
    xflat = enc_batch(X)
    assert not Z[xflat].any()
    s = len(X)
    o = int(np.sum(~(NPH[xflat] | NPV[xflat])))
    h = int(np.sum(NPH[xflat] & ~NPV[xflat]))
    v = int(np.sum(NPV[xflat] & ~NPH[xflat]))
    return {"a": int(len(I)), "t": int(t), "s": int(s), "o": o, "h": h, "v": v}


def load_census_library(path):
    """Load the 21-code read-only library from prior round-1 w09 census."""
    import json
    with open(path) as f:
        d = json.load(f)
    codes = []
    for rec in d["codes"]:
        pts = np.array(rec["points"], dtype=np.int64)
        codes.append({"hash": rec["hash"], "hash12": rec["hash"][:12],
                      "t_private_pairs": rec.get("t_private_pairs"),
                      "points": pts, "sources": rec.get("sources", [])})
    return codes
