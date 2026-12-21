"""Symmetry-reduced Parrilo level-1 (K1) copositive SDP for W_s^{tensor n}-mJ.

Verification of the derivation (all finite n):
  M copositive <= K1 certificate: there exist PSD matrices H_i and nonnegative
  c_{ijk} (only distinct triples) with
    (sum_i y_i)(sum_{a,b} M_ab y_a y_b)
      = sum_i y_i (y^T H_i y) + sum_{i<j<k} c_{ijk} y_i y_j y_k.
  The nonnegative c are eliminated (set to zero: any residual on a distinct
  triple is required >=0).  Translation invariance sets H_i[j,k]=H_0[j-i,k-i];
  H_0 is symmetric PSD and invariant under the signed-permutation point group.
  For n=2 this gives 181 H-orbit variables (matching Stage-30 receipt).  For
  n=3 it gives 1536 H-orbit variables.
"""
import itertools
import numpy as np
import scipy.sparse as sp

def state_tuples(n):
    N = 7 ** n
    return [tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n)) for idx in range(N)]

def index_of(n):
    N = 7 ** n
    d = {}
    for i, w in enumerate(state_tuples(n)):
        d[w] = i
    return d

def add_state(n, a, b):
    # a,b are integer state indices; componentwise mod 7 addition
    return int(_ADD[n][a, b])

_ADD = {}
def build_add(n):
    N = 7 ** n
    ws = state_tuples(n)
    idx = {w: i for i, w in enumerate(ws)}
    A = np.zeros((N, N), dtype=np.int64)
    for i, x in enumerate(ws):
        for j, y in enumerate(ws):
            A[i, j] = idx[tuple((x[t] + y[t]) % 7 for t in range(n))]
    _ADD[n] = A
    return A

def sub_state(n, a, b):
    # a-b
    return int(_ADD[n][a, _NEG[n][b]])

_NEG = {}
def build_neg(n):
    N = 7 ** n
    ws = state_tuples(n)
    idx = {w: i for i, w in enumerate(ws)}
    NEG = np.zeros(N, dtype=np.int64)
    for i, x in enumerate(ws):
        NEG[i] = idx[tuple((-v) % 7 for v in x)]
    _NEG[n] = NEG
    return NEG

def point_group_perms(n):
    N = 7 ** n
    ws = state_tuples(n)
    idx = {w: i for i, w in enumerate(ws)}
    perms = []
    for perm in itertools.permutations(range(n)):
        for signs in itertools.product((1, -1), repeat=n):
            p = np.zeros(N, dtype=np.int64)
            for i, x in enumerate(ws):
                y = tuple((signs[k] * x[perm[k]]) % 7 for k in range(n))
                p[i] = idx[y]
            perms.append(p)
    return np.array(perms)   # (|G|, N)

def orbit_maps(n, verbose=False):
    """Returns (orb_pair, K_h, d_orb, K_d, trip_orb_map, valid_trip_mask, K_tr, perms, wdata)."""
    N = 7 ** n
    if n not in _ADD: build_add(n); build_neg(n)
    perms = point_group_perms(n)
    # ---- H unordered-pair orbits: key = a*N+b with a<=b ----
    U = np.repeat(np.arange(N), N).reshape(N, N)
    V = np.broadcast_to(np.arange(N), (N, N)).copy()
    best = np.full((N, N), N * N + 1, dtype=np.int64)
    for p in perms:
        A = p[U]; B = p[V]
        a = np.minimum(A, B); b = np.maximum(A, B)
        key = a * N + b
        np.minimum(best, key, out=best)
    keys = np.unique(best.ravel())
    kmap = {int(k): i for i, k in enumerate(keys)}
    orb_pair = np.vectorize(kmap.get)(best).astype(np.int64)
    Kh = len(keys)
    # ---- d orbits (nonzero d) under point group ----
    # canonical of single state orbit
    bestd = np.arange(N, dtype=np.int64)
    for p in perms:
        np.minimum(bestd, p, out=bestd)  # p acts on state indices; bestd is min image
    # actually p maps index->image; for each d, min_p p[d]
    bestds = np.full(N, N, dtype=np.int64)
    for p in perms:
        np.minimum(bestds, p, out=bestds)
    dkeys = np.unique(bestds)
    dmap = {int(k): i for i, k in enumerate(dkeys)}
    d_orb = np.vectorize(dmap.get)(bestds).astype(np.int64)
    Kd = len(dkeys)
    # ---- ordered-pair orbits for triples ----
    # d1 as row, d2 as col
    best2 = np.full((N, N), N * N + 1, dtype=np.int64)
    for p in perms:
        A = p[U]; B = p[V]
        key = A * N + B
        np.minimum(best2, key, out=best2)
    zero = 0
    valid = (U != zero) & (V != zero) & (U != V)
    keys2 = np.unique(best2[valid])
    kmap2 = {int(k): i for i, k in enumerate(keys2)}
    # map only valid entries; invalid -> -1
    trip_idx = np.full((N, N), -1, dtype=np.int64)
    vals = best2[valid]
    trip_idx[valid] = [kmap2[int(v)] for v in vals]
    Ktr = len(keys2)
    if verbose:
        print("n=%d N=%d |G|=%d Kh=%d Kd=%d Ktr=%d" % (n, N, len(perms), Kh, Kd, Ktr))
    return {"n": n, "N": N, "perms": perms, "orb_pair": orb_pair, "Kh": Kh,
            "d_orb": d_orb, "Kd": Kd, "trip_idx": trip_idx, "Ktr": Ktr,
            "valid": valid}

def w_vector(n, s):
    N = 7 ** n
    ws = state_tuples(n)
    w = np.zeros(N, dtype=float)
    for i, x in enumerate(ws):
        if all(v in (0, 1, 6) for v in x):
            a = sum(1 for v in x if v != 0)
            w[i] = s ** a
        else:
            w[i] = 0.0
    return w

def build_k1_constraints(n, s, maps):
    """Return sparse-ish dense arrays A (nrows x (Kh+1)) and b such that
    A @ [m, h_0..h_{Kh-1}] + b >= 0.  Variable column 0 is m."""
    N = maps["N"]; Kh = maps["Kh"]; orb = maps["orb_pair"]; tr = maps["trip_idx"]
    w = w_vector(n, s)
    rows = []; consts = []
    # (0) y_i^3: 1 - m - H(0,0) >=0
    row = np.zeros(Kh + 1); row[0] = -1.0; row[1 + orb[0, 0]] -= 1.0
    rows.append(row); consts.append(1.0)
    # (1) d orbits: one representative per d orbit
    seen = set()
    for d in range(1, N):
        ko = int(maps["d_orb"][d])
        if ko in seen: continue
        seen.add(ko)
        # use orbit canonical representative? any d in orbit works since constraint invariant
        row = np.zeros(Kh + 1); row[0] = -3.0
        row[1 + orb[0, d]] -= 2.0
        row[1 + orb[d, d]] -= 1.0
        rows.append(row); consts.append(1.0 + 2.0 * w[d])
    # (2) distinct triples: one per trip orbit
    # precompute d2-d1 via add/sub
    add = _ADD[n]; neg = _NEG[n]
    done = np.zeros(maps["Ktr"], dtype=bool)
    for d1 in range(N):
        if d1 == 0: continue
        for d2 in range(N):
            if d2 == 0 or d2 == d1: continue
            ko = int(tr[d1, d2])
            if ko < 0 or done[ko]: continue
            done[ko] = True
            d3 = int(add[d2, neg[d1]])  # d2 - d1
            # H terms: H(d1,d2) + H(-d1,d3) + H(-d2,-d3)
            md1 = int(neg[d1]); md2 = int(neg[d2]); md3 = int(neg[d3])
            row = np.zeros(Kh + 1); row[0] = -3.0
            row[1 + orb[d1, d2]] -= 1.0
            row[1 + orb[md1, d3]] -= 1.0
            row[1 + orb[md2, md3]] -= 1.0
            rows.append(row); consts.append(w[d1] + w[d2] + w[d3])
    A = np.vstack(rows); b = np.array(consts)
    return A, b

def orbit_indicator_vectors(n, maps):
    """Sparse matrix B_full of shape (N*N, Kh) with B_full[u*N+v, orb[u,v]]=1."""
    N = maps["N"]; orb = maps["orb_pair"]; Kh = maps["Kh"]
    rows = np.arange(N * N, dtype=np.int64)
    cols = orb.reshape(-1)
    data = np.ones(N * N, dtype=float)
    return sp.csr_matrix((data, (rows, cols)), shape=(N * N, Kh))
