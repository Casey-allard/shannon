#!/usr/bin/env python3
"""Clean independent anatomy/bitmask library for the canonical-PS d=10
M=134753 witness (qd-p3-w19, Round 2).

Conventions (self-contained, exact integer arithmetic):
  Z7^5 point p = (p0,...,p4) -> integer index sum_k p_k * 7^k (little endian).
  d10 point = (x0..x4, y0..y4); first-layer coset c = enc(x), fibre J_c = {enc(y)}.
  N(J) = closed confusability neighbourhood union in C7^5 (all p+{-1,0,1}^5).
  A coset d is adjacent to c iff d-c in {-1,0,1}^5 (cyclic), d != c.
  allowed(c) = Z7^5 \\ union_{d adjacent to c, d used} N(J_d).
  A single coset can be refilled with ANY independent set inside allowed(c)
  without affecting any other coset.

The earlier round-1 bug (wrong 1-D mask on a 2-D string) is avoided entirely:
neighbourhood unions are assembled as explicit Python-int 16807-bit masks from
a freshly built bool array per fibre; allowed(c) = FULL ^ union.
"""
from __future__ import annotations

import itertools
import json

import numpy as np

N = 16807
POW = np.array([7 ** k for k in range(5)], dtype=np.int64)
POWL = [7 ** k for k in range(5)]
OFF5 = list(itertools.product((-1, 0, 1), repeat=5))
OFF5_NONZERO = [o for o in OFF5 if o != (0, 0, 0, 0, 0)]
FULL = (1 << N) - 1

_DIGITS = None
_SHIFT = None


def enc(p):
    return int(sum(int(p[k]) * POWL[k] for k in range(5)))


def dec(i):
    return tuple(int((i // POWL[k]) % 7) for k in range(5))


def _build_shift():
    global _DIGITS, _SHIFT
    if _SHIFT is not None:
        return _DIGITS, _SHIFT
    _DIGITS = np.stack([(np.arange(N) // (7 ** k)) % 7 for k in range(5)], axis=-1).astype(np.int64)
    _SHIFT = np.zeros((len(OFF5), N), dtype=np.int32)
    for oi, o in enumerate(OFF5):
        sd = (_DIGITS + np.array(o)) % 7
        _SHIFT[oi] = (sd * POW).sum(axis=1).astype(np.int32)
    return _DIGITS, _SHIFT


def load_witness_arrays(path):
    with open(path) as f:
        doc = json.load(f)
    pts = np.array(doc["points"], dtype=np.int64)
    return doc, pts


def build_anatomy(pts):
    """Return dict with fib, Nmask, allowed_int, allowed_size, deg, nbrs."""
    digits, SHIFT = _build_shift()
    c_idx = (pts[:, :5] * POW).sum(axis=1)
    y_idx = (pts[:, 5:] * POW).sum(axis=1)
    fib = {}
    for ci, yi in zip(c_idx.tolist(), y_idx.tolist()):
        fib.setdefault(ci, []).append(yi)
    used = set(fib)
    # neighbourhood masks of each used fibre as Python ints
    Nmask = {}
    for c, ys in fib.items():
        m = np.zeros(N, dtype=np.uint8)
        ya = np.array(ys, dtype=np.int64)
        for oi in range(len(OFF5)):
            m[SHIFT[oi][ya]] = 1
        packed = np.packbits(m, bitorder="little")
        assert len(packed) == (N + 7) // 8
        Nmask[c] = int.from_bytes(packed.tobytes(), "little")
    # adjacency and allowed
    allowed_int = {}
    allowed_size = {}
    deg = {}
    nbrs = {}
    nb_sizes = {}
    for c in used:
        cd = dec(c)
        nb = []
        for o in OFF5_NONZERO:
            cc = tuple((cd[k] + o[k]) % 7 for k in range(5))
            ci = enc(cc)
            if ci in used:
                nb.append(ci)
        nbrs[c] = nb
        deg[c] = len(nb)
        nb_sizes[c] = tuple(sorted(len(fib[x]) for x in nb))
        union = 0
        for x in nb:
            union |= Nmask[x]
        al = FULL ^ union
        allowed_int[c] = al
        allowed_size[c] = al.bit_count()
    return {
        "fib": fib, "used": used, "Nmask": Nmask,
        "allowed_int": allowed_int, "allowed_size": allowed_size,
        "deg": deg, "nbrs": nbrs, "nb_sizes": nb_sizes,
    }


def bits_to_indices(mask_int):
    b = np.unpackbits(np.frombuffer(mask_int.to_bytes((N + 7) // 8, "little"), dtype=np.uint8),
                      bitorder="little")[:N]
    return np.flatnonzero(b).astype(np.int64)


def indices_to_bool(ids):
    a = np.zeros(N, dtype=bool)
    a[np.fromiter(ids, dtype=np.int64)] = True
    return a
