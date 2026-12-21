#!/usr/bin/env python3
"""Local conventions/utilities for qd-p2-w15 (SDP/moment feasibility bounds).

Writes nothing outside the caller's directory.  No float-only claim is made.
"""
from __future__ import annotations

import os
import sys

import numpy as np

# Read-only prior common definitions (VERT, M, verify_ensemble, ...)
PRIOR_COMMON = (
    "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
    "runs/round2/pod4_lower_round2/common"
)
if PRIOR_COMMON not in sys.path:
    sys.path.insert(0, PRIOR_COMMON)
import c7sq  # noqa: E402

N = 7
NV = 49
VERT = c7sq.VERT
M = c7sq.M


def cdist(a, b):
    d = abs((a - b) % 7)
    return min(d, 7 - d)


def orb_of(u, v):
    du = VERT[u]
    dv = VERT[v]
    a = cdist(du[0], dv[0])
    b = cdist(du[1], dv[1])
    return tuple(sorted((a, b)))


ORBITS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
CONF_ORBITS = {(0, 0), (0, 1), (1, 1)}
orb_index = {o: k for k, o in enumerate(ORBITS)}
PAIR_ORB = np.zeros((NV, NV), dtype=int)
for u in range(NV):
    for v in range(NV):
        PAIR_ORB[u, v] = orb_index[orb_of(u, v)]
ORB_COUNTS = np.array([int((PAIR_ORB == k).sum()) for k in range(10)], dtype=int)
assert ORB_COUNTS.sum() == NV * NV
for u in range(NV):
    for v in range(NV):
        assert (M[u, v] > 0) == (ORBITS[PAIR_ORB[u, v]] in CONF_ORBITS)


def mat_from_orbits(vals):
    vals = np.asarray(vals, dtype=float)
    return vals[PAIR_ORB]


def orbit_of_matrix(A):
    """Average a real symmetric matrix over its orbit classes (returns 10 values)."""
    A = np.asarray(A, dtype=float)
    out = np.zeros(10)
    for k in range(10):
        mask = PAIR_ORB == k
        out[k] = A[mask].mean()
    return out


def herr(x):
    return float(np.max(np.abs(x - x.conj().T))) if x.size else 0.0


def min_eig(x):
    h = 0.5 * (x + x.conj().T)
    return float(np.linalg.eigvalsh(h)[0])


# ---- Weyl-Heisenberg operators on C^7 (clock Z, shift X), ZX = w XZ ----
def weyl_ops():
    w = np.exp(2j * np.pi / 7.0)
    X = np.zeros((7, 7), dtype=complex)
    for j in range(7):
        X[(j + 1) % 7, j] = 1.0
    Z = np.diag([w ** j for j in range(7)]).astype(complex)
    ZX = Z @ X
    XZ = X @ Z
    assert np.max(np.abs(ZX - w * XZ)) < 1e-12
    U = {}
    for a in range(7):
        for b in range(7):
            U[(a, b)] = (np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b))
    # group law check up to phase irrelevant for conjugation; unitaries are unitary
    for g, Ug in U.items():
        assert np.max(np.abs(Ug.conj().T @ Ug - np.eye(7))) < 1e-12
    return U


WEYL = weyl_ops()

# Closed neighbourhood of (0,0) in C7 strong C7: {-1,0,1}^2 mod 7
NEIGH0 = [(a % 7, b % 7) for a in (-1, 0, 1) for b in (-1, 0, 1)]
assert len(NEIGH0) == 9
