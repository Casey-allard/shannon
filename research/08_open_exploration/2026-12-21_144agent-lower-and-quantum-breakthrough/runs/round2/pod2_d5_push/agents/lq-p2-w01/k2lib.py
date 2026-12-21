#!/usr/bin/env python3
"""Shared helpers for the k=2 linear-quotient coset search (lq-p2-w01, Round 2)."""
from __future__ import annotations
import numpy as np

# B = {-1,0,1}^5 (243 vectors), zero first, integer values in {0,1,6} mod 7
_B = np.stack(np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int16)] * 5), indexing="ij"),
              axis=-1).reshape(-1, 5)
_zi = int(np.nonzero((_B == 0).all(axis=1))[0][0])
if _zi != 0:
    _B[[0, _zi]] = _B[[_zi, 0]]
assert (_B[0] == 0).all() and len(_B) == 243
BX = (_B % 7).astype(np.int16)
BX0, BX1, BX2, BX3, BX4 = [BX[:, k] for k in range(5)]
N_H = 7 ** 6  # 117,649 pivot-(0,1) planes


def digits3(codes):
    c = np.atleast_1d(np.asarray(codes, dtype=np.int64))
    return np.stack([c % 7, (c // 7) % 7, (c // 49) % 7], axis=1).astype(np.int16)


def RREF_from_code(c):
    """Return (a, b) RREF parameters for H code c = a_code*343 + b_code."""
    c = int(c)
    a = digits3(c // 343)[0].astype(int).tolist()
    b = digits3(c % 343)[0].astype(int).tolist()
    return a, b


def parity_check(a, b):
    """3x5 parity-check P (over Z, entries 0..6) with kernel H, rows:
    [-a0,-b0,1,0,0], [-a1,-b1,0,1,0], [-a2,-b2,0,0,1]."""
    P = np.zeros((3, 5), dtype=np.int64)
    for j in range(3):
        P[j, 0] = (-a[j]) % 7
        P[j, 1] = (-b[j]) % 7
        P[j, 2 + j] = 1
    return P


def plane_basis(a, b):
    """Two integer vectors (in [0,6]^5) spanning H."""
    r1 = [1, 0, a[0] % 7, a[1] % 7, a[2] % 7]
    r2 = [0, 1, b[0] % 7, b[1] % 7, b[2] % 7]
    return r1, r2


def codes_for_H_batch(idx):
    """For a batch of plane codes idx (int64 array), compute image codes of
    the 243 box vectors under pi (shape (n,243), int16 in 0..342) and the
    feasibility flag (no nonzero box vector maps to 0)."""
    n = len(idx)
    A = digits3(idx // 343)
    Bb = digits3(idx % 343)
    Y0 = (BX2[None, :] - A[:, 0:1] * BX0[None, :] - Bb[:, 0:1] * BX1[None, :]) % 7
    Y1 = (BX3[None, :] - A[:, 1:2] * BX0[None, :] - Bb[:, 1:2] * BX1[None, :]) % 7
    Y2 = (BX4[None, :] - A[:, 2:3] * BX0[None, :] - Bb[:, 2:3] * BX1[None, :]) % 7
    codes = (Y0 + 7 * Y1 + 49 * Y2).astype(np.int16)
    feas = (codes[:, 1:] != 0).all(axis=1)
    return codes, feas


MAXDEG = 228


def Fpad_from_codes(codes, feas):
    """Packed forbidden-difference lists for feasible rows of codes.
    Returns (Fpad (m,MAXDEG) int16 padded with 0, sizes (m,), rows_sel)."""
    rows_sel = np.nonzero(feas)[0]
    cc = codes[rows_sel]
    m = len(rows_sel)
    mem = np.zeros((m, 343), dtype=bool)
    mem[np.arange(m)[:, None], cc] = True
    mem[:, 0] = False
    counts = mem.sum(axis=1)
    assert counts.max() <= MAXDEG and counts.min() >= 1
    Fpad = np.zeros((m, MAXDEG), dtype=np.int16)
    r_idx, c_idx = np.nonzero(mem)
    offs = np.concatenate([[0], np.cumsum(counts)])
    within = np.arange(len(r_idx)) - np.repeat(offs[:-1], counts)
    Fpad[r_idx, within] = c_idx.astype(np.int16)
    return Fpad, counts.astype(np.int32), rows_sel


def make_add_table():
    """ADD[v,w] = code of (digits(v)+digits(w)) mod 7 in F7^3."""
    codes = np.arange(343, dtype=np.int64)
    D = np.stack([codes % 7, (codes // 7) % 7, (codes // 49) % 7], axis=1).astype(np.int16)
    s = (D[:, None, :] + D[None, :, :]) % 7
    ADD = (s[:, :, 0] + 7 * s[:, :, 1] + 49 * s[:, :, 2]).astype(np.int16)
    return ADD


ADD = make_add_table()


def greedy_batch(Fpad, order, ADD=ADD):
    """Greedy MIS on a batch of Cayley graphs.  Fpad (n,MAXDEG) padded with 0;
    order: int16 array of 343 vertices.  Returns chosen-sets as list of arrays
    plus sizes.  Padded 0 acts as 'add v itself' (harmless)."""
    n = Fpad.shape[0]
    maxd = Fpad.shape[1]
    banned = np.zeros((n, 343), dtype=bool)
    chosen_sets = []
    chosen_count = np.zeros(n, dtype=np.int32)
    # We record chosen vertices per row through a list of (v, rows) events
    events = []
    for v in order:
        sel = ~banned[:, v]
        rows = np.nonzero(sel)[0]
        if len(rows) == 0:
            continue
        chosen_count[rows] += 1
        events.append((int(v), rows))
        # ban neighbors: v + f
        nb = ADD[v][Fpad[rows]]  # (m, maxd)
        banned[rows[:, None], nb] = True
    # reconstruct sets: map each chosen event
    sets = [[] for _ in range(n)]
    for v, rows in events:
        for r in rows:
            sets[int(r)].append(v)
    return sets, chosen_count


if __name__ == "__main__":
    idx = np.array([0, 1, 343, 117648], dtype=np.int64)
    codes, feas = codes_for_H_batch(idx)
    print("feas", feas, codes.shape)
    Fpad, counts, rows = Fpad_from_codes(codes, feas)
    print("counts", counts, "Fpad shape", Fpad.shape)
    print("ADD check", ADD[0, 5], ADD[1, 6], ADD[10, 20])
