#!/usr/bin/env python3
"""Compressed 5D-prefix / 1D-tail representation of Z_7^6 codes.

Every subset I of Z_7^6 is written as p -> T_p with p=(x1..x5) in Z_7^5
and T_p subset of Z_7 (tail coordinate x0).  Validity is:
  (a) each T_p is an independent set in C7 (no two distinct tails adjacent);
  (b) for distinct close p,q in Z_7^5, no t in T_p, u in T_q with
      t-u in {-1,0,1} mod 7 (closed adjacency incl. equality).
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))
D5N = 7 ** 5
FULL7 = (1 << 7) - 1

# closed neighborhood bitmask of each tail value in C7
NB = [0] * 7
for _t in range(7):
    m = 0
    for _d in (-1, 0, 1):
        m |= 1 << ((_t + _d) % 7)
    NB[_t] = m

# all independent sets of C7 (including empty), as 7-bit masks
INDEP7 = [0]
for _m in range(1, 1 << 7):
    ok = True
    for _i in range(7):
        if (_m >> _i) & 1 and (_m >> ((_i + 1) % 7)) & 1:
            ok = False
            break
    if ok:
        INDEP7.append(_m)
INDEP7.sort(key=lambda m: -m.bit_count())
MAXINDEP_SIZE = max(m.bit_count() for m in INDEP7)

SHAPE5 = (7, 7, 7, 7, 7)
OFFS5 = [(da, db, dc, dd, de) for da in (-1, 0, 1) for db in (-1, 0, 1)
         for dc in (-1, 0, 1) for dd in (-1, 0, 1) for de in (-1, 0, 1)
         if (da, db, dc, dd, de) != (0, 0, 0, 0, 0)]
POWERS5 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)


def encode_prefix(p):
    v = 0
    for x in p:
        v = v * 7 + x
    return v


def decode_prefix(v):
    out = []
    for _ in range(5):
        out.append(v % 7)
        v //= 7
    return tuple(reversed(out))


def load_start_state():
    with open(START, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    state = {}
    for p in pts:
        v = encode_prefix(p[1:])
        state[v] = state.get(v, 0) | (1 << p[0])
    return state, pts, obj


def state_to_U(state):
    U = np.zeros(D5N, dtype=np.int64)
    for p, mask in state.items():
        u = 0
        m = mask
        while m:
            lb = m & -m
            t = lb.bit_length() - 1
            m ^= lb
            u |= NB[t]
        U[p] = u
    return U


def state_to_points(state):
    pts = []
    for p in sorted(state):
        pc = decode_prefix(p)
        m = state[p]
        while m:
            lb = m & -m
            t = lb.bit_length() - 1
            m ^= lb
            pts.append((t,) + pc)
    return pts


def state_size(state):
    return sum(m.bit_count() for m in state.values())


def forbidden_masks(U):
    grid = U.reshape(SHAPE5)
    F = np.zeros(D5N, dtype=np.int64)
    for off in OFFS5:
        sh = grid
        for ax, d in enumerate(off):
            if d:
                sh = np.roll(sh, d, axis=ax)
        F |= sh.reshape(-1)
    return F


def max_independent_allowed(allowed):
    """Largest independent set of C7 contained in the 7-bit `allowed` mask."""
    for m in INDEP7:
        if m & ~allowed == 0:
            return m.bit_count(), m
    return 0, 0


def verify_points(pts, d=6):
    if len(set(pts)) != len(pts):
        return False, "duplicates"
    arr = np.array(pts, dtype=np.int16)
    if arr.shape[1] != d or arr.min() < 0 or arr.max() > 6:
        return False, "bad coordinate range"
    N = len(pts)
    for start in range(0, N, 256):
        blk = arr[start:start + 256]
        diff = np.abs(blk[:, None, :] - arr[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        bad = np.all(diff <= 1, axis=2)
        for i in range(blk.shape[0]):
            bad[i, start + i] = False
        if bad.any():
            return False, "conflict in chunk %d" % start
    return True, "ok"
