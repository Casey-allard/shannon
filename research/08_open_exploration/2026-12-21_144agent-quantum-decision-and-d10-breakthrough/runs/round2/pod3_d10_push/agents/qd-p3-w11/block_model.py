#!/usr/bin/env python3
"""Exact 5+5 block model of the w07 Gao binary-product seed at d=10.

The seed is the union of 7 Cartesian blocks A_i x C_i in Z7^5 x Z7^5:
    B x B, R x X0, R x XH, Q x XV, X0 x R, XH x Q, XV x R
(where Q = P_V; P_H = R).  For q=(x,y) the number of seed points in its
closed cyclic L_infinity-1 neighborhood factors exactly as
    f(q) = sum_i g_i(x) * h_i(y),
    g_i(x) = |N5(x) cap A_i|,  h_i(y) = |N5(y) cap C_i|.
All arithmetic is integer (int16/int32); no floating point.
"""
import json
import itertools
from pathlib import Path
import numpy as np

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
GADGET = PRIOR / "runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json"
SEED10 = CAMP / "seeds/d10_M134705.json"
N5 = 7 ** 5          # 16807
N10 = 7 ** 10        # 282475249

BLOCK_NAMES = ["B1xB2", "R1xX20", "PH1xX2H", "PV1xX2V",
               "X10xR2", "X1HxP2V", "X1VxP2H"]


def load_gadget():
    with open(GADGET) as fh:
        g = json.load(fh)
    return g


def make_blocks(g):
    I = [tuple(p) for p in g["I"]]
    R = [tuple(p) for p in g["R"]]
    Rs = set(R)
    B = [p for p in I if p not in Rs]
    PH = [tuple(p) for p in g["P_H"]]
    PV = [tuple(p) for p in g["P_V"]]
    X0 = [tuple(p) for p in g["X0"]]
    XH = [tuple(p) for p in g["XH"]]
    XV = [tuple(p) for p in g["XV"]]
    return [(B, B), (R, X0), (PH, XH), (PV, XV),
            (X0, R), (XH, PV), (XV, PH)]


def keys5(points):
    a = np.asarray(points, dtype=np.int64)
    if a.size == 0:
        return np.zeros(0, dtype=np.int64)
    return a[:, 0] * 7 ** 4 + a[:, 1] * 7 ** 3 + a[:, 2] * 7 ** 2 + a[:, 3] * 7 + a[:, 4]


def digits5(keys):
    ks = np.asarray(keys, dtype=np.int64)
    return np.stack([(ks // 7 ** (4 - j)) % 7 for j in range(5)], axis=-1)


def box5(points, dtype=np.int16):
    """Exact g(x) = |N5(x) cap points| over all x in Z7^5."""
    a = np.zeros(N5, dtype=np.int32)
    kk = keys5(points)
    if kk.size:
        np.add.at(a, kk, 1)
    v = a.reshape(7, 7, 7, 7, 7)
    for axis in range(5):
        vv = np.moveaxis(v, axis, 0)
        out = vv.copy()
        out[1:] += vv[:-1]
        out[:-1] += vv[1:]
        out[0] += vv[-1]
        out[-1] += vv[0]
        v = np.moveaxis(out, 0, axis)
    return v.reshape(-1).astype(dtype)


def neighbor_table():
    """N5_TABLE[z] = sorted keys of N5(z), shape (16807,243) int32."""
    ks = np.arange(N5, dtype=np.int64)
    dg = digits5(ks)                          # (16807,5)
    outs = []
    for off in itertools.product((-1, 0, 1), repeat=5):
        sh = (dg + np.array(off, dtype=np.int64)) % 7
        k = sh[:, 0] * 7 ** 4 + sh[:, 1] * 7 ** 3 + sh[:, 2] * 7 ** 2 + sh[:, 3] * 7 + sh[:, 4]
        outs.append(k)
    return np.stack(outs, axis=1).astype(np.int32)   # (16807,243)


class BlockModel:
    def __init__(self, with_f=True):
        g = load_gadget()
        self.blocks = make_blocks(g)
        self.names = BLOCK_NAMES
        self.sizes = [(len(A), len(C)) for A, C in self.blocks]
        self.g = [box5(A) for A, C in self.blocks]
        self.h = [box5(C) for A, C in self.blocks]
        self._f = None
        self._n5 = None
        if with_f:
            self._f = self.build_f()

    def build_f(self):
        f = np.zeros((N5, N5), dtype=np.int16)
        for gi, hi in zip(self.g, self.h):
            f += gi[:, None] * hi[None, :]
        return f

    @property
    def f(self):
        if self._f is None:
            self._f = self.build_f()
        return self._f

    @property
    def n5(self):
        if self._n5 is None:
            self._n5 = neighbor_table()
        return self._n5

    def neigh10_keys(self, key):
        """Flat 10D keys of N10(q) for q with flat key x*N5+y."""
        x, y = divmod(int(key), N5)
        return (self.n5[x][:, None].astype(np.int32) * N5 + self.n5[y][None, :].astype(np.int32)).ravel()

    def seed_keys(self):
        a = np.asarray(json.loads(SEED10.read_text())["points"], dtype=np.int64)
        k = np.zeros(len(a), dtype=np.int64)
        for j in range(10):
            k = k * 7 + a[:, j]
        return k

    def set_from_keys(self, keys):
        """Materialize sorted list of coordinate lists from flat keys."""
        k = np.asarray(keys, dtype=np.int64)
        pts = np.zeros((len(k), 10), dtype=np.int64)
        kk = k.copy()
        for j in range(9, -1, -1):
            pts[:, j] = kk % 7
            kk //= 7
        return pts

    def block_keys(self, idx):
        A, C = self.blocks[idx]
        ka = keys5(A)
        kc = keys5(C)
        return (ka[:, None].astype(np.int64) * N5 + kc[None, :].astype(np.int64)).ravel()

    def all_block_keys(self):
        return np.concatenate([self.block_keys(i) for i in range(len(self.blocks))])
