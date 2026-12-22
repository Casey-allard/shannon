#!/usr/bin/env python3
"""p94-w2: fast exact evaluators for n9 / n21 / n30-baseline + gauge/feasibility helpers."""
from __future__ import annotations
import sys, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import lib94 as M
import lib91 as L
import fast18 as F
import solver94 as S

U1 = L.U1
LN1U = L.LN1U
LIB = F.load_clib()
KEYS = ("R_phi", "R2", "R_J", "R_full", "Z", "Ea", "target", "C_full", "HminusL")


class EvalCode:
    def __init__(self, n, r, cache=24):
        self.n, self.r = n, r
        self.E = M.DEngine(n, r, cache=cache)
        self.count = 0

    def eval_K(self, K, order=None, return_D=False):
        D, wt = self.E.D_from_K(K)
        st = F.eval_D_c(D, wt, self.n, order=order, lib=LIB)
        st["D_size"] = int(len(D))
        self.count += 1
        if return_D:
            st["_D"] = D
            st["_wt"] = wt
        return st


class Eval9(EvalCode):
    def __init__(self, cache=24):
        super().__init__(9, 3, cache=cache)


class Eval21(EvalCode):
    def __init__(self, cache=24):
        super().__init__(21, 7, cache=cache)


def rank_mod7(K):
    return L.rank_mod7(np.asarray(K, dtype=np.int64) % 7)


def random_gauge(K, rng, ops=None):
    """Left-multiply K by a random GL(r,7) element (rowspace unchanged)."""
    K = np.asarray(K, dtype=np.int64).copy() % 7
    r = K.shape[0]
    if ops is None:
        ops = 2 * r * r
    for _ in range(ops):
        t = int(rng.integers(3))
        i, j = rng.choice(r, size=2, replace=False)
        if t == 0:
            K[[i, j]] = K[[j, i]]
        elif t == 1:
            a = int(rng.integers(1, 7))
            K[i] = (K[i] * a) % 7
        else:
            a = int(rng.integers(1, 7))
            K[i] = (K[i] + a * K[j]) % 7
    return K


def random_perm(K, rng):
    K = np.asarray(K, dtype=np.int64) % 7
    return K[:, rng.permutation(K.shape[1])]


def feasible_lists(K, max_sample=None, seed=0):
    """Per-column feasible canonical replacement vectors preserving hitting."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    C = S.all_vectors(r)
    rng = np.random.default_rng(seed)
    out = []
    for j in range(n):
        U = S.uncovered_rows(K, j, C)
        V, info = S.feasible(U, r, rng=rng, max_sample=max_sample)
        out.append((V, info))
    return out


def apply_cols(K, repl):
    """repl: dict col->vector."""
    K2 = np.asarray(K, dtype=np.int64).copy() % 7
    for j, v in repl.items():
        K2[:, j] = np.asarray(v, dtype=np.int64) % 7
    return K2


def packed_mask(v, C=None):
    """Hit mask as packed bits (little endian bytes) for vectorised OR checks."""
    K = None
    r = len(v)
    if C is None:
        C = S.all_vectors(r)
    hit = S.hit_mask(v, C)
    return np.packbits(hit, bitorder="little")


ALL = {}


def allvec(r):
    if r not in ALL:
        ALL[r] = S.all_vectors(r)
    return ALL[r]
