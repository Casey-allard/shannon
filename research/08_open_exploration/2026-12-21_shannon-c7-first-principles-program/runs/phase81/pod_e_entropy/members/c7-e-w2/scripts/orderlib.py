#!/usr/bin/env python3
"""Generic exact order evaluator for signed kernels D under coordinate
permutations (n independent). Reuses tensor_lib/n21_lib phi and weights.

D symbols: mod-7 digits {0,1,6}; mapped to ternary digits {0,1,2}.
Represents phi contribution / R2 / R_J / R_full exactly as in n21_lib.
"""
from __future__ import annotations
import math
import numpy as np
import tensor_lib as TL

U1 = TL.u1
LN1U = TL.ln1u


def phi_fast(C):
    import n21_lib
    return n21_lib.phi_fast(C)


class OrderModel:
    def __init__(self, D, wt, n=None):
        self.D = np.asarray(D, dtype=np.int64)
        if n is None:
            n = self.D.shape[1]
        self.n = int(n)
        self.wt = np.asarray(wt, dtype=np.int64)
        self.w = U1 ** self.wt.astype(np.float64)
        self.Z = float(self.w.sum())
        self.r = self.w / self.Z
        self.m = len(self.r)
        self.Ea = float(np.sum(self.r * self.wt))
        self.target = self.Ea * LN1U
        self.C_full = float(np.sum(self.r * self.r))
        # ternary digits 0,1,2
        if np.any(self.D < 0):
            dig = (self.D + 1).astype(np.int64)
        else:
            dig = np.where(self.D == 6, 2, self.D).astype(np.int64)
        assert np.all((dig >= 0) & (dig <= 2))
        self.dig = dig
        self._cols = [np.ascontiguousarray(self.dig[:, c]) for c in range(self.n)]

    def rphi_levels(self, perm):
        """Return (R_phi, R2, array phi[d], array neg[d], array EC[d])."""
        phi = np.empty(self.n)
        neg = np.empty(self.n)
        EC = np.empty(self.n)
        labels = np.zeros(self.m, dtype=np.int64)
        masses = np.array([float(self.r.sum())])
        for d, c in enumerate(perm):
            dig = self._cols[int(c)]
            comp = labels * 3 + dig
            g = len(masses)
            # group masses by child: key = comp (range 3*g)
            cm = np.bincount(comp, weights=self.r, minlength=3 * g)
            ss = (cm * cm).sum() / 1.0
            # per-parent sumsq: reshape (g,3)
            c2 = cm.reshape(g, 3)
            ss_par = (c2 * c2).sum(axis=1)
            C = ss_par / (masses * masses)
            phi[d] = float(np.sum(masses * phi_fast(C)))
            neg[d] = float(np.sum(masses * (-np.log(C))))
            EC[d] = float(np.sum(masses * C))
            nz = np.flatnonzero(cm > 0)
            newm = cm[nz]
            mp = np.full(3 * g, -1, dtype=np.int64)
            mp[nz] = np.arange(len(nz), dtype=np.int64)
            labels = mp[comp]
            masses = newm
        Rphi = float(phi.sum() - self.target)
        R2 = float(neg.sum() - self.target)
        RJ = float(-np.log(EC).sum() - self.target)
        Rfull = float(-math.log(self.C_full) - self.target)
        return {"R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
                "phi": phi, "neg": neg, "EC": EC}

    def rphi(self, perm):
        return self.rphi_levels(perm)["R_phi"]


def digits_from_D(D):
    return np.where(np.asarray(D) == 6, 2, np.asarray(D)).astype(np.int64)


def product_D(Da, wta, Db, wtb):
    """Cartesian product D = Da x Db with concatenated rows/weights."""
    ma = len(Da)
    mb = len(Db)
    na = Da.shape[1]
    nb = Db.shape[1]
    D = np.empty((ma * mb, na + nb), dtype=D6_DTYPE)
    wt = np.empty(ma * mb, dtype=np.int16)
    ib = np.arange(mb)
    for ia in range(ma):
        sl = slice(ia * mb, (ia + 1) * mb)
        D[sl, :na] = Da[ia]
        D[sl, na:] = Db
        wt[sl] = int(wta[ia]) + wtb.astype(np.int16)
    return D, wt


try:
    D6_DTYPE = np.int8
except Exception:
    D6_DTYPE = np.int8
