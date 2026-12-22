#!/usr/bin/env python3
r"""p74_order.py -- fast exact order evaluator / search for the n21 D7317
signed kernel D (and general D, wt) under coordinate permutations.

Key facts used (all exact):
  * For a coordinate order perm, R_phi = sum_{d=1..21} Ephi[d-1] - target,
    where Ephi[d-1] is the contribution of the partition at depth d-1
    (sets of rows sharing the first d-1 coordinates) refined by the d-th
    coordinate.
  * The partition at depth d depends only on the SET of the first d
    coordinates (not their internal order).  Hence R_phi(perm) =
    sum_{d=0..20} f(S_d, p_d) with S_d the prefix set, a path cost on the
    Boolean lattice; adjacent transpositions change exactly 2 terms.
  * Fast evaluator: start from depth-21 nodes (individual rows if all keys
    distinct) and aggregate parent masses bottom-up with reduceat; skip
    levels with no merges (C=1 -> phi=0).  ~10x faster than scalar code.
"""
from __future__ import annotations
import math
import numpy as np

import n21_lib as L

N = 21
POW7 = (7 ** np.arange(N - 1, -1, -1)).astype(np.int64)
# DIVD[d] = 7**(N-d) for child depth d in 1..N, DIVD[0] unused
DIVD = [0] + [int(7 ** (N - d)) for d in range(1, N + 1)]


class FastOrder:
    def __init__(self, D, wt):
        self.D = np.asarray(D, dtype=np.int64)
        self.wt = np.asarray(wt)
        w = L.U_POW[self.wt.astype(np.int64)]
        self.Z = float(w.sum())
        self.r = w / self.Z
        self.Ea = float(np.sum(self.r * self.wt))
        self.target = self.Ea * L.LN1U
        self.m = int(len(self.r))
        self.dig = self.D  # 0..6 symbols
        # per-coordinate value digits as int64 for key updates
        self._digits = [np.ascontiguousarray(self.D[:, c]) for c in range(N)]

    def keys_from_perm(self, perm):
        return self.D[:, np.asarray(perm, dtype=np.int64)] @ POW7

    def ephi_levels(self, keys):
        """Return (ephi_total, per-level array of length 21)."""
        order = np.argsort(keys, kind="stable")
        ks = keys[order]
        wk = self.r[order]
        ids = ks
        masses = wk
        levels = np.zeros(N)
        for d in range(N, 0, -1):
            pid = ids // 7
            ln = len(pid)
            b = np.empty(ln, dtype=bool)
            b[0] = True
            b[1:] = pid[1:] != pid[:-1]
            st = np.flatnonzero(b)
            if len(st) == ln:
                # no merges: every parent has exactly one child (C=1)
                levels[d - 1] = 0.0
                ids = pid
            else:
                gm = np.add.reduceat(masses, st)
                ss = np.add.reduceat(masses * masses, st)
                C = ss / (gm * gm)
                mask = C < 1.0 - 1e-15
                if mask.any():
                    levels[d - 1] = float(np.sum(gm[mask] * L.phi_fast(C[mask])))
                ids = pid[st]
                masses = gm
        return float(levels.sum()), levels

    def rphi_levels(self, perm):
        return self.ephi_levels(self.keys_from_perm(perm))

    def rphi(self, perm):
        return self.rphi_levels(perm)[0] - self.target

    def rphi_keys(self, keys):
        return self.ephi_levels(keys)[0] - self.target

    def ephi_at_depth(self, keys, d):
        """Exact Ephi[d-1] contribution for child depth d in 1..N."""
        cc = keys // DIVD[d]
        u, inv = np.unique(cc, return_inverse=True)
        cw = np.bincount(inv, weights=self.r)
        pid = u // 7
        b = np.empty(len(pid), dtype=bool)
        b[0] = True
        b[1:] = pid[1:] != pid[:-1]
        st = np.flatnonzero(b)
        if len(st) == len(pid):
            return 0.0
        gm = np.add.reduceat(cw, st)
        ss = np.add.reduceat(cw * cw, st)
        C = ss / (gm * gm)
        mask = C < 1.0 - 1e-15
        if not mask.any():
            return 0.0
        return float(np.sum(gm[mask] * L.phi_fast(C[mask])))

    # ---------------- chain / subset functions ----------------
    def partition(self, S):
        """Dense partition labels + masses of rows grouped by coordinate set S."""
        S = list(S)
        m = self.m
        if not S or len(S) == 0:
            return np.zeros(m, dtype=np.int32), np.array([float(self.r.sum())])
        labels = np.zeros(m, dtype=np.int64)
        # combine via unique on product using sequential refinement
        # start from first coordinate
        lab = self.D[:, S[0]].astype(np.int64).copy()
        u, inv = np.unique(lab, return_inverse=True)
        # dense labels
        labels = inv.astype(np.int64)
        g = len(u)
        for c in S[1:]:
            comp = labels * 7 + self.D[:, c]
            u, inv = np.unique(comp, return_inverse=True)
            labels = inv.astype(np.int64)
            g = len(u)
        masses = np.bincount(labels, weights=self.r)
        return labels.astype(np.int32), masses

    def expand(self, labels, masses, c):
        """Refine a partition state by adding coordinate c.

        Returns (add_cost, new_labels, new_masses, terminal)."""
        g = len(masses)
        comp = labels.astype(np.int64) * 7 + self.D[:, c]
        cm = np.bincount(comp, weights=self.r, minlength=7 * g)
        cm2 = cm.reshape(g, 7)
        ss = (cm2 * cm2).sum(axis=1)
        C = ss / (masses * masses)
        mask = C < 1.0 - 1e-15
        add = float(np.sum(masses[mask] * L.phi_fast(C[mask]))) if mask.any() else 0.0
        nz = np.flatnonzero(cm > 0)
        new_masses = cm[nz]
        mp = np.full(7 * g, -1, dtype=np.int32)
        mp[nz] = np.arange(len(nz), dtype=np.int32)
        new_labels = mp[comp]
        terminal = len(nz) == self.m
        return add, new_labels, new_masses, terminal

    def rphi_chain(self, perm):
        labels = np.zeros(self.m, dtype=np.int32)
        masses = np.array([float(self.r.sum())])
        total = 0.0
        for c in perm:
            add, labels, masses, term = self.expand(labels, masses, int(c))
            total += add
        return total - self.target

    def subset_cost(self, labels, masses, c):
        """f(S,c) = Ephi[|S|] contribution; exact.  Returns (add, terminal)."""
        add, _, nm, term = self.expand(labels, masses, c)
        return add, term
