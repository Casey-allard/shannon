#!/usr/bin/env python3
"""Fast vectorized prefix-trie evaluator for fixed D (used for order / subspace search)."""
import math
import numpy as np
import entropy_eval as ev


class DStats:
    """Precomputed D and fast order-dependent sequential statistics."""
    def __init__(self, D, n=15):
        self.n = n
        self.D = D
        self.ds = [tuple(d for d in dd) for dd, _ in D]
        self.w = np.array([float(w) for _, w in D], dtype=float)
        self.Z = float(self.w.sum())
        self.q = self.w / self.Z
        self.q2 = self.q * self.q
        self.digits = np.array([[int(x) + 1 for x in dd] for dd, _ in D], dtype=np.int16)  # -1,0,1 -> 0,1,2
        self.Ea = float(sum(self.q[i] * sum(1 for x in self.ds[i] if x != 0) for i in range(len(D))))
        self.target = self.Ea * ev.LN1U
        self.C_full = float((self.q2).sum())
        self.R_full = -math.log(self.C_full) - self.target
        self._phi_direct = {}
        self._phi_cached = {}
    def phi(self, C, exact=False):
        key = round(float(C), 13)
        cache = self._phi_cached
        val = cache.get(key)
        if val is None:
            val = ev.phi_exact(C) if exact else _phi_fast(C)
            cache[key] = val
        return val
    def rphi(self, order):
        """Return R_phi for coordinate order `order` (list length n)."""
        n = self.n
        code = np.zeros(len(self.q), dtype=np.int64)
        ephi = 0.0
        for depth in range(n):
            code = code * 7 + self.digits[:, order[depth]]
            u, inv = np.unique(code, return_inverse=True)
            w = np.bincount(inv, weights=self.q)
            parent_codes = u // 7
            up, pinv = np.unique(parent_codes, return_inverse=True)
            wp = np.bincount(pinv, weights=w)
            Csum = np.bincount(pinv, weights=(w / wp[pinv]) ** 2)
            vals = [self.phi(c) for c in Csum]
            ephi += float(np.dot(wp, vals))
        return ephi - self.target
    def seq(self, order, exact=False):
        """Return R2, R_phi, R_J, R_full, EC at a given order."""
        n = self.n
        code = np.zeros(len(self.q), dtype=np.int64)
        EC = [0.0] * n
        Elog = [0.0] * n
        Ephi = [0.0] * n
        for depth in range(n):
            code = code * 7 + self.digits[:, order[depth]]
            u, inv = np.unique(code, return_inverse=True)
            w = np.bincount(inv, weights=self.q)
            parent_codes = u // 7
            up, pinv = np.unique(parent_codes, return_inverse=True)
            wp = np.bincount(pinv, weights=w)
            Csum = np.bincount(pinv, weights=(w / wp[pinv]) ** 2)
            EC[depth] = float(np.dot(wp, Csum))
            Elog[depth] = float(np.dot(wp, -np.log(Csum)))
            if exact:
                Ephi[depth] = float(np.dot(wp, np.array([self.phi(c, True) for c in Csum])))
            else:
                Ephi[depth] = float(np.dot(wp, np.array([self.phi(c) for c in Csum])))
        return {
            "R2": sum(Elog) - self.target,
            "R_phi": sum(Ephi) - self.target,
            "R_J": -sum(math.log(x) for x in EC) - self.target,
            "R_full": self.R_full,
            "EC": EC,
            "Elog": Elog,
            "Ephi": Ephi,
            "target": self.target,
            "D_size": len(self.q),
            "Z": self.Z,
            "E_a": self.Ea,
            "C_full": self.C_full,
        }


def _phi_fast(C):
    """Fast two-valued phi (same as ev.phi_exact, slightly streamlined)."""
    C = float(C)
    if C <= 0.142857142857143 + 1e-15:
        return 1.9459101490553132
    if C >= 1.0 - 1e-15:
        return 0.0
    best = 1e300
    ln = math.log
    for m in range(2, 8):
        v = m * C - 1.0
        if v < -1e-14:
            continue
        if abs(C - 1.0 / m) < 1e-12:
            h = ln(m)
            if h < best:
                best = h
        for k in range(1, m):
            l = m - k
            vv = v
            if vv < 0.0:
                vv = 0.0
            d = math.sqrt(vv / (k * l))
            a = (1.0 - k * d) / m
            b = a + d
            if a < -1e-12 or b > 1.0 + 1e-12:
                continue
            if a < 0.0:
                a = 0.0
            if b > 1.0:
                b = 1.0
            h = 0.0
            if b > 0.0:
                h -= k * b * ln(b)
            if a > 0.0:
                h -= l * a * ln(a)
            if h < best:
                best = h
    return best
