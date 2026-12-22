#!/usr/bin/env python3
"""p94-w2: n30 triangular mixing F1/F2 exact evaluators + reduction formulas.

F1: K' = [[K21, 0],[W, K9]]   (W 3x21) -> D' = {(x,y): x in D21, K9 y = -W x}
F2: K' = [[K21, U],[0, K9]]   (U 7x9)  -> D' = {(x,y): y in D9, K21 x = -U y}
Both preserve rank 10 and hitting 282475248 by the triangular block argument.
Reduction (natural A21-then-B9 order for F1; B9-then-A21 order for F2):
  F1: R_phi(W) = R_phi21 + sum_s P_W(s) R_phi9(s)
  F2: R_phi(U) = R_phi9 + sum_y p9(y) R_phi21(-U y)
R_phi9(s) is coset R_phi of {y ternary^9: K9 y=s}, R_phi21(t) coset R_phi
of {x ternary^21: K21 x=t}.
"""
from __future__ import annotations
import sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib94 as M
import lib91 as L
import fast18 as F
import codes94 as C
import solver94 as S


class Mix94:
    def __init__(self):
        self.lib = F.load_clib()
        # factor D tables
        E21 = M.DEngine(21, 7, cache=4)
        self.D21, self.wt21 = E21.D_from_K(M.K21)
        E9 = M.DEngine(9, 3, cache=4)
        self.D9, self.wt9 = E9.D_from_K(M.K9)
        self.D21 = np.ascontiguousarray(self.D21, dtype=np.int8)
        self.wt21 = np.ascontiguousarray(self.wt21, dtype=np.int16)
        self.D9 = np.ascontiguousarray(self.D9, dtype=np.int8)
        self.wt9 = np.ascontiguousarray(self.wt9, dtype=np.int16)
        self.U21 = L.U_POW[self.wt21.astype(np.int64)]
        self.Z21 = float(self.U21.sum())
        self.U9 = L.U_POW[self.wt9.astype(np.int64)]
        self.Z9 = float(self.U9.sum())
        # ---------- n9 ternary syndrome tables ----------
        T9 = np.ascontiguousarray(L.ternary_table(9, dtype=np.int8))
        S9 = (T9.astype(np.int16) @ M.K9.T.astype(np.int16)) % 7
        k9 = self._enc(S9)
        self.T9 = T9
        self.wtT9 = np.count_nonzero(T9, axis=1).astype(np.int16)
        order = np.argsort(k9, kind="stable")
        self.T9s = T9[order]
        self.wtT9s = self.wtT9[order]
        self.cnt9 = np.bincount(k9, minlength=343).astype(np.int64)
        self.starts9 = np.zeros(343, dtype=np.int64)
        self.starts9[1:] = np.cumsum(self.cnt9)[:-1]
        # ---------- n9 coset R_phi spectrum (all 343 syndromes) ----------
        self.R9coset = np.zeros(343, dtype=np.float64)
        self.Z9coset = np.zeros(343, dtype=np.float64)
        self.n9coset_sizes = np.zeros(343, dtype=np.int64)
        for s in range(343):
            rows = self.T9s[self.starts9[s]:self.starts9[s] + self.cnt9[s]]
            wts = self.wtT9s[self.starts9[s]:self.starts9[s] + self.cnt9[s]]
            st = F.eval_D_c(rows, wts, 9, lib=self.lib)
            self.R9coset[s] = st["R_phi"]
            self.Z9coset[s] = st["Z"]
            self.n9coset_sizes[s] = len(rows)
        # ---------- n21 MITM coset tables (split 10 | 11) ----------
        self.a = 10
        self.Ta = L.ternary_table(10, dtype=np.int8)
        self.Tb = L.ternary_table(11, dtype=np.int8)
        kL = M.half_keys(M.K21[:, :10], self.Ta)
        self.orderL = np.argsort(kL, kind="stable")
        self.cntL = np.bincount(kL[self.orderL], minlength=7 ** 7).astype(np.int64)
        self.startsL = np.zeros(7 ** 7, dtype=np.int64)
        self.startsL[1:] = np.cumsum(self.cntL)[:-1]
        kr = M.half_keys(M.K21[:, 10:], self.Tb)     # (177147,)
        # decode right syndromes to digits
        kk = kr.copy()
        self.Rdigits = np.empty((len(kk), 7), dtype=np.int16)
        for i in range(7):
            self.Rdigits[:, i] = (kk % 7).astype(np.int16)
            kk //= 7
        self.p7 = (7 ** np.arange(7)).astype(np.int64)
        self._coset_cache = {}
        self._cosetR_cache = {}
        self.stats = {"cosets": 0, "coset_cache_hits": 0}

    @staticmethod
    def _enc(S):
        S = np.mod(np.asarray(S, dtype=np.int64), 7)
        key = S[..., 0].copy()
        p = 7
        for i in range(1, S.shape[-1]):
            key += S[..., i] * p
            p *= 7
        return key

    # ---------------- n21 cosets ----------------
    def coset21(self, t):
        """Rows x (ternary^21) with K21 x = t (mod 7); t int vector len 7."""
        t = np.asarray(t, dtype=np.int64) % 7
        tk = int(self._enc(t))
        if tk in self._coset_cache:
            self.stats["coset_cache_hits"] += 1
            return self._coset_cache[tk]
        self.stats["cosets"] += 1
        need = (t[None, :] - self.Rdigits) % 7
        nk = need @ self.p7
        c = self.cntL[nk]
        sel = np.nonzero(c > 0)[0]
        if len(sel) == 0:
            rows = np.zeros((0, 21), dtype=np.int8)
            wt = np.zeros(0, dtype=np.int16)
        else:
            counts = c[sel].astype(np.int64)
            total = int(counts.sum())
            rep = np.repeat(sel, counts)
            cum = np.cumsum(counts) - counts
            within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
            lpos = self.startsL[nk[rep]] + within
            LI = self.orderL[lpos]
            rows = np.empty((total, 21), dtype=np.int8)
            rows[:, :10] = self.Ta[LI]
            rows[:, 10:] = self.Tb[rep]
            wt = np.count_nonzero(rows, axis=1).astype(np.int16)
        if len(self._coset_cache) < 128:
            self._coset_cache[tk] = (rows, wt)
        return rows, wt

    def R21coset(self, t):
        t = np.asarray(t, dtype=np.int64) % 7
        tk = int(self._enc(t))
        if tk in self._cosetR_cache:
            return self._cosetR_cache[tk]
        rows, wt = self.coset21(t)
        st = F.eval_D_c(rows, wt, 21, lib=self.lib)
        out = (st["R_phi"], len(rows), st["Ea"], st["Z"])
        if len(self._cosetR_cache) < 4096:
            self._cosetR_cache[tk] = out
        return out

    # ---------------- F1 ----------------
    def eval_F1_formula(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        S_ = (-(self.D21.astype(np.int64) @ W.T)) % 7
        s = self._enc(S_)
        P = np.bincount(s, weights=self.U21, minlength=343) / self.Z21
        return float(self.R21base + P @ self.R9coset), P

    def D_F1(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        t = (-(W @ self.D21.astype(np.int64).T)) % 7     # 3 x m
        keys = self._enc(t.T).astype(np.int64)
        cnt = self.cnt9[keys]
        total = int(cnt.sum())
        rowsA = np.repeat(np.arange(len(self.D21), dtype=np.int64), cnt)
        cum = np.cumsum(cnt) - cnt
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
        idx9 = np.repeat(self.starts9[keys], cnt) + within
        D = np.empty((total, 30), dtype=np.int8)
        D[:, :21] = self.D21[rowsA]
        D[:, 21:] = self.T9s[idx9]
        wt = (self.wt21[rowsA].astype(np.int32) + self.wtT9s[idx9].astype(np.int32)).astype(np.int16)
        return D, wt

    def eval_F1_direct(self, W, order=None):
        D, wt = self.D_F1(W)
        st = F.eval_D_c(D, wt, 30, order=order, lib=self.lib)
        st["D_size"] = int(len(D))
        return st

    # ---------------- F2 ----------------
    def D_F2(self, U):
        U = np.asarray(U, dtype=np.int64) % 7
        tg = (-(U @ self.D9.astype(np.int64).T)) % 7     # 7 x 47
        parts = []
        wts = []
        for i in range(len(self.D9)):
            rows, wt = self.coset21(tg[:, i])
            if len(rows) == 0:
                continue
            m = len(rows)
            Dp = np.empty((m, 30), dtype=np.int8)
            Dp[:, :21] = rows
            Dp[:, 21:] = np.tile(self.D9[i], (m, 1))
            parts.append(Dp)
            wts.append(wt.astype(np.int32) + int(self.wt9[i]))
        if not parts:
            return np.zeros((0, 30), dtype=np.int8), np.zeros(0, dtype=np.int16)
        D = np.concatenate(parts)
        wt = np.concatenate(wts).astype(np.int16)
        return D, wt

    def eval_F2_direct(self, U, order=None):
        D, wt = self.D_F2(U)
        st = F.eval_D_c(D, wt, 30, order=order, lib=self.lib)
        st["D_size"] = int(len(D))
        return st

    def eval_F2_Bfirst(self, U):
        U = np.asarray(U, dtype=np.int64) % 7
        tg = (-(U @ self.D9.astype(np.int64).T)) % 7
        p9 = self.U9 / self.Z9
        R = np.empty(len(self.D9))
        for i in range(len(self.D9)):
            R[i] = self.R21coset(tg[:, i])[0]
        return float(self.R9base + p9 @ R), R

    def eval_F2_formula_natural(self, U):
        """Not a simple product formula in natural order; return None."""
        return None


# cache baseline n9/n21 R_phi in class
Mix94.R21base = 0.9468978101679006
Mix94.R9base = 0.41896528721670934


if __name__ == "__main__":
    t0 = time.time()
    Mx = Mix94()
    print("init sec", round(time.time() - t0, 2), "Z21", Mx.Z21, "Z9", Mx.Z9)
    print("R9coset min", Mx.R9coset.min(), "argmin", int(Mx.R9coset.argmin()),
          "second", float(np.partition(Mx.R9coset, 1)[1]),
          "base0", Mx.R9coset[0], "max", Mx.R9coset.max(),
          "n_below0", int((Mx.R9coset < Mx.R9coset[0] - 1e-11).sum()),
          "ties0", int((np.abs(Mx.R9coset - Mx.R9coset[0]) <= 1e-11).sum()))
    print("Z9coset rel spread", float((Mx.Z9coset.max() - Mx.Z9coset.min()) / Mx.Z9coset.max()))
    # check coset21(0) equals D21
    rows, wt = Mx.coset21(np.zeros(7, dtype=np.int64))
    print("coset21(0) rows", len(rows), "D21", len(Mx.D21))
    # F1 formula vs direct on a few W
    rng = np.random.default_rng(940601)
    Ws = [np.zeros((3, 21), dtype=np.int64),
          np.array([[0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]] * 3, dtype=np.int64),
          rng.integers(0, 7, size=(3, 21))]
    Ws[1][0, 5] = 2; Ws[1][1, 5] = 3; Ws[1][2, 5] = 4
    for i, W in enumerate(Ws):
        tf = time.time()
        rf, _ = Mx.eval_F1_formula(W)
        td = time.time()
        sd = Mx.eval_F1_direct(W)
        print("F1", i, "formula", rf, "direct", sd["R_phi"], "diff", rf - sd["R_phi"],
              "Dsize", sd["D_size"], "formula s", round(td - tf, 3), "direct s", round(time.time() - td, 3))
    # F2 direct and Bfirst
    Us = [np.zeros((7, 9), dtype=np.int64),
          np.eye(7, 9, dtype=np.int64),
          rng.integers(0, 7, size=(7, 9))]
    orderBA = list(range(21, 30)) + list(range(21))
    for i, U in enumerate(Us):
        t1 = time.time()
        sb = Mx.eval_F2_Bfirst(U)
        t2 = time.time()
        sd_nat = Mx.eval_F2_direct(U)
        t3 = time.time()
        sd_ba = Mx.eval_F2_direct(U, order=orderBA)
        t4 = time.time()
        print("F2", i, "Bfirst_formula", sb[0], "direct_nat", sd_nat["R_phi"],
              "direct_BA", sd_ba["R_phi"], "diff_formula_BA", sb[0] - sd_ba["R_phi"],
              "Dsize", sd_nat["D_size"],
              "times", [round(x, 3) for x in (t2 - t1, t3 - t2, t4 - t3)])
