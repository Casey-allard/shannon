#!/usr/bin/env python3
"""p93-w2: C-accelerated exact evaluators for the n27 block-mixing families
F1: K' = [[K18, 0],[W, K9]]  (W 3x18)  -> D' = {(dA,dB): dA in D18, K9 dB = W dA}
F2: K' = [[K18, U],[0, K9]]  (U 6x9)   -> D' = {(dA,dB): dB in D9, K18 dA = -U dB}
Both preserve rank 9 and hitting 40,353,606 by the phase91 theorems.
D' is rebuilt exactly; metrics via the C trie (float64, same formula as
lib91.trie_stats).
"""
from __future__ import annotations
import math
import numpy as np
import lib91 as L
import fast18 as F

LN1U = L.LN1U
U1 = L.U1


class Mix93:
    def __init__(self, cache_targets=1024):
        self.lib = F.load_clib()
        self.D18, self.wt18, _ = L.D_rref(L.K18)
        self.D9, self.wt9, _ = L.D_rref(L.K9)
        self.D18 = np.ascontiguousarray(self.D18, dtype=np.int8)
        self.wt18 = np.ascontiguousarray(self.wt18, dtype=np.int16)
        self.D9 = np.ascontiguousarray(self.D9, dtype=np.int8)
        self.wt9 = np.ascontiguousarray(self.wt9, dtype=np.int16)
        # --- F1: B-block ternary syndrome tables
        T9 = L.ternary_table(9, dtype=np.int8)
        S = (T9.astype(np.int16) @ L.K9.T.astype(np.int16)) % 7
        k = L.encode_mod7(S).astype(np.int64)
        order = np.argsort(k, kind="stable")
        self.T9s = T9[order]
        self.wt9s = np.count_nonzero(self.T9s, axis=1).astype(np.int16)
        self.counts9 = np.bincount(k, minlength=343).astype(np.int64)
        self.starts9 = np.concatenate(([0], np.cumsum(self.counts9)[:-1])).astype(np.int64)
        # --- F2: n18 MITM left/right syndrome tables
        TA = L.ternary_table(9, dtype=np.int8)
        self.TA = TA
        SL = (TA.astype(np.int16) @ L.K18[:, :9].T.astype(np.int16)) % 7
        SR = (TA.astype(np.int16) @ L.K18[:, 9:].T.astype(np.int16)) % 7
        self.SL = SL
        self.SR = SR
        kSL = L.encode_mod7(SL)
        self.ordL = np.argsort(kSL, kind="stable")
        self.skSL = kSL[self.ordL]
        self.cache_targets = cache_targets
        self._target_cache = {}

    # ---------------- F1 ----------------
    def D_F1(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        t = (W @ self.D18.T.astype(np.int64)) % 7
        keys = L.encode_mod7(t.T)
        cnt = self.counts9[keys]
        total = int(cnt.sum())
        rowsA = np.repeat(np.arange(len(self.D18), dtype=np.int64), cnt)
        cum = np.cumsum(cnt) - cnt
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
        idx9 = np.repeat(self.starts9[keys], cnt) + within
        D = np.empty((total, 27), dtype=np.int8)
        D[:, :18] = self.D18[rowsA]
        D[:, 18:] = self.T9s[idx9]
        wt = (self.wt18[rowsA].astype(np.int32) + self.wt9s[idx9].astype(np.int32)).astype(np.int16)
        return D, wt

    def eval_F1(self, W, order=None):
        D, wt = self.D_F1(W)
        r = F.eval_D_c(D, wt, 27, order=order, lib=self.lib)
        return r

    # ---------------- F2 ----------------
    def L_A_for_target(self, tvec):
        key = int(tvec[0]) + 7 * int(tvec[1]) + 49 * int(tvec[2]) + 343 * int(tvec[3]) \
            + 2401 * int(tvec[4]) + 16807 * int(tvec[5])
        if key in self._target_cache:
            return self._target_cache[key]
        tvec = np.asarray(tvec, dtype=np.int64) % 7
        need = (tvec[None, :] - self.SR.astype(np.int64)) % 7
        need_key = L.encode_mod7(need)
        lo = np.searchsorted(self.skSL, need_key, "left")
        hi = np.searchsorted(self.skSL, need_key, "right")
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        if len(sel) == 0:
            A = np.zeros((0, 18), dtype=np.int8)
        else:
            counts = cnt[sel]
            total = int(counts.sum())
            rep_r = np.repeat(sel, counts)
            starts = np.repeat(lo[sel], counts)
            cum = np.cumsum(counts) - counts
            within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
            left_idx = self.ordL[starts + within]
            A = np.empty((total, 18), dtype=np.int8)
            A[:, :9] = self.TA[left_idx]
            A[:, 9:] = self.TA[rep_r]
        if len(self._target_cache) < self.cache_targets:
            self._target_cache[key] = A
        return A

    def eval_F2(self, U, order=None):
        U = np.asarray(U, dtype=np.int64) % 7
        t = (-(U @ self.D9.T.astype(np.int64))) % 7
        keys = L.encode_mod7(t.T)
        uniq = {}
        for kk in keys.tolist():
            if kk not in uniq:
                uniq[kk] = self.L_A_for_target(L.decode_key(np.int64(kk), 6))
        partsA = []
        partsB = []
        wts = []
        for i, kk in enumerate(keys.tolist()):
            A = uniq[kk]
            m = len(A)
            if m == 0:
                continue
            partsA.append(A)
            partsB.append(np.tile(self.D9[i], (m, 1)))
            wts.append(np.count_nonzero(A, axis=1).astype(np.int32) + int(self.wt9[i]))
        if not partsA:
            return {"D_size": 0, "R_phi": float("inf"), "R2": float("inf")}
        DA = np.concatenate(partsA)
        DB = np.concatenate(partsB)
        D = np.empty((len(DA), 27), dtype=np.int8)
        D[:, :18] = DA
        D[:, 18:] = DB
        wt = np.concatenate(wts).astype(np.int16)
        r = F.eval_D_c(D, wt, 27, order=order, lib=self.lib)
        return r


if __name__ == "__main__":
    import time
    M = Mix93()
    t0 = time.time()
    W0 = np.zeros((3, 18), dtype=np.int64)
    r0 = M.eval_F1(W0)
    print("F1 W=0", {k: r0[k] for k in ("D_size", "R_phi", "R2", "R_J", "R_full", "Z")},
          "sec", round(time.time() - t0, 3))
    ref27 = L.trie_stats(*L.baseline_D27())
    print("lib91 ref", {k: ref27[k] for k in ("D_size", "R_phi", "R2", "R_J", "R_full", "Z")})
    t0 = time.time()
    U0 = np.zeros((6, 9), dtype=np.int64)
    r2 = M.eval_F2(U0)
    print("F2 U=0", {k: r2[k] for k in ("D_size", "R_phi", "R2", "R_J", "R_full", "Z")},
          "sec", round(time.time() - t0, 3))
    # random W smoke
    rng = np.random.default_rng(930701)
    t0 = time.time()
    for _ in range(3):
        W = rng.integers(0, 7, size=(3, 18))
        r = M.eval_F1(W)
        print("F1 rand D", r["D_size"], "R", r["R_phi"], "sec", round(time.time() - t0, 2))
    t0 = time.time()
    for _ in range(2):
        U = rng.integers(0, 7, size=(6, 9))
        r = M.eval_F2(U)
        print("F2 rand D", r["D_size"], "R", r["R_phi"], "sec", round(time.time() - t0, 2))
