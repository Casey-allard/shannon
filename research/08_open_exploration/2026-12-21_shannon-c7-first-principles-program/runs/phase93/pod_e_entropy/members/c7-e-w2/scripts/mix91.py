#!/usr/bin/env python3
"""p91-w2: exact evaluators for block-mixing families around K27.

F1 (A-block W-mixing): K' = [[K18, 0],[W, K9]], W 3x18 over F7.
  Columns of A-block get W components; B-block stays pure W.
  Hitting: for c=(c_U,c_W): c_W=0 -> A-block unchanged hits every nonzero c_U;
  c_W!=0 -> B-block hits (its values depend only on c_W).  So hitting is
  GUARANTEED and rank is 9 for every W.  Kernel:
  D' = { (dA,dB): dA in D18, K9 dB = W dA }.
F2 (B-block U-mixing): K' = [[K18, U],[0,K9]], U 6x9 over F7.
  Hitting: c_U!=0 -> A-block hits; c_U=0 -> B-block unchanged hits.
  Kernel: D' = { (dA,dB): dB in D9, K18 dA = -U dB }.
Both families keep rank 9 / hitting 40,353,606 by theorem (and can be
checked directly with L.hitting_scan).
"""
from __future__ import annotations
import numpy as np
import lib91 as L


class BaseMaps:
    def __init__(self):
        D18, wt18, _ = L.D_rref(L.K18)
        D9, wt9, _ = L.D_rref(L.K9)
        self.D18 = D18
        self.wt18 = wt18
        self.D9 = D9
        self.wt9 = wt9
        T9 = L.ternary_table(9, dtype=np.int8)
        S9 = (T9.astype(np.int16) @ L.K9.T.astype(np.int16)) % 7
        k9 = L.encode_mod7(S9)
        self.counts9 = np.bincount(k9, minlength=343)
        self.starts9 = np.concatenate([[0], np.cumsum(self.counts9)[:-1]]).astype(np.int64)
        order = np.argsort(k9, kind="stable")
        self.T9_sorted = T9[order]
        self.S9_sorted = S9[order]
        self.wt9_sorted = np.count_nonzero(self.T9_sorted, axis=1).astype(np.int16)
        # n18 split for F2 MITM
        TA = L.ternary_table(9, dtype=np.int8)
        self.TA = TA
        self.SL = (TA.astype(np.int16) @ L.K18[:, :9].T.astype(np.int16)) % 7
        self.SR = (TA.astype(np.int16) @ L.K18[:, 9:].T.astype(np.int16)) % 7
        self.kSL = L.encode_mod7(self.SL)
        self.ordL = np.argsort(self.kSL, kind="stable")
        self.skSL = self.kSL[self.ordL]
        self.kSR = L.encode_mod7(self.SR)
        self.pow7 = np.array([7 ** i for i in range(6)], dtype=np.int64)

    # ---------------- F1 ----------------
    def keys_F1(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        t = (W @ self.D18.T.astype(np.int64)) % 7        # (3, N)
        return L.encode_mod7(t.T)

    def D_F1_keys(self, keys):
        counts = self.counts9[keys].astype(np.int64)
        total = int(counts.sum())
        rowsA = np.repeat(np.arange(len(keys), dtype=np.int64), counts)
        cum = np.cumsum(counts) - counts
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
        idx9 = np.repeat(self.starts9[keys], counts) + within
        D = np.empty((total, 27), dtype=np.int8)
        D[:, :18] = self.D18[rowsA]
        D[:, 18:] = self.T9_sorted[idx9]
        wt = (self.wt18[rowsA].astype(np.int32) + self.wt9_sorted[idx9].astype(np.int32)).astype(np.int16)
        return D, wt

    def eval_F1(self, W, order=None, want_levels=False):
        keys = self.keys_F1(W)
        D, wt = self.D_F1_keys(keys)
        r = L.trie_stats(D, wt, order=order, want_levels=want_levels)
        r["D_size"] = int(len(D))
        return r

    # ---------------- F2 ----------------
    def L_A_for_target(self, tvec):
        """All ternary dA (3^9 left x 3^9 right split) with K18 dA = tvec."""
        tvec = np.asarray(tvec, dtype=np.int64) % 7
        need = (tvec[None, :] - self.SR.astype(np.int64)) % 7
        need_key = L.encode_mod7(need)
        lo = np.searchsorted(self.skSL, need_key, "left")
        hi = np.searchsorted(self.skSL, need_key, "right")
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        if len(sel) == 0:
            return np.zeros((0, 18), dtype=np.int8)
        counts = cnt[sel]
        total = int(counts.sum())
        rep_r = np.repeat(sel, counts)
        starts = np.repeat(lo[sel], counts)
        cum = np.cumsum(counts) - counts
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
        left_idx = self.ordL[starts + within]
        D = np.empty((total, 18), dtype=np.int8)
        D[:, :9] = self.TA[left_idx]
        D[:, 9:] = self.TA[rep_r]
        return D

    def keys_F2(self, U):
        U = np.asarray(U, dtype=np.int64) % 7
        t = (-(U @ self.D9.T.astype(np.int64))) % 7       # (6, M9)
        return L.encode_mod7(t.T)

    def eval_F2(self, U, order=None, want_levels=False, cache=None):
        keys = self.keys_F2(U)                            # per dB (47)
        uniq = {}
        for k in keys.tolist():
            if k not in uniq:
                uniq[k] = self.L_A_for_target(L.decode_key(np.int64(k), 6))
        partsA = []
        partsB = []
        wts = []
        for i, k in enumerate(keys.tolist()):
            A = uniq[k]
            m = len(A)
            partsA.append(A)
            partsB.append(np.tile(self.D9[i], (m, 1)))
            wts.append(np.count_nonzero(A, axis=1).astype(np.int32) + int(self.wt9[i]))
        DA = np.concatenate(partsA) if partsA else np.zeros((0, 18), dtype=np.int8)
        DB = np.concatenate(partsB) if partsB else np.zeros((0, 9), dtype=np.int8)
        D = np.empty((len(DA), 27), dtype=np.int8)
        D[:, :18] = DA
        D[:, 18:] = DB
        wt = np.concatenate(wts).astype(np.int16)
        r = L.trie_stats(D, wt, order=order, want_levels=want_levels)
        return r, D, wt


def reps_nonzero_F7(k):
    """One representative of each +- pair among nonzero F7^k vectors."""
    out = []
    total = 7 ** k
    for x in range(1, total):
        digits = []
        y = x
        for _ in range(k):
            digits.append(y % 7)
            y //= 7
        first = next(d for d in digits if d)
        if first <= 3:
            out.append(x)
    return out


if __name__ == "__main__":
    import time
    B = BaseMaps()
    # baseline W=0
    t = time.time()
    W0 = np.zeros((3, 18), dtype=np.int64)
    r0 = B.eval_F1(W0)
    print("baseline F1 W=0", {k: r0[k] for k in ("D_size", "R_phi", "R2", "R_J", "R_full", "Z")}, "time", time.time() - t)
    # single column tests
    for j, wcode in [(0, 1), (0, 2), (0, 3), (0, 7), (0, 10), (5, 1), (17, 100)]:
        W = np.zeros((3, 18), dtype=np.int64)
        wv = np.array([(wcode // 7 ** i) % 7 for i in range(3)], dtype=np.int64)
        W[:, j] = wv
        t = time.time()
        r = B.eval_F1(W)
        print("F1 j", j, "w", wv.tolist(), "D", r["D_size"], "Rphi %.15f" % r["R_phi"], "d", r["R_phi"] - r0["R_phi"], "time %.3f" % (time.time() - t))
    # time an F2 single-column
    U = np.zeros((6, 9), dtype=np.int64)
    uvec = np.array([1, 0, 0, 0, 0, 0], dtype=np.int64)
    U[:, 0] = uvec
    t = time.time()
    r, D, wt = B.eval_F2(U)
    print("F2 col0 u=e1 D", r["D_size"], "Rphi %.15f" % r["R_phi"], "d", r["R_phi"] - r0["R_phi"], "time %.3f" % (time.time() - t))
