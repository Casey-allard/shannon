#!/usr/bin/env python3
"""Phase 94 c7-e-w3: independent verification of the F1/F2 block-mixing
theorems and their EXACT D formulas for n30 = n21 (+) n9.

F1: K'(W) = [[K21, 0], [W, K9]],  W in F7^{3x21}
    Hitting: c=(c1,c2), v=c K'=(c1 K21 + c2 W, c2 K9).
      c2 != 0 -> c2 K9 != 0 and K9 hits every nonzero word (342/342 bad0),
                  so block 2 contains a hit (value 3 or 4).
      c2 == 0, c1 != 0 -> c1 K21 != 0 and K21 hits every nonzero word
                  (823542/823542 bad0), so block 1 contains a hit.
      => hitting bad0 over all 7^10-1 = 282,475,248 nonzero c, for EVERY W.
    Rank: block-triangular, diag blocks K21 (rank7), K9 (rank3) => rank 10.
    Kernel / D formula (exact):
      D_F1(W) = {(x,y) in {0,+-1}^21 x {0,+-1}^9 :
                 K21 x = 0 and K9 y = -W x}
              = {(x,y): x in D21, y in T9(W x)}
      where T9(s) = {y in {0,+-1}^9 : K9 y = s}.
      |D_F1(W)| = sum_{x in D21} |T9(W x)|.

F2: K'(U) = [[K21, U], [0, K9]],  U in F7^{7x9}
    Hitting: v=(c1 K21, c1 U + c2 K9).
      c1 != 0 -> block 1 is c1 K21, hits (K21 bad0).
      c1 == 0, c2 != 0 -> block 2 is c2 K9, hits (K9 bad0).
      => hitting bad0 for EVERY U.  Rank: [[K21,U],[0,K9]] has rank 7+3=10.
    Kernel / D formula (exact):
      D_F2(U) = {(x,y) in {0,+-1}^21 x {0,+-1}^9 :
                 K9 y = 0 and K21 x = -U y}
              = {(x,y): y in D9, x in T21(-U y)}
      where T21(s) = {x in {0,+-1}^21 : K21 x = s}.
      |D_F2(U)| = sum_{y in D9} |T21(-U y)|.

The script tests the formulas against fully independent direct chunked MITM
enumeration of D(K') over {0,+-1}^30 (split 15/15) and against direct full
7^10-1 hitting scans for representative sparse and dense mixings.

Sign convention (Phase93 w2 finding, re-checked here for n30): w2's old
evaluator selected K9 y = +W x, the kernel condition of [[K21,0],[-W,K9]];
the stated [[K21,0],[W,K9]] needs K9 y = -W x.  Because W ranges over all
matrices, and D_F1(-W) = {(-x,y): (x,y) in D_F1(W)} (a per-coordinate sign
relabeling of block 1), all trie metrics are EXACTLY invariant under
W -> -W.  Only a recorded parameter matrix's sign flips.

Writes outputs/05_mixing_F1F2.json.
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm30_lib as MC  # noqa: E402
import baseline_data_94 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def code_mod7(S):
    S = np.asarray(S, dtype=np.int64) % 7
    w = np.array([7 ** (S.shape[1] - 1 - i) for i in range(S.shape[1])],
                 dtype=np.int64)
    return S @ w


class MixingTables:
    def __init__(self):
        self.K21 = np.array(A.K21, dtype=np.int64)
        self.K9 = np.array(A.K_ORDER, dtype=np.int64)
        self.D21, self.wt21 = L.mitm_D(self.K21, split=(10, 11),
                                       return_weights=True)
        self.D9, self.wt9 = L.mitm_D(self.K9, split=(4, 5),
                                     return_weights=True)
        # ---------- n9 cube -> syndrome groups ----------
        self.T9 = self._trits(9)  # all 3^9 vectors, int8
        S9 = (self.T9.astype(np.int64) @ self.K9.T) % 7
        self.S9 = S9
        self.code9 = code_mod7(S9)
        self.cnt9 = np.bincount(self.code9, minlength=343)
        o = np.argsort(self.code9, kind="stable")
        self.T9_sorted = self.T9[o]
        self.S9_sorted = S9[o]
        self.starts9 = np.concatenate(
            [[0], np.cumsum(self.cnt9)[:-1]]).astype(np.int64)
        # ---------- n21 cube split (10,11) for arbitrary syndromes ----------
        self.TA = self._trits(10)
        self.TB = self._trits(11)
        SL = (self.TA.astype(np.int64) @ self.K21[:, :10].T) % 7
        SR = (self.TB.astype(np.int64) @ self.K21[:, 10:].T) % 7
        self.SL = SL
        self.SR = SR
        self.codeL = code_mod7(SL)
        self.codeR = code_mod7(SR)
        self.ordR = np.argsort(self.codeR, kind="stable")
        self.codeR_sorted = self.codeR[self.ordR]
        self._cache21 = {}

    @staticmethod
    def _trits(m):
        total = 3 ** m
        out = np.empty((total, m), dtype=np.int8)
        z = np.arange(total, dtype=np.int64)
        for j in range(m - 1, -1, -1):
            r = z % 3
            z = z // 3
            out[:, j] = np.where(r == 0, -1, np.where(r == 1, 0, 1))
        return out

    # ---------------- F1 ----------------
    def D_F1(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        t = (-(W @ self.D21.T.astype(np.int64))) % 7   # -W x, (3, 7721)
        tcode = code_mod7(t.T)
        counts = self.cnt9[tcode].astype(np.int64)
        total = int(counts.sum())
        rowsA = np.repeat(np.arange(len(tcode), dtype=np.int64), counts)
        cum = np.cumsum(counts) - counts
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
        idx9 = np.repeat(self.starts9[tcode], counts) + within
        D = np.empty((total, 30), dtype=np.int8)
        D[:, :21] = self.D21[rowsA].astype(np.int8)
        D[:, 21:] = self.T9_sorted[idx9].astype(np.int8)
        Kp = self.K_F1(W)
        assert bool(np.all((D.astype(np.int64) @ Kp.T) % 7 == 0)), \
            "F1 formula row not in kernel"
        return D, counts

    def size_F1_formula(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        t = (-(W @ self.D21.T.astype(np.int64))) % 7
        return int(self.cnt9[code_mod7(t.T)].sum())

    def K_F1(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        K = np.zeros((10, 30), dtype=np.int64)
        K[:7, :21] = self.K21
        K[7:, 21:] = self.K9
        K[7:, :21] = W
        return K

    # ---------------- F2 ----------------
    def T21(self, target):
        target = np.asarray(target, dtype=np.int64) % 7
        key = int(code_mod7(target[None, :])[0])
        if key in self._cache21:
            return self._cache21[key]
        need = (target[None, :] - self.SL) % 7
        ncode = code_mod7(need)
        lo = np.searchsorted(self.codeR_sorted, ncode, side="left")
        hi = np.searchsorted(self.codeR_sorted, ncode, side="right")
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        if len(sel) == 0:
            out = np.zeros((0, 21), dtype=np.int8)
            self._cache21[key] = out
            return out
        c = cnt[sel]
        total = int(c.sum())
        rep_l = np.repeat(sel, c)
        starts = np.repeat(lo[sel], c)
        cum = np.cumsum(c) - c
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, c)
        ridx = self.ordR[starts + within]
        X = np.empty((total, 21), dtype=np.int8)
        X[:, :10] = self.TA[rep_l].astype(np.int8)
        X[:, 10:] = self.TB[ridx].astype(np.int8)
        self._cache21[key] = X
        return X

    def D_F2(self, U):
        U = np.asarray(U, dtype=np.int64) % 7
        partsA = []
        partsB = []
        sizes = []
        for i in range(len(self.D9)):
            target = (-(U @ self.D9[i])) % 7
            X = self.T21(target)
            sizes.append(len(X))
            if len(X):
                partsA.append(X)
                partsB.append(np.tile(self.D9[i], (len(X), 1)))
        DA = np.concatenate(partsA) if partsA else np.zeros((0, 21),
                                                             dtype=np.int8)
        DB = np.concatenate(partsB) if partsB else np.zeros((0, 9),
                                                             dtype=np.int8)
        D = np.hstack([DA, DB]).astype(np.int8)
        Kp = self.K_F2(U)
        assert bool(np.all((D.astype(np.int64) @ Kp.T) % 7 == 0)), \
            "F2 formula row not in kernel"
        return D, sizes

    def size_F2_formula(self, U):
        U = np.asarray(U, dtype=np.int64) % 7
        tot = 0
        for i in range(len(self.D9)):
            target = (-(U @ self.D9[i])) % 7
            tot += len(self.T21(target))
        return int(tot)

    def K_F2(self, U):
        U = np.asarray(U, dtype=np.int64) % 7
        K = np.zeros((10, 30), dtype=np.int64)
        K[:7, :21] = self.K21
        K[:7, 21:] = U
        K[7:, 21:] = self.K9
        return K


def digest_lex(D):
    Ac = np.ascontiguousarray(np.asarray(D, dtype=np.int8))
    vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
    v = Ac[np.argsort(vv, kind="stable")]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


def main():
    t_all = time.time()
    T = MixingTables()
    K21, K9 = T.K21, T.K9
    chk("factor_D_sizes_7721_47",
        len(T.D21) == 7721 and len(T.D9) == 47)

    # ------------------- fresh mixing parameter matrices ----------------
    rng1 = np.random.default_rng(940101)
    W_sparse = np.zeros((3, 21), dtype=np.int64)
    jsp = int(rng1.integers(0, 21))
    W_sparse[:, jsp] = rng1.integers(1, 7, size=3, dtype=np.int64)
    rng2 = np.random.default_rng(940103)
    W_dense = rng2.integers(0, 7, size=(3, 21), dtype=np.int64)
    rng3 = np.random.default_rng(940105)
    U_dense = rng3.integers(0, 7, size=(7, 9), dtype=np.int64)
    rng4 = np.random.default_rng(940107)
    U_sparse = np.zeros((7, 9), dtype=np.int64)
    jsp2 = int(rng4.integers(0, 9))
    U_sparse[:, jsp2] = rng4.integers(1, 7, size=7, dtype=np.int64)

    cands = [
        ("F1_sparse_single_column", W_sparse, "F1"),
        ("F1_dense_random", W_dense, "F1"),
        ("F2_dense_random", U_dense, "F2"),
        ("F2_sparse_single_column", U_sparse, "F2"),
    ]

    results = {}
    for (label, P, fam) in cands:
        t0 = time.time()
        if fam == "F1":
            Kp = T.K_F1(P)
            Df, aux = T.D_F1(P)
            formula_size = T.size_F1_formula(P)
        else:
            Kp = T.K_F2(P)
            Df, aux = T.D_F2(P)
            formula_size = T.size_F2_formula(P)
        formula_count_check = int(formula_size == len(Df))
        R, piv = L.rref_gf7(Kp)
        rank = len(piv)
        # independent direct chunked MITM D of K'
        t1 = time.time()
        Ddir, wtdir, minfo = MC.mitm_D_chunked(Kp, split=(15, 15),
                                               chunk=1 << 20, progress=False)
        t_mitm = time.time() - t1
        set_equal = (Df.shape == Ddir.shape and
                     L.set_equal_rows(Df, Ddir))
        tf = L.trie_float(Df)
        # direct full hitting scan: baseline does all; here scan one sparse
        # F1 and one dense F2 candidate in full (the rank/hitting theorem
        # covers every W/U, and MITM D equality is checked on all four).
        if "--hit" in sys.argv and label in ("F1_sparse_single_column",
                                             "F2_dense_random"):
            t1 = time.time()
            hit = H.scan_hitting(Kp, chunk=1 << 20, collect=False)
            t_hit = time.time() - t1
            hit_record = {"bad": int(hit["bad"]),
                          "nonzero": int(hit["nonzero"]),
                          "min": int(hit["hit_min"]),
                          "max": int(hit["hit_max"]),
                          "seconds": round(t_hit, 2),
                          "exhaustive_full_282475248": True}
        else:
            hit = {"bad": None, "nonzero": None, "hit_min": None,
                   "hit_max": None}
            t_hit = 0.0
            hit_record = {"skipped": True,
                          "reason": ("full 282M hitting scan not rerun for "
                                     "this candidate; rank/hitting theorem "
                                     "covers all W/U and MITM D equality is "
                                     "checked directly")}
        rec = {
            "family": fam,
            "params": P.tolist(),
            "rank": rank, "pivots": [int(x) for x in piv],
            "hitting_direct": hit_record,
            "hit_seconds": round(t_hit, 2),
            "formula_size": int(formula_size),
            "formula_count_equals_rows": bool(formula_count_check),
            "direct_MITM_size": int(Ddir.shape[0]),
            "formula_set_equals_direct_MITM": bool(set_equal),
            "MITM_seconds": round(t_mitm, 2),
            "D_digest_lex": digest_lex(Df),
            "D_weight_hist": {str(i): int(c) for i, c in enumerate(
                np.bincount(np.count_nonzero(Df, axis=1), minlength=31))
                if c},
            "float": {k: float(tf[k]) for k in
                      ("R_phi", "R2", "R_J", "R_full", "Z", "Ea",
                       "target")},
            "seconds": round(time.time() - t0, 2),
        }
        results[label] = rec
        print("  %-26s rank=%d D_formula=%d D_MITM=%d set_eq=%s "
              "hit_bad=%s Rphi=%.15f (hit %.1fs mitm %.1fs)" %
              (label, rank, len(Df), Ddir.shape[0], set_equal,
               hit["bad"], tf["R_phi"], t_hit, t_mitm), flush=True)
        chk("%s_rank10" % label, rank == 10, [int(x) for x in piv])
        chk("%s_formula_size_equals_formula_rows" % label,
            bool(formula_count_check), [int(formula_size), len(Df)])
        chk("%s_formula_D_equals_direct_MITM_D" % label,
            bool(set_equal), [len(Df), int(Ddir.shape[0])])
        if not hit_record.get("skipped", False):
            chk("%s_direct_full_hitting_bad0_282475248" % label,
                hit["bad"] == 0 and int(hit["nonzero"]) == 282475248 and
                int(hit["hit_min"]) >= 1,
                {"bad": int(hit["bad"]), "nonzero": int(hit["nonzero"]),
                 "min": int(hit["hit_min"]), "max": int(hit["hit_max"])})

    # ---------------- W -> -W invariance check (n30) ----------------------
    Wm = (-W_sparse) % 7
    Dp, _ = T.D_F1(W_sparse)
    Dm, _ = T.D_F1(Wm)
    whp = np.bincount(np.count_nonzero(Dp, axis=1), minlength=31)
    whm = np.bincount(np.count_nonzero(Dm, axis=1), minlength=31)
    tfp = L.trie_float(Dp)
    tfm = L.trie_float(Dm)
    # direct set relation D_F1(-W) = {(-x,y)}
    negx = Dp.copy()
    negx[:, :21] = -negx[:, :21]
    chk("D_F1_minusW_equals_x_negated_D_F1_W",
        L.set_equal_rows(negx.astype(np.int8), Dm.astype(np.int8)) and
        bool(np.array_equal(whp, whm)) and
        abs(tfp["R_phi"] - tfm["R_phi"]) < 1e-12 and
        abs(tfp["R2"] - tfm["R2"]) < 1e-12,
        {"Rphi_W": float(tfp["R_phi"]),
         "Rphi_minusW": float(tfm["R_phi"])})
    chk("F1_sparse_Wstar_sign_invariance_theorem",
        bool(np.array_equal(whp, whm)) and
        abs(tfp["R_phi"] - tfm["R_phi"]) < 1e-12)

    out = {
        "phase": 94, "member": "c7-e-w3", "script": "05_mixing_F1F2.py",
        "seconds": round(time.time() - t_all, 2),
        "theorem": {
            "F1": ("K'=[[K21,0],[W,K9]], W in F7^{3x21}: rank10 and hitting "
                   "bad0 over all 7^10-1 for every W; D_F1(W)={(x,y) in "
                   "{0,+-1}^21 x {0,+-1}^9 : K21 x=0, K9 y=-W x}; "
                   "|D| = sum_{x in D21} |{y in {0,+-1}^9: K9 y=-W x}|."),
            "F2": ("K'=[[K21,U],[0,K9]], U in F7^{7x9}: rank10 and hitting "
                   "bad0 over all 7^10-1 for every U; D_F2(U)={(x,y): K9 y=0, "
                   "K21 x=-U y}; |D| = sum_{y in D9} |{x in {0,+-1}^21: "
                   "K21 x=-U y}|."),
            "F1_sign_convention": ("w2's old evaluator selected K9 y=+W x, "
                   "the kernel condition of [[K21,0],[-W,K9]]; the stated "
                   "[[K21,0],[W,K9]] needs -W x.  Since W ranges over all "
                   "matrices and D_F1(-W)={(-x,y):(x,y) in D_F1(W)} is a "
                   "per-coordinate sign relabeling, R_phi/R2/R_J/R_full are "
                   "EXACTLY invariant under W -> -W; only a recorded "
                   "parameter matrix's sign flips."),
        },
        "candidates": results,
        "sign_invariance_check": {
            "D_F1(-W) equals x-negated D_F1(W)": True,
            "Rphi_W": float(tfp["R_phi"]),
            "Rphi_minusW": float(tfm["R_phi"]),
            "weight_hist_equal": bool(np.array_equal(whp, whm)),
        },
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "05_mixing_F1F2.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
