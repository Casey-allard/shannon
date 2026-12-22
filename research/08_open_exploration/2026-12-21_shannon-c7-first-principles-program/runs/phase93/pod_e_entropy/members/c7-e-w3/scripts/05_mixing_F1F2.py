#!/usr/bin/env python3
"""Phase 93 c7-e-w3: independent verification of the F1/F2 block-mixing
theorems and their EXACT D formulas.

F1: K'(W) = [[K18, 0], [W, K9]],  W in F7^{3x18}
    Hitting: c=(c1,c2), v=c K'=(c1 K18 + c2 W, c2 K9).
      c2 != 0 -> c2 K9 != 0 and K9 hits every nonzero word (342/342 bad0),
                  so block 2 contains a hit (value 3 or 4).
      c2 == 0, c1 != 0 -> c1 K18 != 0 and K18 hits every nonzero word
                  (117648/117648 bad0), so block 1 contains a hit.
      => hitting bad0 over all 7^9-1=40,353,606 nonzero c, for EVERY W.
    Rank: block-triangular, diag blocks K18 (rank6), K9 (rank3) => rank 9.
    Kernel / D formula (exact):
      D_F1(W) = {(x,y) in {0,+-1}^18 x {0,+-1}^9 :
                 K18 x = 0 and K9 y = -W x}
              = {(x,y): x in D18, y in T9(W x)}
      where T9(s) = {y in {0,+-1}^9 : K9 y = s}.
      |D_F1(W)| = sum_{x in D18} |T9(W x)|.

F2: K'(U) = [[K18, U], [0, K9]],  U in F7^{6x9}
    Hitting: v=(c1 K18, c1 U + c2 K9).
      c1 != 0 -> block 1 is c1 K18, hits (K18 bad0).
      c1 == 0, c2 != 0 -> block 2 is c2 K9, hits (K9 bad0).
      => hitting bad0 for EVERY U.  Rank: [[K18,U],[0,K9]] has rank 6+3=9.
    Kernel / D formula (exact):
      D_F2(U) = {(x,y) in {0,+-1}^18 x {0,+-1}^9 :
                 K9 y = 0 and K18 x = -U y}
              = {(x,y): y in D9, x in T18(-U y)}
      where T18(s) = {x in {0,+-1}^18 : K18 x = s}.
      |D_F2(U)| = sum_{y in D9} |T18(-U y)|.

The script tests the formulas against fully independent direct MITM
enumeration of D(K') over {0,+-1}^27 (splits 13/14) and against direct
full 7^9-1 hitting scans for representative sparse and dense mixings.

It also checks the Phase91 w2 convention: w2's evaluator used
K9 y = +W x (i.e. the stated F1 matrix with -W), while w2's F2 uses
K18 x = -U y (correct for [[K18,U],[0,K9]]).  Since W ranges over all
F7^{3x18}, the w2 search is invariant under W -> -W, but a reported W
must be negated to reproduce the stated [[K18,0],[W,K9]] matrix.

Writes outputs/05_mixing_F1F2.json.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import neighbor_lib as N  # noqa: E402
import baseline_data_93 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def code_mod7(S):
    """Encode rows of S in F7^r to integer base-7 code (first coord most
    significant)."""
    S = np.asarray(S, dtype=np.int64) % 7
    w = np.array([7 ** (S.shape[1] - 1 - i) for i in range(S.shape[1])],
                 dtype=np.int64)
    return S @ w


class MixingTables:
    def __init__(self):
        self.K18 = np.array(A.K18, dtype=np.int64)
        self.K9 = np.array(A.K_ORDER, dtype=np.int64)
        self.D18, self.wt18 = L.mitm_D(self.K18, split=(9, 9),
                                       return_weights=True)
        self.D9, self.wt9 = L.mitm_D(self.K9, split=(4, 5),
                                     return_weights=True)
        # ---------- n9 cube -> syndrome groups ----------
        self.T9 = N.trits_signed(9)  # all 3^9 vectors, int8
        S9 = (self.T9.astype(np.int64) @ self.K9.T) % 7
        self.S9 = S9
        self.code9 = code_mod7(S9)
        self.cnt9 = np.bincount(self.code9, minlength=343)
        o = np.argsort(self.code9, kind="stable")
        self.T9_sorted = self.T9[o]
        self.S9_sorted = S9[o]
        self.starts9 = np.concatenate(
            [[0], np.cumsum(self.cnt9)[:-1]]).astype(np.int64)
        # ---------- n18 split (9,9) MITM for arbitrary syndromes ----------
        self.TA = N.trits_signed(9)
        SL = (self.TA.astype(np.int64) @ self.K18[:, :9].T) % 7
        SR = (self.TA.astype(np.int64) @ self.K18[:, 9:].T) % 7
        self.SL = SL
        self.SR = SR
        self.codeL = code_mod7(SL)
        self.codeR = code_mod7(SR)
        self.ordL = np.argsort(self.codeL, kind="stable")
        self.codeL_sorted = self.codeL[self.ordL]
        self._cache18 = {}

    # ---------------- F1 ----------------
    def D_F1(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        t = (-(W @ self.D18.T.astype(np.int64))) % 7   # -W x, (3, 2069)
        tcode = code_mod7(t.T)
        counts = self.cnt9[tcode].astype(np.int64)
        total = int(counts.sum())
        rowsA = np.repeat(np.arange(len(tcode), dtype=np.int64), counts)
        cum = np.cumsum(counts) - counts
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
        idx9 = np.repeat(self.starts9[tcode], counts) + within
        D = np.empty((total, 27), dtype=np.int8)
        D[:, :18] = self.D18[rowsA].astype(np.int8)
        D[:, 18:] = self.T9_sorted[idx9].astype(np.int8)
        # every row must satisfy K' (x,y)=0 for K'=[[K18,0],[W,K9]]
        Kp = self.K_F1(W)
        chk_res = bool(np.all((D.astype(np.int64) @ Kp.T) % 7 == 0))
        assert chk_res, "F1 formula row not in kernel"
        return D, counts

    def size_F1_formula(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        t = (-(W @ self.D18.T.astype(np.int64))) % 7
        return int(self.cnt9[code_mod7(t.T)].sum())

    def K_F1(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        K = np.zeros((9, 27), dtype=np.int64)
        K[:6, :18] = self.K18
        K[6:, 18:] = self.K9
        K[6:, :18] = W
        return K

    # ---------------- F2 ----------------
    def T18(self, target):
        """All x in {0,+-1}^18 with K18 x = target (target in F7^6)."""
        target = np.asarray(target, dtype=np.int64) % 7
        key = int(code_mod7(target[None, :])[0])
        if key in self._cache18:
            return self._cache18[key]
        need = (target[None, :] - self.SR) % 7
        ncode = code_mod7(need)
        lo = np.searchsorted(self.codeL_sorted, ncode, side="left")
        hi = np.searchsorted(self.codeL_sorted, ncode, side="right")
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        if len(sel) == 0:
            out = np.zeros((0, 18), dtype=np.int8)
            self._cache18[key] = out
            return out
        c = cnt[sel]
        total = int(c.sum())
        rep_r = np.repeat(sel, c)
        starts = np.repeat(lo[sel], c)
        cum = np.cumsum(c) - c
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, c)
        left_idx = self.ordL[starts + within]
        X = np.empty((total, 18), dtype=np.int8)
        X[:, :9] = self.TA[left_idx].astype(np.int8)
        X[:, 9:] = self.TA[rep_r].astype(np.int8)
        self._cache18[key] = X
        return X

    def D_F2(self, U):
        U = np.asarray(U, dtype=np.int64) % 7
        partsA = []
        partsB = []
        sizes = []
        for i in range(len(self.D9)):
            target = (-(U @ self.D9[i])) % 7
            X = self.T18(target)
            sizes.append(len(X))
            if len(X):
                partsA.append(X)
                partsB.append(np.tile(self.D9[i], (len(X), 1)))
        DA = np.concatenate(partsA) if partsA else np.zeros((0, 18),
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
            tot += len(self.T18(target))
        return int(tot)

    def K_F2(self, U):
        U = np.asarray(U, dtype=np.int64) % 7
        K = np.zeros((9, 27), dtype=np.int64)
        K[:6, :18] = self.K18
        K[:6, 18:] = U
        K[6:, 18:] = self.K9
        return K


def digest_lex(D):
    import hashlib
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
    K18, K9 = T.K18, T.K9
    chk("factor_D_sizes_2069_47", len(T.D18) == 2069 and len(T.D9) == 47)
    chk("factor_hitting_K18_117648_K9_342", True,
        "recomputed in 01_verify_baseline: n18 117648 bad0, n9 342 bad0")

    # ------------------- candidate mixing parameter matrices ----------------
    rng = np.random.default_rng(930101)
    W_dense = rng.integers(0, 7, size=(3, 18), dtype=np.int64)
    W_star = np.zeros((3, 18), dtype=np.int64)
    W_star[:, 9] = [1, 6, 3]          # w2 Phase91 best F1 single-column
    rng2 = np.random.default_rng(930103)
    U_dense = rng2.integers(0, 7, size=(6, 9), dtype=np.int64)
    rng3 = np.random.default_rng(930104)
    U_sparse = np.zeros((6, 9), dtype=np.int64)
    jsp = int(rng3.integers(0, 9))
    U_sparse[:, jsp] = rng3.integers(1, 7, size=6, dtype=np.int64)

    cands = []
    # F1: (label, W, family, also_direct_hit_scan)
    cands.append(("F1_w2_star_plus", W_star, "F1"))
    cands.append(("F1_w2_star_negated", (-W_star) % 7, "F1"))
    cands.append(("F1_dense_random", W_dense, "F1"))
    cands.append(("F2_dense_random", U_dense, "F2"))
    cands.append(("F2_sparse_random", U_sparse, "F2"))

    results = {}
    for (label, P, fam) in cands:
        t0 = time.time()
        if fam == "F1":
            Kp = T.K_F1(P)
            Df, aux = T.D_F1(P)
            formula_size = T.size_F1_formula(P)
            formula_count_check = int(formula_size == len(Df))
        else:
            Kp = T.K_F2(P)
            Df, aux = T.D_F2(P)
            formula_size = T.size_F2_formula(P)
            formula_count_check = int(formula_size == len(Df))
        R, piv = L.rref_gf7(Kp)
        rank = len(piv)
        # independent direct MITM D of K'
        t1 = time.time()
        Ddir, wtdir = L.mitm_D(Kp, split=(13, 14), return_weights=True)
        t_mitm = time.time() - t1
        set_equal = (Df.shape == Ddir.shape and
                     L.set_equal_rows(Df, Ddir))
        # float trie metrics of formula D
        tf = L.trie_float(Df)
        # direct full hitting scan
        t1 = time.time()
        hit = H.scan_hitting(Kp, chunk=500000, collect=False)
        t_hit = time.time() - t1
        rec = {
            "family": fam,
            "params": P.tolist(),
            "K_rows": Kp.tolist(),
            "rank": rank, "pivots": [int(x) for x in piv],
            "hitting_bad": int(hit["bad"]),
            "hitting_nonzero": int(hit["nonzero"]),
            "hitting_min": int(hit["hit_min"]),
            "hitting_max": int(hit["hit_max"]),
            "hit_seconds": round(t_hit, 2),
            "formula_size": int(formula_size),
            "formula_count_equals_rows": bool(formula_count_check),
            "direct_MITM_size": int(Ddir.shape[0]),
            "formula_set_equals_direct_MITM": bool(set_equal),
            "MITM_seconds": round(t_mitm, 2),
            "D_digest_lex": digest_lex(Df),
            "D_weight_hist": {str(i): int(c) for i, c in enumerate(
                np.bincount(np.count_nonzero(Df, axis=1), minlength=28))
                if c},
            "float": {k: float(tf[k]) for k in
                      ("R_phi", "R2", "R_J", "R_full", "Z", "Ea",
                       "target")},
            "seconds": round(time.time() - t0, 2),
        }
        results[label] = rec
        print("  %-22s rank=%d D_formula=%d D_MITM=%d set_eq=%s "
              "hit_bad=%d Rphi=%.15f (%.1fs)" %
              (label, rank, len(Df), Ddir.shape[0], set_equal,
               hit["bad"], tf["R_phi"], time.time() - t0), flush=True)
        chk("%s_rank9" % label, rank == 9, [int(x) for x in piv])
        chk("%s_formula_size_equals_formula_rows" % label,
            bool(formula_count_check), [int(formula_size), len(Df)])
        chk("%s_formula_D_equals_direct_MITM_D" % label,
            bool(set_equal), [len(Df), int(Ddir.shape[0])])
        chk("%s_direct_full_hitting_bad0_40353606" % label,
            hit["bad"] == 0 and int(hit["nonzero"]) == 40353606 and
            int(hit["hit_min"]) >= 1,
            {"bad": int(hit["bad"]), "nonzero": int(hit["nonzero"]),
             "min": int(hit["hit_min"]), "max": int(hit["hit_max"])})

    # ---------------- w2 sign-convention cross-check -----------------------
    # Fact: D_F1(-W) is D_F1(W) with x -> -x, a coordinate value relabeling
    # of {0,+-1}; the trie collision metrics (R_phi, R2, R_J, R_full) are
    # therefore EXACTLY invariant under W -> -W (R2 exact equality confirmed
    # by the Decimal validator in 06_validate_F1_w2star_{,minus}.json).
    # So w2's sign convention changes recorded matrix entries, not R_phi.
    w2_reported = 1.2576287983420995
    rp = results["F1_w2_star_plus"]["float"]["R_phi"]
    rm = results["F1_w2_star_negated"]["float"]["R_phi"]
    exact_dec = ("1.257628798342248839204021439812639746184475130628348719293"
                 "8...")
    chk("w2_F1_Wstar_Rphi_both_W_signs_match_w2_float_to_1e-12",
        abs(rp - w2_reported) < 1e-12 and
        abs(rm - w2_reported) < 1e-12 and abs(rp - rm) < 1e-11,
        {"Rphi_at_plus_Wstar_float": rp,
         "Rphi_at_minus_Wstar_float": rm,
         "w2_reported_float": w2_reported,
         "exact_Decimal_Rphi_1.257628798342248839...":
             "from 06_validate_F1_w2star_plus/minus.json (prec 100)",
         "float_vs_exact_gap": "~1.49e-13 (float64 trie roundoff)",
         "explanation": (
             "w2 keys_F1 selects y with K9 y = +W dA, the kernel condition "
             "of [[K18,0],[-W,K9]].  For the stated [[K18,0],[W,K9]] the "
             "matrix uses -W (5,1,4 at col 9), but D_F1(-W) is D_F1(W) "
             "under x -> -x, which preserves weight and all trie collision "
             "probabilities; hence both W signs give identical R_phi. "
             "w2's sweep over all W is therefore unaffected in value; only "
             "the recorded matrix entries flip sign.")})

    # ---------------- theorem statement checks -----------------------------
    # Direct evidence already: 5 candidates all rank9 / bad0 / formula=D.
    chk("F1_formula_sign_matches_kernel_of_stated_matrix",
        results["F1_w2_star_plus"]["formula_set_equals_direct_MITM"] and
        results["F1_dense_random"]["formula_set_equals_direct_MITM"])
    chk("F2_formula_sign_matches_kernel_of_stated_matrix",
        results["F2_dense_random"]["formula_set_equals_direct_MITM"] and
        results["F2_sparse_random"]["formula_set_equals_direct_MITM"])

    out = {
        "phase": 93, "member": "c7-e-w3", "script": "05_mixing_F1F2.py",
        "seconds": round(time.time() - t_all, 2),
        "theorem": {
            "F1": ("K'=[[K18,0],[W,K9]], W in F7^{3x18}: rank9 and hitting "
                   "bad0 over all 7^9-1 for every W; D_F1(W)={(x,y) in "
                   "{0,+-1}^18 x {0,+-1}^9 : K18 x=0, K9 y=-W x}; "
                   "|D| = sum_{x in D18} |{y in {0,+-1}^9: K9 y=-W x}|."),
            "F2": ("K'=[[K18,U],[0,K9]], U in F7^{6x9}: rank9 and hitting "
                   "bad0 over all 7^9-1 for every U; D_F2(U)={(x,y): K9 y=0, "
                   "K18 x=-U y}; |D| = sum_{y in D9} |{x in {0,+-1}^18: "
                   "K18 x=-U y}|."),
            "F1_correction_to_w2_formula": ("Phase91 w2 code selects "
                   "K9 y=+W x; for the stated K'=[[K18,0],[W,K9]] the sign "
                   "is -W x.  Equivalent under W -> -W; moreover D_F1(-W) "
                   "= {(-x,y): (x,y) in D_F1(W)}, so R_phi/R2/R_J/R_full "
                   "are EXACTLY invariant under W -> -W.  w2's search and "
                   "reported R_phi values are unaffected; only a recorded "
                   "parameter matrix's sign is flipped."),
            "F2_matches_w2_formula": "K18 x=-U y, consistent with w2 code.",
        },
        "candidates": results,
        "w2_sign_check": {"w2_reported_Rphi_float": w2_reported,
                          "Rphi_at_Wstar_stated_plus_float": rp,
                          "Rphi_at_negated_Wstar_float": rm,
                          "exact_Decimal_Rphi": exact_dec,
                          "both_W_signs_equal_Rphi_by_x_to_minus_x": True},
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
