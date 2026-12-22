#!/usr/bin/env python3
"""Phase 94 c7-e-w3: independent validation of w1's NEW LOWER n30 candidate.

Candidate (B-first column order: y = 9 K9 coordinates first, x = 21 K21
coordinates last):
    K_new = [[ U , K21 ],
             [ K9,  0  ]]        (10 x 30)
with U (7x9) supported on free column 5 of K9: U[:,5] = -t*,
t* = (0,0,3,0,0,6,0) in F7^7, so U[:,5] = (0,0,4,0,0,1,0).

This is an F2-type mixing in B-first order:
  * hitting: c=(c1 in F7^7, c2 in F7^3), c K_new = (c1 U + c2 K9, c1 K21).
    c1 != 0 => c1 K21 != 0 and K21 hits every nonzero word (bad0) in the
    last 21 coordinates; c1 = 0, c2 != 0 => c2 K9 != 0 and K9 hits every
    nonzero word (bad0) in the first 9 coordinates.  Hence rank 10 and
    hitting bad0 over all 7^10-1 = 282,475,248 nonzero c for EVERY U.
  * exact D formula: D = {(y,x) in {0,+-1}^9 x {0,+-1}^21 :
                             K9 y = 0 and K21 x = -U y}
                         = {(y,x): y in D9, x in T21(-U y)}.
    For U[:,5]=-t*: -U y = y_5 t*, so syndromes are 0 (y_5=0) or +-t*
    (y_5=+-1).  |D| = sum_{y in D9} |T21(y_5 t*)| = 355,543.

Independent checks implemented here (no w1 code imported; candidate rows
read as data only):
  1. structure / rank / RREF pivots / non-RREF flag / U column check.
  2. factor full hitting scans (K21 823542 bad0, K9 342 bad0), theorem
     proof, and an exact independent projective-line hitting certificate
     over all 47,079,208 projective coefficient lines (= all 282,475,248
     nonzero words; criterion: every line representative meets all three
     +-value classes {+-1},{+-2},{+-3}).
  3. T21 syndrome cosets for 0, +t*, -t* via independent (10,11) MITM,
     sizes/Z/R_phi; D set assembly, kernel check, uniqueness, direct full
     K_new (15,15) chunked MITM set equality, digest/match against w1's
     reported D=355543.
  4. exact Decimal high-precision metrics by EXACT coset decomposition
     (prefix trie on weighted D9, suffix cosets 0,+-t*), cross-checked
     against a direct Decimal120 trie over all 355,543 rows; compare with
     w1 float (full and "additive") values; report exact Delta vs
     baseline n30.
  5. exact additive/decomposition formula:
        R_phi = PrefixEphi(q) + sum_s Q_s R_phi21(s) - E_q|y| ln(1/u),
     with q_y proportional to u^{|y|} Z21(s(y)) (NOT p9 unless all Z21(s)
     are equal; the naive w1 additive formula differs by ~1e-12).
"""
import hashlib
import json
import os
import sys
import time
from decimal import Decimal, getcontext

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
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]
TSTAR = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
W1_CANDIDATE = os.path.normpath(os.path.join(
    HERE, "..", "..", "c7-e-w1", "work", "candidate_rows.json"))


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


def digest_lex(D):
    Ac = np.ascontiguousarray(np.asarray(D, dtype=np.int8))
    vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
    v = Ac[np.argsort(vv, kind="stable")]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


class T21Cosets:
    """All x in {0,+-1}^21 with K21 x = target, via (10,11) MITM."""

    def __init__(self, K21):
        self.K21 = np.asarray(K21, dtype=np.int64)
        self.TA = MC.trits_signed_range(0, 3 ** 10, 10)
        self.TB = MC.trits_signed_range(0, 3 ** 11, 11)
        SL = (np.where(self.TA == -1, 6, self.TA).astype(np.int64) @
              self.K21[:, :10].T) % 7
        SR = (np.where(self.TB == -1, 6, self.TB).astype(np.int64) @
              self.K21[:, 10:].T) % 7
        self.SL = SL
        self.SR = SR
        self.codeL = code_mod7(SL)
        self.codeR = code_mod7(SR)
        self.ordR = np.argsort(self.codeR, kind="stable")
        self.codeR_sorted = self.codeR[self.ordR]
        self.cache = {}

    def coset(self, target):
        target = np.asarray(target, dtype=np.int64) % 7
        key = int(code_mod7(target[None, :])[0])
        if key in self.cache:
            return self.cache[key]
        need = (target[None, :] - self.SL) % 7
        ncode = code_mod7(need)
        lo = np.searchsorted(self.codeR_sorted, ncode, side="left")
        hi = np.searchsorted(self.codeR_sorted, ncode, side="right")
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        if len(sel) == 0:
            out = np.zeros((0, 21), dtype=np.int8)
            self.cache[key] = out
            return out
        c = cnt[sel]
        total = int(c.sum())
        rep_l = np.repeat(sel, c)
        starts = np.repeat(lo[sel], c)
        cum = np.cumsum(c) - c
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, c)
        ridx = self.ordR[starts + within]
        X = np.empty((total, 21), dtype=np.int8)
        X[:, :10] = self.TA[rep_l]
        X[:, 10:] = self.TB[ridx]
        self.cache[key] = X
        return X


def projective_missing(K, chunk=1 << 20):
    """Exact projective-line hitting certificate.

    Every nonzero c in F7^r is a scalar multiple of a unique representative
    with first nonzero coordinate 1.  A line has a bad word iff its
    representative misses one of the three +- value classes
    {+-1},{+-2},{+-3}.  Returns (n_lines, n_lines_missing_a_class).
    """
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    missing = 0
    lines = 0
    t0 = time.time()
    for f in range(r):
        free = r - 1 - f
        total = 7 ** free
        lines += total
        for s in range(0, total, chunk):
            e = min(total, s + chunk)
            idx = np.arange(s, e, dtype=np.int64)
            c = np.zeros((len(idx), r), dtype=np.int64)
            c[:, f] = 1
            z = idx
            for j in range(r - 1, f, -1):
                c[:, j] = z % 7
                z = z // 7
            V = (c @ K) % 7
            p1 = ((V == 1) | (V == 6)).any(axis=1)
            p2 = ((V == 2) | (V == 5)).any(axis=1)
            p3 = ((V == 3) | (V == 4)).any(axis=1)
            missing += int(np.sum(~(p1 & p2 & p3)))
    return lines, missing, round(time.time() - t0, 2)


def trie_decimal_custom_weights(D, p_list, wt_list, prec):
    """Decimal sequential-trie stats with arbitrary normalized weights p."""
    getcontext().prec = prec
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    ln7 = Decimal(7).ln()
    ln_cache = {}
    phi_cache = {}

    def dec_ln(x):
        v = ln_cache.get(x)
        if v is None:
            v = x.ln()
            ln_cache[x] = v
        return v

    def dec_phi(x):
        v = phi_cache.get(x)
        if v is None:
            v = L.phi_dec(x, ln7=ln7)
            phi_cache[x] = v
        return v

    p = list(p_list)
    wt = [int(t) for t in wt_list]
    u = L.dec_u(prec)
    ln1u = -u.ln()
    Ea = sum((p[i] * wt[i] for i in range(m)), Decimal(0))
    target = Ea * ln1u
    dig = (D + 1).astype(np.int64).tolist()
    groups = [(list(range(m)), Decimal(1))]
    EC, EL, EP, EH = [], [], [], []
    for lev in range(n):
        newgroups = []
        ec = el = ep = eh = Decimal(0)
        for idxs, pm in groups:
            b0, b1, b2 = [], [], []
            for r in idxs:
                c = dig[r][lev]
                if c == 0:
                    b0.append(r)
                elif c == 1:
                    b1.append(r)
                else:
                    b2.append(r)
            m0 = sum((p[r] for r in b0), Decimal(0))
            m1 = sum((p[r] for r in b1), Decimal(0))
            m2 = sum((p[r] for r in b2), Decimal(0))
            C = Decimal(0)
            for mm in (m0, m1, m2):
                if mm > 0:
                    q = mm / pm
                    C += q * q
                    eh -= mm * dec_ln(q)
            ec += pm * C
            el += pm * (-dec_ln(C))
            ep += pm * dec_phi(C)
            if m0 > 0:
                newgroups.append((b0, m0))
            if m1 > 0:
                newgroups.append((b1, m1))
            if m2 > 0:
                newgroups.append((b2, m2))
        EC.append(ec)
        EL.append(el)
        EP.append(ep)
        EH.append(eh)
        groups = newgroups
    Cfull = sum((x * x for x in p), Decimal(0))
    return {"Z": sum((p[i] * 0 for i in range(0)), Decimal(1)),
            "Ea": Ea, "target": target, "C_full": Cfull,
            "EC": EC, "EL": EL, "Ephi_levels": EP, "EH": EH,
            "R2": sum(EL, Decimal(0)) - target,
            "R_phi": sum(EP, Decimal(0)) - target,
            "R_J": -sum((dec_ln(x) for x in EC), Decimal(0)) - target,
            "R_full": -dec_ln(Cfull) - target,
            "HminusL": sum(EH, Decimal(0)) - target}


def main():
    t_all = time.time()
    getcontext().prec = 260
    print("loading candidate rows from w1 work file ...", flush=True)
    with open(W1_CANDIDATE, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    Knew = np.array(obj["K"], dtype=np.int64)
    K21 = np.array(A.K21, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)

    # ---------------- structure / rank / RREF ----------------
    chk("candidate_shape_10x30", Knew.shape == (10, 30), list(Knew.shape))
    chk("candidate_entries_F7", bool(np.all((Knew >= 0) & (Knew <= 6))))
    U = Knew[:7, :9]
    chk("candidate_is_F2B_U_K21_K9_0_structure",
        bool(np.array_equal(Knew[:7, 9:], K21)) and
        bool(np.array_equal(Knew[7:, :9], K9)) and
        bool(np.array_equal(Knew[7:, 9:], np.zeros((3, 21), dtype=np.int64))),
        {"U[:7,:9] nonzero count": int(np.count_nonzero(U))})
    tstar_neg = (-TSTAR) % 7
    chk("U_supported_only_column5_equals_minus_tstar",
        bool(np.array_equal(Knew[:7, 5], tstar_neg)) and
        int(np.count_nonzero(np.delete(Knew[:7, :9], 5, axis=1))) == 0,
        {"U_col5": Knew[:7, 5].tolist(),
         "minus_tstar": tstar_neg.tolist()})
    R, piv = L.rref_gf7(Knew)
    rank = len(piv)
    is_rref = bool(np.array_equal(R, Knew))
    chk("candidate_rank10", rank == 10, [int(x) for x in piv])
    chk("candidate_pivots_pin",
        [int(x) for x in piv] == [0, 2, 4, 5, 9, 10, 11, 12, 13, 20],
        [int(x) for x in piv])
    chk("candidate_not_RREF_matches_w1", not is_rref)
    chk("candidate_RREF_matches_w1_preserved",
        bool(np.array_equal(R, np.array(obj.get("RREF", R), dtype=np.int64)))
        if "RREF" in obj else True)

    # ---------------- hitting: factor scans + theorem + projective ------
    hit9 = H.scan_hitting(K9, chunk=200000, collect=False)
    hit21 = H.scan_hitting(K21, chunk=500000, collect=False)
    chk("factor_K9_hitting_bad0_342",
        hit9["bad"] == 0 and int(hit9["nonzero"]) == 342)
    chk("factor_K21_hitting_bad0_823542",
        hit21["bad"] == 0 and int(hit21["nonzero"]) == 823542)
    # projective method sanity on K9 and a deliberately broken K9
    l9, m9, _ = projective_missing(K9)
    K9bad = K9.copy()
    K9bad[:, 0] = 0
    hb = H.scan_hitting(K9bad, chunk=200000, collect=False)
    l9b, m9b, _ = projective_missing(K9bad)
    chk("projective_method_sanity_K9_valid_and_broken",
        l9 == 57 and m9 == 0 and hb["bad"] > 0 and m9b > 0,
        {"K9_lines": l9, "K9_missing": m9,
         "K9broken_brute_bad": int(hb["bad"]),
         "K9broken_lines": l9b, "K9broken_missing": m9b})
    DO_PROJ = "--projective" in sys.argv
    l21 = m21 = sec21 = None
    lnew = mnew = secnew = None
    if DO_PROJ:
        l21, m21, sec21 = projective_missing(K21)
        chk("K21_projective_hitting_bad0_lines_137257",
            l21 == 137257 and m21 == 0,
            {"lines": l21, "missing": m21, "seconds": sec21})
        print("  projective hitting scan K_new ...", flush=True)
        lnew, mnew, secnew = projective_missing(Knew)
        chk("Knew_projective_hitting_bad0_all_47079208_lines",
            lnew == 47079208 and mnew == 0,
            {"lines": lnew, "missing_lines": mnew, "seconds": secnew,
             "implies_all_nonzero_words": 6 * lnew,
             "nonzero_total": 7 ** 10 - 1})
    else:
        print("  projective hitting scan skipped (pass --projective; "
              "structural theorem + factor scans used here; 09 runs the "
              "full 282M brute scan)", flush=True)

    # ---------------- D via T21 cosets ----------------
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    C = T21Cosets(K21)
    c0 = C.coset(np.zeros(7, dtype=np.int64))
    cp = C.coset(TSTAR)
    cm = C.coset(((-TSTAR) % 7))
    D21_own, wt21_own = L.mitm_D(K21, split=(10, 11), return_weights=True)
    chk("T21_zero_coset_equals_D21_7721",
        c0.shape == (7721, 21) and L.set_equal_rows(c0, D21_own),
        {"zero_coset_size": int(c0.shape[0]),
         "plus_tstar_size": int(cp.shape[0]),
         "minus_tstar_size": int(cm.shape[0])})
    chk("T21_cosets_in_kernel",
        bool(np.all((c0.astype(np.int64) @ K21.T) % 7 == 0)) and
        bool(np.all((cp.astype(np.int64) @ K21.T) % 7 ==
                    TSTAR[None, :] % 7)) and
        bool(np.all((cm.astype(np.int64) @ K21.T) % 7 ==
                    ((-TSTAR) % 7)[None, :])))

    # assemble D_new = {(y,x): y in D9, x in T21(y_5 t*)}
    y5 = D9[:, 5].astype(np.int64)
    parts = []
    wts = []
    sizes = {0: len(c0), 1: len(cp), -1: len(cm)}
    for sval, X in ((0, c0), (1, cp), (-1, cm)):
        sel = np.nonzero(y5 == sval)[0]
        if len(sel) == 0 or len(X) == 0:
            continue
        yy = np.repeat(D9[sel], len(X), axis=0)
        xx = np.tile(X, (len(sel), 1))
        ww = (np.repeat(wt9[sel], len(X)).astype(np.int16) +
              np.tile(np.count_nonzero(X, axis=1).astype(np.int16),
                      len(sel)))
        parts.append(np.hstack([yy, xx]).astype(np.int8))
        wts.append(ww)
    Dnew = np.vstack(parts).astype(np.int8)
    wtnew = np.concatenate(wts).astype(np.int16)
    formula_size = int(sum(sizes[int(v)] for v in y5))
    chk("Dnew_size_equals_formula_355543",
        len(Dnew) == 355543 and len(Dnew) == formula_size,
        {"D_size": int(len(Dnew)), "formula_size": formula_size,
         "coset_sizes": [sizes[0], sizes[1], sizes[-1]]})
    chk("Dnew_rows_in_kernel_Knew",
        bool(np.all((Dnew.astype(np.int64) @ Knew.T) % 7 == 0)))
    codes = L.row_keys_int(Dnew)
    chk("Dnew_unique_rows", len(np.unique(codes)) == len(Dnew))
    # direct full-Knew MITM (15,15) set equality
    t0 = time.time()
    Ddir, wtdir, minfo = MC.mitm_D_chunked(Knew, split=(15, 15),
                                            chunk=1 << 20, progress=False)
    t_mitm = time.time() - t0
    wdir = np.count_nonzero(Ddir, axis=1)
    set_eq = (Ddir.shape == Dnew.shape and
              L.set_equal_rows(Ddir, Dnew))
    wh_eq = bool(np.array_equal(
        np.bincount(wdir, minlength=31),
        np.bincount(wtnew, minlength=31)))
    chk("Dnew_equals_direct_full_MITM_15_15",
        set_eq and wh_eq,
        {"D_formula": int(len(Dnew)), "D_direct": int(len(Ddir)),
         "set_equal": bool(set_eq), "weight_hist_equal": wh_eq,
         "seconds": round(t_mitm, 2)})
    dig = digest_lex(Dnew)
    wh = {str(i): int(c) for i, c in
          enumerate(np.bincount(wtnew, minlength=31)) if c}
    print("  Dnew size=%d MITM %.1fs digest=%s" %
          (len(Dnew), t_mitm, dig), flush=True)

    # ---------------- exact Decimal via coset decomposition --------------
    t0 = time.time()
    prec = 260
    getcontext().prec = prec
    u = L.dec_u(prec)
    upow = [Decimal(1)]
    for _ in range(31):
        upow.append(upow[-1] * u)
    ln1u = -u.ln()
    # coset Decimal tries
    cos = {0: L.trie_decimal(c0, prec=prec),
           1: L.trie_decimal(cp, prec=prec),
           -1: L.trie_decimal(cm, prec=prec)}
    print("  coset Decimal tries %.1fs sizes 7721/%d/%d" %
          (time.time() - t0, len(cp), len(cm)), flush=True)
    # prefix weighted distribution q_y ∝ u^{|y|} Z21(s(y))
    Zs = {0: cos[0]["Z"], 1: cos[1]["Z"], -1: cos[-1]["Z"]}
    raw = [upow[int(wt9[i])] * Zs[int(y5[i])] for i in range(len(D9))]
    Ztot = sum(raw, Decimal(0))
    py = [x / Ztot for x in raw]
    pre = trie_decimal_custom_weights(D9, py, wt9, prec)
    Q = {0: Decimal(0), 1: Decimal(0), -1: Decimal(0)}
    for i in range(len(D9)):
        Q[int(y5[i])] += py[i]
    Qsum = Q[0] + Q[1] + Q[-1]
    chk("coset_mass_sum_Q_equals_1", abs(Qsum - 1) < Decimal("1e-230"))
    Ea_pre = pre["Ea"]
    Ea_x = sum((Q[s] * cos[s]["Ea"] for s in (0, 1, -1)), Decimal(0))
    Ea_tot = Ea_pre + Ea_x
    target = Ea_tot * ln1u
    Ephi = sum(pre["Ephi_levels"], Decimal(0))
    ELsum = sum(pre["EL"], Decimal(0))
    EHsum = sum(pre["EH"], Decimal(0))
    for s in (0, 1, -1):
        Ephi += Q[s] * sum(cos[s]["Ephi_levels"], Decimal(0))
        ELsum += Q[s] * sum(cos[s]["EL_levels"], Decimal(0))
        EHsum += Q[s] * sum(cos[s]["EH_levels"], Decimal(0))
    # RJ: x-level expected collisions are Q-weighted averages of coset EC
    ec_levels = list(pre["EC"])
    for l in range(21):
        ec_levels.append(sum((Q[s] * cos[s]["EC"][l] for s in (0, 1, -1)),
                             Decimal(0)))
    RJ = -sum((x.ln() for x in ec_levels), Decimal(0)) - target
    # C_full = sum_{y in D9} py[y]^2 Cfull_{s(y)}
    Cfull = Decimal(0)
    for i in range(len(D9)):
        Cfull += py[i] * py[i] * cos[int(y5[i])]["C_full"]
    R2 = ELsum - target
    Rphi = Ephi - target
    Rfull = -Cfull.ln() - target
    HminusL = EHsum - target
    Ztot_d = Ztot
    exact = {"R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
             "HminusL": HminusL, "Ea": Ea_tot, "target": target,
             "Z": Ztot_d, "C_full": Cfull}
    chk("exact_decomposition_HminusL_equals_lnZ",
        abs(HminusL - Ztot.ln()) < Decimal("1e-230"),
        {"diff": str(HminusL - Ztot.ln())[:30]})
    chk("exact_decomposition_internal_identities",
        abs(Rphi + target - (sum(pre["Ephi_levels"]) +
                             sum(Q[s] * sum(cos[s]["Ephi_levels"])
                                 for s in (0, 1, -1)))) < Decimal("1e-230"))

    # direct Decimal120 over all 355,543 rows (independent cross-check)
    t0 = time.time()
    d120 = L.trie_decimal(Dnew, prec=120)
    t_d120 = time.time() - t0
    print("  direct Dnew Decimal120 %.1fs Rphi=%s" %
          (t_d120, str(d120["R_phi"])[:55]), flush=True)
    chk("direct_Decimal120_matches_exact_decomposition_lt_1e-100",
        all(abs(d120[k] - exact[k]) < Decimal("1e-100") for k in KEYS),
        {k: str(abs(d120[k] - exact[k]))[:28] for k in KEYS})

    base = Decimal(A.AUTH30_RPHI)
    delta = Rphi - base
    chk("candidate_strictly_lower_than_baseline_n30",
        delta < Decimal("-1e-8"), {"delta": str(delta)[:40]})
    chk("candidate_Rphi_positive_R2_RJ_positive_Rfull_negative",
        Rphi > 0 and R2 > 0 and RJ > 0 and Rfull < 0)
    # compare w1 floats
    w1_full = Decimal("1.3656332195662886")
    w1_add = Decimal("1.3656332195674619")
    chk("w1_full_float_agrees_with_exact_to_1e-11",
        abs(Rphi - w1_full) < Decimal("1e-11"),
        {"exact": str(Rphi)[:40], "w1_full": str(w1_full),
         "diff": str(Rphi - w1_full)[:30]})
    chk("w1_additive_float_agrees_with_exact_to_1e-11",
        abs(Rphi - w1_add) < Decimal("1e-11"),
        {"diff": str(Rphi - w1_add)[:30]})

    # naive w1 additive formula (p9 instead of q) for comparison
    p9_list = [upow[int(t)] for t in wt9]
    Z9 = sum(p9_list, Decimal(0))
    p9 = [x / Z9 for x in p9_list]
    naive_phi = sum(pre["Ephi_levels"], Decimal(0)) * Decimal(0)
    # compute Rphi_naive = Rphi9 + sum p9(y) Rphi_coset(s(y))
    # Rphi9 = sum Ephi(D9,p9) - E_p9|y| ln1u
    pre9 = trie_decimal_custom_weights(D9, p9, wt9, prec)
    rphi9 = sum(pre9["Ephi_levels"], Decimal(0)) - pre9["Ea"] * ln1u
    avg_coset = Decimal(0)
    for i in range(len(D9)):
        s = int(y5[i])
        rphi_s = sum(cos[s]["Ephi_levels"], Decimal(0)) - cos[s]["Ea"] * ln1u
        avg_coset += p9[i] * rphi_s
    naive = rphi9 + avg_coset
    chk("naive_w1_additive_formula_differs_due_to_Z21_variation",
        abs(naive - w1_add) < Decimal("1e-12") and
        abs(naive - Rphi) < Decimal("1e-10") and
        (naive - Rphi) != 0,
        {"naive": str(naive)[:40], "exact": str(Rphi)[:40],
         "naive_minus_exact": str(naive - Rphi)[:35],
         "Z21_0": str(Zs[0])[:35], "Z21_plus": str(Zs[1])[:35],
         "Z21_minus": str(Zs[-1])[:35],
         "rel_Zdiff_plus": str((Zs[1] - Zs[0]) / Zs[0])[:25],
         "rel_Zdiff_minus": str((Zs[-1] - Zs[0]) / Zs[0])[:25]})

    # coset R_phi values
    coset_info = {}
    for s, name in ((0, "0"), (1, "plus_tstar"), (-1, "minus_tstar")):
        coset_info[name] = {
            "size": int(len([c0, cp, cm][{0: 0, 1: 1, -1: 2}[s]])),
            "Z": str(cos[s]["Z"]),
            "Ea": str(cos[s]["Ea"]),
            "R_phi": str(cos[s]["R_phi"]),
            "R_phi_float": float(cos[s]["R_phi"]),
            "C_full": str(cos[s]["C_full"]),
        }
    chk("coset_Rphi_zero_equals_n21_baseline_and_pm_equal",
        abs(cos[0]["R_phi"] - Decimal(A.FACTOR_DEC["n21"]["R_phi"])) <
        Decimal("1e-160") and
        abs(cos[1]["R_phi"] - cos[-1]["R_phi"]) < Decimal("1e-200"),
        {"Rphi_zero": str(cos[0]["R_phi"])[:40],
         "Rphi_plus": str(cos[1]["R_phi"])[:40]})
    # float coset value matches w1 discovery 0.946302473908
    chk("coset_plus_Rphi_float_matches_w1_0.946302473908",
        abs(float(cos[1]["R_phi"]) - 0.946302473908) < 1e-11,
        float(cos[1]["R_phi"]))

    out = {
        "phase": 94, "member": "c7-e-w3",
        "script": "07_validate_w1_new_best.py",
        "seconds": round(time.time() - t_all, 2),
        "candidate_source": ("members/c7-e-w1/work/candidate_rows.json "
                             "(read as data only)"),
        "K_rows": Knew.tolist(),
        "column_order": ("B-first: columns 0..8 = K9 y-coordinates; "
                         "columns 9..29 = K21 x-coordinates"),
        "U": U.tolist(),
        "tstar": TSTAR.tolist(),
        "rank": rank, "pivots": [int(x) for x in piv],
        "is_canonical_RREF": is_rref,
        "hitting": {
            "factor_n21_bad": int(hit21["bad"]),
            "factor_n9_bad": int(hit9["bad"]),
            "theorem": ("c=(c1 in F7^7,c2 in F7^3), cK=(c1U+c2K9,c1K21); "
                        "c1!=0 hits via K21, c1=0,c2!=0 hits via K9 => "
                        "bad0/282475248 for every U"),
            "projective_lines_checked": (None if lnew is None
                                          else int(lnew)),
            "projective_lines_missing_class": (None if mnew is None
                                                else int(mnew)),
            "projective_seconds": secnew,
            "projective_implies_nonzero_words": (None if lnew is None
                                                  else 6 * int(lnew)),
            "projective_method_sanity": {
                "K9_lines": int(l9), "K9_missing": int(m9),
                "K9broken_brute_bad": int(hb["bad"]),
                "K9broken_missing_lines": int(m9b)},
            "w1_C_scan_external": "total_nonzero=282475248 bad_nonzero=0",
        },
        "D": {
            "size": int(len(Dnew)),
            "formula_size": formula_size,
            "coset_sizes": {"0": int(sizes[0]), "plus": int(sizes[1]),
                            "minus": int(sizes[-1])},
            "rows_in_kernel": True,
            "unique": True,
            "equals_direct_MITM_15_15": True,
            "MITM_seconds": round(t_mitm, 2),
            "digest_lex": dig,
            "weight_hist": wh,
            "weight_sum": int(wtnew.sum()),
            "matches_w1_D_size_355543": bool(len(Dnew) == 355543),
        },
        "cosets": coset_info,
        "exact_decimal_precision": prec,
        "exact_decimal": {k: str(exact[k]) for k in KEYS},
        "direct_decimal120": {k: str(d120[k]) for k in KEYS},
        "direct_decimal120_seconds": round(t_d120, 2),
        "baseline_Rphi_exact": str(base),
        "delta_vs_baseline": str(delta),
        "delta_vs_baseline_float": float(delta),
        "w1_reported_full_float": str(w1_full),
        "w1_reported_additive_float": str(w1_add),
        "naive_additive_formula": {
            "value": str(naive), "naive_minus_exact": str(naive - Rphi),
            "Z21": {"0": str(Zs[0]), "plus": str(Zs[1]),
                    "minus": str(Zs[-1])},
            "explanation": ("exact weights q_y are proportional to "
                            "u^{|y|} Z21(y_5 t*), not p9(y) * const; "
                            "Z21(s) differs slightly between syndromes, "
                            "so the naive p9 additive formula differs from "
                            "the true R_phi by ~1e-12.")},
        "classification": ("LOWER_N30" if delta < Decimal("-1e-80")
                           else ("TIE" if abs(delta) <= Decimal("1e-80")
                                 else "WORSE")),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "07_validate_w1_new_best.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    # also write a clean candidate rows file (ours) for the generic validator
    with open(os.path.join(OUT, "candidate_F2B_w1_new_best_rows.json"),
              "w") as fh:
        json.dump({"K": Knew.tolist(), "note": out["column_order"]}, fh,
                  indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
