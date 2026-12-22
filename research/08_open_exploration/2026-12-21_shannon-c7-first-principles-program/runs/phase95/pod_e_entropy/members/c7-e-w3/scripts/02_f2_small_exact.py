#!/usr/bin/env python3
"""Phase 95 c7-e-w3: small EXACT tests of the F2 coset-mixing formulas.

All computations here use tiny codes so every set below is enumerated by
brute force over {0,+1,-1}^n and every Decimal sum is explicit.

Definitions (matching own_lib / Phase94 coset spectrum):
  D_K = {d in {0,+-1}^n : K d^T = 0 mod 7}
  p_K(d) = u^{wt(d)} / Z_K,  Z_K = sum_{d in D_K} u^{wt(d)},
  u = 1/(2 cos(pi/7)) = root of u^3-2u^2-u+1.
  T_K(t) = {d in {0,+-1}^n : K d^T = t}, Z_K(t)=sum_{d in T_K(t)} u^{wt(d)}.
  R_phi(K) = sum_levels E_{p_K}[phi(C_level)] - E_{p_K}[wt] ln(1/u).

F2 code (B-first order: y in F7^9 first, x in F7^m last):
  K_new = [[U, K_m],[K_9, 0]],  y in D_9, x in T_m(-U y).
  D_new = {(y,x): y in D_9, x in T_m(-U y)}.
  p_new(y,x) = u^{wt(y)+wt(x)}/Z_new.
  Exact general decomposition:
     q_y = u^{wt(y)} Z_m(-U y) / Z_new,  Z_new=sum_y u^{wt(y)} Z_m(-U y)
     R_phi(new,B-first) = R_phi_pref(D_9,q) + sum_y q_y R_phi(T_m(-Uy)).
  If K_m is HITTING (some coordinate of every nonzero c K_m is in {3,4}),
  Fourier vanishing gives Z_m(t)=const for ALL t in F7^{rank}; then q_y=p_9
  and the additive-looking formula
     R_phi(new) = R_phi(9) + sum_{y in D_9} p_9(y) R_phi(T_m(-Uy))
  is EXACT.  It is NOT exact for a non-hitting K_m; corrected q formula is.

Cases: A both factors hitting; B K9 non-hitting, Km hitting; C Km
non-hitting (exactness of the corrected q formula; not a valid code family
unless hitting separately).  Also checks additivity at U=0 and probability
normalization/marginals/weights.
"""
import itertools
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def trits(n):
    return [np.array(x, dtype=np.int64) for x in itertools.product((0, 1, -1), repeat=n)]


def rows_mod7(X):
    return np.where(np.asarray(X) == -1, 6, X).astype(np.int64)


def all_cube(n):
    return np.array(list(itertools.product((0, 1, -1), repeat=n)), dtype=np.int64)


def is_hitting_brute(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    bad = 0
    for c in itertools.product(range(7), repeat=r):
        if not any(c):
            continue
        v = (np.array(c, dtype=np.int64) @ K) % 7
        if not np.any((v == 3) | (v == 4)):
            bad += 1
    return bad == 0, bad


def trie_dec_weights(D, p_list, wt_list, prec=100):
    """Decimal sequential-trie metrics for arbitrary normalized weights p."""
    getcontext().prec = prec
    D = np.asarray(D, dtype=np.int64)
    m, n = D.shape
    ln7 = Decimal(7).ln()
    u = L.dec_u(prec)
    ln1u = -u.ln()
    ln_cache = {}
    phi_cache = {}

    def dln(x):
        v = ln_cache.get(x)
        if v is None:
            v = x.ln()
            ln_cache[x] = v
        return v

    def dphi(x):
        v = phi_cache.get(x)
        if v is None:
            v = L.phi_dec(x, ln7=ln7)
            phi_cache[x] = v
        return v

    p = list(p_list)
    wt = [int(t) for t in wt_list]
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
                (b0 if c == 0 else b1 if c == 1 else b2).append(r)
            m0 = sum((p[r] for r in b0), Decimal(0))
            m1 = sum((p[r] for r in b1), Decimal(0))
            m2 = sum((p[r] for r in b2), Decimal(0))
            C = Decimal(0)
            for mm in (m0, m1, m2):
                if mm > 0:
                    qq = mm / pm
                    C += qq * qq
                    eh -= mm * dln(qq)
            cvals = (C,)
            ec += pm * C
            el += pm * (-dln(C))
            ep += pm * dphi(C)
            for bi, mm in ((b0, m0), (b1, m1), (b2, m2)):
                if mm > 0:
                    newgroups.append((bi, mm))
        EC.append(ec)
        EL.append(el)
        EP.append(ep)
        EH.append(eh)
        groups = newgroups
    Cfull = sum((x * x for x in p), Decimal(0))
    return {
        "Ea": Ea, "target": target, "C_full": Cfull,
        "EC": EC, "EL": EL, "Ephi_levels": EP, "EH": EH,
        "R2": sum(EL, Decimal(0)) - target,
        "R_phi": sum(EP, Decimal(0)) - target,
        "R_J": -sum((dln(x) for x in EC), Decimal(0)) - target,
        "R_full": -dln(Cfull) - target,
        "HminusL": sum(EH, Decimal(0)) - target,
    }


def main():
    t_all = time.time()
    getcontext().prec = 100
    prec = 100
    u = L.dec_u(prec)
    ln1u = -u.ln()
    upow = [Decimal(1)]
    for _ in range(10):
        upow.append(upow[-1] * u)

    K_hit = np.array([[1, 2, 3]], dtype=np.int64)
    K_nonhit = np.array([[1, 1, 1]], dtype=np.int64)
    hit_ok, bad_hit = is_hitting_brute(K_hit)
    nonhit_ok, bad_nonhit = is_hitting_brute(K_nonhit)
    chk("small_K_hit_is_hitting_bad0", hit_ok and bad_hit == 0, {"bad": bad_hit})
    chk("small_K_nonhit_is_not_hitting_badgt0", (not nonhit_ok) and bad_nonhit > 0,
        {"bad": bad_nonhit})

    U_list_A = [
        [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
        [1, 2, 3], [1, 1, 0], [3, 5, 6], [2, 2, 2], [6, 4, 1],
    ]
    U_list_B = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 2, 3], [1, 1, 0]]
    U_list_C = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 1], [1, 2, 3]]
    cases = []
    for U in U_list_A:
        cases.append(("A_hit_hit", K_hit, K_hit, U))
    for U in U_list_B:
        cases.append(("B_nonhit9_hitm", K_nonhit, K_hit, U))
    for U in U_list_C:
        cases.append(("C_hit9_nonhitm", K_hit, K_nonhit, U))

    cube_idx = {}
    rows = []
    for name, K9, Km, U in cases:
        K9 = np.asarray(K9, dtype=np.int64)
        Km = np.asarray(Km, dtype=np.int64)
        # small test: length-3 K9/Km; U entries are 3-vectors for the
        # single top row (r_m=1), shape r_m x 3.
        U = np.array(U, dtype=np.int64).reshape(Km.shape[0], 3)
        km_hit = is_hitting_brute(Km)[0]
        # General F2: n9=3, m=3, again use U of shape r_m x 3 (top rows).
        K9_ = K9
        Km_ = Km
        n9, m = 3, 3
        # Build K_new: top r_m rows [U, Km]; bottom r9 rows [K9, 0].
        top = np.hstack([U, Km_])
        bot = np.hstack([K9_, np.zeros((K9_.shape[0], m), dtype=np.int64)])
        Knew = np.vstack([top, bot]) % 7
        hbad = None
        hit_new, hbad = is_hitting_brute(Knew)
        # enumerate D9, T_m(t), Dnew by brute over full cubes
        C9 = all_cube(n9)
        y_rows = C9[np.all((C9 @ K9_.T) % 7 == 0, axis=1)]
        wt9 = np.count_nonzero(y_rows, axis=1).astype(np.int64)
        Cm = all_cube(m)
        tm_all = (Cm @ Km_.T) % 7
        # cosets keyed by tuple target
        cosets = {}
        for t in itertools.product(range(7), repeat=Km_.shape[0]):
            tvec = np.array(t, dtype=np.int64)
            sel = np.all(tm_all == tvec[None, :], axis=1)
            cosets[tuple(int(z) for z in t)] = Cm[sel]
        # Dnew formula
        parts = []
        for i, y in enumerate(y_rows):
            t = (-(U @ y)) % 7
            X = cosets[tuple(int(z) for z in t.tolist())]
            if len(X):
                parts.append(np.hstack([np.tile(y, (len(X), 1)), X]))
        Dform = (np.vstack(parts) if parts else np.zeros((0, n9 + m), dtype=np.int64))
        # brute Dnew over full cube
        Call = all_cube(n9 + m)
        Dbrute = Call[np.all((Call @ Knew.T) % 7 == 0, axis=1)]
        form_set = set(map(tuple, Dform.tolist()))
        brute_set = set(map(tuple, Dbrute.tolist()))
        set_eq = (form_set == brute_set)
        wt_brute = np.count_nonzero(Dbrute, axis=1).astype(np.int64) if len(Dbrute) else np.zeros(0, dtype=np.int64)
        # weight hist of Dform
        wt_form = np.count_nonzero(Dform, axis=1).astype(np.int64) if len(Dform) else np.zeros(0, dtype=np.int64)
        wh_eq = np.array_equal(np.bincount(wt_brute, minlength=n9 + m + 1),
                               np.bincount(wt_form, minlength=n9 + m + 1))
        # Decimal direct metrics of Dbrute
        direct = L.trie_decimal(Dbrute, prec=prec)
        # factor metrics
        d9 = L.trie_decimal(y_rows, prec=prec)
        cos_dec = {t: L.trie_decimal(X, prec=prec) if len(X) else None
                   for t, X in cosets.items()}
        Z9 = d9["Z"]
        p9 = [upow[int(w)] / Z9 for w in wt9]
        # hitting of Km => Z_m(t) constant?
        Zm = {}
        for t, X in cosets.items():
            if len(X):
                Zm[t] = sum((upow[int(w)] for w in wt_brute[:0]), Decimal(0))
                Zm[t] = sum((upow[int(np.count_nonzero(x))] for x in X), Decimal(0))
            else:
                Zm[t] = Decimal(0)
        Zm_vals = list(Zm.values())
        Zm_const = max(Zm_vals) - min(Zm_vals) < Decimal("1e-90")
        # corrected weights q_y
        raw = []
        for i, y in enumerate(y_rows):
            t = (-(U @ y)) % 7
            raw.append(upow[int(wt9[i])] * Zm[tuple(int(z) for z in t.tolist())])
        Znew_sum = sum(raw, Decimal(0))
        qy = [x / Znew_sum for x in raw]
        pref_q = trie_dec_weights(y_rows, qy, wt9, prec=prec)
        # RHS corrected
        rphi_corr = sum(pref_q["Ephi_levels"], Decimal(0))
        r2_corr = sum(pref_q["EL"], Decimal(0))
        rj_pref_ec = list(pref_q["EC"])
        for i, y in enumerate(y_rows):
            t = (-(U @ y)) % 7
            cd = cos_dec[tuple(int(z) for z in t.tolist())]
            if cd is None:
                continue
            rphi_corr += qy[i] * sum(cd["Ephi_levels"], Decimal(0))
            r2_corr += qy[i] * sum(cd["EL_levels"], Decimal(0))
            # note: mixing over y conditional on each y's t -> weighted EC
        Ea_corr = pref_q["Ea"] + sum(
            qy[i] * cos_dec[tuple(int(z) for z in ((-(U @ y)) % 7).tolist())]["Ea"]
            for i, y in enumerate(y_rows)
            if cos_dec[tuple(int(z) for z in ((-(U @ y)) % 7).tolist())] is not None)
        target_corr = Ea_corr * ln1u
        rphi_corr -= target_corr
        r2_corr -= target_corr
        # hitting Km formula with p9
        rphi_p9 = sum(d9["Ephi_levels"], Decimal(0))
        Ea_x_p9 = Decimal(0)
        for i, y in enumerate(y_rows):
            t = (-(U @ y)) % 7
            cd = cos_dec[tuple(int(z) for z in t.tolist())]
            if cd is None:
                continue
            rphi_p9 += p9[i] * sum(cd["Ephi_levels"], Decimal(0))
            Ea_x_p9 += p9[i] * cd["Ea"]
        target_p9 = (d9["Ea"] + Ea_x_p9) * ln1u
        rphi_p9 -= target_p9
        # probability normalization checks
        w_d = np.array([upow[int(w)] for w in wt_brute], dtype=object) if len(Dbrute) else np.zeros(0)
        Znew_direct = direct["Z"]
        norm_ok = abs(sum((upow[int(w)] for w in wt_brute), Decimal(0)) / Znew_direct - 1) < Decimal("1e-95")
        Z_identity = abs(Znew_direct - Z9 * (Zm_vals[0] if hit_ok else Decimal(1)) *
                         (Decimal(1) if hit_ok else Decimal(1))) if False else None
        # marginal p(y)=p9 if Zm const; here check via explicit sums
        py_observed = {}
        if len(Dbrute):
            idx_map = {tuple(v): i for i, v in enumerate(Dbrute.tolist())}
            for i, y in enumerate(y_rows):
                key = tuple(int(z) for z in y.tolist())
                mass = Decimal(0)
                for j, d in enumerate(Dbrute):
                    if tuple(int(z) for z in d[:n9].tolist()) == key:
                        mass += upow[int(wt_brute[j])] / Znew_direct
                py_observed[key] = mass
        marg_ok = True
        if Zm_const and len(Dbrute):
            for i, y in enumerate(y_rows):
                marg_ok &= abs(py_observed[tuple(int(z) for z in y.tolist())] - p9[i]) < Decimal("1e-95")
        Zm_identity_ok = (abs(Znew_direct - Z9 * Zm_vals[0]) < Decimal("1e-95")) if Zm_const else None
        chk("%s_U%s_Dform_equals_brute" % (name, U.reshape(-1).tolist()),
            set_eq and wh_eq and len(Dbrute) > 0,
            {"size": int(len(Dbrute)), "set_equal": bool(set_eq),
             "weight_hist_equal": bool(wh_eq)})
        chk("%s_U%s_exact_corrected_q_formula_lt_1e-70" % (name, U.reshape(-1).tolist()),
            abs(rphi_corr - direct["R_phi"]) < Decimal("1e-70") and
            abs(r2_corr - direct["R2"]) < Decimal("1e-70"),
            {"direct_Rphi": str(direct["R_phi"])[:55],
             "corr_Rphi": str(rphi_corr)[:55],
             "diff_Rphi": str(abs(rphi_corr - direct["R_phi"]))[:25],
             "diff_R2": str(abs(r2_corr - direct["R2"]))[:25]})
        if km_hit:
            chk("%s_U%s_Zm_const_when_Km_hitting_by_fourier" % (name, U.reshape(-1).tolist()),
                Zm_const, {"Zm_0": str(Zm_vals[0])[:40],
                           "Zm_span": str(max(Zm_vals) - min(Zm_vals))[:25]})
            chk("%s_U%s_p9_formula_exact_when_Km_hitting" % (name, U.reshape(-1).tolist()),
                abs(rphi_p9 - direct["R_phi"]) < Decimal("1e-70") and marg_ok and
                (Zm_identity_ok is True),
                {"diff_Rphi": str(abs(rphi_p9 - direct["R_phi"]))[:25],
                 "marginal_p9_ok": bool(marg_ok),
                 "Z_product_ok": Zm_identity_ok})
        else:
            chk("%s_U%s_nonhit_Km_Zm_varies_and_p9_formula_fails_but_q_works" %
                (name, U.reshape(-1).tolist()),
                (not Zm_const) and abs(rphi_corr - direct["R_phi"]) < Decimal("1e-70"),
                {"Zm_0": str(Zm_vals[0])[:35],
                 "Zm_span": str(max(Zm_vals) - min(Zm_vals))[:25],
                 "p9_minus_direct": str(rphi_p9 - direct["R_phi"])[:30]})
        rows.append({
            "case": name, "U": U.reshape(-1).tolist(),
            "K9_hitting": bool(is_hitting_brute(K9_)[0]),
            "Km_hitting": bool(is_hitting_brute(Km_)[0]),
            "Knew_hitting": bool(hit_new), "Knew_bad_count": int(hbad),
            "D_size": int(len(Dbrute)), "set_eq": bool(set_eq),
            "Zm_const": bool(Zm_const),
            "direct_R_phi": str(direct["R_phi"]),
            "corrected_q_R_phi": str(rphi_corr),
            "p9_formula_R_phi": str(rphi_p9),
            "corrected_minus_direct": str(rphi_corr - direct["R_phi"]),
            "p9_minus_direct": str(rphi_p9 - direct["R_phi"]),
            "Z_new_direct": str(Znew_direct),
            "Z9_times_Zm": str(Z9 * Zm_vals[0]) if Zm_const else None,
            "marginal_p_y_equals_p9": bool(marg_ok),
        })
        print("%-16s U=%-12s D=%3d hit=%s ZmConst=%s p9diff=%s qdiff=%s" %
              (name, U.reshape(-1).tolist(), len(Dbrute), hit_new, Zm_const,
               str(rphi_p9 - direct["R_phi"])[:12],
               str(rphi_corr - direct["R_phi"])[:12]), flush=True)

    # Additivity U=0 special exact check for both hitting case (D product)
    K9 = K_hit
    Km = K_hit
    U = np.zeros((1, 3), dtype=np.int64)
    Knew = np.vstack([np.hstack([U, Km]),
                      np.hstack([K9, np.zeros((1, 3), dtype=np.int64)])])
    Call = all_cube(6)
    Dbr = Call[np.all((Call @ Knew.T) % 7 == 0, axis=1)]
    dir_dec = L.trie_decimal(Dbr, prec=prec)
    Cm = all_cube(3)
    Dm = Cm[np.all((Cm @ K_hit.T) % 7 == 0, axis=1)]
    D9 = Dm
    dec_m = L.trie_decimal(Dm, prec=prec)
    dec_9 = L.trie_decimal(D9, prec=prec)
    chk("U0_additivity_Rphi_R2_RJ_Rfull_HminusL_exact_lt_1e-80",
        all(abs(dir_dec[k] - (dec_m[k] + dec_9[k])) < Decimal("1e-80")
            for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]),
        {k: str(dir_dec[k] - (dec_m[k] + dec_9[k]))[:25]
         for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]})
    chk("U0_Z_Cfull_multiply_exact",
        abs(dir_dec["Z"] - dec_m["Z"] * dec_9["Z"]) < Decimal("1e-80") and
        abs(dir_dec["C_full"] - dec_m["C_full"] * dec_9["C_full"]) < Decimal("1e-80"),
        {"Z": str(dir_dec["Z"])[:40], "Zprod": str(dec_m["Z"] * dec_9["Z"])[:40]})

    npass = sum(1 for c in CHECKS if c["ok"])
    res = {"phase": 95, "member": "c7-e-w3",
           "script": "02_f2_small_exact.py",
           "seconds": round(time.time() - t_all, 2),
           "setup": {
               "K_hit": K_hit.tolist(), "K_nonhit": K_nonhit.tolist(),
               "u_prefix": str(u)[:70],
               "note": ("tiny length-3 factors; case A both hitting, B K9 nonhit "
                        "Km hit, C Km nonhit.  Corrected q formula is exact in "
                        "every case; p9-formula is exact iff Zm(t) is constant, "
                        "which holds whenever Km is hitting (Fourier vanishing).")},
           "rows": rows,
           "checks_total": len(CHECKS), "checks_passed": npass,
           "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
           "checks": CHECKS}
    with open(os.path.join(OUT, "02_f2_small_exact.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), res["all_checks_ok"], time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
