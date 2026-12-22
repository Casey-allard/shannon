#!/usr/bin/env python3
"""p91-w2: independent exact verification of CURRENT n27 baseline K27 =
blockdiag(K18 D2069, K9 K_ORDER D47).  Writes outputs/01_verify_baseline.json."""
from __future__ import annotations
import json, sys, time, hashlib
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)


def main():
    t0 = time.time()
    res = {"checks": {}, "pass": True}
    checks = res["checks"]

    def chk(name, cond, detail=None):
        checks[name] = {"ok": bool(cond), "detail": detail}
        if not cond:
            res["pass"] = False
        print(("PASS " if cond else "FAIL ") + name + ((" :: " + str(detail)) if detail is not None else ""))

    # 1. algebra
    K18, K9, K27 = L.K18, L.K9, L.K27
    R, piv = L.rref_mod7(K27)
    chk("rank9", len(piv) == 9, piv)
    chk("rref_K27_is_self", bool(np.array_equal(R, K27 % 7)))
    chk("pivots", list(piv) == [0, 1, 2, 3, 5, 9, 18, 20, 22], list(piv))
    chk("rank_K18", L.rank_mod7(K18) == 6)
    chk("rank_K9", L.rank_mod7(K9) == 3)
    chk("blockdiag", bool(np.array_equal(K27[:6, 18:], np.zeros((6, 9), dtype=np.int64))) and
        bool(np.array_equal(K27[6:, :18], np.zeros((3, 18), dtype=np.int64))))

    # 2. kernel D (factors via RREF enum; full via MITM) and Cartesian equality
    D18, wt18, meta18 = L.D_rref(K18)
    D9, wt9, meta9 = L.D_rref(K9)
    chk("D18_size_2069", len(D18) == 2069, len(D18))
    chk("D9_size_47", len(D9) == 47, len(D9))
    chk("D18_kernel", int(np.count_nonzero((K18.astype(np.int64) @ D18.astype(np.int64).T) % 7)) == 0)
    chk("D9_kernel", int(np.count_nonzero((K9.astype(np.int64) @ D9.astype(np.int64).T) % 7)) == 0)
    T9 = L.ternary_table(9, dtype=np.int64)
    S9 = (T9 @ K9.T) % 7
    D9b = T9[(S9 == 0).all(axis=1)].astype(np.int8)
    set9a = set(map(bytes, (D9.astype(np.int16) + 1).astype(np.int8).tolist()))
    set9b = set(map(bytes, (D9b.astype(np.int16) + 1).astype(np.int8).tolist()))
    chk("D9_rref_eq_all3pow9", set9a == set9b, len(set9a))

    D27c, wt27c = L.baseline_D27()
    chk("D27_size_97243", len(D27c) == 97243, len(D27c))
    chk("D27_kernel", int(np.count_nonzero((K27.astype(np.int64) @ D27c.astype(np.int64).T) % 7)) == 0)
    Dm, wtm = L.D_mitm(K27)
    sa = set(map(bytes, (D27c.astype(np.int16) + 1).astype(np.int8).tolist()))
    sb = set(map(bytes, (Dm.astype(np.int16) + 1).astype(np.int8).tolist()))
    chk("D27_MITM_equals_Cartesian_set", sa == sb, [len(sa), len(sb)])
    chk("D27_sha256", hashlib.sha256(b"".join(sorted(sa))).hexdigest() == L.D_sha256(D27c),
        L.D_sha256(D27c)[:16])
    chk("D27_kernel_multiset_equal_cart", sorted(wtm.tolist()) == sorted(wt27c.tolist()))
    hist = L.hist_of_wt(wt27c)
    res["D"] = {"D18": 2069, "D9": 47, "D27": int(len(D27c)),
                "D27_wt_hist": {str(k): v for k, v in hist.items()},
                "D27_digest_lex_plus1": L.D_sha256(D27c)}
    chk("wt_hist_convolution", all(
        hist.get(k, 0) == sum(
            int(wt18.tolist().count(a)) * int(wt9.tolist().count(b)) for a in set(wt18.tolist()) for b in set(wt9.tolist()) if a + b == k)
        for k in hist))

    # 3. hitting: factor exact + full 7^9-1 scan
    h18 = L.hitting_scan(K18)
    h9 = L.hitting_scan(K9)
    chk("hit18_bad0_117648", h18["bad"] == 0 and h18["total"] == 117648, {"bad": h18["bad"], "total": h18["total"]})
    chk("hit9_bad0_342", h9["bad"] == 0 and h9["total"] == 342, {"bad": h9["bad"], "total": h9["total"]})
    # factor cover count identity: (7^6-1)*7^3 + (7^3-1) = 7^9-1
    chk("factor_cover_count_40M", 117648 * 343 + 342 == 40353606)
    h27 = L.hitting_scan(K27)
    chk("hit27_full_bad0_40353606", h27["bad"] == 0 and h27["total"] == 40353606,
        {"bad": h27["bad"], "total": h27["total"]})
    res["hitting"] = {"h18": h18, "h9": h9, "h27": {"bad": h27["bad"], "total": h27["total"],
                                                    "hist_low": {str(k): v for k, v in h27["hist"].items() if k < 3}}}

    # 4. float metrics direct + additive
    st = L.trie_stats(D27c, wt27c)
    st18 = L.trie_stats(D18, wt18)
    st9 = L.trie_stats(D9, wt9)
    chk("float_Z_additive_product", abs(st["Z"] - st18["Z"] * st9["Z"]) < 1e-9 * st["Z"],
        [st["Z"], st18["Z"] * st9["Z"]])
    chk("float_Rphi_additive", abs(st["R_phi"] - (st18["R_phi"] + st9["R_phi"])) < 1e-11,
        [st["R_phi"], st18["R_phi"] + st9["R_phi"], st["R_phi"] - st18["R_phi"] - st9["R_phi"]])
    chk("float_R2_additive", abs(st["R2"] - (st18["R2"] + st9["R2"])) < 1e-11)
    chk("float_Rfull_additive", abs(st["R_full"] - (st18["R_full"] + st9["R_full"])) < 1e-11)
    res["metrics_float_direct"] = {k: st[k] for k in ("D_size", "Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full", "HminusL")}
    res["metrics_float_factors"] = {"n18": {k: st18[k] for k in ("R_phi", "R2", "R_J", "R_full", "Z", "Ea", "target", "C_full")},
                                    "n9": {k: st9[k] for k in ("R_phi", "R2", "R_J", "R_full", "Z", "Ea", "target", "C_full")}}

    # 5. order additivity / interleaving neutrality
    rng = np.random.default_rng(910001)
    maxdev = 0.0
    for _ in range(24):
        perm = rng.permutation(27).tolist()
        o18 = [x for x in perm if x < 18]
        o9 = [x - 18 for x in perm if x >= 18]
        s = L.trie_stats(D27c, wt27c, order=perm)
        s18 = L.trie_stats(D18, wt18, order=o18)
        s9 = L.trie_stats(D9, wt9, order=o9)
        dev = abs(s["R_phi"] - (s18["R_phi"] + s9["R_phi"]))
        maxdev = max(maxdev, dev)
    chk("interleaving_additivity_24rand", maxdev < 1e-11, maxdev)
    res["interleaving_maxdev"] = maxdev

    # 6. Decimal from factors (independent high precision) + compare brief
    tdec = time.time()
    dd18 = L.trie_decimal(D18, wt18, prec=180)
    dd9 = L.trie_decimal(D9, wt9, prec=180)
    getcontext().prec = 260
    rphi_sum = dd18["R_phi"] + dd9["R_phi"]
    rphi_s = L.dec_str(rphi_sum, 180)
    frac_digits = len(L.BASE_RPHI_DEC180) - 2
    rphi_trunc = format(rphi_sum, "f")[:2 + frac_digits]
    res["decimal_factors"] = {
        "R_phi_n18_80": L.dec_str(dd18["R_phi"], 80),
        "R_phi_n9_80": L.dec_str(dd9["R_phi"], 80),
        "R_phi_sum_180": rphi_s,
        "R_phi_sum_full": format(rphi_sum, "f"),
        "R_phi_sum_trunc_brief_len": rphi_trunc,
        "R2_sum_60": L.dec_str(dd18["R2"] + dd9["R2"], 60),
        "R_J_sum_60": L.dec_str(dd18["R_J"] + dd9["R_J"], 60),
        "R_full_sum_60": L.dec_str(dd18["R_full"] + dd9["R_full"], 60),
        "Ea_sum_60": L.dec_str(dd18["Ea"] + dd9["Ea"], 60),
        "target_sum_60": L.dec_str(dd18["target"] + dd9["target"], 60),
        "Cfull_prod_60": L.dec_str(dd18["C_full"] * dd9["C_full"], 60),
        "Z_prod_60": L.dec_str(dd18["Z"] * dd9["Z"], 60),
        "HminusL_sum_60": L.dec_str(dd18["HminusL"] + dd9["HminusL"], 60),
        "seconds": round(time.time() - tdec, 3),
    }
    chk("Decimal_Rphi_trunc_matches_brief", rphi_trunc == L.BASE_RPHI_DEC180,
        {"got_trunc": rphi_trunc, "brief": L.BASE_RPHI_DEC180, "brief_frac_digits": frac_digits,
         "round180": rphi_s})
    chk("R2_positive", (dd18["R2"] + dd9["R2"]) > 0)
    chk("Rphi_positive", rphi_sum > 0)

    res["elapsed_s"] = round(time.time() - t0, 3)
    res["pass_count"] = sum(1 for v in checks.values() if v["ok"])
    res["n_checks"] = len(checks)
    (OUT / "01_verify_baseline.json").write_text(json.dumps(res, indent=1))
    print("OVERALL", res["pass"], res["pass_count"], "/", res["n_checks"], "elapsed", res["elapsed_s"])


if __name__ == "__main__":
    main()
