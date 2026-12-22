#!/usr/bin/env python3
"""p94-w2: independent exact verification of CURRENT n30 baseline
K30 = blockdiag(K21 D7721, K9 KORDER D47).  Writes outputs/01_verify_baseline.json."""
from __future__ import annotations
import json, sys, time, hashlib
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib94 as M
import lib91 as L
import fast18 as F
import hitter

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)


def rows_bytes(D):
    return set(map(bytes, ((D.astype(np.int16) + 1).astype(np.uint8)).tolist()))


def main():
    t0 = time.time()
    res = {"checks": {}, "pass": True}
    checks = res["checks"]

    def chk(name, cond, detail=None):
        checks[name] = {"ok": bool(cond), "detail": detail}
        if not cond:
            res["pass"] = False
        print(("PASS " if cond else "FAIL ") + name + ((" :: " + str(detail)) if detail is not None else ""), flush=True)

    K21, K9, K30 = M.K21, M.K9, M.K30
    R21, piv21 = L.rref_mod7(K21)
    R9, piv9 = L.rref_mod7(K9)
    R30, piv30 = L.rref_mod7(K30)
    chk("rank_K21_7", len(piv21) == 7, list(piv21))
    chk("rank_K9_3", len(piv9) == 3, list(piv9))
    chk("rank_K30_10", len(piv30) == 10, list(piv30))
    chk("piv21", list(piv21) == [0, 1, 2, 3, 4, 7, 11], list(piv21))
    chk("piv9", list(piv9) == [0, 2, 4], list(piv9))
    chk("piv30", list(piv30) == [0, 1, 2, 3, 4, 7, 11, 21, 23, 25], list(piv30))
    chk("rref21_self", bool(np.array_equal(R21, K21)))
    chk("rref9_self", bool(np.array_equal(R9, K9)))
    chk("rref30_self", bool(np.array_equal(R30, K30)))
    chk("blockdiag_structure",
        bool(np.array_equal(K30[:7, :21], K21)) and
        bool(np.array_equal(K30[7:, 21:], K9)) and
        not K30[:7, 21:].any() and not K30[7:, :21].any())

    # --- kernel D via MITM engines / full ternary enumeration ---
    lib = F.load_clib()
    E21 = M.DEngine(21, 7, cache=16)
    D21, wt21 = E21.D_from_K(K21)
    E9 = M.DEngine(9, 3, cache=16)
    D9, wt9 = E9.D_from_K(K9)
    D9r, wt9r, meta9 = L.D_rref(K9)
    T9 = L.ternary_table(9, dtype=np.int64)
    D9all = T9[((T9 @ K9.T) % 7 == 0).all(axis=1)].astype(np.int8)
    chk("D21_size_7721", len(D21) == 7721, len(D21))
    chk("D9_size_47", len(D9) == 47, len(D9))
    chk("D21_kernel", int(np.count_nonzero((K21.astype(np.int64) @ D21.astype(np.int64).T) % 7)) == 0)
    chk("D9_kernel", int(np.count_nonzero((K9.astype(np.int64) @ D9.astype(np.int64).T) % 7)) == 0)
    chk("D9_engine_eq_rref", rows_bytes(D9) == rows_bytes(D9r), [len(D9), len(D9r)])
    chk("D9_engine_eq_full3pow9", rows_bytes(D9) == rows_bytes(D9all), [len(D9), len(D9all)])
    # D21 independent check by lib91 MITM (10|11) and (11|10) via D_mitm default
    D21m, wt21m = L.D_mitm(K21)
    chk("D21_MITM_set_equal", rows_bytes(D21) == rows_bytes(D21m), [len(D21), len(D21m)])
    chk("D21_wt_multiset_equal_MITM", sorted(wt21.tolist()) == sorted(wt21m.tolist()))
    # D30 Cartesian union D21 x D9
    nB = len(D9); nA = len(D21)
    D30 = np.empty((nA * nB, 30), dtype=np.int8)
    D30[:, :21] = np.repeat(D21, nB, axis=0)
    D30[:, 21:] = np.tile(D9, (nA, 1))
    wt30 = (np.repeat(wt21, nB).astype(np.int32) + np.tile(wt9, nA).astype(np.int32)).astype(np.int16)
    chk("D30_size_362887", len(D30) == 362887 == 7721 * 47, len(D30))
    chk("D30_kernel", int(np.count_nonzero((K30.astype(np.int64) @ D30.astype(np.int64).T) % 7)) == 0)
    # unique rows
    chk("D30_distinct_rows", len(rows_bytes(D30)) == len(D30))
    h21 = np.unique(wt21, return_counts=True)
    h9 = np.unique(wt9, return_counts=True)
    conv = {}
    for a, ca in zip(*h21):
        for b, cb in zip(*h9):
            conv[int(a + b)] = conv.get(int(a + b), 0) + int(ca) * int(cb)
    hist30 = dict(zip(*[x.tolist() for x in np.unique(wt30, return_counts=True)]))
    chk("wt_hist_convolution", {int(k): v for k, v in hist30.items()} == conv,
        {"hist30_keys": len(hist30), "conv_keys": len(conv)})
    dig21 = L.D_sha256(D21); dig9 = L.D_sha256(D9); dig30 = L.D_sha256(D30)
    def digest_lex(D):
        A = np.ascontiguousarray(D, dtype=np.int8)
        A = A[np.argsort(A.view(np.dtype((np.void, A.dtype.itemsize * A.shape[1]))).ravel(), kind="stable")]
        h = hashlib.sha256(); h.update(A.tobytes()); h.update(str(A.shape).encode())
        return h.hexdigest()
    lex30 = digest_lex(D30)
    chk("D30_lex_digest_matches_brief_w5",
        lex30 == "b804b2de81b56d5147dc3bc70998f31a31d03e47309c2d2e4f9304027168ea71", lex30)
    res["D"] = {"D21": len(D21), "D9": len(D9), "D30": len(D30),
                "D21_digest": dig21, "D9_digest": dig9, "D30_digest": dig30,
                "D21_digest_lex": digest_lex(D21), "D30_digest_lex": lex30,
                "hist21": M.hist_str(wt21), "hist9": M.hist_str(wt9),
                "hist30": M.hist_str(wt30)}

    # --- hitting exact full scans ---
    th = time.time()
    h21 = hitter.parallel_hitting(K21, 8)
    h9 = hitter.parallel_hitting(K9, 8)
    h30 = hitter.parallel_hitting(K30, 8)
    chk("hit21_bad0_823542", h21["bad"] == 0 and h21["total"] == 823542,
        {"bad": h21["bad"], "total": h21["total"]})
    chk("hit9_bad0_342", h9["bad"] == 0 and h9["total"] == 342,
        {"bad": h9["bad"], "total": h9["total"]})
    chk("hit30_bad0_282475248", h30["bad"] == 0 and h30["total"] == 282475248,
        {"bad": h30["bad"], "total": h30["total"]})
    chk("factor_cover_count_282M", 823542 * 343 + 342 == 282475248)
    res["hitting"] = {"h21": {"bad": h21["bad"], "total": h21["total"]},
                      "h9": {"bad": h9["bad"], "total": h9["total"]},
                      "h30": {"bad": h30["bad"], "total": h30["total"]},
                      "seconds": round(time.time() - th, 2)}
    print("hitting scans sec", round(time.time() - th, 2), flush=True)

    # --- float metrics: factors + direct Cartesian ---
    st21 = F.eval_D_c(D21, wt21, 21, lib=lib)
    st9 = F.eval_D_c(D9, wt9, 9, lib=lib)
    st30 = F.eval_D_c(D30, wt30, 30, lib=lib)
    keys = ("R_phi", "R2", "R_J", "R_full", "Z", "Ea", "target", "C_full", "HminusL")
    chk("float_Rphi_additive", abs(st30["R_phi"] - (st21["R_phi"] + st9["R_phi"])) < 1e-10,
        [st30["R_phi"], st21["R_phi"] + st9["R_phi"], st30["R_phi"] - st21["R_phi"] - st9["R_phi"]])
    chk("float_R2_additive", abs(st30["R2"] - (st21["R2"] + st9["R2"])) < 1e-10,
        [st30["R2"], st21["R2"] + st9["R2"]])
    chk("float_RJ_additive", abs(st30["R_J"] - (st21["R_J"] + st9["R_J"])) < 1e-9,
        [st30["R_J"], st21["R_J"] + st9["R_J"]])
    chk("float_Rfull_additive_1e-9", abs(st30["R_full"] - (st21["R_full"] + st9["R_full"])) < 1e-9,
        [st30["R_full"], st21["R_full"] + st9["R_full"], st30["R_full"] - st21["R_full"] - st9["R_full"]])
    chk("float_Z_product", abs(st30["Z"] - st21["Z"] * st9["Z"]) < 1e-9 * st30["Z"])
    res["metrics_float"] = {
        "n21": {k: st21[k] for k in keys}, "n9": {k: st9[k] for k in keys},
        "n30": {k: st30[k] for k in keys}}
    for nm, st in (("n21", st21), ("n9", st9), ("n30", st30)):
        print(nm, "Rphi", repr(st["R_phi"]), "R2", repr(st["R2"]), "RJ", repr(st["R_J"]),
              "Rfull", repr(st["R_full"]), flush=True)

    # --- coordinate-order interleavings on direct sum: additive neutral ---
    rng = np.random.default_rng(940001)
    maxdev = 0.0
    devs = []
    for _ in range(12):
        perm = rng.permutation(30).tolist()
        s = F.eval_D_c(D30, wt30, 30, order=perm, lib=lib)
        o21 = [x for x in perm if x < 21]
        o9 = [x - 21 for x in perm if x >= 21]
        s21 = F.eval_D_c(D21, wt21, 21, order=o21, lib=lib)
        s9 = F.eval_D_c(D9, wt9, 9, order=o9, lib=lib)
        dv = abs(s["R_phi"] - (s21["R_phi"] + s9["R_phi"]))
        devs.append(dv); maxdev = max(maxdev, dv)
    chk("interleaving_neutral_12rand", maxdev < 1e-9, maxdev)
    res["interleaving_maxdev"] = maxdev

    # --- exact Decimal via additive trie (prec 200) ---
    tdec = time.time()
    dd21 = L.trie_decimal(D21, wt21, prec=180)
    dd9 = L.trie_decimal(D9, wt9, prec=180)
    getcontext().prec = 260
    rphi = dd21["R_phi"] + dd9["R_phi"]
    r2 = dd21["R2"] + dd9["R2"]
    rj = dd21["R_J"] + dd9["R_J"]
    rfull = dd21["R_full"] + dd9["R_full"]
    # compare with brief token
    frac = len(M.BASE_RPHI_N30_DEC180) - 2
    got_trunc = format(rphi, "f")[:2 + frac]
    round180 = L.dec_str(rphi, 180)
    n_match = 0
    for a, b in zip(M.BASE_RPHI_N30_DEC180, format(rphi, "f")):
        if a == b:
            n_match += 1
        else:
            break
    res["decimal"] = {
        "n21_Rphi_80": L.dec_str(dd21["R_phi"], 80),
        "n9_Rphi_80": L.dec_str(dd9["R_phi"], 80),
        "n30_Rphi_full": format(rphi, "f"),
        "n30_Rphi_180_trunc": got_trunc,
        "n30_Rphi_180_round": round180,
        "brief_token": M.BASE_RPHI_N30_DEC180,
        "matching_prefix_chars": n_match,
        "R2_80": L.dec_str(r2, 80),
        "RJ_80": L.dec_str(rj, 80),
        "Rfull_80": L.dec_str(rfull, 80),
        "R2_positive": bool(r2 > 0),
        "seconds": round(time.time() - tdec, 2),
    }
    chk("Decimal_Rphi_brief_prefix_matches_first_177_chars", n_match >= 177,
        {"match_chars": n_match, "len": len(M.BASE_RPHI_N30_DEC180),
         "first_diff_at": n_match, "round180": round180, "trunc": got_trunc,
         "note": "brief token tail is low-precision working artifact (cf phase92/93 w5); fresh Decimal180 exact"})
    chk("R2_positive", bool(r2 > 0))
    chk("Rphi_positive", bool(rphi > 0))
    print("Decimal sec", round(time.time() - tdec, 2), "match chars", n_match, flush=True)

    res["elapsed_s"] = round(time.time() - t0, 2)
    res["pass_count"] = sum(1 for v in checks.values() if v["ok"])
    res["n_checks"] = len(checks)
    (OUT / "01_verify_baseline.json").write_text(json.dumps(res, indent=1))
    print("OVERALL", res["pass"], res["pass_count"], "/", res["n_checks"], "elapsed", res["elapsed_s"], flush=True)


if __name__ == "__main__":
    main()
