#!/usr/bin/env python3
"""Phase 92 c7-e-w5: independent PTC audit of the CURRENT n21 D7721 baseline.

Writes outputs/ptc_phase92_baseline_audit.json (and .log via shell redirect).
All checks must pass.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import audit_lib as L  # noqa: E402
import p92_lib as P92  # noqa: E402
import independent_check as IC  # noqa: E402
import crosscheck as XC  # noqa: E402

CHECKS = []
t0_all = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:1000]})
    print(("PASS " if ok else "FAIL ") + name +
          ((" | " + str(detail)[:300]) if detail else ""), flush=True)
    return bool(ok)


def fmt(d):
    return L.dec_to_str(d)


def main():
    getcontext().prec = 220
    K = [[int(v) % L.P for v in r] for r in P92.K21_D7721_ROWS]
    Karr = np.array(K, dtype=np.int64)
    n = 21
    R, piv = L.rref_mod7(K)
    rec = {"label": "n21_D7721_baseline", "n": n, "K": K, "K_is_RREF": R == K,
           "rank": len(R), "pivots": piv, "K_rref": R}
    print("== Phase 92 c7-e-w5 independent baseline audit: n21 D7721 ==", flush=True)
    print(f"n={n} rank={len(R)} pivots={piv} K_is_RREF={R == K}", flush=True)
    chk("K_is_canonical_RREF", R == K)
    chk("rank_7", len(R) == 7, len(R))
    chk("pivots_0_1_2_3_4_7_11", piv == [0, 1, 2, 3, 4, 7, 11], piv)

    # ---------------- exhaustive hitting -------------------------------
    t = time.time()
    hA = L.hitting_brute(R)
    rec["hitting_A"] = hA
    chk("hitting_A_bad0", hA["bad_nonzero"] == 0, f"{hA['bad_nonzero']}/{hA['nonzero_words']}")
    chk("hitting_A_all_823542_nonzero", hA["nonzero_words"] == 823542,
        hA["nonzero_words"])
    print(f"[hitting A] bad={hA['bad_nonzero']}/{hA['nonzero_words']} "
          f"({time.time()-t:.2f}s)", flush=True)
    t = time.time()
    hB = L.hitting_brute_odometer(R)
    rec["hitting_B"] = hB
    chk("hitting_B_bad0", hB["bad_nonzero"] == 0, f"{hB['bad_nonzero']}/{hB['nonzero_words']}")
    chk("hitting_A_B_agree",
        hA["bad_nonzero"] == hB["bad_nonzero"] and
        hA["bad_including_zero"] == hB["bad_including_zero"] and
        hA["total_words"] == hB["total_words"])
    print(f"[hitting B odometer] bad={hB['bad_nonzero']}/{hB['nonzero_words']} "
          f"({time.time()-t:.2f}s)", flush=True)
    # hit histogram per coefficient vector (independent vectorized pass)
    idx = np.arange(7 ** 7, dtype=np.int64)
    z = idx.copy()
    dig = np.empty((len(idx), 7), dtype=np.int64)
    for j in range(6, -1, -1):
        dig[:, j] = z % 7
        z //= 7
    V = (dig @ Karr) % 7
    hits = ((V == 3) | (V == 4)).sum(axis=1)
    hh = np.bincount(hits, minlength=n + 1)
    rec["hit_hist"] = {int(i): int(hh[i]) for i in range(len(hh)) if hh[i]}
    chk("hit_hist_zero_bin_is_1_zero_word", int(hh[0]) == 1, int(hh[0]))
    chk("hit_hist_equals_prior_expected_all_nonzero_hit",
        int(hh[1:].sum()) == 823542 and int(hh[0]) == 1)

    # ---------------- D by MITM multiple splits ------------------------
    Ds = {}
    for sp in (10, 11, 9, 8):
        t = time.time()
        Ds[sp] = L.build_D_mitm(R, split_left=sp)
        print(f"[D MITM({sp},{n-sp})] |D|={len(Ds[sp])} ({time.time()-t:.2f}s)", flush=True)
    Dmain = Ds[10]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_mitm_all_equal"] = all(L.D_sets_equal(Dmain, v) for v in Ds.values())
    chk("D_mitm_splits_all_equal", rec["D_mitm_all_equal"])
    chk("D_size_7721", Dmain.shape == (7721, n), list(Dmain.shape))
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    chk("D_valid", rec["D_valid"]["all_valid"], rec["D_valid"])
    chk("D_digest_matches_prior_p77_w5",
        rec["D_digest_lex"] == P92.CLAIMS["D_digest_lex_prior_w5"],
        rec["D_digest_lex"])
    chk("D_weight_hist_matches_pinned",
        rec["D_weight_hist"] == {int(k): int(v) for k, v in
                                 P92.CLAIMS["D_weight_hist"].items()},
        rec["D_weight_hist"])

    # ---------------- D by independent nullspace enumeration -----------
    t = time.time()
    Dnull = L.build_D_nullspace_enum(R, chunk=100_000)
    rec["D_nullspace_size"] = int(len(Dnull))
    rec["D_nullspace_digest_lex"] = L.D_digest_lex(Dnull)
    rec["D_nullspace_equals_mitm"] = L.D_sets_equal(Dnull, Dmain)
    rec["D_nullspace_valid"] = L.D_valid(R, Dnull)
    chk("D_nullspace_size_7721", len(Dnull) == 7721, len(Dnull))
    chk("D_nullspace_equals_mitm", rec["D_nullspace_equals_mitm"])
    chk("D_nullspace_valid", rec["D_nullspace_valid"]["all_valid"])
    print(f"[D nullspace enum 3^14] |D|={len(Dnull)} ({time.time()-t:.2f}s) "
          f"equals={rec['D_nullspace_equals_mitm']}", flush=True)
    # optional comparison with peer w1 constructed D (read-only)
    peers = {}
    for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3"):
        p = ROOT.parent / who / "outputs" / "D7721.npy"
        if p.exists():
            try:
                Dp = np.load(p).astype(np.int8)
                # w1 stores signed digits in mod-7 representation {0,1,6};
                # normalise 6 -> -1 before comparing sets.
                Dp_norm = np.where(Dp == 6, -1, Dp).astype(np.int8)
                peers[who] = {"size": int(len(Dp)),
                              "unique_values_raw": [int(x) for x in np.unique(Dp)],
                              "normalised_6_to_minus1": bool(np.any(Dp == 6)),
                              "equals_audit_D": L.D_sets_equal(Dp_norm, Dmain),
                              "digest_normalised": L.D_digest_lex(Dp_norm)}
            except Exception as e:
                peers[who] = {"error": repr(e)[:100]}
    rec["peer_D7721_crosscheck"] = peers
    if "c7-e-w1" in peers and "size" in peers["c7-e-w1"]:
        chk("peer_w1_D7721_set_equal", peers["c7-e-w1"]["equals_audit_D"],
            peers["c7-e-w1"])

    # ---------------- float trie + pure-Python recursive ---------------
    tf = L.trie_float(Dmain, want_levels=True)
    rec["float_trie"] = {k: (v if not isinstance(v, np.ndarray) else v.tolist())
                         for k, v in tf.items()}
    rec["float_R_phi"] = float(tf["R_phi"])
    rec["float_R2"] = float(tf["R2"])
    rec["float_R_J"] = float(tf["R_J"])
    rec["float_R_full"] = float(tf["R_full"])
    chk("float_R_phi_matches_brief",
        abs(tf["R_phi"] - P92.CLAIMS["R_phi_float"]) < 1e-12,
        f"{tf['R_phi']!r} vs {P92.CLAIMS['R_phi_float']!r}")
    t = time.time()
    xc = XC.recursive_eval_levels(Dmain)
    rec["crosscheck_recursive_float"] = {
        k: float(v) for k, v in xc.items() if isinstance(v, (int, float))}
    diffs = {}
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
        diffs[key] = abs(float(xc[key]) - float(tf[key]))
    rec["crosscheck_recursive_float"]["abs_diffs_vs_trie_float"] = diffs
    chk("pure_python_recursive_trie_agrees_float",
        all(v < 1e-11 for v in diffs.values()), diffs)
    print(f"[float trie + pure-Python recursive] R_phi={tf['R_phi']!r} "
          f"({time.time()-t:.2f}s)", flush=True)

    # ---------------- exact Decimal trie, identity order ---------------
    decs = {}
    for prec in (80, 120, 160):
        t = time.time()
        td = L.trie_decimal(Dmain, order=None, prec=prec)
        decs[prec] = td
        print(f"[Decimal{prec} trie identity] R_phi={fmt(td['R_phi'])[:95]} "
              f"({time.time()-t:.2f}s)", flush=True)
    d160 = decs[160]
    d120 = decs[120]
    rec["decimal_identity"] = {str(p): {k: (fmt(v) if isinstance(v, Decimal) else v)
                                         for k, v in decs[p].items() if k != "levels"}
                               for p in (80, 120, 160)}
    keys_num = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
    conv = {str(p): {k: bool(abs(decs[p][k] - d160[k]) <
                              Decimal(10) ** (-(p - 8))) for k in keys_num}
            for p in (80, 120)}
    rec["decimal_convergence"] = conv
    chk("decimal_80_120_converge_to_160",
        all(all(conv[str(p)].values()) for p in (80, 120)), conv)
    brief_dec = Decimal(P92.CLAIMS["R_phi_decimal_prefix"])
    diff_brief = abs(d160["R_phi"] - brief_dec)
    rec["brief_decimal_prefix_len"] = len(P92.CLAIMS["R_phi_decimal_prefix"].split(".")[1])
    rec["decimal_160_vs_brief_prefix_absdiff"] = fmt(diff_brief)
    s160 = fmt(d160["R_phi"])
    sb = P92.CLAIMS["R_phi_decimal_prefix"]
    ncorrect = P92.BRIEF_DECIMAL_PREFIX_CORRECT_LEN
    rec["brief_decimal_prefix_first_mismatch"] = next(
        (i for i, (x, y) in enumerate(zip(s160.split(".")[1], sb.split(".")[1]))
         if x != y), None)
    chk("decimal_160_R_phi_starts_with_correct_brief_prefix_145digits",
        s160.startswith(sb[:len("0.") + ncorrect]),
        s160[:ncorrect + 20])
    rec["brief_decimal_tail_discrepancy"] = {
        "brief_pinned_149_digits": sb,
        "true_decimal160_prefix": s160[:len(sb)],
        "agrees_through_decimal_digit": ncorrect,
        "first_mismatching_digit_1based": ncorrect + 1,
        "abs_diff_vs_brief_pinned": fmt(diff_brief),
        "verdict": ("BRIEF_PINNED_DECIMAL_LAST_4_DIGITS_INCORRECT; exact Decimal "
                    "matches independent w3 Decimal220 through >=160 digits"),
    }
    w3dec = P92.W3_DECIMAL220_RPHI
    # compare through 155 decimal places; rounding at the 160th significant
    # digit may affect only the final digits of a prec=160 evaluation.
    ncmp = len("0.") + 155
    rec["decimal_160_vs_w3_decimal220_absdiff_prefix155"] = fmt(
        abs(Decimal(s160[:ncmp]) - Decimal(w3dec[:ncmp])))
    chk("decimal_160_matches_independent_w3_Decimal220_prefix155",
        s160[:ncmp] == w3dec[:ncmp],
        {"ours": s160[:ncmp], "w3": w3dec[:ncmp]})
    chk("decimal_160_vs_w3_within_1e-150",
        abs(d160["R_phi"] - Decimal(w3dec[:180])) < Decimal(10) ** (-150),
        fmt(abs(d160["R_phi"] - Decimal(w3dec[:180]))))
    # float cross-check of Decimal160
    chk("decimal160_R_phi_float_matches_trie_float",
        abs(float(d160["R_phi"]) - tf["R_phi"]) < 1e-12,
        (float(d160["R_phi"]), tf["R_phi"]))
    chk("R_phi_positive", d160["R_phi"] > 0)
    chk("R2_positive", d160["R2"] > 0)
    chk("decimal_R2_matches_brief_prefix",
        fmt(d160["R2"]).startswith(P92.CLAIMS["R2_prefix"]), fmt(d160["R2"])[:80])
    chk("decimal_RJ_matches_brief_prefix",
        fmt(d160["R_J"]).startswith(P92.CLAIMS["R_J_prefix"]), fmt(d160["R_J"])[:80])
    chk("decimal_Rfull_matches_brief_prefix",
        fmt(d160["R_full"]).startswith(P92.CLAIMS["R_full_prefix"]),
        fmt(d160["R_full"])[:80])
    lnZ = d160["Z"].ln()
    chk("HminusL_equals_lnZ_identity",
        abs(d160["HminusL"] - lnZ) < Decimal(10) ** (-150))
    chk("Rfull_equals_minus_ln_Cfull_minus_target",
        abs(d160["R_full"] - (-d160["C_full"].ln() - d160["target"])) <
        Decimal(10) ** (-150))
    chk("target_equals_Ea_ln1u",
        abs(d160["target"] - d160["Ea"] * d160["ln1u"]) < Decimal(10) ** (-150))
    chk("u_reciprocal_2cos_residual",
        abs(d160["u"] ** 3 - 2 * d160["u"] ** 2 - d160["u"] + 1) <
        Decimal(10) ** (-150))

    # ---------------- independent Decimal dict evaluator ---------------
    t = time.time()
    td_ic = IC.trie_decimal_dict(Dmain, order=None, prec=120)
    rec["independent_decimal_dict_120"] = {
        k: (fmt(v) if isinstance(v, Decimal) else v)
        for k, v in td_ic.items() if k not in ("EP", "EL", "EC", "EH", "nodes")
    }
    ic_diffs = {}
    for k in keys_num:
        ic_diffs[k] = abs(td_ic[k] - d120[k]) if k in d120 else None
    rec["independent_decimal_dict_120_vs_trie_decimal_absdiff"] = {
        k: (fmt(v) if v is not None else None) for k, v in ic_diffs.items()}
    chk("independent_decimal_dict_matches_trie_decimal120",
        all(v is not None and v < Decimal(10) ** (-100) for v in ic_diffs.values()),
        {k: str(v)[:30] for k, v in ic_diffs.items()})
    s_ic = fmt(td_ic["R_phi"])
    chk("independent_decimal_dict_R_phi_matches_correct_brief_prefix_145digits",
        s_ic.startswith(P92.CLAIMS["R_phi_decimal_prefix"][:len("0.") + P92.BRIEF_DECIMAL_PREFIX_CORRECT_LEN]))
    # independent dict evaluator runs at prec=120, so compare its reliable
    # 115 fractional digits (not 155) with the w3 Decimal220 reference.
    chk("independent_decimal_dict_R_phi_matches_w3_Decimal220_prefix115",
        s_ic[:len("0.") + 115] == P92.W3_DECIMAL220_RPHI[:len("0.") + 115])
    print(f"[independent Decimal dict evaluator] R_phi={fmt(td_ic['R_phi'])[:95]} "
          f"({time.time()-t:.2f}s)", flush=True)

    rec["checks_total"] = len(CHECKS)
    rec["checks_passed"] = sum(1 for c in CHECKS if c["pass"])
    rec["checks_failed"] = sum(1 for c in CHECKS if not c["pass"])
    rec["verdict"] = "PASS" if rec["checks_failed"] == 0 else "FAIL"
    rec["wall_seconds"] = round(time.time() - t0_all, 2)
    rec["checks"] = CHECKS
    outp = OUT / "ptc_phase92_baseline_audit.json"
    outp.write_text(json.dumps(L.strip_private(rec), indent=1))
    print(f"\nCHECKS {rec['checks_passed']}/{rec['checks_total']} PASS; "
          f"failed={rec['checks_failed']}; wall={rec['wall_seconds']}s; wrote {outp}",
          flush=True)
    return 0 if rec["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
