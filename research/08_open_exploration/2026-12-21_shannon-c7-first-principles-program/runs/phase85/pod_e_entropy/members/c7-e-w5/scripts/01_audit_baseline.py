#!/usr/bin/env python3
"""Phase 85 c7-e-w5 baseline audit: n15 D563 canonical RREF (brief-pinned)."""
from __future__ import annotations

import json
import os
import sys
import time
from decimal import Decimal, getcontext

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")
os.makedirs(OUT, exist_ok=True)

CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:600]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:240]) if detail else ""))


def audit_one(K, label, dec_prec=(100, 180), do_direct=True):
    K = [[int(v) % L.P for v in row] for row in K]
    R, piv = L.rref_mod7(K)
    n = len(K[0])
    is_rref = (R == K)
    rec = {"label": label, "n": n, "K": K, "is_rref": is_rref,
           "rank": len(R), "pivots": piv, "K_rref": R}
    print(f"[{label}] rank={len(R)} pivots={piv} is_rref={is_rref}")
    # ---- hitting: two independent enumerations ----
    hA = L.hitting_brute(R)
    print(f"[{label}] hitting A: bad={hA['bad_nonzero']}/{hA['nonzero_words']} ({hA['method']})")
    t0 = time.time()
    hB = L.hitting_brute_odometer(R)
    print(f"[{label}] hitting B: bad={hB['bad_nonzero']}/{hB['nonzero_words']} ({hB['method']}) {time.time()-t0:.1f}s")
    rec["hitting_A"] = hA
    rec["hitting_B"] = hB
    rec["hitting_agree"] = (hA["bad_nonzero"] == hB["bad_nonzero"]
                            and hA["bad_including_zero"] == hB["bad_including_zero"]
                            and hA["rank"] == hB["rank"])
    # ---- D: multiple MITM splits + direct box scan ----
    Ds = {}
    for sp in (7, 8, 6, 9):
        t0 = time.time()
        D = L.build_D_mitm(R, split_left=sp)
        Ds[sp] = D
        print(f"[{label}] D MITM split({sp},{n-sp}): |D|={len(D)} {time.time()-t0:.2f}s")
    Dmain = Ds[7]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_mitm_sets_equal_all"] = all(L.D_sets_equal(Dmain, v) for v in Ds.values())
    if do_direct:
        t0 = time.time()
        Dd = L.build_D_direct(R)
        print(f"[{label}] D direct 3^{n}: |D|={len(Dd)} {time.time()-t0:.2f}s")
        rec["D_size_direct"] = int(len(Dd))
        rec["D_direct_equals_mitm"] = L.D_sets_equal(Dd, Dmain)
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    rec["D_zero_included"] = bool(np.any(np.all(Dmain == 0, axis=1)))
    # weight polynomial check: sum of weights = 3^n box total relation? not relevant.
    # ---- metrics float ----
    t0 = time.time()
    tf = L.trie_float(Dmain, want_levels=True)
    print(f"[{label}] float metrics {time.time()-t0:.2f}s: Rphi={tf['R_phi']!r} R2={tf['R2']!r} RJ={tf['R_J']!r} Rfull={tf['R_full']!r}")
    rec["float"] = tf
    # ---- Decimal at two precisions ----
    dec = {}
    for prec in dec_prec:
        t0 = time.time()
        td = L.trie_decimal(Dmain, prec=prec)
        print(f"[{label}] Decimal{prec} ({time.time()-t0:.1f}s): Rphi={L.dec_to_str(td['R_phi'])[:80]}...")
        dd = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v) for k, v in td.items()}
        dec[str(prec)] = dd
    rec["decimal"] = dec
    # precision stability: digits common between prec 100 and 180
    r100 = Decimal(dec["100"]["R_phi"])
    r180 = Decimal(dec["180"]["R_phi"])
    diff = abs(r100 - r180)
    rec["decimal_precision_stability"] = {
        "abs_diff_Rphi_100_vs_180": L.dec_to_str(diff),
        "Rphi_180": dec["180"]["R_phi"],
        "R2_180": dec["180"]["R2"],
        "RJ_180": dec["180"]["R_J"],
        "Rfull_180": dec["180"]["R_full"],
        "HminusL_180": dec["180"]["HminusL"],
        "target_180": dec["180"]["target"],
        "Ea_180": dec["180"]["Ea"],
        "Z_180": dec["180"]["Z"],
        "C_full_180": dec["180"]["C_full"],
        "lnZ_180": dec["180"]["lnZ"],
    }
    return rec


def main():
    t_all = time.time()
    print("=" * 78)
    print("PTC Phase 85 baseline audit: n15 D563 canonical RREF from PHASE85_BRIEF")
    print("=" * 78)
    K = L.K15_D563
    rec = audit_one(K, "n15_D563_brief", dec_prec=(100, 180), do_direct=True)
    cl = L.BASELINE_CLAIMS
    chk("baseline_rank", rec["rank"] == cl["rank"], rec["rank"])
    chk("baseline_pivots", rec["pivots"] == cl["pivots"], rec["pivots"])
    chk("baseline_is_exact_RREF", rec["is_rref"])
    chk("baseline_D", rec["D"] == cl["D"], rec["D"])
    chk("baseline_D_mitm_splits_all_equal", rec["D_mitm_sets_equal_all"])
    chk("baseline_D_direct_equals_mitm", rec["D_direct_equals_mitm"])
    chk("baseline_D_valid", rec["D_valid"]["all_valid"], rec["D_valid"])
    chk("baseline_D_zero_included", rec["D_zero_included"])
    chk("baseline_hitting_ok_A", rec["hitting_A"]["bad_nonzero"] == cl["bad"], rec["hitting_A"]["bad_nonzero"])
    chk("baseline_hitting_ok_B", rec["hitting_B"]["bad_nonzero"] == cl["bad"], rec["hitting_B"]["bad_nonzero"])
    chk("baseline_hitting_nonzero_words", rec["hitting_A"]["nonzero_words"] == cl["nonzero_words"], rec["hitting_A"]["nonzero_words"])
    chk("baseline_hitting_methods_agree", rec["hitting_agree"])
    tf = rec["float"]
    for key, ck in (("R_phi", "R_phi_float"), ("R2", "R2_float"), ("R_J", "R_J_float"),
                    ("R_full", "R_full_float"), ("HminusL", "HminusL_float"),
                    ("Ea", "Ea_float"), ("target", "target_float"),
                    ("C_full", "C_full_float"), ("Z", "Z_float")):
        diff = abs(tf[key] - cl[ck])
        chk(f"baseline_float_{key}", diff <= 2e-12 * max(1.0, abs(cl[ck])), f"got={tf[key]!r} claim={cl[ck]!r} |diff|={diff:.3e}")
    d180 = rec["decimal"]["180"]
    prefix = cl["R_phi_decimal_prefix"]
    got_rphi = d180["R_phi"]
    # compare first len(prefix)-? digits: prefix has 66 decimals; Decimal180 should match it
    common = 0
    for a, b in zip(got_rphi, prefix):
        if a != b:
            break
        common += 1
    chk("baseline_decimal_Rphi_prefix", got_rphi.startswith(prefix), f"common_chars={common} got={got_rphi[:90]} prefix={prefix[:90]}")
    chk("baseline_float_vs_decimal_Rphi", abs(float(Decimal(got_rphi)) - tf["R_phi"]) <= 2e-15,
        f"{float(Decimal(got_rphi))!r} vs {tf['R_phi']!r}")
    # identity HminusL == ln Z in Decimal180
    diff_lnZ = abs(Decimal(d180["HminusL"]) - Decimal(d180["lnZ"]))
    chk("baseline_HminusL_eq_lnZ_decimal180", diff_lnZ < Decimal(10) ** (-170), f"diff={L.dec_to_str(diff_lnZ)[:30]}")
    # R2/RJ/Rfull positive/negative signs
    chk("baseline_Rphi_positive", Decimal(got_rphi) > 0, got_rphi[:40])
    chk("baseline_R2_positive", Decimal(d180["R2"]) > 0, d180["R2"][:40])
    chk("baseline_RJ_positive", Decimal(d180["R_J"]) > 0, d180["R_J"][:40])
    chk("baseline_Rfull_negative", Decimal(d180["R_full"]) < 0, d180["R_full"][:40])
    # Decimal precision stability at 100 vs 180
    diff = Decimal(rec["decimal_precision_stability"]["abs_diff_Rphi_100_vs_180"])
    chk("baseline_decimal_precision_stable_100_vs_180", diff < Decimal(10) ** (-95), f"|diff|={L.dec_to_str(diff)[:25]}")

    # ---- diagnostic: Phase67 w1 order-polished matrix ----
    print("-" * 78)
    print("Diagnostic cross-check: Phase67 w1 order-polished K (" + "piv [0,1,3,5,7])")
    rec67 = audit_one(L.K15_D563_P67, "n15_D563_P67_w1", dec_prec=(100, 180), do_direct=False)
    diag = {
        "phase67_K": L.K15_D563_P67,
        "rank": rec67["rank"], "pivots": rec67["pivots"],
        "D": rec67["D"], "D_digest_lex": rec67["D_digest_lex"],
        "hitting_A_bad": rec67["hitting_A"]["bad_nonzero"],
        "float": rec67["float"],
        "Rphi_decimal180": rec67["decimal"]["180"]["R_phi"],
        "R2_decimal180": rec67["decimal"]["180"]["R2"],
        "same_D_digest_as_brief": rec67["D_digest_lex"] == rec["D_digest_lex"],
        "same_weight_hist": rec67["D_weight_hist"] == rec["D_weight_hist"],
    }
    print("Phase67 diagnostic: D=", diag["D"], "same_D_digest=", diag["same_D_digest_as_brief"],
          "Rphi=", diag["Rphi_decimal180"][:80])
    # Compare metrics equality to 50 digits
    equal_to_50 = (rec67["decimal"]["180"]["R_phi"][:52] == rec["decimal"]["180"]["R_phi"][:52])
    diag["Rphi_equal_to_50_digits"] = equal_to_50
    print("Phase67 Rphi equal to brief Rphi first 52 chars:", equal_to_50)

    # ---- coordinate permutation search: is brief K a coordinate permutation of p67 K? ----
    # Try all mappings via matching column patterns is too much; instead compare D weight hist as diagnostic.
    print("brief weight hist:", rec["D_weight_hist"])
    print("p67   weight hist:", rec67["D_weight_hist"])

    out = {"label": "ptc_phase85_baseline_audit",
           "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "python": sys.version, "numpy": np.__version__,
           "definitions": L.__doc__,
           "baseline": rec, "phase67_diagnostic": diag,
           "checks": CHECKS,
           "checks_total": len(CHECKS),
           "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
           "wall_seconds": round(time.time() - t_all, 2)}
    out = L.strip_private(out)
    with open(os.path.join(OUT, "ptc_phase85_baseline_audit.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {os.path.join(OUT, 'ptc_phase85_baseline_audit.json')}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed")
    print(f"WALL: {out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
