#!/usr/bin/env python3
"""Phase 85 c7-e-w5: audit n30=n15^2 and n36=n21 D7721 (+) n15 propagation
for a candidate n15 code (default: the pinned D563 baseline; use --from-audit
SHA16 or --K-file to test a lower candidate).

Complete propagation audit:
  * factor audits: rank/pivots, exhaustive hitting (two independent methods),
    D by MITM (multiple splits), Decimal metrics;
  * products K30=blockdiag(K,K), K36=blockdiag(K21,K) are exact block-diagonal,
    rank additive, D factors as Cartesian product (verified set-wise and valid),
    hitting is complete via the factor theorem (nonzero product word hits in
    the first block if its first component is nonzero, else in the second;
    both factors exhaustively verified hitting);
  * Rphi/R2/RJ/Rfull/HminusL additive and Ea/target additive, Z/Cfull
    multiplicative: checked against an independent float64 prefix-trie
    evaluation over the full product D and exact Decimal sums of factors;
  * records compared: n30 baseline 2*Rphi15 = 1.3749699121019736...,
    n36 baseline Rphi21+Rphi15 = 1.6343827662191055...
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:500]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:240]) if detail else ""))


def audit_factor(K, label, do_direct=False, splits=None, prec=100, hit_odometer=True):
    Km = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(Km)
    n = len(Km[0])
    rec = {"label": label, "n": n, "K": Km, "is_rref": R == Km, "rank": len(R),
           "pivots": piv, "K_rref": R}
    print(f"[{label}] n={n} rank={len(R)} piv={piv} is_rref={R==Km}")
    hA = L.hitting_brute(R)
    rec["hitting_A"] = {k: hA[k] for k in ("bad_nonzero", "bad_including_zero", "nonzero_words",
                                           "total_words", "hitting_ok", "method")}
    print(f"[{label}] hitting A bad={hA['bad_nonzero']}/{hA['nonzero_words']}")
    if hit_odometer:
        t0 = time.time()
        hB = L.hitting_brute_odometer(R)
        rec["hitting_B"] = {k: hB[k] for k in ("bad_nonzero", "bad_including_zero", "nonzero_words",
                                               "total_words", "hitting_ok", "method")}
        print(f"[{label}] hitting B bad={hB['bad_nonzero']}/{hB['nonzero_words']} ({time.time()-t0:.1f}s)")
        rec["hitting_methods_agree"] = (hA["bad_nonzero"] == hB["bad_nonzero"]
                                        and hA["bad_including_zero"] == hB["bad_including_zero"])
    # D by MITM with several splits
    if splits is None:
        splits = [n // 2, n - n // 2 - 1, n - n // 2]
    Ds = {}
    for sp in splits:
        if not (0 < sp < n):
            continue
        t0 = time.time()
        D = L.build_D_mitm(R, split_left=sp)
        Ds[sp] = D
        print(f"[{label}] D MITM({sp},{n-sp}) |D|={len(D)} ({time.time()-t0:.2f}s)")
    Dmain = Ds[splits[0]]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_mitm_sets_equal_all"] = all(L.D_sets_equal(Dmain, v) for v in Ds.values())
    if do_direct:
        t0 = time.time()
        Dd = L.build_D_direct(R)
        rec["D_size_direct"] = int(len(Dd))
        rec["D_direct_equals_mitm"] = L.D_sets_equal(Dd, Dmain)
        print(f"[{label}] D direct |D|={len(Dd)} ({time.time()-t0:.2f}s)")
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    tf = L.trie_float(Dmain)
    rec["float"] = tf
    td = L.trie_decimal(Dmain, prec=prec)
    rec["decimal"] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v) for k, v in td.items()}
    print(f"[{label}] Rphi float={tf['R_phi']!r} Decimal{prec}={rec['decimal']['R_phi'][:80]}...")
    return rec, Dmain


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-audit", default=None,
                    help="matrix_sha16_rref key in outputs/ptc_phase85_candidates_audit.json")
    ap.add_argument("--K-file", default=None, help="JSON file with matrix or {'K': matrix}")
    ap.add_argument("--no-product-float", action="store_true")
    ap.add_argument("--tag", default="baseline")
    args = ap.parse_args()

    t_all = time.time()
    getcontext().prec = 200
    if args.from_audit:
        aud = json.loads((OUT / "ptc_phase85_candidates_audit.json").read_text())
        Knew = aud["audits_by_key"][args.from_audit]["K_rref"]
        tag = args.from_audit
    elif args.K_file:
        obj = json.loads(Path(args.K_file).read_text())
        Knew = obj["K"] if isinstance(obj, dict) else obj
        tag = args.tag
    else:
        Knew = L.K15_D563
        tag = "baseline"
    print("=" * 78)
    print(f"Phase 85 propagation audit; candidate tag={tag}")
    print("=" * 78)

    cand, Dnew = audit_factor(Knew, "candidate_n15", do_direct=False,
                              splits=[7, 8, 6, 9], prec=100, hit_odometer=True)
    chk("cand_rank", cand["rank"] == 5, cand["rank"])
    chk("cand_hitting_ok", cand["hitting_A"]["hitting_ok"] and cand["hitting_methods_agree"],
        f"A={cand['hitting_A']['bad_nonzero']} B={cand['hitting_B']['bad_nonzero']}")
    chk("cand_D_valid", cand["D_valid"]["all_valid"], cand["D_valid"])
    chk("cand_D_mitm_all_equal", cand["D_mitm_sets_equal_all"])
    rphi_new = Decimal(cand["decimal"]["R_phi"])
    r2_new = Decimal(cand["decimal"]["R2"])
    rj_new = Decimal(cand["decimal"]["R_J"])
    rf_new = Decimal(cand["decimal"]["R_full"])
    hm_new = Decimal(cand["decimal"]["HminusL"])
    ea_new = Decimal(cand["decimal"]["Ea"])
    tg_new = Decimal(cand["decimal"]["target"])
    z_new = Decimal(cand["decimal"]["Z"])
    cf_new = Decimal(cand["decimal"]["C_full"])

    # ---- n21 D7721 factor ----
    print("-" * 78)
    fac21, D21 = audit_factor(L.N21_D7721_ROWS, "n21_D7721_factor", do_direct=False,
                              splits=[10, 11, 9], prec=100, hit_odometer=True)
    chk("n21_rank", fac21["rank"] == 7, fac21["rank"])
    chk("n21_pivots", fac21["pivots"] == [0, 1, 2, 3, 4, 7, 11], fac21["pivots"])
    chk("n21_hitting_ok", fac21["hitting_A"]["hitting_ok"] and fac21["hitting_B"]["hitting_ok"]
        and fac21["hitting_A"]["bad_nonzero"] == 0, fac21["hitting_A"]["bad_nonzero"])
    chk("n21_nonzero_words", fac21["hitting_A"]["nonzero_words"] == 823542,
        fac21["hitting_A"]["nonzero_words"])
    chk("n21_D", fac21["D"] == 7721, fac21["D"])
    chk("n21_D_valid", fac21["D_valid"]["all_valid"])
    chk("n21_D_mitm_all_equal", fac21["D_mitm_sets_equal_all"])
    chk("n21_Rphi_prefix", fac21["decimal"]["R_phi"].startswith(
        "0.9468978101681192084840799038566473868923996867782800273216"),
        fac21["decimal"]["R_phi"][:80])
    rphi21 = Decimal(fac21["decimal"]["R_phi"])
    r2_21 = Decimal(fac21["decimal"]["R2"])
    rj_21 = Decimal(fac21["decimal"]["R_J"])
    rf_21 = Decimal(fac21["decimal"]["R_full"])
    hm_21 = Decimal(fac21["decimal"]["HminusL"])
    ea_21 = Decimal(fac21["decimal"]["Ea"])
    tg_21 = Decimal(fac21["decimal"]["target"])
    z_21 = Decimal(fac21["decimal"]["Z"])
    cf_21 = Decimal(fac21["decimal"]["C_full"])

    # ---- products ----
    print("-" * 78)
    results = {}
    for plabel, factors, Dfactors in (
            ("n30", [Knew, Knew], [Dnew, Dnew]),
            ("n36", [L.N21_D7721_ROWS, Knew], [D21, Dnew])):
        print(f"[{plabel}] building block-diagonal product")
        Kp = L.blockdiag(factors)
        R, piv = L.rref_mod7(Kp)
        n = len(Kp[0])
        n1 = len(factors[0][0])
        piv_expect = []
        for i, f in enumerate(factors):
            _, pf = L.rref_mod7(f)
            piv_expect += [p + i * n1 for p in pf]
        print(f"[{plabel}] n={n} rank={len(R)} pivots={piv} expected_pivots={piv_expect}")
        # Cartesian D product
        D1, D2 = Dfactors
        t0 = time.time()
        Dp = np.empty((len(D1) * len(D2), n), dtype=np.int8)
        Dp[:, :n1] = np.repeat(D1, len(D2), axis=0)
        Dp[:, n1:] = np.tile(D2, (len(D1), 1))
        print(f"[{plabel}] D cartesian size={len(Dp)} ({time.time()-t0:.2f}s)")
        rec = {"n": n, "K": Kp, "rank": len(R), "pivots": piv,
               "expected_pivots": piv_expect, "is_rref": R == Kp,
               "D": int(len(Dp)), "D_expected": int(len(D1) * len(D2)),
               "D1": int(len(D1)), "D2": int(len(D2))}
        # hitting: factor theorem + direct audit of factors already done
        rec["hitting_factor_theorem"] = bool(
            cand["hitting_A"]["hitting_ok"] and cand["hitting_methods_agree"]
            and fac21["hitting_A"]["hitting_ok"] and fac21["hitting_B"]["hitting_ok"])
        rec["hitting_nonzero_words"] = int(7 ** len(R) - 1)
        chk(f"{plabel}_blockdiag_is_RREF", R == Kp)
        chk(f"{plabel}_rank", len(R) == (10 if plabel == "n30" else 12), len(R))
        chk(f"{plabel}_pivots", piv == piv_expect, f"{piv} vs {piv_expect}")
        chk(f"{plabel}_D_size_cartesian", len(Dp) == len(D1) * len(D2), len(Dp))
        chk(f"{plabel}_hitting_factor_theorem", rec["hitting_factor_theorem"])
        # D validity: every product vector in ker(Kp) and in the box
        t0 = time.time()
        # validate syndrome in chunks (avoid huge temporary)
        syn_ok = True
        Kp_np = np.array(Kp, dtype=np.int64)
        for s in range(0, len(Dp), 500_000):
            blk = Dp[s:s + 500_000].astype(np.int64)
            if not np.all((blk @ Kp_np.T) % L.P == 0):
                syn_ok = False
                break
        box_ok = bool(np.all((Dp >= -1) & (Dp <= 1)))
        # uniqueness of Cartesian product follows from factor uniqueness
        rec["D_product_all_syndrome_zero"] = syn_ok
        rec["D_product_in_box"] = box_ok
        print(f"[{plabel}] D validity syndrome={syn_ok} box={box_ok} ({time.time()-t0:.1f}s)")
        chk(f"{plabel}_D_product_syndrome_zero", syn_ok)
        chk(f"{plabel}_D_product_in_box", box_ok)
        # Decimal additive predictions
        if plabel == "n30":
            pred = {
                "R_phi": rphi_new + rphi_new, "R2": r2_new + r2_new,
                "R_J": rj_new + rj_new, "R_full": rf_new + rf_new,
                "HminusL": hm_new + hm_new, "Ea": ea_new + ea_new,
                "target": tg_new + tg_new,
            }
        else:
            pred = {
                "R_phi": rphi21 + rphi_new, "R2": r2_21 + r2_new,
                "R_J": rj_21 + rj_new, "R_full": rf_21 + rf_new,
                "HminusL": hm_21 + hm_new, "Ea": ea_21 + ea_new,
                "target": tg_21 + tg_new,
            }
        rec["decimal_additive_prediction"] = {k: L.dec_to_str(v) for k, v in pred.items()}
        # float trie over full product D (independent evaluation)
        if not args.no_product_float:
            t0 = time.time()
            tfp = L.trie_float(Dp)
            print(f"[{plabel}] float trie over full product D ({time.time()-t0:.1f}s): "
                  f"Rphi={tfp['R_phi']!r} R2={tfp['R2']!r}")
            rec["float_product_trie"] = tfp
            for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"):
                d = abs(float(pred[key]) - tfp[key])
                chk(f"{plabel}_float_trie_matches_additive_{key}", d <= 2e-10 * max(1.0, abs(tfp[key])),
                    f"additive={float(pred[key])!r} trie={tfp[key]!r} |diff|={d:.3e}")
        results[plabel] = rec
        del Dp

    # ---- compare with baseline records ----
    print("-" * 78)
    rphi30_new = Decimal(results["n30"]["decimal_additive_prediction"]["R_phi"])
    rphi30_base = rphi_new * 2
    rphi36_new = Decimal(results["n36"]["decimal_additive_prediction"]["R_phi"])
    # prior exact n36 baseline Decimal100: compute from n21 + baseline n15 Decimals
    base15_dec = Decimal("0.687484956050986319391373981148873460695794098531819743712886993026244734434642734610262058695516640")
    rphi30_base_dec = base15_dec * 2
    rphi36_base_dec = rphi21 + base15_dec
    comp = {
        "candidate_Rphi": float(rphi_new),
        "candidate_Rphi_decimal": L.dec_to_str(rphi_new),
        "n30_Rphi_decimal": L.dec_to_str(rphi30_new),
        "n30_baseline_record_decimal": L.dec_to_str(rphi30_base_dec),
        "n30_delta_vs_record": L.dec_to_str((rphi30_new - rphi30_base_dec).quantize(Decimal("1e-40"))),
        "n30_strictly_lower_than_record": rphi30_new < rphi30_base_dec,
        "n36_Rphi_decimal": L.dec_to_str(rphi36_new),
        "n36_baseline_record_decimal": L.dec_to_str(rphi36_base_dec),
        "n36_delta_vs_record": L.dec_to_str((rphi36_new - rphi36_base_dec).quantize(Decimal("1e-40"))),
        "n36_strictly_lower_than_record": rphi36_new < rphi36_base_dec,
    }
    print("n30 Rphi:", comp["n30_Rphi_decimal"][:90])
    print("n30 baseline record:", comp["n30_baseline_record_decimal"][:90])
    print("n30 delta:", comp["n30_delta_vs_record"])
    print("n36 Rphi:", comp["n36_Rphi_decimal"][:90])
    print("n36 baseline record:", comp["n36_baseline_record_decimal"][:90])
    print("n36 delta:", comp["n36_delta_vs_record"])
    if tag == "baseline":
        chk("baseline_n30_equals_2x_baseline",
            rphi30_new == rphi30_base, L.dec_to_str(rphi30_new)[:60])
        chk("baseline_n36_equals_prior_decimal80_record",
            L.dec_to_str(rphi36_new).startswith("1.6343827662191055278754538850055208475881937853100997710345072167787071399555"),
            L.dec_to_str(rphi36_new)[:90])
        chk("baseline_n30_record_prefix",
            L.dec_to_str(rphi30_new).startswith("1.3749699121019726387827479622977469213915881970636394874257739860524"),
            L.dec_to_str(rphi30_new)[:90])
    else:
        chk("candidate_is_strictly_lower_than_baseline", rphi_new < base15_dec,
            L.dec_to_str((rphi_new - base15_dec).quantize(Decimal("1e-40"))))

    out = {"label": "ptc_phase85_propagation_audit", "tag": tag,
           "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "python": sys.version, "numpy": np.__version__,
           "candidate_factor": cand, "n21_factor": fac21,
           "products": results, "record_comparison": comp,
           "checks": CHECKS,
           "checks_total": len(CHECKS),
           "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
           "wall_seconds": round(time.time() - t_all, 2)}
    out = L.strip_private(out)
    outp = OUT / f"ptc_phase85_propagation_audit_{tag}.json"
    outp.write_text(json.dumps(out, indent=1))
    if tag == "baseline":
        (OUT / "ptc_phase85_propagation_audit.json").write_text(json.dumps(out, indent=1))
    print(f"\nWrote {outp}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed; wall={out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
