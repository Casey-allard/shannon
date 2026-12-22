#!/usr/bin/env python3
"""Phase 87 c7-e-w5: audit n30 = n21 D7721 (+) n9 (baseline or candidate).

Checks:
  * n9 factor: rank 3, exhaustive hitting (two methods), D direct + MITM
    splits + syndrome DP, Decimal180 metrics;
  * n21 factor (phase-pinned rows): rank 7, pivots [0,1,2,3,4,7,11],
    exhaustive hitting, D 7721 by MITM splits, Decimal180 metrics matching
    the pinned exact prefix;
  * n15 factor (phase-85 pinned rows): rank 5, pivots [0,1,2,5,9], D 563,
    hitting 0/16806, Decimal180 Rphi; verifies current n30 record
    = n15^2 = 2 * Rphi(n15);
  * n30 = blockdiag(K21, K9): exact RREF, rank 10, pivots = piv21 +
    (21 + piv9), D = D21 * D9 = 7721 * D9 (Cartesian product: all rows
    syndrome-zero and in box), hitting by factor theorem + random pairs;
  * independent float64 trie over the full Cartesian D product vs exact
    additive Decimal predictions for Rphi, R2, RJ, Rfull, HminusL, Ea,
    target and multiplicative Z, Cfull;
  * record comparison vs current n30 = 1.37496991210197263878...
    and the threshold Rphi(n9) needed to beat it:
    threshold = record(n15^2) - Rphi(n21) ~= 0.428072101933853430...
  * n9^2, n9^3 direct-sum factors reported for completeness.
"""
from __future__ import annotations

import argparse
import json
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
PREC = 180


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:260]) if detail else ""))


def audit_factor(K, label, splits, prec=PREC, do_direct=False, hit_odometer=True):
    Km = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(Km)
    n = len(Km[0])
    rec = {"label": label, "n": n, "K": Km, "is_rref": R == Km, "rank": len(R),
           "pivots": piv, "K_rref": R}
    print(f"[{label}] n={n} rank={len(R)} piv={piv} is_rref={R == Km}")
    hA = L.hitting_brute(R)
    rec["hitting_A"] = {k: hA[k] for k in ("bad_nonzero", "bad_including_zero", "nonzero_words",
                                           "total_words", "hitting_ok", "method")}
    print(f"[{label}] hitting A bad={hA['bad_nonzero']}/{hA['nonzero_words']}")
    if hit_odometer:
        t0 = time.time()
        hB = L.hitting_brute_odometer(R)
        rec["hitting_B"] = {k: hB[k] for k in ("bad_nonzero", "bad_including_zero", "nonzero_words",
                                               "total_words", "hitting_ok", "method")}
        print(f"[{label}] hitting B bad={hB['bad_nonzero']}/{hB['nonzero_words']} ({time.time()-t0:.2f}s)")
        rec["hitting_methods_agree"] = (
            hA["bad_nonzero"] == hB["bad_nonzero"]
            and hA["bad_including_zero"] == hB["bad_including_zero"]
            and hA["rank"] == hB["rank"]
        )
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
        print(f"[{label}] D direct 3^{n} |D|={len(Dd)} ({time.time()-t0:.2f}s)")
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    tf = L.trie_float(Dmain)
    rec["float"] = tf
    td = L.trie_decimal(Dmain, prec=prec)
    rec["decimal"] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
                      for k, v in td.items() if k != "levels"}
    print(f"[{label}] Rphi float={tf['R_phi']!r} Decimal{prec}={rec['decimal']['R_phi'][:105]}...")
    return rec, Dmain


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-audit", default=None, help="candidate RREF sha16 in candidates audit")
    ap.add_argument("--K-file", default=None)
    ap.add_argument("--tag", default="baseline")
    args = ap.parse_args()

    t_all = time.time()
    getcontext().prec = PREC + 40
    if args.from_audit:
        aud = json.loads((OUT / "ptc_phase87_candidates_audit.json").read_text())
        Knew = aud["audits_by_key"][args.from_audit]["K_rref"]
        tag = args.from_audit
    elif args.K_file:
        obj = json.loads(Path(args.K_file).read_text())
        Knew = obj["K"] if isinstance(obj, dict) else obj
        tag = args.tag
    else:
        Knew = L.K9_D41
        tag = "baseline"
    print("=" * 78)
    print(f"Phase 87 n30 propagation audit; n9 tag={tag}; Decimal{PREC}")
    print("=" * 78)

    # ---- n9 factor (candidate or baseline) ----
    cand, Dnew = audit_factor(Knew, "n9_candidate", splits=[4, 3, 5, 2, 6],
                              prec=PREC, do_direct=True, hit_odometer=True)
    chk("cand_rank_3", cand["rank"] == 3, cand["rank"])
    chk("cand_hitting_ok",
        cand["hitting_A"]["hitting_ok"] and cand["hitting_methods_agree"]
        and cand["hitting_A"]["bad_nonzero"] == 0,
        f"A={cand['hitting_A']['bad_nonzero']} B={cand['hitting_B']['bad_nonzero']}")
    chk("cand_hitting_342_nonzero", cand["hitting_A"]["nonzero_words"] == 342,
        cand["hitting_A"]["nonzero_words"])
    chk("cand_D_valid", cand["D_valid"]["all_valid"], cand["D_valid"])
    chk("cand_D_mitm_all_equal", cand["D_mitm_sets_equal_all"])
    chk("cand_D_direct_equals_mitm", cand["D_direct_equals_mitm"])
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
    fac21, D21 = audit_factor(L.N21_D7721_ROWS, "n21_D7721_factor", splits=[10, 11, 9],
                              prec=PREC, do_direct=False, hit_odometer=True)
    chk("n21_rank_7", fac21["rank"] == 7, fac21["rank"])
    chk("n21_pivots", fac21["pivots"] == [0, 1, 2, 3, 4, 7, 11], fac21["pivots"])
    chk("n21_hitting_ok",
        fac21["hitting_A"]["hitting_ok"] and fac21["hitting_B"]["hitting_ok"]
        and fac21["hitting_methods_agree"] and fac21["hitting_A"]["bad_nonzero"] == 0,
        fac21["hitting_A"]["bad_nonzero"])
    chk("n21_nonzero_words", fac21["hitting_A"]["nonzero_words"] == 7 ** 7 - 1,
        fac21["hitting_A"]["nonzero_words"])
    chk("n21_D_7721", fac21["D"] == 7721, fac21["D"])
    chk("n21_D_valid", fac21["D_valid"]["all_valid"])
    chk("n21_D_mitm_all_equal", fac21["D_mitm_sets_equal_all"])
    chk("n21_Rphi_prefix", fac21["decimal"]["R_phi"].startswith(L.N21_RPHI_DEC_PREFIX),
        fac21["decimal"]["R_phi"][:100])
    rphi21 = Decimal(fac21["decimal"]["R_phi"])
    r2_21 = Decimal(fac21["decimal"]["R2"])
    rj_21 = Decimal(fac21["decimal"]["R_J"])
    rf_21 = Decimal(fac21["decimal"]["R_full"])
    hm_21 = Decimal(fac21["decimal"]["HminusL"])
    ea_21 = Decimal(fac21["decimal"]["Ea"])
    tg_21 = Decimal(fac21["decimal"]["target"])
    z_21 = Decimal(fac21["decimal"]["Z"])
    cf_21 = Decimal(fac21["decimal"]["C_full"])

    # ---- n15 factor + current n30 record = n15^2 ----
    print("-" * 78)
    fac15, D15 = audit_factor(L.K15_D563, "n15_D563_factor", splits=[7, 8, 6],
                              prec=PREC, do_direct=True, hit_odometer=True)
    chk("n15_rank_5", fac15["rank"] == 5, fac15["rank"])
    chk("n15_pivots", fac15["pivots"] == [0, 1, 2, 5, 9], fac15["pivots"])
    chk("n15_hitting_ok",
        fac15["hitting_A"]["hitting_ok"] and fac15["hitting_B"]["hitting_ok"]
        and fac15["hitting_methods_agree"] and fac15["hitting_A"]["bad_nonzero"] == 0,
        fac15["hitting_A"]["bad_nonzero"])
    chk("n15_nonzero_words_16806", fac15["hitting_A"]["nonzero_words"] == 16806,
        fac15["hitting_A"]["nonzero_words"])
    chk("n15_D_563", fac15["D"] == 563, fac15["D"])
    chk("n15_D_valid", fac15["D_valid"]["all_valid"])
    chk("n15_D_mitm_all_equal", fac15["D_mitm_sets_equal_all"])
    chk("n15_D_direct_equals_mitm", fac15["D_direct_equals_mitm"])
    rphi15 = Decimal(fac15["decimal"]["R_phi"])
    n30_rec = Decimal(L.N30_RECORD_DEC)
    n30_from_n15sq = 2 * rphi15
    rec_diff = abs(n30_from_n15sq - n30_rec)
    rec_check = {
        "n15_Rphi_decimal": L.dec_to_str(rphi15),
        "n30_from_n15sq_decimal": L.dec_to_str(n30_from_n15sq),
        "n30_pinned_record_decimal": L.N30_RECORD_DEC,
        "abs_diff": L.dec_to_str(rec_diff),
    }
    chk("n30_record_equals_2_Rphi_n15", rec_diff < Decimal(10) ** (-150),
        L.dec_to_str(rec_diff))

    # ---- n30 = n21 (+) n9 ----
    print("-" * 78)
    Kp = L.blockdiag([L.N21_D7721_ROWS, Knew])
    Rp, piv = L.rref_mod7(Kp)
    n = len(Kp[0])
    n1 = 21
    expected_piv = fac21["pivots"] + [n1 + p for p in cand["pivots"]]
    expected_D = int(len(D21) * len(Dnew))
    print(f"[n30] n={n} rank={len(Rp)} pivots={piv} expected={expected_piv}")
    rec = {
        "n": n, "K_rows": len(Kp), "K_blockdiag": Kp, "rank": len(Rp), "pivots": piv,
        "expected_pivots": expected_piv, "is_rref": Rp == Kp,
        "D": expected_D, "D_expected": expected_D,
        "D1": int(len(D21)), "D2": int(len(Dnew)),
        "D_formula": f"7721*{cand['D']}={7721 * cand['D']}",
    }
    chk("n30_blockdiag_is_RREF", Rp == Kp)
    chk("n30_rank_10", len(Rp) == 10, len(Rp))
    chk("n30_pivots", piv == expected_piv, f"{piv} vs {expected_piv}")
    chk("n30_D_size_cartesian", expected_D == len(D21) * len(Dnew) == 7721 * cand["D"],
        f"{expected_D} = 7721*{cand['D']}")
    chk("n30_hitting_factor_theorem",
        bool(cand["hitting_A"]["hitting_ok"] and cand["hitting_methods_agree"]
             and fac21["hitting_A"]["hitting_ok"] and fac21["hitting_B"]["hitting_ok"]
             and fac21["hitting_methods_agree"]),
        f"all 7^10-1 = {7 ** 10 - 1} nonzero words hit by factor theorem")

    # Build full Cartesian product D and verify syndrome/box/uniqueness.
    t0 = time.time()
    Dp = np.empty((expected_D, n), dtype=np.int8)
    Dp[:, :n1] = np.repeat(D21, len(Dnew), axis=0)
    Dp[:, n1:] = np.tile(Dnew, (len(D21), 1))
    Kp_np = np.array(Kp, dtype=np.int64)
    syn_zero = bool(np.all((Dp.astype(np.int64) @ Kp_np.T) % L.P == 0))
    in_box = bool(np.all((Dp >= -1) & (Dp <= 1)))
    rec["D_product_rows"] = int(len(Dp))
    rec["D_product_all_syndrome_zero"] = syn_zero
    rec["D_product_in_box"] = in_box
    rec["D_product_digest_lex"] = L.D_digest_lex(Dp)
    rec["D_product_weight_hist"] = L.weight_hist(Dp)
    print(f"[n30] D Cartesian size={expected_D}; syndrome={syn_zero} box={in_box} "
          f"({time.time()-t0:.1f}s)")
    chk("n30_D_product_syndrome_zero", syn_zero)
    chk("n30_D_product_in_box", in_box)
    chk("n30_D_product_size", len(Dp) == 7721 * cand["D"], len(Dp))

    # random hitting sanity check for the product
    rng = np.random.default_rng(870030)
    bad_rand = 0
    for _ in range(20_000):
        a = rng.integers(0, L.P, size=7)
        b = rng.integers(0, L.P, size=3)
        wa = (a @ np.array(L.N21_D7721_ROWS, dtype=np.int64)) % L.P
        wb = (b @ np.array(Knew, dtype=np.int64)) % L.P
        if not (np.any((wa == 3) | (wa == 4)) or np.any((wb == 3) | (wb == 4))):
            bad_rand += 1
    rec["hitting_random_nonzero_pairs_tested"] = 20000
    rec["hitting_random_nonzero_pairs_bad"] = bad_rand
    chk("n30_hitting_random_pairs", bad_rand == 0, f"bad={bad_rand}/20000")

    # Exact additive predictions
    pred = {
        "R_phi": rphi21 + rphi_new, "R2": r2_21 + r2_new,
        "R_J": rj_21 + rj_new, "R_full": rf_21 + rf_new,
        "HminusL": hm_21 + hm_new, "Ea": ea_21 + ea_new,
        "target": tg_21 + tg_new,
    }
    rec["decimal_additive_prediction"] = {k: L.dec_to_str(v) for k, v in pred.items()}
    rec["decimal_multiplicative_prediction"] = {
        "Z": L.dec_to_str(z_21 * z_new), "C_full": L.dec_to_str(cf_21 * cf_new),
    }

    # Independent float64 trie over the full Cartesian product D.
    t0 = time.time()
    tfp = L.trie_float(Dp)
    print(f"[n30] full float trie over {expected_D} rows ({time.time()-t0:.1f}s): "
          f"Rphi={tfp['R_phi']!r} R2={tfp['R2']!r}")
    rec["float_product_trie"] = tfp
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"):
        d = abs(float(pred[key]) - tfp[key])
        chk(f"n30_float_trie_matches_additive_{key}",
            d <= 5e-10 * max(1.0, abs(tfp[key])),
            f"additive={float(pred[key])!r} trie={tfp[key]!r} |diff|={d:.3e}")
    for key, pv in (("Z", z_21 * z_new), ("C_full", cf_21 * cf_new)):
        d = abs(float(pv) - tfp[key])
        chk(f"n30_float_trie_matches_multiplicative_{key}",
            d <= 5e-10 * max(1.0, abs(tfp[key])),
            f"mult={float(pv)!r} trie={tfp[key]!r} |diff|={d:.3e}")
    del Dp

    # ---- record comparison ----
    threshold = n30_rec - rphi21  # exact Rphi(n9) needed to beat n30 record
    delta = pred["R_phi"] - n30_rec
    comp = {
        "candidate_n9_Rphi_decimal": L.dec_to_str(rphi_new),
        "n21_Rphi_decimal": L.dec_to_str(rphi21),
        "n30_via_n21_plus_n9_Rphi_decimal": L.dec_to_str(pred["R_phi"]),
        "n30_current_record_n15sq_decimal": L.N30_RECORD_DEC,
        "n30_delta_vs_record_decimal": L.dec_to_str(delta),
        "n30_delta_vs_record_quantized": L.dec_to_str(delta.quantize(Decimal("1e-120"))),
        "n30_strictly_lower_than_record": bool(pred["R_phi"] < n30_rec),
        "new_n9_Rphi_threshold_to_beat_n30_record": L.dec_to_str(threshold),
        "candidate_minus_threshold": L.dec_to_str(rphi_new - threshold),
        "candidate_beats_n30_threshold": bool(rphi_new < threshold),
        "n30_R2_decimal": L.dec_to_str(pred["R2"]),
        "n30_RJ_decimal": L.dec_to_str(pred["R_J"]),
        "n30_Rfull_decimal": L.dec_to_str(pred["R_full"]),
        "n30_HminusL_decimal": L.dec_to_str(pred["HminusL"]),
        "n30_Z_decimal": rec["decimal_multiplicative_prediction"]["Z"],
        "n30_C_full_decimal": rec["decimal_multiplicative_prediction"]["C_full"],
        "n9_square_2Rphi_decimal": L.dec_to_str(2 * rphi_new),
        "n9_cube_3Rphi_decimal": L.dec_to_str(3 * rphi_new),
        "baseline_n9_Rphi_decimal": L.dec_to_str(Decimal(cand["decimal"]["R_phi"])),
    }
    rec["record_comparison"] = comp
    print("n9   Rphi Decimal:", comp["candidate_n9_Rphi_decimal"][:110])
    print("n30  Rphi via n21+n9:", comp["n30_via_n21_plus_n9_Rphi_decimal"][:110])
    print("n30  current record :", L.N30_RECORD_DEC[:110])
    print("n30  delta vs record:", comp["n30_delta_vs_record_quantized"])
    print("threshold n9 Rphi   :", comp["new_n9_Rphi_threshold_to_beat_n30_record"][:110])

    if tag == "baseline":
        chk("baseline_n9_D_41", cand["D"] == 41, cand["D"])
        chk("baseline_n9_Rphi_matches_baseline_audit",
            cand["decimal"]["R_phi"].startswith(
                "0.42968279114913003946283157836310825381169401308805910881193561952"),
            cand["decimal"]["R_phi"][:110])
        chk("baseline_n30_from_n21_n9_is_worse_than_record",
            not comp["n30_strictly_lower_than_record"],
            comp["n30_delta_vs_record_quantized"])
        chk("baseline_n9_not_below_n30_threshold",
            not comp["candidate_beats_n30_threshold"],
            comp["candidate_minus_threshold"])
    else:
        chk("candidate_n9_strictly_lower_than_n9_baseline",
            rphi_new < Decimal("0.429682791149130039462831578363108253811694013088059108811935619522"),
            L.dec_to_str(rphi_new))
        if comp["n30_strictly_lower_than_record"]:
            chk("candidate_n9_beats_n30_threshold", comp["candidate_beats_n30_threshold"],
                comp["candidate_minus_threshold"])

    out = {
        "label": "ptc_phase87_propagation_audit", "tag": tag,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": sys.version, "numpy": np.__version__,
        "dec_precision": PREC,
        "candidate_factor": cand, "n21_factor": fac21, "n15_factor": fac15,
        "n30_record_reference": rec_check,
        "product_n30": rec, "record_comparison": comp,
        "checks": CHECKS,
        "checks_total": len(CHECKS),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "wall_seconds": round(time.time() - t_all, 2),
    }
    out = L.strip_private(out)
    outp = OUT / f"ptc_phase87_propagation_audit_{tag}.json"
    outp.write_text(json.dumps(out, indent=1))
    if tag == "baseline":
        (OUT / "ptc_phase87_propagation_audit.json").write_text(json.dumps(out, indent=1))
    print(f"\nWrote {outp}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed; "
          f"wall={out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
