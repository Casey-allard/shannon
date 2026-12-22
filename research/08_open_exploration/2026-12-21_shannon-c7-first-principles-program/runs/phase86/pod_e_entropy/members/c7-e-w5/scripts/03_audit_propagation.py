#!/usr/bin/env python3
"""Phase 86 c7-e-w5: audit n33 = n21 D7721 (+) n12 candidate/baseline.

Complete propagation audit:
  * factor audits: rank/pivots, exhaustive hitting (two independent methods),
    D by multiple MITM splits, Decimal160 metrics;
  * K33 = blockdiag(K21, K12) is exact block-diagonal RREF, rank 11, pivots
    [0,1,2,3,4,7,11,21,22,23,24], D = D21 x D12 (size 7721*D12), all product
    vectors in box and kernel; hitting is complete via the factor theorem;
  * Rphi/R2/RJ/Rfull/HminusL/Ea/target additive and Z/Cfull multiplicative:
    checked against an independent float64 prefix-trie evaluation over the
    full product D and exact Decimal160 sums of factors;
  * record compared against the current n33 baseline
    1.5059860904577344141471524940455882911851170689301027727379036351985637737033...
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
N33_RECORD_DEC = (
    "1.505986090457734414147152494045588291185117068930102772737903635198563773703331320886882746397196579"
)
N33_RECORD_PREFIX80 = (
    "1.50598609045773441414715249404558829118511706893010277273790363519856377370333132"
)
K12_BASELINE_DEC = (
    "0.5590882802896152056630725901889409042927173821518227454162834114461013681824339571279788788947826285130935466148"
)


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:260]) if detail else ""))


def audit_factor(K, label, splits, prec=160, do_direct=False, hit_odometer=True):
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
    rec["decimal"] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v) for k, v in td.items()}
    print(f"[{label}] Rphi float={tf['R_phi']!r} Decimal{prec}={rec['decimal']['R_phi'][:90]}...")
    return rec, Dmain


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-audit", default=None)
    ap.add_argument("--K-file", default=None)
    ap.add_argument("--no-product-float", action="store_true")
    ap.add_argument("--precision", type=int, default=160)
    ap.add_argument("--tag", default="baseline")
    args = ap.parse_args()

    t_all = time.time()
    getcontext().prec = args.precision + 40
    if args.from_audit:
        aud = json.loads((OUT / "ptc_phase86_candidates_audit.json").read_text())
        Knew = aud["audits_by_key"][args.from_audit]["K_rref"]
        tag = args.from_audit
    elif args.K_file:
        obj = json.loads(Path(args.K_file).read_text())
        Knew = obj["K"] if isinstance(obj, dict) else obj
        tag = args.tag
    else:
        Knew = L.K12_D153
        tag = "baseline"
    print("=" * 78)
    print(f"Phase 86 n33 propagation audit; candidate tag={tag}; Decimal{args.precision}")
    print("=" * 78)

    cand, Dnew = audit_factor(Knew, "candidate_n12", splits=[6, 5, 7, 4, 8],
                              prec=args.precision, do_direct=True, hit_odometer=True)
    chk("cand_rank", cand["rank"] == 4, cand["rank"])
    chk("cand_hitting_ok",
        cand["hitting_A"]["hitting_ok"] and cand["hitting_methods_agree"]
        and cand["hitting_A"]["bad_nonzero"] == 0,
        f"A={cand['hitting_A']['bad_nonzero']} B={cand['hitting_B']['bad_nonzero']}")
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
                              prec=args.precision, do_direct=False, hit_odometer=True)
    chk("n21_rank", fac21["rank"] == 7, fac21["rank"])
    chk("n21_pivots", fac21["pivots"] == [0, 1, 2, 3, 4, 7, 11], fac21["pivots"])
    chk("n21_hitting_ok",
        fac21["hitting_A"]["hitting_ok"] and fac21["hitting_B"]["hitting_ok"]
        and fac21["hitting_methods_agree"] and fac21["hitting_A"]["bad_nonzero"] == 0,
        fac21["hitting_A"]["bad_nonzero"])
    chk("n21_nonzero_words", fac21["hitting_A"]["nonzero_words"] == 7 ** 7 - 1,
        fac21["hitting_A"]["nonzero_words"])
    chk("n21_D", fac21["D"] == 7721, fac21["D"])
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

    # ---- n33 = n21 (+) n12 ----
    print("-" * 78)
    Kp = L.blockdiag([L.N21_D7721_ROWS, Knew])
    Rp, piv = L.rref_mod7(Kp)
    n = len(Kp[0])
    n1 = 21
    expected_piv = fac21["pivots"] + [n1 + p for p in cand["pivots"]]
    print(f"[n33] n={n} rank={len(Rp)} pivots={piv} expected_pivots={expected_piv}")
    D1, D2 = D21, Dnew
    expected_D = int(len(D1) * len(D2))
    rec = {
        "n": n, "K_rows": len(Kp), "K_blockdiag": Kp, "rank": len(Rp), "pivots": piv,
        "expected_pivots": expected_piv, "is_rref": Rp == Kp,
        "D": expected_D, "D_expected": expected_D,
        "D1": int(len(D1)), "D2": int(len(D2)),
    }
    chk("n33_blockdiag_is_RREF", Rp == Kp)
    chk("n33_rank", len(Rp) == 11, len(Rp))
    chk("n33_pivots", piv == expected_piv, f"{piv} vs {expected_piv}")
    chk("n33_D_size_cartesian", expected_D == len(D1) * len(D2) and expected_D == 7721 * cand["D"],
        f"{expected_D} = {len(D1)}*{len(D2)} = 7721*{cand['D']}")
    rec["hitting_factor_theorem"] = bool(
        cand["hitting_A"]["hitting_ok"] and cand["hitting_methods_agree"]
        and fac21["hitting_A"]["hitting_ok"] and fac21["hitting_B"]["hitting_ok"]
        and fac21["hitting_methods_agree"]
    )
    rec["hitting_nonzero_words"] = int(7 ** len(Rp) - 1)
    chk("n33_hitting_factor_theorem", rec["hitting_factor_theorem"],
        f"file_size would be {rec['hitting_nonzero_words']} nonzero words")

    # Stream Cartesian D product for syndrome/box checks and hash/digest.
    Kp_np = np.array(Kp, dtype=np.int64)
    t0 = time.time()
    syn_ok = True
    box_ok = True
    rows_done = 0
    chunk_rows = max(1, min(len(D2), 500_000 // max(1, n)))
    for s in range(0, len(D1), chunk_rows):
        a = D1[s:s + chunk_rows]
        Dp = np.empty((len(a) * len(D2), n), dtype=np.int8)
        Dp[:, :n1] = np.repeat(a, len(D2), axis=0)
        Dp[:, n1:] = np.tile(D2, (len(a), 1))
        if not np.all((Dp >= -1) & (Dp <= 1)):
            box_ok = False
        if not np.all((Dp.astype(np.int64) @ Kp_np.T) % L.P == 0):
            syn_ok = False
        rows_done += len(Dp)
        if not syn_ok or not box_ok:
            break
    rec["D_product_all_syndrome_zero"] = syn_ok
    rec["D_product_in_box"] = box_ok
    rec["D_product_rows_checked"] = rows_done
    print(f"[n33] D Cartesian size={expected_D}; syndrome={syn_ok} box={box_ok} checked={rows_done} ({time.time()-t0:.1f}s)")
    chk("n33_D_product_syndrome_zero", syn_ok)
    chk("n33_D_product_in_box", box_ok)
    chk("n33_D_product_all_rows_checked", rows_done == expected_D, rows_done)

    # Random nonzero hitting sanity check for the product (factor theorem is the exhaustive proof).
    rng = np.random.default_rng(860033)
    bad_rand = 0
    for _ in range(20_000):
        a = rng.integers(0, L.P, size=7)
        b = rng.integers(0, L.P, size=4)
        wa = (a @ np.array(L.N21_D7721_ROWS, dtype=np.int64)) % L.P
        wb = (b @ np.array(Knew, dtype=np.int64)) % L.P
        if not (np.any((wa == 3) | (wa == 4)) or np.any((wb == 3) | (wb == 4))):
            bad_rand += 1
    rec["hitting_random_nonzero_pairs_tested"] = 20000
    rec["hitting_random_nonzero_pairs_bad"] = bad_rand
    chk("n33_hitting_random_pairs", bad_rand == 0, f"bad={bad_rand}/20000")

    # Exact additive/multiplicative predictions.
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
    if not args.no_product_float:
        t0 = time.time()
        Dp = np.empty((expected_D, n), dtype=np.int8)
        Dp[:, :n1] = np.repeat(D1, len(D2), axis=0)
        Dp[:, n1:] = np.tile(D2, (len(D1), 1))
        print(f"[n33] built full D {Dp.shape} ({time.time()-t0:.2f}s); running float trie...")
        t0 = time.time()
        tfp = L.trie_float(Dp)
        print(f"[n33] full float trie ({time.time()-t0:.1f}s): Rphi={tfp['R_phi']!r} R2={tfp['R2']!r}")
        rec["float_product_trie"] = tfp
        for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"):
            d = abs(float(pred[key]) - tfp[key])
            chk(f"n33_float_trie_matches_additive_{key}",
                d <= 5e-10 * max(1.0, abs(tfp[key])),
                f"additive={float(pred[key])!r} trie={tfp[key]!r} |diff|={d:.3e}")
        for key, pv in (("Z", z_21 * z_new), ("C_full", cf_21 * cf_new)):
            d = abs(float(pv) - tfp[key])
            chk(f"n33_float_trie_matches_multiplicative_{key}",
                d <= 5e-10 * max(1.0, abs(tfp[key])),
                f"mult={float(pv)!r} trie={tfp[key]!r} |diff|={d:.3e}")
        del Dp

    # Record comparison.
    r33_record = Decimal(N33_RECORD_DEC)
    r33_base12 = Decimal(K12_BASELINE_DEC)
    rphi33 = pred["R_phi"]
    comp = {
        "candidate_n12_Rphi_decimal": L.dec_to_str(rphi_new),
        "n21_Rphi_decimal": L.dec_to_str(rphi21),
        "n33_Rphi_decimal": L.dec_to_str(rphi33),
        "n33_current_record_decimal": N33_RECORD_DEC,
        "n33_delta_vs_record": L.dec_to_str((rphi33 - r33_record).quantize(Decimal("1e-80"))),
        "n33_strictly_lower_than_record": bool(rphi33 < r33_record),
        "n33_R2_decimal": L.dec_to_str(pred["R2"]),
        "n33_RJ_decimal": L.dec_to_str(pred["R_J"]),
        "n33_Rfull_decimal": L.dec_to_str(pred["R_full"]),
        "n33_HminusL_decimal": L.dec_to_str(pred["HminusL"]),
        "n33_Z_decimal": rec["decimal_multiplicative_prediction"]["Z"],
        "n33_C_full_decimal": rec["decimal_multiplicative_prediction"]["C_full"],
    }
    rec["record_comparison"] = comp
    print("n33 Rphi Decimal:", comp["n33_Rphi_decimal"][:110])
    print("n33 current record:", N33_RECORD_DEC[:110])
    print("n33 delta vs record:", comp["n33_delta_vs_record"])

    if tag == "baseline":
        chk("baseline_n12_D", cand["D"] == 153, cand["D"])
        chk("baseline_n12_Rphi_prefix", cand["decimal"]["R_phi"].startswith(K12_BASELINE_DEC),
            cand["decimal"]["R_phi"][:110])
        chk("baseline_n33_Rphi_matches_record_prefix",
            comp["n33_Rphi_decimal"].startswith(N33_RECORD_PREFIX80),
            comp["n33_Rphi_decimal"][:110])
        chk("baseline_n33_Rphi_equals_record_to_80dp",
            abs(rphi33 - r33_record) < Decimal(10) ** (-80),
            comp["n33_delta_vs_record"])
    else:
        chk("candidate_is_strictly_lower_than_baseline",
            rphi_new < r33_base12,
            f"delta={L.dec_to_str((rphi_new - r33_base12).quantize(Decimal('1e-80')))}")
        chk("candidate_n33_strictly_lower_than_record",
            comp["n33_strictly_lower_than_record"],
            comp["n33_delta_vs_record"])

    out = {
        "label": "ptc_phase86_propagation_audit", "tag": tag,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": sys.version, "numpy": np.__version__,
        "dec_precision": args.precision,
        "candidate_factor": cand, "n21_factor": fac21,
        "product_n33": rec, "record_comparison": comp,
        "checks": CHECKS,
        "checks_total": len(CHECKS),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "wall_seconds": round(time.time() - t_all, 2),
    }
    out = L.strip_private(out)
    outp = OUT / f"ptc_phase86_propagation_audit_{tag}.json"
    outp.write_text(json.dumps(out, indent=1))
    if tag == "baseline":
        (OUT / "ptc_phase86_propagation_audit.json").write_text(json.dumps(out, indent=1))
    print(f"\nWrote {outp}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed; wall={out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
