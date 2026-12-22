#!/usr/bin/env python3
"""Phase 92 c7-e-w5: propagation audit for a lower n21 D7721 order.

If a strictly lower coordinate order R_phi(n21_new) = R_phi(n21_base) - Delta
is present in the candidate audit, every additive product record with an n21
D7721 factor lowers automatically by (# of n21 factors) * Delta.

Audits independently (own audit_lib, fast Decimal evaluator):
  * the seven basic additive factors line_n3, n6, n9 KORDER, n12 D153,
    n15 D563, n18 D2069, n21 D7721: rank/pivots, exhaustive hitting,
    D by MITM splits, D validity, float + Decimal120 trie;
  * reproduces the known additive record R_phi values from these factors;
  * computes new exact values for all records containing at least one n21:
      n24=n21+n3, n30=n21+n9, n33=n21+n12, n36=n21+n15, n39=n21+n18,
      n42=2*n21, n45=2*n21+n3, n48=n21+n18+n9, n51=2*n21+n9,
      n54=2*n21+n12, n57=2*n21+n15, n60=2*n21+n18, n63=3*n21
    and the periodic families n21^k (+) base for k=1,2,3 and
    base in {empty, n3, n9, n12, n15, n18};
  * if a lower candidate exists, materialises the n30 product float trie
    over D21[:,order] x D9 and checks additivity directly.

Usage: 03_propagate.py [--tag baseline]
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
import numpy as np  # noqa: E402
import audit_lib as L  # noqa: E402
import p92_lib as P92  # noqa: E402
import independent_check as IC  # noqa: E402

CHECKS = []
PREC = 120


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:600]})
    print(("PASS " if ok else "FAIL ") + name +
          ((" | " + str(detail)[:250]) if detail else ""), flush=True)
    return bool(ok)


def fmt(d):
    return L.dec_to_str(d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="baseline")
    args = ap.parse_args()
    getcontext().prec = PREC + 20
    t0 = time.time()
    base = json.loads((OUT / "ptc_phase92_baseline_audit.json").read_text())
    base_rphi = Decimal(base["decimal_identity"]["160"]["R_phi"])
    target_order = P92.BASELINE_ORDER
    target_rphi = base_rphi
    target_relation = "baseline_identity"
    cand = None
    cp = OUT / "ptc_phase92_candidates_audit.json"
    if cp.exists():
        cand = json.loads(cp.read_text())
        lowers = [r for r in cand.get("order_inventory_sorted", [])
                  if r.get("decimal_relation") == "STRICTLY_LOWER"]
        lm = [v for v in cand.get("matrix_inventory", {}).values()
              if v.get("decimal_relation") == "STRICTLY_LOWER"]
        if lowers:
            target_order = lowers[0]["order"]
            target_rphi = Decimal(lowers[0]["decimal_Rphi"])
            target_relation = "strictly_lower_order_candidate"
        elif lm:
            target_relation = "strictly_lower_matrix_candidate_see_matrix_audit"
            target_rphi = Decimal(lm[0]["decimal120"]["R_phi"])
            target_order = None
        else:
            target_order = None if len([r for r in cand.get("order_inventory_sorted", [])
                                        if r.get("is_identity")]) == 0 else P92.BASELINE_ORDER
            target_rphi = base_rphi
            target_relation = "baseline_identity"
    delta = base_rphi - target_rphi
    is_lower = bool(delta > Decimal(10) ** (-100))
    print(f"propagate tag={args.tag}: target={target_relation} "
          f"Rphi_new={fmt(target_rphi)[:75]} delta={fmt(delta)[:75]} "
          f"is_lower={is_lower}", flush=True)

    # ---------------- basic additive factors ---------------------------
    factors = {}
    for name, K, piv_exp, D_exp, rphi_prefix in P92.BASIC_FACTORS:
        Km = [[int(v) % L.P for v in r] for r in K]
        R, piv = L.rref_mod7(Km)
        n = len(Km[0])
        rec = {"n": n, "rank": len(R), "pivots": piv, "is_rref": R == Km,
               "K": Km}
        chk(f"{name}_rref_rank_pivots",
            R == Km and piv == piv_exp and len(R) == len(piv_exp),
            f"{piv} vs {piv_exp}")
        h = L.hitting_brute(R)
        rec["hitting"] = {k: h[k] for k in ("bad_nonzero", "nonzero_words",
                                            "hitting_ok")}
        chk(f"{name}_hitting_bad0", h["bad_nonzero"] == 0,
            f"{h['bad_nonzero']}/{h['nonzero_words']}")
        splits = sorted(set([max(1, n // 2), max(1, n // 2 - 1)]))
        Ds = {}
        for sp in splits:
            Ds[sp] = L.build_D_mitm(R, split_left=sp)
        D = Ds[splits[0]]
        rec["D"] = int(len(D))
        rec["D_sizes"] = {str(k): int(len(v)) for k, v in Ds.items()}
        rec["D_splits_equal"] = all(L.D_sets_equal(D, v) for v in Ds.values())
        rec["D_digest_lex"] = L.D_digest_lex(D)
        rec["D_weight_hist"] = L.weight_hist(D)
        rec["D_valid"] = L.D_valid(R, D)["all_valid"]
        chk(f"{name}_D_size", len(D) == D_exp, f"{len(D)} vs {D_exp}")
        chk(f"{name}_D_splits_equal_valid", rec["D_splits_equal"] and rec["D_valid"])
        tf = L.trie_float(D)
        rec["float"] = {k: float(tf[k]) for k in
                        ("R_phi", "R2", "R_J", "R_full", "Ea", "target",
                         "Z", "C_full")}
        td = IC.trie_decimal_fast(D, order=None, prec=PREC)
        rec["decimal120"] = {k: (fmt(td[k]) if isinstance(td[k], Decimal) else td[k])
                             for k in ("R_phi", "R2", "R_J", "R_full",
                                       "Ea", "target", "Z", "C_full")}
        chk(f"{name}_Rphi_prefix_matches_phase91_w5",
            rec["decimal120"]["R_phi"].startswith(rphi_prefix),
            rec["decimal120"]["R_phi"][:80])
        rec["_dec"] = td
        factors[name if name != "n21_D7721" else "n21_base"] = rec
        print(f"[factor {name}] n={n} D={len(D)} Rphi={rec['decimal120']['R_phi'][:70]}... "
              f"t={time.time()-t0:.1f}s", flush=True)
    # rename keys for readability
    fac = {
        "n3": factors["line_n3"], "n6": factors["n6_K6"],
        "n9": factors["n9_KORDER"], "n12": factors["n12_D153"],
        "n15": factors["n15_D563"], "n18": factors["n18_D2069"],
        "n21_base": factors["n21_base"],
    }
    rphi_base_factors = {k: v["_dec"]["R_phi"] for k, v in fac.items()}
    chk("factor_n21_equals_baseline_decimal160_to_115dp",
        abs(rphi_base_factors["n21_base"] - base_rphi) < Decimal(10) ** (-108),
        fmt(abs(rphi_base_factors["n21_base"] - base_rphi)))

    # ---------------- reproduce known additive records ----------------
    record_new = {}
    record_checks = {}
    for n, recstr in sorted(P92.RECORDS_DEC180.items()):
        comp = P92.RECORD_COMPOSITIONS[n]
        total_base = Decimal(0)
        for c in comp:
            if c == 21:
                total_base += rphi_base_factors["n21_base"]
            else:
                total_base += rphi_base_factors[f"n{c}"]
        expected = Decimal(recstr)
        diff = abs(total_base - expected)
        ok = diff < Decimal(10) ** (-100)
        record_checks[str(n)] = {"composition": comp,
                                 "recomputed_Rphi": fmt(total_base),
                                 "record_Rphi": fmt(expected),
                                 "absdiff": fmt(diff), "ok": bool(ok)}
        chk(f"record_n{n}_reproduced_from_factors", ok, fmt(diff))
        k21 = comp.count(21)
        new_val = total_base - k21 * (rphi_base_factors["n21_base"] - target_rphi)
        record_new[str(n)] = {
            "composition": comp, "n21_factor_count": k21,
            "baseline_Rphi": fmt(expected),
            "new_Rphi": fmt(new_val),
            "delta": fmt(new_val - expected),
            "strictly_lower": bool(new_val < expected - Decimal(10) ** (-90)),
        }

    # ---------------- periodic families table -------------------------
    bases = [("empty", None, 0), ("n3", "n3", 3), ("n9", "n9", 9),
             ("n12", "n12", 12), ("n15", "n15", 15), ("n18", "n18", 18)]
    periodic = []
    for k in (1, 2, 3):
        for bname, fkey, bn in bases:
            n = 21 * k + bn
            if n > 63:
                continue
            base_val = Decimal(0) if fkey is None else rphi_base_factors[fkey]
            cur_val = k * rphi_base_factors["n21_base"] + base_val
            new_val = k * target_rphi + base_val
            periodic.append({
                "n": n, "k": k, "base": bname,
                "composition": [21] * k + ([bn] if fkey else []),
                "R_phi_baseline": fmt(cur_val),
                "R_phi_if_lower_by_Delta": fmt(new_val),
                "lowering": fmt(-(k * delta)),
                "in_known_record_table": str(n) in P92.RECORDS_DEC180,
            })

    # ---------------- if lower: direct n30 product check --------------
    n30_product = None
    if is_lower and target_order is not None:
        R21, piv21 = L.rref_mod7(np.array(P92.K21_D7721_ROWS, dtype=np.int64))
        R21 = np.array(R21, dtype=np.int64)
        order = np.array(target_order, dtype=np.int64)
        # relabel columns so that natural order == target order
        Kn = R21[:, order] % L.P
        Rn, pivn = L.rref_mod7(Kn)
        D21 = L.build_D_mitm(R21, split_left=10)[:, order]
        D9 = L.build_D_mitm(np.array(P92.K9_KORDER_D47, dtype=np.int64),
                            split_left=4)
        K30 = L.blockdiag([Rn, P92.K9_KORDER_D47])
        R30, piv30 = L.rref_mod7(K30)
        D30 = L.cartesian_D(D21.astype(np.int8), D9.astype(np.int8))
        tf30 = L.trie_float(D30)
        tf21new = L.trie_float(D21)
        tf9 = L.trie_float(D9)
        pred_float = tf21new["R_phi"] + tf9["R_phi"]
        n30_add = target_rphi + rphi_base_factors["n9"]
        n30_product = {
            "K21_new_rref": Rn, "pivots_new": pivn,
            "rank_K30": len(R30), "pivots_K30": piv30,
            "K30_is_RREF": R30 == K30,
            "D30_size": int(len(D30)),
            "D30_expected": 7721 * 47,
            "D30_digest_lex": L.D_digest_lex(D30),
            "float_trie_R_phi": float(tf30["R_phi"]),
            "float_additive_prediction": float(pred_float),
            "float_absdiff": float(abs(tf30["R_phi"] - pred_float)),
            "decimal_additive_R_phi": fmt(n30_add),
            "beats_old_n30": bool(n30_add < Decimal(P92.RECORDS_DEC180[30])
                                   - Decimal(10) ** (-90)),
        }
        chk("n30_product_float_matches_additive",
            abs(float(tf30["R_phi"]) - pred_float) < 1e-9,
            n30_product["float_absdiff"])
        chk("n30_product_D_size", len(D30) == 7721 * 47)
        chk("n30_product_is_strictly_lower_than_record",
            n30_product["beats_old_n30"], fmt(n30_add)[:80])
        del D30

    summary = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "tag": args.tag,
        "target_order": target_order,
        "target_relation": target_relation,
        "baseline_R_phi_decimal160": fmt(base_rphi),
        "target_R_phi_decimal120": fmt(target_rphi),
        "delta_Decimal": fmt(delta),
        "is_strictly_lower": is_lower,
        "no_propagation_triggered": not is_lower,
        "meaning": (
            "If a lower n21 order by Delta exists, every additive product "
            "record containing k n21 D7721 factors lowers automatically by "
            "k*Delta; otherwise all records below are unchanged."),
        "basic_factors": fac,
        "record_reproduction": record_checks,
        "affected_records_new_values": record_new,
        "periodic_families": periodic,
        "n30_product_direct_check": n30_product,
        "checks_total": len(CHECKS),
        "checks_passed": sum(1 for c in CHECKS if c["pass"]),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "wall_seconds": round(time.time() - t0, 2),
        "checks": CHECKS,
    }
    out = OUT / f"ptc_phase92_propagation_audit_{args.tag}.json"
    out.write_text(json.dumps(L.strip_private(summary), indent=1))
    if args.tag == "baseline":
        (OUT / "ptc_phase92_propagation_audit.json").write_text(
            json.dumps(L.strip_private(summary), indent=1))
    print(f"\nCHECKS {summary['checks_passed']}/{summary['checks_total']} PASS; "
          f"failed={summary['checks_failed']}; wrote {out}", flush=True)
    return 0 if summary["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
