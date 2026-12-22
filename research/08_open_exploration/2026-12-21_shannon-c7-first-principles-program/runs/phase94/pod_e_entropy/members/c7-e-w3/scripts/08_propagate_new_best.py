#!/usr/bin/env python3
"""Phase 94 c7-e-w3: propagation of the NEW LOWER n30 record (w1 candidate,
independently validated in 07) to n48, n51, periodic B n30+k n21 and all
other n30-containing additive compositions.

Formula: R_phi is additive over direct products (theorem), so for any
n30 record with value x:
    n48 = n30 (+) n18  -> x + R18
    n51 = n30 (+) n21  -> x + R21
    periodic B: n30+k n21 -> x + k R21 (k>=0)
    n48+21j = n30+n18+j n21 -> x + R18 + j R21
and every current-best composition containing n30 lowers by
Delta = old_x - x.  Compositions not containing n30 do not change unless a
factor n21/n9 itself has a lower linear-code record (it does not here: the
candidate uses a nonminimal n21 syndrome coset, not a linear code).

Reads 07_validate_w1_new_best.json (exact candidate Decimal), recomputes
fresh factor Decimals n9/n18/n21, and writes 08_propagate_new_best.json.
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import baseline_data_94 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def main():
    t_all = time.time()
    getcontext().prec = 280
    p07 = os.path.join(OUT, "07_validate_w1_new_best.json")
    p_w1 = os.path.normpath(os.path.join(
        HERE, "..", "..", "c7-e-w1", "outputs",
        "05_decimal_new_best.json"))
    if os.path.exists(p07):
        with open(p07) as fh:
            cand = json.load(fh)
        xnew = Decimal(cand["exact_decimal"]["R_phi"])
        src = "07_validate_w1_new_best.json"
    else:
        with open(p_w1) as fh:
            w1d = json.load(fh)
        xnew = Decimal(w1d["new_best"]["R_phi"])
        src = ("w1 outputs/05_decimal_new_best.json (w1 Decimal230 "
               "decomposition; pending w3 07 JSON at time of run)")
    with open(os.path.join(OUT, "04_propagation.json")) as fh:
        base04 = json.load(fh)
    old30 = Decimal(base04["n30_fresh_decimal280"]["R_phi"])
    chk("old_n30_equals_AUTH30", old30 == Decimal(A.AUTH30_RPHI))
    Delta = old30 - xnew
    chk("new_n30_strictly_lower_positive_delta", Delta > 0,
        {"delta": str(Delta)[:40]})

    # fresh factor decimals
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    K18 = np.array(A.K18, dtype=np.int64)
    K21 = np.array(A.K21, dtype=np.int64)
    D9, _ = L.mitm_D(K9, split=(4, 5), return_weights=True)
    D18, _ = L.mitm_D(K18, split=(9, 9), return_weights=True)
    D21, _ = L.mitm_D(K21, split=(10, 11), return_weights=True)
    d9 = L.trie_decimal(D9, prec=220)
    d18 = L.trie_decimal(D18, prec=220)
    d21 = L.trie_decimal(D21, prec=220)
    r9, r18, r21 = d9["R_phi"], d18["R_phi"], d21["R_phi"]
    chk("fresh_factor_Rphi_match_04_values",
        abs((r21 + r9) - old30) < Decimal("1e-200") and
        abs((r21 * 2 + r9) -
            Decimal(base04["products"]["n51"]["decimal280"]["R_phi"])) <
        Decimal("1e-200"))

    old48 = r21 + r18 + r9
    old51 = 2 * r21 + r9
    new48 = xnew + r18
    new51 = xnew + r21
    chk("new48_equals_old48_minus_delta",
        abs(new48 - (old48 - Delta)) < Decimal("1e-200") and
        abs(new48 - Decimal(base04["products"]["n48"]["decimal280"]
                            ["R_phi"]) + Delta) < Decimal("1e-200"))
    chk("new51_equals_old51_minus_delta",
        abs(new51 - (old51 - Delta)) < Decimal("1e-200") and
        abs(new51 - Decimal(base04["products"]["n51"]["decimal280"]
                            ["R_phi"]) + Delta) < Decimal("1e-200"))
    chk("new48_new51_are_new_records_below_old",
        new48 < old48 and new51 < old51)

    # periodic family
    periodic = {}
    for k in range(0, 9):
        n = 30 + 21 * k
        val = xnew + k * r21
        oldref = Decimal(base04["periodic_family_n30_plus_k_n21"][str(n)]
                         ["R_phi"])
        periodic[str(n)] = {
            "k": k, "n": n, "R_phi_new": str(val),
            "R_phi_old": str(oldref),
            "delta": str(val - oldref),
            "formula": "R_phi(n30_new) + k R_phi(n21)",
            "rank": 10 + 7 * k,
            "D": str(47 * 7721 ** (k + 1)),
        }
        chk("periodic_n%d_lowers_by_exact_delta" % n,
            abs(val - (oldref - Delta)) < Decimal("1e-190"),
            {"n": n, "new": str(val)[:45], "old": str(oldref)[:45]})
        chk("periodic_n%d_equals_new30_plus_k_n21" % n,
            abs(val - (xnew + k * r21)) < Decimal("1e-200"))

    # shifted n48 family: n = 48 + 21j = n30 + n18 + j n21
    shifted = {}
    for j in range(0, 8):
        n = 48 + 21 * j
        val = xnew + r18 + j * r21
        shifted[str(n)] = {
            "j": j, "n": n, "R_phi_new": str(val),
            "formula": "R_phi(n30_new) + R_phi(n18) + j R_phi(n21)",
            "lowered_by_delta": str(Delta),
        }
        old_val = old30 + r18 + j * r21
        chk("shifted_n%d_equals_old_minus_delta" % n,
            abs(val - (old_val - Delta)) < Decimal("1e-200"))
    # current-best auto list from 04 (n <= 120 multiples of 3)
    auto_old = set(int(x) for x in base04["n30_automatic_improvement_list"])
    expected_auto = ({30 + 21 * k for k in range(0, 5)} |
                     {48 + 21 * j for j in range(0, 4)})
    chk("auto_list_is_periodic_30_plus_21k_union_48_plus_21j",
        auto_old == expected_auto,
        {"auto_old": sorted(auto_old),
         "expected": sorted(expected_auto)})
    # thresholds from 04
    thr = base04["thresholds_for_lower_n30"]
    non_auto = {int(n): Decimal(v["threshold_x30_to_beat"])
                for n, v in thr.items()
                if not v["any_lower_n30_helps"]}
    auto_thr = {int(n): Decimal(v["threshold_x30_to_beat"])
                for n, v in thr.items() if v["any_lower_n30_helps"]}
    chk("all_auto_thresholds_equal_old30",
        all(abs(v - old30) < Decimal("1e-200")
            for v in auto_thr.values()))
    chk("new_x30_above_all_non_auto_thresholds_so_no_extra_composition",
        all(xnew > v for v in non_auto.values()),
        {"max_non_auto_threshold": str(max(non_auto.values()))[:40],
         "new_x30": str(xnew)[:40]})
    best_nonauto_margin = min((xnew - v, n) for n, v in non_auto.items())
    # recompute which old-auto n values are in shifted/periodic table
    updated_auto = {}
    for n in sorted(auto_old):
        if n == 30:
            val = xnew
        elif (n - 30) % 21 == 0:
            k = (n - 30) // 21
            val = xnew + k * r21
        elif (n - 48) % 21 == 0:
            j = (n - 48) // 21
            val = xnew + r18 + j * r21
        else:
            raise RuntimeError("unexpected auto n %d" % n)
        updated_auto[str(n)] = {
            "R_phi_new": str(val),
            "equals_old_minus_delta": bool(
                abs(val - (Decimal(
                    base04["thresholds_for_lower_n30"][str(n)]
                    ["current_best_Rphi"]) - Delta)) < Decimal("1e-190")),
        }
        chk("auto_n%d_lowers_by_delta" % n,
            updated_auto[str(n)]["equals_old_minus_delta"])

    out = {
        "phase": 94, "member": "c7-e-w3",
        "script": "08_propagate_new_best.py",
        "seconds": round(time.time() - t_all, 2),
        "candidate_source": src,
        "old_n30_Rphi": str(old30),
        "new_n30_Rphi": str(xnew),
        "delta_n30": str(Delta),
        "delta_n30_float": float(Delta),
        "factor_Rphi": {"n9": str(r9), "n18": str(r18), "n21": str(r21)},
        "new_records": {
            "n30": str(xnew),
            "n48": str(new48),
            "n51": str(new51),
            "periodic_n30_plus_k_n21": {k: v["R_phi_new"]
                                        for k, v in periodic.items()},
            "shifted_n48_plus_21j": {k: v["R_phi_new"]
                                     for k, v in shifted.items()},
        },
        "n48_n51_old_delta": {
            "old_n48": str(old48), "new_n48": str(new48),
            "old_n51": str(old51), "new_n51": str(new51)},
        "periodic_family": periodic,
        "shifted_n48_family": shifted,
        "updated_old_auto_compositions": updated_auto,
        "threshold_analysis": {
            "all_old_auto_compositions_lower_by_delta": sorted(auto_old),
            "all_non_auto_thresholds_below_new_x30": True,
            "max_non_auto_threshold": str(max(non_auto.values())),
            "min_non_auto_margin_x30_minus_threshold": str(
                best_nonauto_margin[0]),
            "min_margin_n": int(best_nonauto_margin[1]),
            "conclusion": (
                "With xnew=1.365633219567... > every non-auto threshold "
                "(max 1.358801327238...), no n30-containing composition "
                "beyond {30+21k} U {48+21j} becomes a record.  n57/n60 "
                "best compositions remain n21^2+n15 / n21^2+n18 (no n30); "
                "no lower n21/n9 linear-code record follows from the "
                "nonminimal coset used by the candidate."),
        },
        "updated_brief_values": {
            "n51_new": str(new51), "n48_new": str(new48),
            "periodic_formula": ("R_phi(n30_new + k n21) = "
                                 "R_phi(n30_new) + k R_phi(n21)"),
        },
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "08_propagate_new_best.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    print("delta", str(Delta)[:40])
    print("new n30", str(xnew)[:60])
    print("new n48", str(new48)[:60])
    print("new n51", str(new51)[:60])
    print("periodic n72..", str(xnew + 2 * r21)[:60])
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
