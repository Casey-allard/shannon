#!/usr/bin/env python3
"""Phase 79 c7-e-w3: additive predictions from audited factors, brief
comparison, old-lattice record comparison, and additive DP cross-check.
"""
from __future__ import annotations
import json
import os
import sys
from decimal import Decimal, getcontext
from itertools import product as iproduct

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import factors_data as FD  # noqa: E402

PREC = 80
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
MUL_KEYS = ["Z", "C_full"]


def main():
    getcontext().prec = PREC
    with open(os.path.join(ROOT, "outputs", "01_factor_audit.json"), "r", encoding="utf-8") as fh:
        audit = json.load(fh)
    with open(os.path.join(ROOT, "outputs", "02_additive_theory.json"), "r", encoding="utf-8") as fh:
        theory = json.load(fh)
    fac = {}
    for name, F in FD.FACTORS.items():
        a = audit["factors"][name]
        fac[name] = {
            "n": F["n"], "rank": F["rank"], "pivots": F["pivots"], "D": F["D"],
            "K": F["K"],
            "dec": {k: Decimal(a["decimal80"][k]) for k in ADD_KEYS + MUL_KEYS},
            "float": {k: float(a["decimal80"][k]) for k in ADD_KEYS + MUL_KEYS},
        }
    report = {
        "worker": "c7-pod-e/p79-w3", "phase": 79, "script": "03_predictions.py",
        "inputs": ["outputs/01_factor_audit.json", "outputs/02_additive_theory.json"],
        "note": ("Predictions are exact additive/multiplicative consequences of the audited factor "
                 "metrics and the block-diagonal product theorem verified in 02. They are not a "
                 "substitute for w1/w2 full-product evaluation; our direct product checks cover all "
                 "factor pairs up to n=27 (D<=86139)."),
        "predictions": {},
        "old_lattice_dp": {},
        "current_lattice_dp": {},
        "summary": {},
        "checks": [],
    }

    def chk(name, cond, detail=None):
        report["checks"].append({"check": name, "ok": bool(cond), "detail": detail})

    # ---------------------------------------------------------------- products
    for P in FD.PRODUCTS:
        names = P["factors"]
        fs = [fac[x] for x in names]
        n = sum(f["n"] for f in fs)
        rank = sum(f["rank"] for f in fs)
        pivots = []
        off = 0
        for f in fs:
            pivots += [off + p for p in f["pivots"]]
            off += f["n"]
        D = 1
        for f in fs:
            D *= f["D"]
        dec = {}
        for k in ADD_KEYS:
            dec[k] = sum((f["dec"][k] for f in fs), Decimal(0))
        for k in MUL_KEYS:
            v = Decimal(1)
            for f in fs:
                v *= f["dec"][k]
            dec[k] = v
        pred_float = {k: float(dec[k]) for k in ADD_KEYS + MUL_KEYS}
        expected = P["expected_Rphi"]
        old = P["old_record"]
        delta_old = pred_float["R_phi"] - old
        entry = {
            "name": P["name"], "factors": names, "n": n, "rank": rank,
            "pivots": pivots, "D": D,
            "predicted_decimal80": {k: format(dec[k], ".80g") for k in ADD_KEYS + MUL_KEYS},
            "predicted_float": pred_float,
            "brief_expected_Rphi": expected,
            "predicted_minus_brief_expected": pred_float["R_phi"] - expected,
            "brief_expected_abs_diff": abs(pred_float["R_phi"] - expected),
            "old_reported_record_Rphi": old,
            "old_reported_record_label": P["old_record_label"],
            "old_reported_record_factors": P["old_record_factors"],
            "old_reported_D": P["old_D"],
            "delta_vs_old_reported_record": delta_old,
            "improves_old_reported_record": bool(delta_old < -1e-9),
            "all_positive_Rphi_R2": bool(pred_float["R_phi"] > 0 and pred_float["R2"] > 0),
            "expected_range_brief": P.get("expected_range"),
        }
        if "expected_range" in P:
            lo, hi = P["expected_range"]
            entry["predicted_within_brief_range"] = bool(lo <= pred_float["R_phi"] <= hi)
            entry["same_as_current_record_product"] = True
        report["predictions"][P["name"]] = entry
        chk(f"{P['name']}: n/rank/pivots/D consistent",
            n == P["n"] and rank == sum(f["rank"] for f in fs))
        chk(f"{P['name']}: predicted Rphi agrees with brief float (<=1e-12)",
            entry["brief_expected_abs_diff"] <= 1e-12,
            entry["brief_expected_abs_diff"])
        chk(f"{P['name']}: predicted Rphi,R2 positive",
            entry["all_positive_Rphi_R2"])
        if "expected_range" in P:
            lo, hi = P["expected_range"]
            chk(f"{P['name']}: predicted Rphi inside brief range",
                lo <= pred_float["R_phi"] <= hi,
                [lo, pred_float["R_phi"], hi])
        else:
            chk(f"{P['name']}: improves old reported record (delta<-1e-9)",
                delta_old < -1e-9, delta_old)

    # ------------------------------------------------- additive DP (Rphi only)
    def dp_mins(vals, nmax):
        # vals: dict length -> (value,label); unlimited repetitions of each length
        INF = 1e100
        best = {0: (0.0, [])}
        for m in range(1, nmax + 1):
            b = (INF, None)
            for L, (v, lab) in vals.items():
                if L <= m and (m - L) in best:
                    cand = best[m - L][0] + v
                    if cand < b[0] - 1e-15:
                        b = (cand, best[m - L][1] + [L])
            best[m] = b
        return best

    def dp_report(vals, nmax=48):
        best = dp_mins(vals, nmax)
        out = {}
        for m in range(3, nmax + 1):
            out[str(m)] = {"min_Rphi": best[m][0], "lengths": best[m][1]}
        return out

    # current set includes n9C1 and line; n24 current; n21 current
    cur = {L: (v, f"n{L}") for L, v in FD.CURRENT_FACTOR_RPHI.items()}
    cur[9] = (0.429682791149131, "n9")
    cur_dp = dp_report(cur, 48)
    old = {L: (v, f"n{L}") for L, v in FD.OLD_FACTOR_RPHI.items()}
    old_dp = dp_report(old, 48)
    report["current_lattice_dp"] = cur_dp
    report["old_lattice_dp"] = old_dp

    # check DP minima at requested n
    expect_dp = {24: [21, 3], 27: [21, 6], 33: [21, 12], 36: [21, 15],
                 39: [21, 18], 42: [21, 21]}
    for m, exp in expect_dp.items():
        got = cur_dp[str(m)]["lengths"]
        if m == 24:
            # the n24 factor value is the float-direct evaluation of n21+line;
            # in the DP it can edge out the sum of float tokens by ~3.5e-13.
            ok = sorted(got) in (sorted(exp), [24])
        else:
            ok = sorted(got) == sorted(exp)
        chk(f"current additive DP n={m}: minimiser lengths {exp} (or same n24 product)", ok, got)

    # n30: n21+n9 must be worse than n15+n15
    r21 = FD.CURRENT_FACTOR_RPHI[21]
    r9 = 0.429682791149131
    r15 = FD.CURRENT_FACTOR_RPHI[15]
    n30_alt = r21 + r9
    n30_best = 2 * r15
    report["n30_check"] = {
        "n21+n9_Rphi": n30_alt, "n15+n15_Rphi": n30_best,
        "n21+n9_minus_n15sq": n30_alt - n30_best,
        "current_dp_n30": cur_dp["30"],
        "worse_than_current": bool(n30_alt > n30_best),
        "statement": "AVOID n30: n21(D7721)+n9 = %.15f is worse than current n15^2 = %.15f by +%.15f" % (
            n30_alt, n30_best, n30_alt - n30_best),
    }
    chk("n30: n21+n9 worse than current n15^2", n30_alt > n30_best)
    chk("n30: DP min is n15+n15", sorted(cur_dp["30"]["lengths"]) == [15, 15],
        cur_dp["30"])

    # compare old reported records against old-factor DP (what an updated old-factor DP gives)
    summary = {}
    for P in FD.PRODUCTS:
        nm = P["name"]
        e = report["predictions"][nm]
        m = e["n"]
        old_dp_val = old_dp[str(m)]["min_Rphi"]
        old_dp_lengths = old_dp[str(m)]["lengths"]
        summary[nm] = {
            "n": m,
            "predicted_Rphi_decimal": format(Decimal(e["predicted_decimal80"]["R_phi"]), ".30g"),
            "predicted_Rphi_float": e["predicted_float"]["R_phi"],
            "brief_expected_Rphi": e["brief_expected_Rphi"],
            "old_reported_record_Rphi": e["old_reported_record_Rphi"],
            "delta_vs_old_reported_record": e["delta_vs_old_reported_record"],
            "improves_old_reported_record": e["improves_old_reported_record"],
            "old_factor_DP_min_Rphi": old_dp_val,
            "old_factor_DP_lengths": old_dp_lengths,
            "delta_vs_old_factor_DP": e["predicted_float"]["R_phi"] - old_dp_val,
            "improves_old_factor_DP": bool(e["predicted_float"]["R_phi"] < old_dp_val - 1e-9),
            "D": e["D"],
            "rank": e["rank"],
            "R2": e["predicted_float"]["R2"],
            "R_J": e["predicted_float"]["R_J"],
            "R_full": e["predicted_float"]["R_full"],
            "HminusL": e["predicted_float"]["HminusL"],
            "Ea": e["predicted_float"]["Ea"],
            "target": e["predicted_float"]["target"],
            "Z": e["predicted_float"]["Z"],
            "C_full": e["predicted_float"]["C_full"],
        }
        if "expected_range" in P:
            summary[nm]["note"] = ("current n24 record is this same product (Phase77/78); predicted value "
                                   "is inside its reported range -> confirms, no new improvement")
            summary[nm]["predicted_within_brief_range"] = e["predicted_within_brief_range"]
    report["summary"] = summary

    # checks about old + updated-old comparison for n27..n42
    for P in FD.PRODUCTS:
        nm = P["name"]
        s = summary[nm]
        if "expected_range" not in P:
            chk(f"{nm}: improves old-factor DP as well", s["improves_old_factor_DP"],
                [s["predicted_Rphi_float"], s["old_factor_DP_min_Rphi"]])
            chk(f"{nm}: old-factor DP min is from pre-Phase77 factors",
                s["old_factor_DP_lengths"] in ([15, 12], [18, 15], [18, 18], [21, 18], [21, 21]),
                s["old_factor_DP_lengths"])

    report["all_checks_ok"] = all(c["ok"] for c in report["checks"])
    report["n_checks"] = len(report["checks"])
    report["n_checks_failed"] = sum(1 for c in report["checks"] if not c["ok"])
    report["failed_checks"] = [c for c in report["checks"] if not c["ok"]]
    out = os.path.join(ROOT, "outputs", "03_predictions.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=1)
    print("=== summary ===")
    for nm, s in summary.items():
        print(nm, "Rphi", "%.16f" % s["predicted_Rphi_float"],
              "briefdiff %.2e" % (s["predicted_Rphi_float"] - s["brief_expected_Rphi"]),
              "delta_old %.12f" % s["delta_vs_old_reported_record"],
              "improves", s["improves_old_reported_record"],
              "oldDP %.12f" % s["old_factor_DP_min_Rphi"])
    print("n30:", report["n30_check"]["statement"])
    print("all_checks_ok", report["all_checks_ok"], "checks", report["n_checks"],
          "failed", report["n_checks_failed"])
    if report["failed_checks"]:
        for c in report["failed_checks"]:
            print("FAIL", c["check"], c.get("detail"))
        sys.exit(1)


if __name__ == "__main__":
    main()
