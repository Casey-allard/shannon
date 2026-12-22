#!/usr/bin/env python3
"""p94-w2: exact additive propagation of the new n30 record R30_new.

Baseline additive factors/records from phase92 w5 propagation audit JSON
(n3,n6,n9,n12,n15,n18,n21_base exact Decimal).  New factor n30_new = w1
B-first candidate validated in outputs/05_validate_new_best.json.
R_phi additive for direct sums: Rphi(K (+) K') = Rphi(K) + Rphi(K').
Writes outputs/07_propagation.json.
"""
from __future__ import annotations
import json, sys
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
RUNS = HERE.parent.parent.parent.parent.parent  # runs/
P92 = RUNS / "phase92" / "pod_e_entropy" / "members" / "c7-e-w5" / "outputs" / "ptc_phase92_propagation_audit_baseline.json"


def main():
    getcontext().prec = 260
    p92 = json.loads(P92.read_text())
    base_factors = {k: Decimal(v["decimal120"]["R_phi"]) for k, v in p92["basic_factors"].items()}
    # lengths
    fvals = {
        3: base_factors["n3"], 6: base_factors["n6"], 9: base_factors["n9"],
        12: base_factors["n12"], 15: base_factors["n15"], 18: base_factors["n18"],
        21: base_factors["n21_base"],
    }
    val = json.loads((OUT / "05_validate_new_best.json").read_text())
    R30new = Decimal(val["decimal"]["R_phi"])
    R30old = fvals[21] + fvals[9]
    delta = R30old - R30new
    # baseline DP over lengths up to 300
    NMAX = 300
    INF = None
    dp_old = [None] * (NMAX + 1)
    dp_old[0] = Decimal(0)
    for n in range(1, NMAX + 1):
        best = None
        for L, v in fvals.items():
            if L <= n and dp_old[n - L] is not None:
                c = dp_old[n - L] + v
                if best is None or c < best:
                    best = c
        dp_old[n] = best
    # new DP with n30_new factor
    fvals_new = dict(fvals); fvals_new[30] = R30new
    dp_new = [None] * (NMAX + 1)
    dp_new[0] = Decimal(0)
    for n in range(1, NMAX + 1):
        best = None
        for L, v in fvals_new.items():
            if L <= n and dp_new[n - L] is not None:
                c = dp_new[n - L] + v
                if best is None or c < best:
                    best = c
        dp_new[n] = best
    improved = []
    unchanged = []
    for n in range(1, NMAX + 1):
        if dp_old[n] is not None and dp_new[n] is not None and dp_new[n] < dp_old[n]:
            improved.append(n)
        else:
            unchanged.append(n)

    def composition(dp, n):
        # recover one optimal composition (prefer larger factors for readability)
        comp = []
        while n > 0:
            # try factor lengths sorted desc, pick one achieving dp[n]
            for L in sorted([k for k in (fvals_new if dp is dp_new else fvals) if k <= n], reverse=True):
                v = (fvals_new if dp is dp_new else fvals)[L]
                if dp[n - L] is not None and dp[n - L] + v == dp[n]:
                    comp.append(L); n -= L
                    break
            else:
                break
        return sorted(comp)

    rows = []
    for n in improved:
        rows.append({
            "n": n,
            "baseline_Rphi": L_dec(dp_old[n], 80),
            "new_Rphi": L_dec(dp_new[n], 80),
            "delta": L_dec(dp_old[n] - dp_new[n], 80),
            "new_composition": composition(dp_new, n),
            "uses_n30_new": 30 in composition(dp_new, n),
        })
    res = {
        "R30_old_80": L_dec(R30old, 80),
        "R30_new_80": L_dec(R30new, 80),
        "Delta_80": L_dec(delta, 80),
        "baseline_factors_80": {str(k): L_dec(v, 80) for k, v in fvals.items()},
        "new_factor_30_80": L_dec(R30new, 80),
        "NMAX": NMAX,
        "improved_lengths": improved,
        "n_improved": len(improved),
        "rows": rows,
        "n48_new": L_dec(R30new + fvals[18], 80),
        "n51_new": L_dec(R30new + fvals[21], 80),
        "n48_old": L_dec(dp_old[48], 80),
        "n51_old": L_dec(dp_old[51], 80),
        "periodic_n30_k_n21": {
            "formula": "R(n30_new (+) k*n21) = R30_new + k*R21",
            "k0": L_dec(R30new, 80),
            "k1_n51": L_dec(R30new + fvals[21], 80),
            "k2_n72": L_dec(R30new + 2 * fvals[21], 80),
            "k3_n93": L_dec(R30new + 3 * fvals[21], 80),
            "k4_n114": L_dec(R30new + 4 * fvals[21], 80),
            "baseline_DP_same_lengths": {str(n): L_dec(dp_old[n], 80) for n in (30, 51, 72, 93, 114)},
            "new_DP_same_lengths": {str(n): L_dec(dp_new[n], 80) for n in (30, 51, 72, 93, 114)},
        },
        "note": ("n30_new is a mixed F2/B-first rank10 code; n30_new (+) n30_new and "
                 "n30_new (+) k*n21 are valid direct sums (additive theorem); DP over "
                 "factors {3,6,9,12,15,18,21,30_new} up to %d; every DP improvement uses "
                 "n30_new at least once." % NMAX),
    }
    (OUT / "07_propagation.json").write_text(json.dumps(res, indent=1))
    print("Delta", L_dec(delta, 30))
    print("improved lengths", improved, "count", len(improved))
    for r in rows[:40]:
        print("n", r["n"], "new", r["new_Rphi"][:30], "delta", r["delta"][:24],
              "comp", r["new_composition"])
    print("n48 new", res["n48_new"][:40])
    print("n51 new", res["n51_new"][:40])


def L_dec(x, digits):
    from decimal import Decimal
    q = Decimal(10) ** (-digits)
    return format(x.quantize(q), "f")


if __name__ == "__main__":
    main()
