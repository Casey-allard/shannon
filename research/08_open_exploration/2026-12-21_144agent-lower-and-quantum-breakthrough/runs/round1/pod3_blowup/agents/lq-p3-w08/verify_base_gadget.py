#!/usr/bin/env python3
"""Independent exact verification of base_gadget.json from raw Z_7^5 coordinates.

Checks
------
1. Each of the seven BPZ families is an independent set in C_7^{\\boxtimes 5}.
2. All 11 required separation relations hold pairwise on the actual points.
3. Cardinalities match w = (359,322,19,26,8,8,8), and sigma w is its swap.
4. The underlying Gao gadget conditions hold: I = F_B u F_O (367 points) and
   X = F_N u F_A u F_D (367 points) are independent; the 8 private pairs are
   exact; P^H, P^V are independent complementary transversals; and
   X0/XH/XV classification by confusability with the transversals equals
   F_N/F_D/F_A with sizes 322/26/19.

Output: verify_base_output.json
"""
from __future__ import annotations

import hashlib
import json
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = ["B", "N", "A", "D", "O", "H", "V"]


def dcyc(x, y):
    return min((x - y) % 7, (y - x) % 7)


def confusable(a, b):
    """a ~= b iff a=b or adjacent in every coordinate (closed C7 distance <= 1)."""
    return all(dcyc(x, y) <= 1 for x, y in zip(a, b))


def is_independent(points, d):
    pts = sorted(points)
    bad = []
    for a, b in combinations(pts, 2):
        if confusable(a, b):
            bad.append([list(a), list(b)])
            if len(bad) >= 5:
                break
    return bad


def all_separated(A, B):
    bad = []
    for a in A:
        for b in B:
            if confusable(a, b):
                bad.append([list(a), list(b)])
                if len(bad) >= 5:
                    break
        if bad:
            break
    return bad


def main():
    with (HERE / "base_gadget.json").open() as f:
        g = json.load(f)
    d = g["dimension"]
    assert d == 5
    fam = {lab: [tuple(p) for p in g["families"][lab]] for lab in LABELS}
    ok = True
    report = {"agent": "lq-p3-w08", "input": "base_gadget.json"}

    # Format + distinctness + coordinate range.
    format_errors = []
    for lab in LABELS:
        pts = fam[lab]
        if len(pts) != len(set(pts)):
            format_errors.append(f"duplicate points in {lab}")
        for p in pts:
            if len(p) != 5 or any((not isinstance(x, int)) or x < 0 or x > 6 for x in p):
                format_errors.append(f"bad point {p} in {lab}")
                break
    report["format_errors"] = format_errors
    ok = ok and not format_errors

    # 1. Independence within each family.
    indep = {}
    for lab in LABELS:
        pts = fam[lab]
        bad = is_independent(pts, 5)
        checked = len(pts) * (len(pts) - 1) // 2
        indep[lab] = {"size": len(pts), "pairs_checked": checked,
                      "violations": len(bad), "independent": not bad}
        if bad:
            indep[lab]["examples"] = bad
            ok = False
    report["family_independence"] = indep

    # 2. Separation relations on the actual points.
    sep_rel = g["meta"]["separation"] if "meta" in g else None
    with (HERE / "bpz_rules.json").open() as f:
        rules = json.load(f)
    sep_sets = {k: set(v) for k, v in rules["meta"]["separation"].items()}
    sep_out = {}
    for i, lam in enumerate(LABELS):
        for mu in LABELS:
            if mu not in sep_sets[lam] or LABELS.index(mu) < i:
                continue
            bad = all_separated(fam[lam], fam[mu])
            checked = len(fam[lam]) * len(fam[mu])
            key = f"{lam}_sep_{mu}"
            sep_out[key] = {"pairs_checked": checked,
                            "violations": len(bad), "separated": not bad}
            if bad:
                sep_out[key]["examples"] = bad
                ok = False
    report["separations"] = sep_out
    report["separations_checked"] = len(sep_out)
    report["separations_all_hold"] = all(v["separated"] for v in sep_out.values())

    # 3. Cardinalities / paper profile.
    sz = {lab: len(fam[lab]) for lab in LABELS}
    expected = {"B": 359, "N": 322, "A": 19, "D": 26, "O": 8, "H": 8, "V": 8}
    sigma_expected = {"B": 359, "N": 322, "A": 26, "D": 19, "O": 8, "H": 8, "V": 8}
    report["cardinalities"] = sz
    report["cardinality_matches_w"] = (sz == expected)
    report["cardinality_matches_sigma_w"] = (sz == sigma_expected)
    ok = ok and (sz == expected)

    # 4. Gao gadget conditions.
    I = set(map(tuple, g["gao_gadget_sets"]["I_B_union_O"]))
    X = set(map(tuple, g["gao_gadget_sets"]["X_N_union_A_union_D"]))
    B, N, A, D, O, H, V = (set(fam[k]) for k in LABELS)
    report["gao_sets"] = {
        "I_size": len(I), "X_size": len(X),
        "I_equals_B_union_O_disjoint": (B | O == I) and not (B & O),
        "X_equals_N_union_A_union_D_disjoint": (N | A | D == X) and not (N & A) and not (N & D) and not (A & D),
        "I_independent_by_union_check": not is_independent(I, 5),
        "X_independent_by_union_check": not is_independent(X, 5),
    }
    ok = ok and report["gao_sets"]["I_equals_B_union_O_disjoint"]
    ok = ok and report["gao_sets"]["X_equals_N_union_A_union_D_disjoint"]
    ok = ok and report["gao_sets"]["I_independent_by_union_check"]
    ok = ok and report["gao_sets"]["X_independent_by_union_check"]

    # Transversals independent.
    PH = set(map(tuple, g["transversals"]["P_H"]))
    PV = set(map(tuple, g["transversals"]["P_V"]))
    ph_bad = is_independent(PH, 5)
    pv_bad = is_independent(PV, 5)
    report["transversals"] = {
        "P_H_size": len(PH), "P_V_size": len(PV),
        "P_H_independent": not ph_bad, "P_V_independent": not pv_bad,
        "intersection_size": len(PH & PV),
    }
    ok = ok and not ph_bad and not pv_bad and len(PH & PV) == 0

    # Private pairs.
    pairs = [(tuple(p["r"]), tuple(p["q"])) for p in g["private_pairs"]]
    pair_checks = []
    endpoints = []
    for r, q in pairs:
        nb = sorted(x for x in I if confusable(x, q))
        exact = (r in I) and (q not in I) and (nb == [r])
        in_trans = ((r in PH and q in PV) or (r in PV and q in PH))
        pair_checks.append({
            "r": list(r), "q": list(q),
            "r_in_I": r in I, "q_in_I": q in I,
            "neighbors_in_I": [list(x) for x in nb],
            "q_not_in_I": q not in I,
            "exact_private_pair": exact,
            "one_endpoint_in_each_transversal": in_trans,
        })
        endpoints.extend([r, q])
        if not exact or not in_trans:
            ok = False
    report["private_pairs"] = {
        "count": len(pairs),
        "endpoints_distinct": len(set(endpoints)) == 16,
        "one_endpoint_in_each_transversal_exact": (PH | PV) == set(endpoints),
        "all_exact": all(p["exact_private_pair"] and
                         p["one_endpoint_in_each_transversal"]
                         for p in pair_checks),
        "checks": pair_checks,
    }
    ok = ok and report["private_pairs"]["endpoints_distinct"]
    ok = ok and report["private_pairs"]["all_exact"]
    ok = ok and report["private_pairs"]["one_endpoint_in_each_transversal_exact"]

    # X classification by confusability with the transversals.
    def hits(x, P):
        return any(confusable(x, p) for p in P)
    X0, XH, XV, Xboth = [], [], [], []
    for x in X:
        a = hits(x, PH)
        b = hits(x, PV)
        if a and b:
            Xboth.append(x)
        elif a:
            XH.append(x)
        elif b:
            XV.append(x)
        else:
            X0.append(x)
    report["x_classification"] = {
        "X0_size": len(X0), "XH_size": len(XH), "XV_size": len(XV),
        "both_size": len(Xboth),
        "X0_equals_FN": set(X0) == N,
        "XH_equals_FD": set(XH) == D,
        "XV_equals_FA": set(XV) == A,
        "condition_X_cap_NPH_cap_NPV_empty": len(Xboth) == 0,
    }
    ok = ok and all(v for k, v in report["x_classification"].items() if k.endswith("equals_FN") or k.endswith("equals_FD") or k.endswith("equals_FA") or k == "condition_X_cap_NPH_cap_NPV_empty")

    # 5. Seed audit reproduction (optional consistency with build script).
    seed_rel = g["seed_d5_audit"]["seed_file_relative"]
    seed_path = HERE.parents[7] / seed_rel
    seed = set()
    with seed_path.open() as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            seed.add(tuple(int(t) for t in line.split()))
    report["seed_d5_check"] = {
        "size": len(seed),
        "independent": not is_independent(seed, 5),
        "sha256": hashlib.sha256(seed_path.read_bytes()).hexdigest(),
        "matches_build_audit": len(seed) == g["seed_d5_audit"]["size"],
    }
    ok = ok and report["seed_d5_check"]["independent"] and len(seed) == 367

    report["status"] = "PASS" if ok else "FAIL"
    with (HERE / "verify_base_output.json").open("w") as f:
        json.dump(report, f, indent=1)
        f.write("\n")
    print("status:", report["status"])
    print("cardinalities:", sz)
    print("family independence:", {k: v["independent"] for k, v in indep.items()})
    print("separations checked:", report["separations_checked"],
          "all hold:", report["separations_all_hold"])
    print("gao sets:", report["gao_sets"])
    print("private pairs:", report["private_pairs"]["count"],
          "all exact:", report["private_pairs"]["all_exact"],
          "endpoints distinct:", report["private_pairs"]["endpoints_distinct"])
    print("X classification:", report["x_classification"])
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
