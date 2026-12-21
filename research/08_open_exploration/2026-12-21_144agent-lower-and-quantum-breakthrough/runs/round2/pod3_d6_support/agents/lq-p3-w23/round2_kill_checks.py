#!/usr/bin/env python3
"""Round-2 R2-4 structural kill memo arithmetic + d6 feasibility checks.

Pinned run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error round2_kill_checks.py

No searches, no floats for any certification (Decimal only for display roots).
"""
from __future__ import annotations

import hashlib
import json
import os
from decimal import Decimal, getcontext
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
POD3 = os.path.abspath(os.path.join(HERE, "..", ".."))
ROUND2 = os.path.abspath(os.path.join(POD3, ".."))
CAMPAIGN = os.path.abspath(os.path.join(ROUND2, "..", ".."))
OUT = os.path.join(HERE, "round2_kill_results.json")

B_NUM = 32588407547461085
B_DEN = 10 ** 16
B_EXP = 16

getcontext().prec = 60


def beats(M: int, d: int) -> bool:
    return M * (10 ** (B_EXP * d)) > B_NUM ** d


def threshold(d: int) -> int:
    """Least integer M with M^{1/d} > B: floor(B^d)+1 (B^d non-integer)."""
    num = B_NUM ** d
    den = 10 ** (B_EXP * d)
    q, r = divmod(num, den)
    # If B^d were an integer we would need q+1 too (strict >), so always q+1.
    return q + 1


def root_dec(M: int, d: int, digits: int = 24) -> str:
    # Decimal nth root by Newton iteration
    x = Decimal(M) ** (Decimal(1) / Decimal(d))
    for _ in range(12):
        x = ((Decimal(d) - 1) * x + Decimal(M) / (x ** (d - 1))) / Decimal(d)
    return format(x, f".{digits}f")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cyc7(a, b):
    x = abs(a - b) % 7
    return x if x <= 3 else 7 - x


def verify_discrete(points, d):
    """Exact two-method check of a Z7^d independent set."""
    pts = [tuple(int(v) for v in p) for p in points]
    M = len(pts)
    distinct = len(set(pts)) == M
    inrange = all(0 <= v <= 6 for p in pts for v in p)
    # method (i): forward 2^d boxes p+{0,1}^d must be pairwise disjoint
    owner = {}
    box_ok = True
    for i, p in enumerate(pts):
        for mask in range(1 << d):
            q = tuple((p[c] + ((mask >> c) & 1)) % 7 for c in range(d))
            if q in owner and owner[q] != i:
                box_ok = False
                break
            owner[q] = i
        if not box_ok:
            break
    # method (ii): direct cyclic pairwise
    direct_ok = True
    bad = None
    for i in range(M):
        a = pts[i]
        for j in range(i + 1, M):
            b = pts[j]
            if not any(cyc7(a[c], b[c]) >= 2 for c in range(d)):
                direct_ok = False
                bad = [list(a), list(b)]
                break
        if not direct_ok:
            break
    return {"M": M, "d": d, "distinct": distinct, "in_range": inrange,
            "method_i_forward_boxes_disjoint": box_ok,
            "method_ii_direct_independent": direct_ok,
            "bad_pair": bad, "sha256": None}


def inspect_candidate(path):
    try:
        with open(path) as f:
            j = json.load(f)
    except Exception as e:
        return {"path": path, "parse_error": str(e)[:200]}
    ent = {"path": os.path.relpath(path, CAMPAIGN), "sha256": sha256_file(path),
           "witness_id": j.get("witness_id"), "kind": j.get("kind"),
           "d": j.get("d"), "claimed_M": j.get("claimed_M")}
    pts = j.get("points")
    if isinstance(pts, list) and isinstance(j.get("d"), int):
        if len(pts) and isinstance(pts[0], list) and len(pts[0]) == j["d"]:
            v = verify_discrete(pts, j["d"])
            v["sha256"] = ent["sha256"]
            ent["verification"] = v
            M = v["M"]
            d = j["d"]
            if v["distinct"] and v["in_range"] and v["method_i_forward_boxes_disjoint"] \
                    and v["method_ii_direct_independent"]:
                ent["root_float"] = root_dec(M, d, 18)
                ent["beats_baseline"] = beats(M, d)
                ent["threshold"] = threshold(d)
                ent["margin_below_threshold"] = threshold(d) - M
                ent["exact_integer_check"] = (
                    f"{M}*10^({B_EXP*d}) {'>' if beats(M,d) else '<'} {B_NUM}^{d}")
    return ent


def main():
    res = {
        "meta": {
            "agent": "lq-p3-w23", "pod": "pod3_d6_support",
            "round": 2, "order": "R2-4 (also R2-1/R2-2 arithmetic)",
            "tree": "tree-cf3b9aaf4be9b9c1", "shared_task": "task-31",
            "baseline": "32588407547461085 / 10^16 = 3.2588407547461085",
            "method": "exact integer arithmetic; Decimal only for display roots",
        },
        "thresholds": {},
        "d6": {},
        "products": {},
        "sub_baseline_lift_argument": {},
        "observed_round2_candidates": [],
        "kill_ledger": [],
    }

    # exact thresholds table d=1..16
    tab = []
    for d in range(1, 17):
        th = threshold(d)
        tab.append({
            "d": d, "threshold_M": th,
            "threshold_minus_1_beats": beats(th - 1, d),
            "threshold_beats": beats(th, d),
            "threshold_root_float": root_dec(th, d, 18),
        })
    res["thresholds"] = {
        "definition": "least integer M with M*10^(16d) > 32588407547461085^d",
        "table": tab,
    }

    # d=6 specifics
    d = 6
    th6 = threshold(6)
    M1120 = 1120
    M1119 = 1119
    res["d6"] = {
        "threshold_M": th6,
        "threshold_root": root_dec(th6, 6, 30),
        "threshold_1_below_root": root_dec(th6 - 1, 6, 20),
        "1197_beats": beats(1197, 6),
        "1198_beats": beats(1198, 6),
        "exact_1198": f"1198*10^96 {'>' if beats(1198,6) else '<'} 32588407547461085^6",
        "exact_1197": f"1197*10^96 {'>' if beats(1197,6) else '<'} 32588407547461085^6",
        "base_M1120_root": root_dec(M1120, 6, 30),
        "base_M1120_beats": beats(M1120, 6),
        "base_M1120_below_threshold_by": th6 - M1120,
        "base_M1120_exact": f"1120*10^96 {'>' if beats(1120,6) else '<'} 32588407547461085^6",
        "base_M1119_root": root_dec(M1119, 6, 30),
        "base_M1119_beats": beats(M1119, 6),
        "base_M1119_below_threshold_by": th6 - M1119,
        "base_M1118_root": root_dec(1118, 6, 30),
        "base_M1118_beats": beats(1118, 6),
        "integer_gap_M1120_to_1198": th6 - M1120,
        "growth_ratio_1120_to_1198": f"{th6}/{M1120}",
    }
    assert th6 == 1198
    assert not beats(1197, 6) and beats(1198, 6)
    assert not beats(1120, 6)

    # products
    prod5_368 = 368 ** 2
    prod5_367 = 367 ** 2
    prod6_1198 = 1198 ** 2
    prod6_1197 = 1197 ** 2
    prod6_1120 = 1120 ** 2
    prod6_1120_cube = 1120 ** 3
    th10 = threshold(10)
    th12 = threshold(12)
    th18 = threshold(18)
    res["products"] = {
        "d5_M368_squared_d10": {
            "M": prod5_368, "d": 10, "threshold_d10": th10,
            "beats_baseline": beats(prod5_368, 10),
            "margin_over_threshold": prod5_368 - th10,
            "exact": f"{prod5_368}*10^160 {'>' if beats(prod5_368,10) else '<'} 32588407547461085^10",
            "rate_float": root_dec(prod5_368, 10, 20),
        },
        "d5_M367_squared_d10_control": {
            "M": prod5_367, "d": 10, "threshold_d10": th10,
            "beats_baseline": beats(prod5_367, 10),
            "margin_below_threshold": th10 - prod5_367,
        },
        "d6_M1198_squared_d12": {
            "M": prod6_1198, "d": 12, "threshold_d12": th12,
            "beats_baseline": beats(prod6_1198, 12),
            "margin_over_threshold": prod6_1198 - th12,
            "exact": f"{prod6_1198}*10^192 {'>' if beats(prod6_1198,12) else '<'} 32588407547461085^12",
            "rate_float": root_dec(prod6_1198, 12, 20),
        },
        "d6_M1197_squared_d12_control": {
            "M": prod6_1197, "d": 12, "threshold_d12": th12,
            "beats_baseline": beats(prod6_1197, 12),
            "margin_below_threshold": th12 - prod6_1197,
        },
        "d6_M1120_squared_d12_control": {
            "M": prod6_1120, "d": 12, "threshold_d12": th12,
            "beats_baseline": beats(prod6_1120, 12),
            "margin_below_threshold": th12 - prod6_1120,
            "rate_float": root_dec(prod6_1120, 12, 20),
        },
        "d6_M1120_cubed_d18_control": {
            "M": prod6_1120_cube, "d": 18, "threshold_d18": th18,
            "beats_baseline": beats(prod6_1120_cube, 18),
            "margin_below_threshold": th18 - prod6_1120_cube,
            "rate_float": root_dec(prod6_1120_cube, 18, 20),
        },
        "dimension_clarification": (
            "1198^2=1,435,204 is the square of a d=6 code and lives at "
            "d=12 (threshold 1,434,689). At d=10 the relevant squared-product "
            "threshold is 368^2=135,424 (threshold 135,093); 1198 is not a "
            "d=5 factor. The dimension of a Cartesian product is the sum of "
            "the factor dimensions."
        ),
    }
    assert beats(prod5_368, 10) and not beats(prod5_367, 10)
    assert beats(prod6_1198, 12) and not beats(prod6_1197, 12)
    assert not beats(prod6_1120, 12) and not beats(prod6_1120_cube, 18)

    # general no-sub-baseline-product lemma, exact demonstration
    seeds = [(4, 108), (5, 367), (6, 1118), (7, 3686), (8, 12143)]
    factor_checks = []
    for dd, M in seeds:
        factor_checks.append({
            "d": dd, "M": M, "beats_baseline": beats(M, dd),
            "exact_product_inequality_holds": (
                M * 10 ** (B_EXP * dd) < B_NUM ** dd)})
    # powers of 1120 for k=1..5 exact
    power_checks = []
    for k in range(1, 6):
        D = 6 * k
        M = 1120 ** k
        power_checks.append({
            "k": k, "d": D, "M": M, "threshold": threshold(D),
            "beats_baseline": beats(M, D),
            "exact_below": f"{M}*10^({B_EXP*D}) < 32588407547461085^{D}"})
    res["sub_baseline_lift_argument"] = {
        "lemma": ("If each factor satisfies M_i*10^(16 d_i) < B_NUM^(d_i) "
                  "(i.e. M_i^{1/d_i} < B), then for every finite product "
                  "D=sum d_i, M=prod M_i: M*10^(16D) = prod(M_i*10^(16 d_i)) "
                  "< prod(B_NUM^(d_i)) = B_NUM^D. Hence the product rate is "
                  "<= max factor rate < B. The same holds for sub-baseline "
                  "torus codes because floor(2x) / reverse x/2 are exact "
                  "cardinality-preserving equivalences, and for isometric "
                  "wreath twists because they preserve size."),
        "seed_factor_checks": factor_checks,
        "powers_of_M1120": power_checks,
        "round1_lift_ledger_summary": [
            "pure products: killed; exact geometric-mean rate bound",
            "automorphism twists x->+-x+b, permutations: size-neutral isometries",
            "non-automorphism affine x->a x+b a in {2,3,4,5}: explicit d5 conflicts",
            "weighted blow-up on independent base: W<=alpha_d alpha_e, product-bounded",
            "uniform general-base blow-ups: small exact instances killed; crude ceiling 3.5>B explicitly not a universal kill",
            "continuous torus: exactly equivalent to discrete alpha(C7^d)",
            "circular graph PS382: ratio 191/54>7/2, maps to C2,8 not C7",
            "BH/Zhu good boxes: complement-specific; C7 analogue rate ->2",
        ],
    }

    # inspect observed Round-2 candidates
    cand_paths = []
    for rel in [
        "common/base/witness_d6_M1119.json",
        "common/base/witness_d6_M1120.json",
        os.path.join("..", "pod1_d6_push", "START_d6_M1120.json"),
    ]:
        p = os.path.abspath(os.path.join(POD3, rel))
        if os.path.isfile(p):
            cand_paths.append(p)
    # Any other small witness JSON already present under pod3 round2 agents
    # (read-only; excludes this agent's directory).
    for root, dirs, files in os.walk(POD3):
        if os.path.abspath(root).startswith(HERE):
            continue
        for fn in files:
            if fn.lower().startswith("witness") and fn.endswith(".json"):
                p = os.path.join(root, fn)
                if p not in cand_paths:
                    cand_paths.append(p)
    seen = set()
    for p in cand_paths:
        rp = os.path.realpath(p)
        if rp in seen:
            continue
        seen.add(rp)
        ent = inspect_candidate(p)
        res["observed_round2_candidates"].append(ent)
    # summarize observed best
    best = None
    for e in res["observed_round2_candidates"]:
        v = e.get("verification")
        if v and v.get("method_i_forward_boxes_disjoint") and v.get("method_ii_direct_independent"):
            if best is None or v["M"] > best["M"]:
                best = {"M": v["M"], "d": e["d"],
                        "sha256": e["sha256"], "path": e["path"]}
    res["observed_round2_summary"] = {
        "num_candidates_observed": len(res["observed_round2_candidates"]),
        "best_verified_candidate": best,
        "note": ("At script time only Round-1 carry-over M1119/M1120 and the "
                 "Pod1 START copy were present; any Round-2 witness M>1120 "
                 "must be exact-verified and compared to threshold 1198 "
                 "before claiming a baseline improvement."),
    }

    res["kill_ledger"] = [
        {"family": "d6 M1120 / M1119 base", "exact_result":
         "1120^(1/6)=3.2216... < B=3.2588407547461085; threshold M>=1198; "
         "below threshold by 78",
         "verdict": "intermediate records only; no corridor move"},
        {"family": "d10 product of d5 M368", "exact_result":
         "368^2=135,424 > d10 threshold 135,093 (beats B)",
         "verdict": "only becomes available if d5 M368 is first certified"},
        {"family": "d12 product of d6 M1198", "exact_result":
         "1198^2=1,435,204 > d12 threshold 1,434,689 (beats B)",
         "verdict": "only becomes available if d6 M1198 is first certified"},
        {"family": "d10 square of d5 M367 (Round-1 w07 M134,689)",
         "exact_result": "367^2=134,689 < 135,093", "verdict": "sub-baseline"},
        {"family": "d12 square/cube of d6 M1120",
         "exact_result": "1120^2=1,254,400 < 1,434,689; 1120^3 < threshold d18",
         "verdict": "sub-baseline; no lift gain"},
        {"family": "any product of sub-baseline factors",
         "exact_result": "∏(M_i 10^{16d_i}) < B_NUM^D by exact integer multiplication",
         "verdict": "structurally cannot beat B; multiplicative lift closure"},
        {"family": "non-multiplicative constructions / direct witness",
         "exact_result": "no claim; must reach d6 M>=1198 (or d5 M>=368 etc.) directly",
         "verdict": "only remaining route"},
    ]

    with open(OUT, "w") as f:
        json.dump(res, f, indent=1, sort_keys=True)
        f.write("\n")
    print("wrote", OUT)
    print("threshold d6", th6, "1198 root", res["d6"]["threshold_root"])
    print("1120 root", res["d6"]["base_M1120_root"], "beats", res["d6"]["base_M1120_beats"])
    print("368^2", prod5_368, "d10 threshold", th10, "beats", beats(prod5_368, 10))
    print("1198^2", prod6_1198, "d12 threshold", th12, "beats", beats(prod6_1198, 12))
    print("candidates observed", len(res["observed_round2_candidates"]),
          "best", res["observed_round2_summary"]["best_verified_candidate"])


if __name__ == "__main__":
    main()
