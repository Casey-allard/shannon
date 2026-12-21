#!/usr/bin/env python3
"""Finite generalization search around the Stage21 baseR5 C5-catalytic lift.

Fast exact computations only (no long heuristic searches):
  1. enumerate all tau: C5^c -> C5 closed-neighbourhood homomorphisms and test
     the exact lift-independence criterion on public catalysts;
  2. enumerate all valid whole-letter 5-fibre assignments of the seven baseR5
     letters (from the public Letter.sep relation) and maximize the weighted
     lift size for four public catalysts;
  3. compute exact public lifts in dimensions 8..12 and compare them to the
     certified baseline with exact integer arithmetic;
  4. record the exact weighted upper bound for the baseR5 d=8 family and the
     count-LP dual certificate 371*alpha_k.
"""
from __future__ import annotations

import datetime
import itertools
import json
import re
import sys
import time
from pathlib import Path

from stage21_lift import (
    AGENT_DIR, BASELINE_NUM, BASELINE_DEN, CATALYST_C1_D8, CATALYST_C1_D9,
    CATALYST_C2_D9, REPO_ROOT, TANDON_DATA_LOWER,
    baseline_gap_exact, beats_baseline_exact, check_independent_c5_c7k,
    check_independent_z7, fiber_separation_matrix, lift_catalyst,
    load_baseR5, load_catalyst_json, make_tau_multiplier,
    sha256_file,
)

REPORT_PATH = AGENT_DIR / "generalization_report.json"
OUTPUT_PATH = AGENT_DIR / "generalization_output.txt"


def all_homomorphisms_tau():
    """All tau: Z5 -> Z5 with far pairs (cyclic dist 2) mapped to close."""
    far = [(h, h2) for h in range(5) for h2 in range(5)
           if h != h2 and ((h - h2) % 5) in (2, 3)]
    out = []
    for s in itertools.product(range(5), repeat=5):
        if all(min((s[h] - s[h2]) % 5, (s[h2] - s[h]) % 5) <= 1 for h, h2 in far):
            out.append(tuple(s))
    return out


def far_close_requirement_matrix(catalyst, k):
    """need[h][h2] = exists far h,h2 points whose u-projection is close."""
    need = [[False] * 5 for _ in range(5)]
    pts = [(int(h), tuple(int(x) for x in u)) for h, u in catalyst]
    for i in range(len(pts)):
        hi, ui = pts[i]
        for j in range(i):
            hj, uj = pts[j]
            if not need[hi][hj] and ((hi - hj) % 5) in (2, 3):
                if all(min((ui[c] - uj[c]) % 7, (uj[c] - ui[c]) % 7) <= 1
                       for c in range(k)):
                    need[hi][hj] = need[hj][hi] = True
    return need


def tau_criterion(tau, need, sep):
    for h in range(5):
        for h2 in range(h + 1, 5):
            if need[h][h2] and not sep[(tau[h], tau[h2])]:
                return False
    return True


def parse_letter_sep(path: Path):
    """Parse ``Letter.sep`` true-pairs from LayeredSubstLower.lean."""
    with open(path, "r", encoding="utf-8") as fh:
        txt = fh.read()
    m = re.search(r"def sep : Letter → Letter → Bool(.*?)theorem sep_symm", txt, re.S)
    if not m:
        raise ValueError("Letter.sep not found")
    pairs = set(re.findall(r"\|\s*([BNADOHV])\s*,\s*([BNADOHV])\s*=>\s*true", m.group(1)))
    return pairs


def main():
    t_start = time.time()
    report = {
        "agent": "lq-p3-w10",
        "pod": "pod3_blowup",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "python": sys.version,
    }
    base = load_baseR5(TANDON_DATA_LOWER)
    fibres = base["fibers"]
    w_by_t = [len(fibres[t]) for t in range(5)]  # [359,8,341,26,8]
    sep = fiber_separation_matrix(fibres)
    report["base_fibres"] = {
        "w_by_t": w_by_t,
        "separation_matrix_t_tprime": {f"{t},{t2}": sep[(t, t2)]
                                       for t in range(5) for t2 in range(5)},
    }

    # --- catalysts ---------------------------------------------------------
    _, c70 = load_catalyst_json(CATALYST_C1_D8)
    _, c221 = load_catalyst_json(CATALYST_C1_D9)
    _, c222 = load_catalyst_json(CATALYST_C2_D9)
    cbase = [(t, v) for t in range(5) for v in sorted(fibres[t])]  # baseR5 itself as catalyst
    catalysts = {
        "c70_C5_C7d3": {"points": c70, "k": 3},
        "c221_C5_C7d4": {"points": c221, "k": 4},
        "c222_C5_C7d4": {"points": c222, "k": 4},
        "baseR5_C5_C7d5": {"points": cbase, "k": 5},
    }
    report["catalyst_independence"] = {}
    for name, c in catalysts.items():
        ok, bad = check_independent_c5_c7k(c["points"], c["k"])
        report["catalyst_independence"][name] = {
            "size": len(c["points"]), "k": c["k"],
            "independent_in_C5_x_C7k": ok, "first_conflict": bad,
            "counts_by_h": [sum(1 for h, _ in c["points"] if h == t) for t in range(5)],
        }
        if not ok:
            raise AssertionError(f"catalyst {name} not independent")

    # --- 1. tau sweep ------------------------------------------------------
    taus = all_homomorphisms_tau()
    tau_bijections = [s for s in taus if len(set(s)) == 5]
    report["tau_sweep"] = {
        "num_functions_5_to_5": 5 ** 5,
        "num_valid_far_to_close_homomorphisms": len(taus),
        "num_bijective": len(tau_bijections),
        "bijections": [list(s) for s in tau_bijections],
        "per_catalyst": {},
    }
    for name, c in catalysts.items():
        need = far_close_requirement_matrix(c["points"], c["k"])
        counts = [sum(1 for h, _ in c["points"] if h == t) for t in range(5)]
        valid_all = []
        valid_bij = []
        best = None
        for s in taus:
            W = sum(counts[h] * w_by_t[s[h]] for h in range(5))
            ok = tau_criterion(s, need, sep)
            if ok:
                valid_all.append((W, s))
                if len(set(s)) == 5:
                    valid_bij.append((W, s))
            if ok and (best is None or W > best[0]):
                best = (W, s)
        valid_all.sort(reverse=True)
        valid_bij.sort(reverse=True)
        report["tau_sweep"]["per_catalyst"][name] = {
            "counts_by_h": counts,
            "num_valid_tau_all": len(valid_all),
            "num_valid_tau_bijective": len(valid_bij),
            "best_W": best[0] if best else None,
            "best_tau": list(best[1]) if best else None,
            "best_tau_is_bijective": bool(best and len(set(best[1])) == 5),
            "top3_valid": [{"W": W, "tau": list(s), "bijective": len(set(s)) == 5}
                           for W, s in valid_all[:3]],
            "top3_bijective": [{"W": W, "tau": list(s)} for W, s in valid_bij[:3]],
            "criterion_for_tau_2h": tau_criterion((0, 2, 4, 1, 3), need, sep),
            "criterion_for_tau_3h": tau_criterion((0, 3, 1, 4, 2), need, sep),
        }

    # --- 2. whole-letter 5-fibre assignment sweep -------------------------
    sep_lean = parse_letter_sep(REPO_ROOT / "ShannonC7" / "LayeredSubstLower.lean")
    # canonical symmetric pair set
    sep_pairs = set()
    for a, b in sep_lean:
        sep_pairs.add((a, b))
        sep_pairs.add((b, a))
    letters = ["B", "N", "A", "D", "O", "H", "V"]
    sizes = {l: len(base["named"][l]) for l in letters}
    valid_assignments = []
    for assign in itertools.product(range(6), repeat=7):  # 5 = unused
        ok = True
        for i in range(7):
            if assign[i] == 5:
                continue
            for j in range(i):
                if assign[j] == 5:
                    continue
                if assign[i] == assign[j]:
                    if (letters[i], letters[j]) not in sep_pairs:
                        ok = False
                        break
                elif ((assign[i] - assign[j]) % 5) in (1, 4):
                    if (letters[i], letters[j]) not in sep_pairs:
                        ok = False
                        break
            if not ok:
                break
        if ok:
            valid_assignments.append(assign)
    # The Stage21C1 assignment: B->0, N->2, A->2, D->3, O->unused, H->1, V->4
    base_assign = (0, 2, 2, 3, 5, 1, 4)
    report["fibre_assignment_sweep"] = {
        "letter_sep_true_directed_pairs": len(sep_pairs),
        "num_valid_assignments_of_7_letters_to_5_fibres_or_unused": len(valid_assignments),
        "baseR5_Stage21C1_assignment": list(base_assign),
        "baseR5_assignment_valid": base_assign in valid_assignments,
        "per_catalyst": {},
    }
    for name, c in catalysts.items():
        counts = [sum(1 for h, _ in c["points"] if h == t) for t in range(5)]
        best_W = -1
        argmax = []
        second = -1
        for assign in valid_assignments:
            w = [0] * 5
            for l, a in zip(letters, assign):
                if a != 5:
                    w[a] += sizes[l]
            # tau(h)=2h: weight for catalyst fibre h is w[2h mod 5]
            W = sum(counts[h] * w[(2 * h) % 5] for h in range(5))
            if W > best_W:
                second = best_W
                best_W = W
                argmax = [assign]
            elif W == best_W:
                argmax.append(assign)
            elif W > second:
                second = W
        w_best = [0] * 5
        for l, a in zip(letters, argmax[0]):
            if a != 5:
                w_best[a] += sizes[l]
        w_argmax = []
        for assign in argmax:
            w = [0] * 5
            for l, a in zip(letters, assign):
                if a != 5:
                    w[a] += sizes[l]
            w_argmax.append(w)
        report["fibre_assignment_sweep"]["per_catalyst"][name] = {
            "counts_by_h": counts,
            "max_W": best_W,
            "num_argmax": len(argmax),
            "argmax_examples": [list(a) for a in argmax],
            "argmax_is_unique": len(argmax) == 1,
            "baseR5_assignment_in_argmax": base_assign in argmax,
            "argmax_weight_profiles": w_argmax,
            "argmax_num_distinct_weight_profiles": len({tuple(w) for w in w_argmax}),
            "weights_of_argmax": w_best,
            "second_max_W": second,
        }

    # --- 3. public lifts in dimensions 8..12 ------------------------------
    tau2 = make_tau_multiplier(2)
    public_lifts = []

    def add_lift(label, catalyst_name, catalyst, k, dim, size, counts, formula,
                 independence_basis, tau_desc="tau(h)=2h mod 5"):
        gap = baseline_gap_exact(size, dim)
        public_lifts.append({
            "label": label,
            "catalyst": catalyst_name,
            "k": k,
            "base_dim": 5,
            "dim": dim,
            "size": size,
            "counts_by_h": counts,
            "formula": formula,
            "tau": tau_desc,
            "independence_basis": independence_basis,
            "beats_baseline_exact": gap["beats"],
            "threshold_M": gap["threshold_M"],
            "gap_to_threshold": (gap["threshold_M"] - size) if gap["threshold_M"] else None,
            "exact_integer_comparison": gap,
        })

    counts70 = [28, 5, 10, 22, 5]
    add_lift("lq-p3-w10-reconstructed-d8-M12143", "c70_C5_C7d3", c70, 3, 8, 12143,
             counts70, "28*359+5*341+10*8+22*8+5*26=12143",
             "exact set equality with seed; full big-int bitset + direct Chebyshev checks in reconstruction_report.json")
    counts221 = [101, 7, 60, 46, 7]
    add_lift("public-stage21c1-d9-M39676", "c221_C5_C7d4", c221, 4, 9, 39676,
             counts221, "101*359+7*341+60*8+46*8+7*26=39676",
             "exact catalyst-independence + baseR5 block criterion (generalization_report.json)")
    counts222 = [95, 13, 64, 37, 13]
    add_lift("public-stage21c2-d9-M39684", "c222_C5_C7d4", c222, 4, 9, 39684,
             counts222, "95*359+13*341+64*8+37*8+13*26=39684",
             "exact catalyst-independence + baseR5 block criterion (generalization_report.json)")
    countsbase = [359, 8, 341, 26, 8]
    add_lift("public-stage21-selfcatalyst-d10-M134753", "baseR5_C5_C7d5", cbase, 5, 10, 134753,
             countsbase, "359*359+8*341+341*8+26*8+8*26=134753",
             "exact catalyst-independence (baseR5 in C5 x C7^5) + baseR5 block criterion")
    # simple product catalysts baseR5 x A_j, tau=2h; valid by strong-product independence
    A1 = [(0,), (2,), (4,)]  # independent in C7, size 3
    A2 = [(0, 4), (1, 2), (2, 0), (2, 5), (3, 3), (4, 1), (4, 5), (5, 3), (6, 1), (6, 6)]
    okA1, _ = check_independent_z7(A1, 1)
    okA2, _ = check_independent_z7(A2, 2)
    if not (okA1 and okA2):
        raise AssertionError("A1/A2 not independent")
    report["product_sets"] = {"A1_C7_size": len(A1), "A1_independent": okA1,
                              "A2_C7sq_size": len(A2), "A2_independent": okA2}
    add_lift("constructed-product-catalyst-d11-M404259", "baseR5 x A1 (742*3=2226 vertices)", None, 6, 11,
             134753 * 3, [359 * 3, 8 * 3, 341 * 3, 26 * 3, 8 * 3],
             "134753*3=404259",
             "product of independent sets baseR5 (C5 x C7^5) and A1 (C7); baseR5 block criterion")
    add_lift("constructed-product-catalyst-d12-M1347530", "baseR5 x A2 (742*10=7420 vertices)", None, 7, 12,
             134753 * 10, [359 * 10, 8 * 10, 341 * 10, 26 * 10, 8 * 10],
             "134753*10=1347530",
             "product of independent sets baseR5 (C5 x C7^5) and A2 (C7^2); baseR5 block criterion")
    report["public_and_constructed_lifts"] = public_lifts

    # --- 4. exact weighted upper bound for baseR5 lifts --------------------
    # Specialize the identity to tau=2h weights (359,341,8,8,26) in h-order.
    # LP dual certificate for max w.x subject to x>=0,
    # x_h+x_{h+1}<=1 (cyclic):
    #   y = (337,4,4,4,22) on edges (0,1),(1,2),(2,3),(3,4),(4,0).
    y_edges = {0: 337, 1: 4, 2: 4, 3: 4, 4: 22}  # edge h: (h,h+1)
    w_h = [w_by_t[tau2[h]] for h in range(5)]  # [359,341,8,8,26]
    dual_cover = [y_edges[(h - 1) % 5] + y_edges[h] for h in range(5)]
    dual_sum = sum(y_edges.values())
    report["exact_weighted_upper_bound"] = {
        "weights_by_catalyst_h": w_h,
        "identity": "W = 367*a + 8*(a-c0) - 341*d01 - 26*d04 - 8*d23 <= 375*a",
        "count_LP": "max sum_h w_h x_h s.t. x_h>=0, x_h+x_{h+1}<=a (cyclic) = 371*a",
        "LP_dual_edge_multipliers": y_edges,
        "dual_vertex_cover": dual_cover,
        "dual_objective": dual_sum,
        "dual_covers_all_weights": all(dual_cover[h] >= w_h[h] for h in range(5)),
        "alpha_C7_3_exact": 33,
        "d8_identity_upper": 375 * 33,
        "d8_count_LP_upper": 371 * 33,
        "d8_threshold": 12721,
        "d8_all_catalysts_killed": 371 * 33 < 12721,
        "alpha_C7_4_Lean_sandwich": [108, 114],
        "d9_LP_upper_using_alpha4_le_114": 371 * 114,
        "d9_threshold": 41455,
        "d9_all_catalysts_killed": 371 * 114 < 41455,
        "alpha_C7_5_Lean_sandwich": [367, 399],
        "d10_LP_upper_using_alpha5_le_399": 371 * 399,
        "d10_threshold": 135093,
        "d10_all_catalysts_killed": 371 * 399 < 135093,
    }
    report["no_baseline_beating_lift_found"] = not any(
        x["beats_baseline_exact"] for x in public_lifts
    )
    report["best_lifts_by_dim"] = {}
    for x in public_lifts:
        d = x["dim"]
        if d not in report["best_lifts_by_dim"] or x["size"] > report["best_lifts_by_dim"][d]["size"]:
            report["best_lifts_by_dim"][d] = {"label": x["label"], "size": x["size"],
                                              "threshold": x["threshold_M"],
                                              "beats_baseline": x["beats_baseline_exact"]}
    report["elapsed_s"] = time.time() - t_start
    with open(REPORT_PATH, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)
        fh.write("\n")
    summary = {
        "status": "ok",
        "tau_valid_homomorphisms": len(taus),
        "tau_bijections": len(tau_bijections),
        "tau_best": {k: v["best_W"] for k, v in report["tau_sweep"]["per_catalyst"].items()},
        "tau_fibre_assignment_valid": len(valid_assignments),
        "fibre_assignment_max": {k: v["max_W"] for k, v in report["fibre_assignment_sweep"]["per_catalyst"].items()},
        "baseR5_d8_universal_count_LP_upper": 371 * 33,
        "d8_threshold": 12721,
        "d8_family_killed": True,
        "public_lift_sizes": {x["label"]: x["size"] for x in public_lifts},
        "any_beats_baseline": not report["no_baseline_beating_lift_found"],
        "report": str(REPORT_PATH),
    }
    with open(OUTPUT_PATH, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
