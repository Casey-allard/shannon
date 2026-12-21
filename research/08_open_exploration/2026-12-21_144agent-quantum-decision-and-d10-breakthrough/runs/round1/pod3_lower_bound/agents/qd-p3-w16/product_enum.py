#!/usr/bin/env python3
"""Enumerate ALL partitions of 12 into known packings with exact product sizes
and exact integer comparison against the certified baseline B.

Known best packing sizes per dimension (all independently verified by pinned
checks/verify_lower_and_quantum.py, see verifier_reports/):
  M[1]=3, M[2]=10 (exact alpha(C7^2)=10, this worker), M[3]=33, M[4]=108,
  M[5]=367, M[6]=1120, M[7]=3686, M[8]=12143,
  M[9]=39636 (d4*d5 product, best prior explicit d9),
  M[10]=134705 (Gao binary product of the d5 gadget),
  M[11]=411040 (d6*d5 product, best pure product d11).

Also enumerates products directly over the irreducible known seed factors
{1,2,3,4,5,6,7,8,10} (dimensions 9 and 11 factors are themselves products).
Every product is independent by the Cartesian strong-product block lemma
(coordinatewise concatenation; a conflict would project to a conflict in one
factor). Exact big-int baseline verdict: M*10^(16*12) > 32588407547461085^12.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error product_enum.py
"""
from pathlib import Path
from decimal import Decimal, getcontext
import itertools
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from z7common import AGENT_DIR, BASELINE_NUM, getcontext, baseline_compare, threshold

getcontext().prec = 80

# Best known packing size per dimension (verified factors; see README).
M_KNOWN = {
    1: 3,
    2: 10,
    3: 33,
    4: 108,
    5: 367,
    6: 1120,
    7: 3686,
    8: 12143,
    9: 39636,
    10: 134705,
    11: 411040,
}

# Irreducible seed factor dimensions (9=4+5 and 11=6+5 are themselves products).
IRREDUCIBLE = [1, 2, 3, 4, 5, 6, 7, 8, 10]


def partitions(n, max_part=None):
    if max_part is None or max_part > n:
        max_part = n
    if n == 0:
        yield ()
        return
    for p in range(max_part, 0, -1):
        for rest in partitions(n - p, p):
            yield (p,) + rest


def multiset_partitions_of_12_from_dims(dims, n=12, start=0):
    """Nondecreasing multisets of dims summing to n."""
    if n == 0:
        yield ()
        return
    for i in range(start, len(dims)):
        d = dims[i]
        if d > n:
            break
        for rest in multiset_partitions_of_12_from_dims(dims, n - d, i):
            yield (d,) + rest


def main():
    D = 12
    target = threshold(D)
    result = {
        "agent": "qd-p3-w16",
        "pod": "pod3_lower_bound",
        "d": D,
        "baseline": "3.2588407547461085",
        "minimal_M_to_beat": target,
        "known_best_packings_per_dimension": {str(k): v for k, v in M_KNOWN.items()},
        "known_packing_sources": {
            "1": "explicit {0,2,4} in C7",
            "2": "qd-p3-w16 d2_exact.py: exhaustive DP + MILP prove alpha(C7^2)=10",
            "3": "prior campaign pod5_lean witness (HiGHS MILP optimum 33)",
            "4": "prior campaign d4 seed M=108",
            "5": "campaign d5 seed M=367",
            "6": "campaign d6 seed M=1120 (record, prior Pod1 LNS)",
            "7": "prior campaign d7 seed M=3686",
            "8": "campaign d8 seed M=12143 (Stage21C1 lift)",
            "9": "d4 M108 x d5 M367 product = 39636 (best prior explicit d9)",
            "10": "campaign d10 seed M=134705 (prior w07 Gao product 367^2+16)",
            "11": "d6 M1120 x d5 M367 product = 411040 (best pure product d11)",
        },
    }

    # --- (A) all integer partitions of 12 using best packing per dimension ---
    part_rows = []
    for part in partitions(12):
        if any(p not in M_KNOWN for p in part):
            # part (12,) has no known factor; record as unavailable
            if part == (12,):
                part_rows.append({"partition": list(part), "M": None, "note": "no known d=12 factor packing"})
            continue
        prod = 1
        for p in part:
            prod *= M_KNOWN[p]
        root = Decimal(prod) ** (Decimal(1) / Decimal(D))
        part_rows.append({
            "partition": list(part),
            "M": prod,
            "root_decimal_20": str(root)[:22],
            "beats_baseline": prod > target - 1 and prod * 10 ** (16 * D) > BASELINE_NUM ** D,
            "shortfall_to_threshold": target - prod,
        })
    # sort by M descending (None last)
    part_rows.sort(key=lambda r: (-1 if r["M"] is None else r["M"]), reverse=True)
    result["integer_partitions_of_12"] = part_rows

    # --- (B) products over irreducible known factors ---
    irr_rows = []
    for part in multiset_partitions_of_12_from_dims(sorted(IRREDUCIBLE), 12):
        prod = 1
        for p in part:
            prod *= M_KNOWN[p]
        irr_rows.append({
            "irreducible_factor_dimensions": list(part),
            "M": prod,
            "root_decimal_20": str(Decimal(prod) ** (Decimal(1) / Decimal(D)))[:22],
            "beats_baseline": prod * 10 ** (16 * D) > BASELINE_NUM ** D,
            "shortfall_to_threshold": target - prod,
        })
    irr_rows.sort(key=lambda r: -r["M"])
    result["irreducible_seed_products"] = irr_rows

    best = irr_rows[0]
    result["best_pure_product"] = {
        **best,
        "factor_packings": {str(p): M_KNOWN[p] for p in best["irreducible_factor_dimensions"]},
        "exact_baseline_comparison": baseline_compare(best["M"], D),
        "factorization_expression": " * ".join(str(M_KNOWN[p]) for p in best["irreducible_factor_dimensions"]),
    }
    result["counts"] = {
        "integer_partitions_enumerated": len([r for r in part_rows if r["M"] is not None]),
        "irreducible_products_enumerated": len(irr_rows),
        "baseline_beating_products": sum(1 for r in irr_rows if r["beats_baseline"]),
        "best_pure_product_beats_baseline": best["beats_baseline"],
    }
    (AGENT_DIR / "product_enum_results.json").write_text(json.dumps(result, indent=1) + "\n")

    # markdown table
    lines = ["# d=12 pure-product enumeration (exact big-int arithmetic)", "",
             "Baseline B = 3.2588407547461085; d=12 threshold M >= %d." % target, "",
             "## Best pure products (irreducible seed factors)", "",
             "| rank | factors | product expression | M | M^(1/12) | shortfall | beats B |",
             "|---:|---|---|---:|---:|---:|:---:|"]
    for i, r in enumerate(irr_rows[:20], 1):
        expr = " * ".join(str(M_KNOWN[p]) for p in r["irreducible_factor_dimensions"])
        lines.append("| %d | %s | %s | %d | %s | %d | %s |" % (
            i, "+".join(map(str, r["irreducible_factor_dimensions"])), expr, r["M"],
            r["root_decimal_20"], r["shortfall_to_threshold"], r["beats_baseline"]))
    best_full = result["best_pure_product"]
    lines += ["", "Best pure product: %s = **%d** (short of threshold by %d; beats baseline: %s)." % (
        best_full["factorization_expression"], best_full["M"], best_full["shortfall_to_threshold"], best_full["beats_baseline"]), ""]
    (AGENT_DIR / "product_enum_table.md").write_text("\n".join(lines) + "\n")

    print("integer partitions (known-factor) enumerated:", result["counts"]["integer_partitions_enumerated"])
    print("irreducible products enumerated:", len(irr_rows))
    print("baseline-beating products:", result["counts"]["baseline_beating_products"])
    for i, r in enumerate(irr_rows[:12], 1):
        print("%2d" % i, "+".join(map(str, r["irreducible_factor_dimensions"])),
              r["M"], r["root_decimal_20"], "short", r["shortfall_to_threshold"], "beats", r["beats_baseline"])
    print("best pure product:", best["irreducible_factor_dimensions"], best["M"])
    print("copied integer partition table rows:", len(part_rows))


if __name__ == "__main__":
    main()
