#!/usr/bin/env python3
"""Exact obstruction / threshold bookkeeping for the lattice-block assignment.

Reads the captured exhaustive enumeration outputs and proves the Minkowski
upper bounds with exact integer arithmetic.  No floating point is used for any
certified claim (root_float fields come from pod2_exact.check_bound display only).
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
TOOLS = HERE.parents[1] / "tools"
sys.path.insert(0, str(TOOLS))
import pod2_exact  # noqa: E402


def d1_d2_exhaustive():
    out = {}
    # d=1: subgroups of (Z/M)^1 of order M are the whole group; condition on
    # nonzero residues r: 7*min(r,M-r) >= 2M.  M=1 vacuous; brute M=1..5.
    d1 = {}
    for M in range(1, 9):
        ok = all(7 * min(r, M - r) >= 2 * M for r in range(1, M))
        d1[str(M)] = ok
    out["d1"] = d1
    # d=2 exhaustive HNF enumeration [[a,b],[0,d]], ad=M, 0<=b<d.
    d2 = {}
    for M in range(1, 14):
        wins = []
        tot = 0
        for a in range(1, M + 1):
            if M % a:
                continue
            d = M // a
            for b in range(d):
                tot += 1
                cols = [(d, 0), (-b, a)]
                S = {(0, 0)}
                for col in cols:
                    col = (col[0] % M, col[1] % M)
                    g = math.gcd(M, math.gcd(col[0], col[1]))
                    order = M // g
                    if order == 1:
                        continue
                    ns = set()
                    for v in S:
                        cur = v
                        for _ in range(order):
                            ns.add(cur)
                            cur = ((cur[0] + col[0]) % M, (cur[1] + col[1]) % M)
                    S = ns
                assert len(S) == M
                good = True
                for r in S:
                    if r == (0, 0):
                        continue
                    mx = max(min(x, M - x) for x in r)
                    if 7 * mx < 2 * M:
                        good = False
                        break
                if good:
                    wins.append([a, b])
        d2[str(M)] = {"M": M, "total_hnf": tot, "num_packings": len(wins),
                      "examples": wins[:10]}
    out["d2"] = d2
    return out


def slice_upper_bounds():
    # k_1 <= floor(7/2) = 3 (at most 3 unit intervals on circle length 7/2).
    # For d>=2, slicing one coordinate: every (d-1)-slice is a packing in
    # dimension d-1, so k_d <= floor((7/2) * k_{d-1}) in cardinality terms:
    # M = integral |S(z)| dz <= (7/2) * k_{d-1}.
    k = {1: 3}
    k[2] = (7 * k[1]) // 2  # floor(10.5)
    k[3] = (7 * k[2]) // 2  # floor(35)
    k[4] = (7 * k[3]) // 2  # floor(122.5)
    k[5] = (7 * k[4]) // 2
    return k


def minkowski_check(d, M):
    """Exact check: if t^d > M^(d-1) with t=ceil(2M/7), lattice is IMPOSSIBLE.

    L' = adj(B) Z^d has det M^(d-1) and contains M Z^d.  Any nonzero point in
    the open cube (-t,t)^d gives a nonzero residue in R with cyclic L_inf < t,
    violating the packing condition (t < M for M>=3).  Minkowski: an open
    symmetric cube of volume (2t)^d > 2^d det(L') contains a nonzero lattice
    point, i.e. impossible when t^d > M^(d-1).
    """
    t = (2 * M + 6) // 7  # ceil(2M/7)
    lhs = t ** d
    rhs = M ** (d - 1)
    return {"d": d, "M": M, "t": t, "t_pow_d": lhs, "M_pow_dminus1": rhs,
            "Minkowski_excludes": bool(lhs > rhs)}


def main():
    obs = {}
    # ---- d=3 exhaustive results ----
    d3 = json.loads((HERE / "d3_enum_results.json").read_text())
    max3 = max(int(m) for m, v in d3.items() if v["num_packings"] > 0) if d3 else None
    gaps3 = [int(m) for m in range(32, 43) if int(d3[str(m)]["num_packings"]) == 0]
    obs["d3"] = {
        "method": "exhaustive row-HNF sublattice enumeration, exact integer adjugate",
        "range_scanned": "M=1..42",
        "max_lattice_M": max3,
        "all_M_32_to_42_zero_packings": len(gaps3) == 11,
        "zero_M_list": gaps3,
        "total_hnf_M_32_to_42": sum(int(d3[str(m)]["total_hnf"]) for m in range(32, 43)),
        "volume_bound_M_le": int(Fraction(7, 2) ** 3),  # 42
        "max_lattice_rate_float": float(max3) ** (1 / 3),
    }

    # ---- d=4 exhaustive scan ----
    scan = {}
    for line in (HERE / "d4_enum_scan.txt").read_text().splitlines():
        if not line.startswith("M="):
            continue
        # M=NNN RESULT M=NNN examined=X found=Y
        parts = line.split()
        M = int(parts[0][2:])
        examined = int(parts[-2].split("=")[1])
        found = int(parts[-1].split("=")[1])
        scan[M] = {"examined": examined, "found": found}
    zero_range = list(range(106, 148))
    assert all(scan[m]["found"] == 0 for m in zero_range), "scan missing zero M"
    nonzero = {str(m): v for m, v in scan.items() if v["found"] > 0}
    obs["d4"] = {
        "method": "exhaustive row-HNF sublattice enumeration, exact integer adjugate (C, int64)",
        "range_scanned": "M=101..147",
        "max_lattice_M": 105,
        "all_M_106_to_147_zero_packings": True,
        "zero_scan_M_count": len(zero_range),
        "total_hnf_examined_106_to_147": sum(scan[m]["examined"] for m in zero_range),
        "nonzero_found_in_scan": nonzero,
        "minkowski_exclusions": [minkowski_check(4, m) for m in (148, 149, 150)],
        "max_lattice_rate_float": 105 ** 0.25,
        "volume_bound_M_le": int(Fraction(7, 2) ** 4),  # 150
    }

    d12 = d1_d2_exhaustive()
    obs["d1"] = {
        "method": "direct exhaustive subgroup check",
        "max_lattice_M": 3,
        "all_M_ge_4_fail": not any(d12["d1"][str(m)] for m in range(4, 9)),
    }
    d2 = d12["d2"]
    max2 = max(int(m) for m, v in d2.items() if v["num_packings"] > 0)
    obs["d2"] = {
        "method": "exhaustive row-HNF enumeration",
        "max_lattice_M": max2,
        "per_M": {m: {"examined": v["total_hnf"], "num_packings": v["num_packings"]}
                  for m, v in d2.items()},
        "volume_bound_M_le": int(Fraction(7, 2) ** 2),  # 12
        "max_lattice_rate_float": max2 ** 0.5,
    }

    obs["slice_upper_bounds_any_packing"] = {
        "note": "for every packing (not only lattices): k_1<=floor(7/2)=3; "
                "k_d <= floor((7/2)*k_{d-1}) by integrating the number of cubes over slices",
        "k": slice_upper_bounds(),
    }

    # ---- direct products from best blocks (max size for each d=5..9,12,16) ----
    blocks = {1: 3, 2: 10, 3: 31, 4: 105}
    # For completeness, compute best product size per d using only block dims 1..4
    # and best block sizes (maximise product; equivalent integer knapsack).
    best = {0: (1, ())}
    for dim in range(1, 17):
        best_prod = 0
        best_comp = None
        for b, (val, comp) in best.items():
            if b < dim and dim - b <= 4:
                cand = val * blocks[dim - b]
                if cand > best_prod:
                    best_prod = cand
                    best_comp = comp + (dim - b,)
        # also allow adding any block composition directly
        best[dim] = (best_prod, best_comp)
    products = {}
    for dim, (M, comp) in sorted(best.items()):
        if dim == 0:
            continue
        c = pod2_exact.check_bound(M, dim)
        products[str(dim)] = {
            "d": dim, "M": M, "factors_dims": list(comp) if comp else [],
            "threshold": c["threshold_d"], "meets_threshold": c["meets_threshold"],
            "beats_certified_baseline": c["beats_certified_baseline"],
            "root_float": c["root_float"],
        }
    obs["best_direct_products_from_lattice_blocks"] = products
    obs["d12_implied_product"] = {
        "d": 12, "M": 105 ** 3, "factors": "d4 M=105 x d4 M=105 x d4 M=105",
        "threshold": 1434689, "meets_threshold": 105 ** 3 >= 1434689,
        "beats_certified_baseline": pod2_exact.check_bound(105 ** 3, 12)["beats_certified_baseline"],
        "rate_float": (105 ** 3) ** (1 / 12),
        "note": "exact direct-product theorem; witness JSON not materialized (approx 87MB) "
                "because it is below threshold and O(M^2) direct verification is impractical.",
    }
    (HERE / "obstruction_analysis.json").write_text(json.dumps(obs, indent=1))
    print(json.dumps(obs, indent=1))


if __name__ == "__main__":
    main()
