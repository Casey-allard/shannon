#!/usr/bin/env python3
"""Small-graph rho_2 table and ratio data (Task 2).

* Enumerates all unlabeled graphs on <=4 vertices (18 graphs), computes rho_2, alpha and
  theta; all are perfect, so rho_2=alpha=theta and every pair G,H among them has
  rho_2(G boxtimes H)=rho_2(G)rho_2(H) (strong product of perfect graphs is perfect),
  i.e. R(G,H)=1 exactly.
* Loads the exact/numerical target values (C5^2=5 exact by sandwich, C5 x C7=7 exact
  MILP lower + SDP numeric, C7^2 bounds) and assembles the ratio table.

Outputs: outputs/03_small_and_ratios.json
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rho2_lib as R

OUT = Path(__file__).resolve().parent.parent / "outputs"
SQRT5 = math.sqrt(5.0)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def canon(A):
    n = A.shape[0]
    best = None
    for p in itertools.permutations(range(n)):
        B = A[np.ix_(p, p)]
        key = tuple(B[np.triu_indices(n, 1)].tolist())
        if best is None or key < best:
            best = key
    return best


def unlabeled_upto4():
    reps = {}
    for n in range(1, 5):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for mask in range(1 << len(pairs)):
            A = np.zeros((n, n), dtype=int)
            for k, (i, j) in enumerate(pairs):
                if mask >> k & 1:
                    A[i, j] = A[j, i] = 1
            key = canon(A)
            if key not in reps:
                reps[key] = A.copy()
    return reps


def alpha_small(A):
    # exact via R.alpha_milp is overkill; brute-force subsets for n<=4
    n = A.shape[0]
    best = 0
    for mask in range(1 << n):
        S = [i for i in range(n) if mask >> i & 1]
        if len(S) > best and R.independent_masks(A, n).count(sum(1 << i for i in S)):
            # use direct check
            ok = all(A[i, j] == 0 for i, j in itertools.combinations(S, 2))
            if ok:
                best = len(S)
    return best


def main():
    res = {}
    reps = unlabeled_upto4()
    small = []
    for key, A in reps.items():
        n = A.shape[0]
        alpha = alpha_small(A)
        r = R.generic_sdp(A, solver="SCS")
        th = R.theta_sdp(A, solver="CLARABEL")
        small.append(
            {
                "n": n,
                "edges": int(A.sum() // 2),
                "edge_mask": list(key),
                "alpha": alpha,
                "rho2": r["value"],
                "theta": th["value"],
                "rho2_minus_alpha": None if r["value"] is None else r["value"] - alpha,
            }
        )
        print("small", n, key, "alpha", alpha, "rho2", r["value"], "theta", th["value"], flush=True)
    res["small_graphs_le4"] = small
    res["small_le4_max_abs_rho2_alpha"] = max(abs(x["rho2_minus_alpha"]) for x in small if x["rho2_minus_alpha"] is not None)
    res["small_le4_all_rho2_eq_alpha_eq_theta"] = all(
        abs(x["rho2"] - x["alpha"]) < 1e-3 and abs(x["theta"] - x["alpha"]) < 1e-3 for x in small
    )
    res["theory_le4_pairs"] = (
        "Every graph on <=4 vertices is perfect (no induced C5 / odd antihole). "
        "If G,H are perfect then G boxtimes H is perfect: chi(G boxtimes H) <= chi(G)chi(H) "
        "= omega(G)omega(H) = omega(G boxtimes H). For perfect graphs theta=alpha, so "
        "alpha(G boxtimes H)=theta(G boxtimes H)=theta(G)theta(H)=alpha(G)alpha(H). "
        "With alpha <= rho2 <= theta this gives rho2(G boxtimes H)=rho2(G)rho2(H), R=1."
    )

    # ---------- structured ratio table (using saved target outputs) ----------
    targets_path = OUT / "02_targets_c5sq_c5xc7.json"
    targets = json.loads(targets_path.read_text())["targets"] if targets_path.exists() else {}
    c5sq_rho = targets.get("C5^2", {}).get("rho2_SCS", {}).get("value")
    c5xc7_rho = targets.get("C5xC7", {}).get("rho2_SCS", {}).get("value")
    c7sq_rho = None
    c7sq_path = OUT / "02b_target_c7sq.json"
    if c7sq_path.exists():
        c7sq_rho = json.loads(c7sq_path.read_text()).get("rho2_SCS_fourier_block", {}).get("value")
    ratios = {
        "C5,C5": {
            "rho2_G": 2.0,
            "rho2_H": 2.0,
            "rho2_product": c5sq_rho,
            "product_is": "C5^2",
            "ratio": None if c5sq_rho is None else c5sq_rho / 4.0,
            "exact_claim": "rho2(C5^2)=5 exactly (alpha=5<=rho2<=theta=5), ratio=5/4 exactly",
            "exact_ratio": 1.25,
        },
        "C5,C7": {
            "rho2_G": 2.0,
            "rho2_H": 3.0,
            "rho2_product": c5xc7_rho,
            "product_is": "C5 x C7",
            "ratio": None if c5xc7_rho is None else c5xc7_rho / 6.0,
            "bounds": {"alpha_product": 7, "theta_product": SQRT5 * THETA_C7, "ratio_lower": 7 / 6.0, "ratio_upper": SQRT5 * THETA_C7 / 6.0},
        },
        "C7,C7": {
            "rho2_G": 3.0,
            "rho2_H": 3.0,
            "rho2_product": c7sq_rho,
            "product_is": "C7^2",
            "ratio": None if c7sq_rho is None else c7sq_rho / 9.0,
            "bounds": {"alpha_product": 10, "theta_product": THETA_C7**2, "ratio_lower": 10 / 9.0, "ratio_upper": THETA_C7**2 / 9.0},
        },
        "C5^2,C5^2": {
            "rho2_G": c5sq_rho,
            "rho2_H": c5sq_rho,
            "product_is": "C5^4 (rho2=25 exactly: alpha=theta=25)",
            "exact_claim": "rho2(C5^4)=25=theta(C5^4)=alpha(C5^4) => ratio=1 exactly",
            "exact_ratio": 1.0,
        },
    }
    res["ratios"] = ratios
    res["observed_sup_ratio"] = max(
        [v for v in [c5sq_rho / 4.0 if c5sq_rho else None, c5xc7_rho / 6.0 if c5xc7_rho else None, c7sq_rho / 9.0 if c7sq_rho else None] if v is not None] + [1.25]
    )
    (OUT / "03_small_and_ratios.json").write_text(json.dumps(res, indent=2))
    print("max |rho2-alpha| on <=4:", res["small_le4_max_abs_rho2_alpha"])
    print("observed sup ratio:", res["observed_sup_ratio"])
    print("wrote outputs/03_small_and_ratios.json")


if __name__ == "__main__":
    main()
