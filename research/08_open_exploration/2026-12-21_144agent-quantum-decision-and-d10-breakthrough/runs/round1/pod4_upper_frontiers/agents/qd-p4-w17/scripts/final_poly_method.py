#!/usr/bin/env python3
"""
qd-p4-w17 final exact computation: polynomial-method / rank bounds on C7^3.

All arithmetic is exact over F_p (int64, no floats in any rank computation).
Deterministic, runtime < ~15 s.

Objects
-------
For a field F (characteristic p) and a function f : F_7^3 -> F supported in
S^3 = {0,1,6}^3 with f(0) != 0, let
    M_f[a,b] = f(a - b)        (a,b in F_7^3, 343 x 343).
If A is an independent set of C7^{boxtimes 3}, then a-b in S^3 for distinct
a,b in A forces M_f|_A to be diagonal with nonzero diagonal, so
    |A| <= rank_F(M_f).
This is the exact Croot-Lev-Pach-Tao / Tao slice-rank matrix bound with the
monomial-counting inequality replaced by the exact rank.
"""
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from explore_char7_rank import build_matrix, cube_points, rank_mod  # noqa: E402


def main():
    t0 = time.time()
    out = {
        "agent": "qd-p4-w17",
        "object": "C7^{boxtimes 3} = Cayley(F_7^3, S^3\\{0}), S={0,1,6}",
        "exact_arithmetic": "int64 modular Gaussian elimination over F_p; no floating point used in ranks",
        "known_reference_values": {
            "alpha_C7_pow3_certified": 33,
            "alpha_C7_pow3_note": "cited from certified repository record (d=3 row, Lean-certified); not re-proved here",
            "theta_C7_pow3_float_display": 36.51728326918374,
            "theta_C7_pow3_formula": "(7*cos(pi/7)/(1+cos(pi/7)))^3",
            "certified_baseline_pow3_float_display": 34.60902915671006,
            "certified_baseline": 3.2588407547461085,
            "alpha_lower_bound_of_any_rank_bound": 33,
            "k2_haemers_floor_pow3": 42.875,
            "scalar_polynomial_floor_pow3": 125,
        },
    }

    # ---------- d=1 exhaustive over all f: F_7 -> F_7 supported on S ----------
    pts1 = cube_points(1)
    hist1 = {}
    argmin1 = []
    for f0 in range(1, 7):
        for f1 in range(7):
            for f2 in range(7):
                r = rank_mod(build_matrix([f0, f1, f2], pts1, 1))
                hist1[r] = hist1.get(r, 0) + 1
                if r == 5:
                    argmin1.append((f0, f1, f2))
    out["d1_exhaustive_over_F7"] = {
        "n_functions_f0_nonzero": 6 * 7 * 7,
        "rank_histogram": {str(k): v for k, v in sorted(hist1.items())},
        "min_rank": min(hist1),
        "min_rank_argmin": argmin1,
    }

    # ---------- d=2 signed-permutation-symmetric subspace exhaustive ----------
    pts2 = cube_points(2)
    supp2 = [sum(1 for c in t if c != 0) for t in pts2]
    hist2 = {}
    argmin2 = []
    for a0 in range(1, 7):
        for a1 in range(7):
            for a2 in range(7):
                vals = (a0, a1, a2)
                f = [vals[s] for s in supp2]
                r = rank_mod(build_matrix(f, pts2, 2))
                hist2[r] = hist2.get(r, 0) + 1
                if r == 25:
                    argmin2.append((a0, a1, a2))
    out["d2_symmetric_subspace_exhaustive"] = {
        "subspace": "f invariant under (C2)^2 rtimes S2 (values by support size 0,1,2)",
        "n_functions_f0_nonzero": 6 * 7 * 7,
        "rank_histogram": {str(k): v for k, v in sorted(hist2.items())},
        "min_rank": min(hist2),
        "min_rank_argmin": argmin2,
    }

    # ---------- factorized scalar CLP optimum f(t)=prod_i h(t_i) ----------
    h = {0: 1, 1: 3, 6: 3}  # h(t)=prod_{a in {2,3,4,5}}(t-a) = t^4+t^2+1 mod 7
    pts3 = cube_points(3)
    f3 = [h[t[0]] * h[t[1]] * h[t[2]] % 7 for t in pts3]
    M3 = build_matrix(f3, pts3, 3)
    ranks_by_p = {}
    for p in (2, 3, 5, 7, 11, 13):
        ranks_by_p[str(p)] = int(rank_mod(M3, p))
    out["d3_factorized_f"] = {
        "h_values_on_S": {"0": 1, "1": 3, "6": 3},
        "f_values": f3,
        "rank_of_integer_matrix_reduced_mod_p": ranks_by_p,
        "rank_F7": ranks_by_p["7"],
        "comment": "rank_F7 = 125 = 5^3; over p != 7 the same F_7-valued function has larger rank (295/282), no char-p improvement.",
    }

    # ---------- d=3 symmetric structured sample + random full-space sample ----------
    supp3 = [sum(1 for c in t if c != 0) for t in pts3]
    tests = [
        (1, 3, 2, 6),  # factorized h
        (1, 0, 0, 0), (1, 1, 1, 1), (1, 0, 0, 1), (1, 1, 1, 0),
        (1, 2, 4, 1), (1, 4, 2, 1), (1, 3, 3, 3), (1, 6, 1, 6), (1, 2, 1, 2),
    ]
    sym_tests = {}
    for a in tests:
        f = [a[s] for s in supp3]
        sym_tests[str(a)] = int(rank_mod(build_matrix(f, pts3, 3)))
    out["d3_symmetric_structured_tests"] = sym_tests

    rng = np.random.default_rng(20261221)
    hist_r = {}
    best_r = (10 ** 9, None)
    N_RANDOM = 12
    for _ in range(N_RANDOM):
        f = [int(x) for x in rng.integers(0, 7, size=27)]
        f[0] = 1
        r = int(rank_mod(build_matrix(f, pts3, 3)))
        hist_r[str(r)] = hist_r.get(str(r), 0) + 1
        if r < best_r[0]:
            best_r = (r, f)
    out["d3_random_full_space_sample"] = {
        "n": N_RANDOM,
        "seed": 20261221,
        "rank_histogram": hist_r,
        "min_rank": best_r[0],
        "argmin_f": best_r[1],
        "note": "random full-space probe only, not exhaustive",
    }

    # ---------- theorem / no-go summary ----------
    out["theorems_recorded"] = {
        "T1_p_not_7_lower_floor": (
            "For p != 7 and every f: F_7^3 -> F_p with f supported in S^3 and f(0)!=0, "
            "rank_{F_p}(M_f) >= (7-2)^3 = 125. Proof: over K=F_p(zeta_7), M_f is "
            "diagonalised by the Fourier transform; its eigenvalues are "
            "hat f(chi)=sum_{t in S^3} f(t) zeta^{chi.t}, which after multiplying by "
            "(z1 z2 z3) is a nonzero polynomial of individual degree <=2 on the 7x7x7 "
            "grid mu_7^3. Alon-Furedi / Combinatorial Nullstellensatz gives at least "
            "(7-2)^3=125 nonzeros. Hence no F_p (p!=7) choice can beat 125."
        ),
        "T2_multi_copy_k2": (
            "Any closed-clique bivariate fitting matrix M_{xy}=P(x,y) for C7^3 has "
            "rank >= H_f(C7)^3 = 3.5^3 = 42.875 (fractional Haemers multiplicativity, "
            "Bucket 2/16 closure), already > theta^3 = 36.517 and > certified baseline^3 = 34.609."
        ),
        "T3_hasse_multiplicity": (
            "Prior closed results (Bucket 30 / p1b-w3): reduced Hasse order s>=2 forces P=0 "
            "(line restriction 4s>6); formal jet ranks are >= the value rank >= 5^d. "
            "So multiplicity-CLP on C7^d is >= 5^d and cannot improve on 125 at d=3."
        ),
        "T4_valid_upper_bound": (
            "125 is a valid (but weak) upper bound on alpha(C7^3); the certified true "
            "value is alpha(C7^3)=33, so 125 is strictly weaker and is not a new record. "
            "It gives no asymptotic certificate below theta (rate 125^{1/3}=5 > theta=3.317667)."
        ),
    }

    out["elapsed_s"] = round(time.time() - t0, 3)

    outpath = os.path.join(HERE, "..", "outputs", "final_exact_output.json")
    with open(outpath, "w") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
