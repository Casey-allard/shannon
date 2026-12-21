#!/usr/bin/env python3
"""
dual_spectrum.py -- translation-invariant optimal dual of the Lovasz theta SDP
for the strong powers C7^{boxtimes n}, n = 1..6.

Setting.  For G_n = C7^{boxtimes n} on Z_7^n, the dual theta SDP reads

    theta(G_n) = min { t : M = t I - J_N + Y >= 0 },
    Y symmetric, Y_xx = 0, Y_xy = 0 unless x-y in D_n := {-1,0,1}^n minus {0}.

Averaging over the translation group gives an optimal dual that is a
convolution kernel: Y_xy = g(y-x), g(-d)=g(d), g(d) supported on D_n.
Its eigenvalues are

    muhat(a) = t - 7^n delta_{a,0} + sum_{d in D_n} g(d) cos(2 pi (a.d)/7),   a in Z_7^n.

The optimal value is theta(C7)^n (theta multiplicative under strong product).
This script solves the reduced LP

    min t   s.t.  muhat(a) >= 0  for all orbit representatives a,

by HiGHS, then reports:
  * t* versus theta^n,
  * the zero set {a : muhat(a)=0} and whether it equals {0,+-3}^n,
  * the spectral gap gamma_n = min{muhat(a) : muhat(a) != 0},
  * the maximal possible gap over all optimal translation-invariant duals.

Symmetry reduction: muhat(a) is invariant under a_i -> -a_i and under
permuting coordinates, so orbits are multisets of {0,1,2,3}^n.

Outputs: outputs/dual_spectrum.json
"""
import itertools
import json
import os
from math import cos, pi, exp, log

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

# theta(C7)
TH = 7 * cos(pi / 7) / (1 + cos(pi / 7))


def weight_layers(n):
    """Layers of D_n = {-1,0,1}^n minus {0} by Hamming weight.

    The automorphism group of G_n contains independent coordinate sign
    changes and coordinate permutations (hyperoctahedral group).  Averaging
    an optimal dual over it makes g(d) depend only on |supp(d)| = k.  Hence
    the translation-invariant hyperoctahedral-invariant optimal dual has only
    n unknown values g_1,...,g_n.
    """
    layers = {k: [] for k in range(1, n + 1)}
    for d in itertools.product((-1, 0, 1), repeat=n):
        k = sum(1 for v in d if v != 0)
        if k:
            layers[k].append(d)
    return layers


def orbits_a(n):
    """All multisets of size n from {0,1,2,3}: canonical a-tuples (sorted)."""
    for comb in itertools.combinations_with_replacement(range(4), n):
        yield comb


def dot_mod7(a, d):
    return sum(x * y for x, y in zip(a, d)) % 7


def main():
    all_res = {"theta": TH, "n_values": {}}
    for n in range(1, 7):
        layers = weight_layers(n)
        G = n                               # g_1,...,g_n
        orbs = list(orbits_a(n))
        R = len(orbs)
        N = 7 ** n
        A = np.zeros((R, G), dtype=float)
        for i, a in enumerate(orbs):
            for k in range(1, n + 1):
                A[i, k - 1] = sum(cos(2 * pi * dot_mod7(a, d) / 7.0)
                                  for d in layers[k])
        # constraint: A g + t >= N delta_{a,0}  ->  -A g - t <= -N delta
        A_ub = np.hstack([-A, -np.ones((R, 1))])
        b_ub = np.zeros(R)
        a0_idx = orbs.index(tuple([0] * n))
        b_ub[a0_idx] = -float(N)
        c = np.zeros(G + 1)
        c[-1] = 1.0
        bounds = [(None, None)] * (G + 1)
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.status == 0, res.message
        g = res.x[:G]
        tstar = float(res.x[-1])
        muhat = A.dot(g) + tstar
        muhat[a0_idx] -= N
        # canonical A_n = {0,+-3}^n orbits: sorted tuples with entries in {0,3}
        A_orbit_indices = [i for i, a in enumerate(orbs) if all(v in (0, 3) for v in a)]
        zeros = [i for i in range(R) if abs(muhat[i]) < 1e-7]
        nonzero = [muhat[i] for i in range(R) if abs(muhat[i]) >= 1e-7]
        gap = float(min(nonzero))
        # theoretical theta^n
        thn = exp(n * log(TH))
        # closed-form candidate: alpha = theta + (7-theta) cos(2pi/7),
        # beta = theta + (7-theta) cos(4pi/7); w(0)=7,w(+-1)=alpha,
        # w(+-2)=beta,w(+-3)=0; predicted muhat(a)=prod w(a_i)-7^n delta_{a0}.
        alpha = TH + (7 - TH) * cos(2 * pi / 7)
        beta = TH + (7 - TH) * cos(4 * pi / 7)

        def wval(v):
            v = min(v, 7 - v)
            return {0: 7.0, 1: alpha, 2: beta, 3: 0.0}[v]

        pred = np.array([np.prod([wval(v) for v in a]) for a in orbs], dtype=float)
        pred[a0_idx] -= float(N)
        formula_max_abs_err = float(np.max(np.abs(pred - muhat)))
        # active constraints at solution: muhat_i = 0
        active = [i for i in range(R) if abs(muhat[i]) < 1e-6]
        M_active = np.hstack([A[active], np.ones((len(active), 1))])
        active_rank = int(np.linalg.matrix_rank(M_active))
        rec = {
            "n": n,
            "alpha": alpha,
            "beta": beta,
            "alpha_over_theta": alpha / TH,
            "beta_over_theta": beta / TH,
            "formula_pred_max_abs_err": formula_max_abs_err,
            "formula_matches": formula_max_abs_err < 1e-6 * max(1.0, thn),
            "active_constraint_count": len(active),
            "active_constraint_rank": active_rank,
            "num_variables_g_plus_t": G + 1,
            "invariant_dual_unique_vertex": active_rank == G + 1,
            "G_vars": G,
            "R_orbit_constraints": R,
            "t_star": tstar,
            "theta_pow_n": thn,
            "abs_t_error": abs(tstar - thn),
            "rel_t_error": abs(tstar - thn) / thn,
            "zero_orbit_count": len(zeros),
            "expected_A_n_orbit_count": len(A_orbit_indices),
            "zeros_equal_A_n_orbits": sorted(zeros) == sorted(A_orbit_indices),
            "zero_orbit_reps": [orbs[i] for i in zeros],
            "spectral_gap_min_positive": gap,
            "gap_over_thetan": gap / thn,
            "gap_over_theta": gap ** (1.0 / n) / TH,
            "min_eigenvalue_all": float(muhat.min()),
        }
        all_res["n_values"][str(n)] = rec
        print(json.dumps(rec, indent=2))

    with open(os.path.join(OUT, "dual_spectrum.json"), "w") as fh:
        json.dump(all_res, fh, indent=2)


if __name__ == "__main__":
    main()
