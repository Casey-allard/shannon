#!/usr/bin/env python3
"""Wedge D / D3 Lemma D3.1 check (exact arithmetic in floating point + 1-D LP uniqueness).

Lemma D3.1. Let c = cos(pi/7), p0 = c/(1+c).  The Delsarte-Lovasz optimal face of C_7^{⊠d}
  F = { mu prob. on Z_7^d : supp(mu) ⊆ {0} ∪ {k : some k_i = ±3},  sum_k mu(k) e(k.x/7) = 0 for x in {0,±1}^d \\ 0 }
contains exactly one product measure mu* = nu*^{⊗d}, nu* = p0 δ0 + (1-p0)/2 (δ3 + δ-3), and mu* is not the
normalised power spectrum |f^|^2/||f^||^2 of any nonnegative f != 0 on Z_7^d.
Proof sketch (checked numerically below):
 (a) a product mu = ⊗ nu_i lies in F iff every nu_i lies in the 1-D face; the 1-D face is the single point nu*
     (sin-constraint forces nu(3)=nu(-3), cos-constraint fixes nu(0)=p0).
 (b) marginal N(a) = sum_{x_1=a} f(x) has N^(k) = f^(k e_1); so |N^(±3)|^2/|N^(0)|^2 = nu*(3)/nu*(0) = 1/(2c),
     N^(±1)=N^(±2)=0, hence 7N(a)/N^(0) = 1 + 2 rho cos(6 pi a/7 + phi), rho = (2c)^{-1/2};
     min_a cos(...) <= -cos(pi/7), so min_a 7N(a)/N^(0) <= 1 - sqrt(2c) < 0.  Contradiction.
 (c) nonnegativity with {0,±3} marginal spectrum forces rho^2 <= 1/(4c^2); the per-coordinate pair ratio
     A(2)/A(3), A(x) = 1 + 2 rho^2 cos(6 pi x/7), is then <= 1.6039 (vs the R1 / product target 2.2470).
"""
import json
import numpy as np
from scipy.optimize import linprog

c = np.cos(np.pi / 7)
p0 = c / (1 + c)
res = {}
res["theta"] = 7 * p0
res["nu_ratio_3_over_0"] = (1 - p0) / 2 / p0
res["one_over_2c"] = 1 / (2 * c)
res["nonneg_cap_one_over_4c2"] = 1 / (4 * c * c)
res["min_marginal_over_mean"] = 1 - np.sqrt(2 * c)
# brute-force over phase: min_a (1 + 2 rho cos(6 pi a /7 + phi)) maximised over phi
rho = (2 * c) ** -0.5
phis = np.linspace(0, 2 * np.pi, 200001)
best = max(np.min(1 + 2 * rho * np.cos(6 * np.pi * np.arange(7)[:, None] / 7 + phis[None, :]), axis=0))
res["best_phase_min_marginal"] = float(best)
# 1-D LP face: maximise and minimise nu(0) and nu(3)-nu(-3) over the face to show it is a point
K = np.arange(7)
A_eq = np.vstack([np.ones(7), np.cos(2 * np.pi * K / 7), np.sin(2 * np.pi * K / 7)])
b_eq = np.array([1.0, 0.0, 0.0])
bounds = [(0, None) if k in (0, 3, 4) else (0, 0) for k in K]
lo0 = linprog(np.eye(7)[0], A_eq=A_eq, b_eq=b_eq, bounds=bounds).fun
hi0 = -linprog(-np.eye(7)[0], A_eq=A_eq, b_eq=b_eq, bounds=bounds).fun
d34 = np.eye(7)[3] - np.eye(7)[4]
lo34 = linprog(d34, A_eq=A_eq, b_eq=b_eq, bounds=bounds).fun
hi34 = -linprog(-d34, A_eq=A_eq, b_eq=b_eq, bounds=bounds).fun
res["face_nu0_range"] = [lo0, hi0]
res["face_nu3_minus_nu4_range"] = [lo34, hi34]
r2 = res["nonneg_cap_one_over_4c2"]
res["pair_ratio_ceiling"] = (1 + 2 * r2 * np.cos(12 * np.pi / 7)) / (1 + 2 * r2 * np.cos(18 * np.pi / 7))
g1 = lambda x: p0 + (1 - p0) * np.cos(6 * np.pi * x / 7)
res["product_pair_ratio_R1"] = g1(2) / g1(3)
checks = {
    "face_is_point": abs(hi0 - lo0) < 1e-9 and abs(hi34 - lo34) < 1e-9 and abs(lo0 - p0) < 1e-9,
    "ratio_eq_1_over_2c": abs(res["nu_ratio_3_over_0"] - res["one_over_2c"]) < 1e-12,
    "marginal_negative": best < 0 and abs(best - res["min_marginal_over_mean"]) < 1e-6,
    "ceiling_below_R1": res["pair_ratio_ceiling"] < res["product_pair_ratio_R1"],
}
res["checks"] = {k: bool(v) for k, v in checks.items()}
res = {k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in res.items()}
print(json.dumps(res, indent=1))
print("ALL PASS" if all(checks.values()) else "FAIL")
json.dump(res, open(__file__.replace(".py", "_out.json"), "w"), indent=1)
