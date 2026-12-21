#!/usr/bin/env python3
"""
qd-p4-w12 : level-1 Schrijver theta' on C7^{boxtimes 3} (343 vertices).

Exact argument (no SDP solver needed, LP-verified):
  For a vertex-transitive graph G, theta'(G) = max{<J,X>: Tr X=1, X>=0 entrywise,
  X_{ij}=0 for edges ij, X psd} (Schrijver's entrywise-nonnegative theta SDP).
  For C7 the translation-invariant optimum is a 7x7 circulant matrix
    X1 = circ(f0, 0, f2, f3, f3, f2, 0),  f0=1/7, f1=0,
  with f2,f3 >= 0 obtained by the tiny LP below.  It satisfies
    X1 >= 0 entrywise, X1_{0,+-1}=0 (edges of C7), Fourier eigenvalues >= 0,
    <J,X1> = 7*(1/7 + 2 f2 + 2 f3) = theta(C7).
  Hence X1 is feasible for theta'(C7) and theta'(C7)=theta(C7).
  The strong-product tensor X1^{otimes 3} is entrywise nonnegative, psd
  (Kronecker product of psd matrices), has zero entries on every edge of
  C7^{boxtimes 3} (an edge forces at least one coordinate difference +-1), and
    <J, X1^{otimes 3}> = theta(C7)^3 = theta(C7^{boxtimes 3}).
  Since theta'(G) <= theta(G) always and theta(G boxtimes H) <= theta(G)theta(H)
  (with equality theta(C7^{boxtimes d}) = theta(C7)^d by vertex-transitivity /
  the matching product lower bound), this proves
    theta'(C7^{boxtimes 3}) = theta(C7)^3   exactly.
"""
import json, math, os
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))

def main():
    th = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    cos = lambda m, k: math.cos(2 * math.pi * m * k / 7)
    # fhat(k) = 1/7 + 2 f2 cos(4 pi k/7) + 2 f3 cos(6 pi k/7) >= 0
    A = [[-2 * cos(2, k), -2 * cos(3, k)] for k in range(7)]
    b = [1.0 / 7.0] * 7
    res = linprog(c=[-14.0, -14.0], A_ub=A, b_ub=b, bounds=[(0, None), (0, None)], method="highs")
    assert res.status == 0, res.message
    f2, f3 = map(float, res.x)
    fhat = np.array([1.0 / 7.0 + 2 * f2 * cos(2, k) + 2 * f3 * cos(3, k) for k in range(7)])
    val = 7.0 * (1.0 / 7.0 + 2 * f2 + 2 * f3)
    out = {
        "theta_C7_formula": th,
        "theta_C7_cubed": th ** 3,
        "theta_C7_squared": th ** 2,
        "LP_status": res.message,
        "f0": 1.0 / 7.0, "f1": 0.0, "f2": f2, "f3": f3,
        "X1_min_entry": min(1.0 / 7.0, f2, f3),
        "fourier_eigenvalues": [float(x) for x in fhat],
        "fourier_min": float(fhat.min()),
        "theta_prime_C7_value": val,
        "level1_value_theta_prime_C7_pow3": val ** 3,
        "theta_C7_pow3": th ** 3,
        "diff": val ** 3 - th ** 3,
        "note": "theta'(C7^3)=theta(C7)^3 by the tensor-product feasible point and theta'(G)<=theta(G)=theta(C7)^3.",
    }
    with open(os.path.join(HERE, "out", "level1_check.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
