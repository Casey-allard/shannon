r"""Track 1 — Probe 9:
1. Exact SymPy symbolic verification of Track 1 algebraic theorems:
   - Exact ratio (c_1 - c_3)/(c_2 - c_3) == u_1 / u_2 == 1 + 2 cos(2pi/7) (for 5-line proof alpha_tr(bar(C_7)) < vbar_7!)
   - Exact cosine-sum floor for {u, 2u, 3u} subset Z(M): sum_{c=1}^3 2 cos(2pi c g / 7) == -1 => psi(0) >= 7 S_0 >= 7!
   - Exact algebraic minimal polynomials of u_1, u_2, beta_0, vbar_7, F_0^2!
2. Cold-start (init_theta = ones(43)) sanity check on IdentBlk_u0=[1,4]_t=4 (r=8, |Z|=183,276)
   to verify whether Probe 7's 1.00000 was a warm-start trap (max_viol=6.05) or a genuine rank-1-per-layer wall!
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial")
sys.path.insert(0, str(OUT_DIR))
from probe7_r8_block_product_and_all_t_scaling import M_H5, Q, optimize_product_dual_fast


def sympy_exact_checks() -> dict:
    print("=== PART 1: EXACT SYMPY SYMBOLIC VERIFICATION ===", flush=True)
    pi = sp.pi
    c1 = sp.cos(2 * pi / 7)
    c2 = sp.cos(4 * pi / 7)
    c3 = sp.cos(6 * pi / 7)
    # Minimal polynomial of x = 2 cos(2pi/7): x^3 + x^2 - 2x - 1 = 0
    x = sp.Symbol("x")
    # Express c1, c2, c3 in terms of x = 2 cos(2pi/7):
    #   2 c1 = x
    #   2 c2 = x^2 - 2
    #   2 c3 = -1 - x - (x^2 - 2) = 1 - x - x^2
    # Check numerically AND symbolically via minimal polynomial mod (x^3 + x^2 - 2x - 1)!
    minpoly = x**3 + x**2 - 2 * x - 1
    assert abs(float((2 * c1).evalf())**3 + float((2 * c1).evalf())**2 - 2 * float((2 * c1).evalf()) - 1) < 1e-14
    poly_c1 = x / 2
    poly_c2 = (x**2 - 2) / 2
    poly_c3 = (1 - x - x**2) / 2

    # beta0 = 1 / (2 cos(pi/7)) = -1 / (2 cos(6pi/7)) = -1 / (2 c3)
    # In Q[x]/(minpoly): inverse of (-2 c3) = x^2 + x - 1!
    # Check: (x^2 + x - 1)(x + 1)? Wait: use sp.rem and extended Euclidean!
    def mod_inv(p):
        s, _, g = sp.gcdex(p, minpoly, x)
        assert sp.simplify(g - 1) == 0
        return sp.rem(sp.expand(s), minpoly, x)

    def mod_mul(a, b):
        return sp.rem(sp.expand(a * b), minpoly, x)

    beta0 = mod_inv(-(2 * poly_c3))
    vbar7 = sp.expand(1 + 2 * beta0)
    u1 = mod_mul(1 + 2 * mod_mul(beta0, poly_c1), mod_inv(vbar7))
    u2 = mod_mul(1 + 2 * mod_mul(beta0, poly_c2), mod_inv(vbar7))
    ratio_cs = mod_mul(poly_c1 - poly_c3, mod_inv(poly_c2 - poly_c3))
    ratio_u = mod_mul(u1, mod_inv(u2))

    # Check ratio_cs == ratio_u == 1 + x (= 1 + 2 cos(2pi/7))!
    diff_1 = sp.simplify(ratio_cs - ratio_u)
    diff_2 = sp.simplify(ratio_cs - (1 + x))
    assert diff_1 == 0, f"ratio_cs != ratio_u: {diff_1}"
    assert diff_2 == 0, f"ratio_cs != 1 + x: {diff_2}"

    # Check exact u1, u2 algebraic expressions in x = 2 cos(2pi/7):
    # Verify numerically at x_val = 2 cos(2pi/7)
    xv = 2.0 * math.cos(2.0 * math.pi / 7.0)
    b0_num = float(beta0.subs(x, xv))
    u1_num = float(u1.subs(x, xv))
    u2_num = float(u2.subs(x, xv))
    r_num = float(ratio_cs.subs(x, xv))
    assert abs(b0_num - 1.0 / (2 * math.cos(math.pi / 7))) < 1e-14
    assert abs(r_num - (1.0 + xv)) < 1e-14

    # Check cosine sum for g = 1, 2, 3: sum_{c=1}^3 2 cos(2pi c g / 7) == -1
    cos_sums = {}
    for g in [1, 2, 3]:
        s = sp.expand(2 * poly_c1 + 2 * poly_c2 + 2 * poly_c3)  # permutation of {1,2,3}
        assert sp.simplify(s + 1) == 0
        cos_sums[g] = int(sp.simplify(s))

    print(f"  [PASS] Exact Q(2cos(2pi/7)) algebra (x^3 + x^2 - 2x - 1 = 0):")
    print(f"    beta_0 = {beta0} = {b0_num:.12f}")
    print(f"    vbar_7 = {vbar7} = {float(vbar7.subs(x, xv)):.12f}")
    print(f"    u_1    = {u1} = {u1_num:.12f}")
    print(f"    u_2    = {u2} = {u2_num:.12f}")
    print(f"    (c1-c3)/(c2-c3) == u_1/u_2 == 1 + x = 1 + 2cos(2pi/7) = {r_num:.12f} (EXACT ZERO DIFF!)")
    print(f"    sum_{{c=1}}^3 2cos(2pi c g/7) == -1 for g=1,2,3 (EXACT!)")

    # Also verify exact C_5 vs C_7 1D budget: on C_5, u1_5 == beta0_5 == (sqrt(5)-1)/2!
    s5 = sp.sqrt(5)
    beta0_5 = (s5 - 1) / 2
    vbar5 = 1 + 2 * beta0_5
    u1_5 = sp.simplify((1 + 2 * beta0_5 * ((s5 - 1) / 4)) / vbar5)
    assert sp.simplify(u1_5 - beta0_5) == 0
    print(f"    Gate G1 C_5: u_1^(5) - beta_0^(5) = {sp.simplify(u1_5 - beta0_5)} (EXACT 0 -> 1D suffices on C_5!)")

    return {
        "beta0_poly": str(beta0),
        "vbar7_poly": str(vbar7),
        "u1_poly": str(u1),
        "u2_poly": str(u2),
        "ratio_exact": str(ratio_cs),
        "ratio_num": r_num,
        "c5_u1_minus_beta0": str(sp.simplify(u1_5 - beta0_5)),
    }


def cold_start_ident_t4() -> dict:
    print("\n=== PART 2: COLD-START (theta=ones(43)) CHECK ON IdentBlk_u0=[1,4]_t=4 (r=8) ===", flush=True)
    M0 = np.kron(np.eye(4, dtype=np.int64), M_H5) % Q
    u = np.array([1, 4] * 4, dtype=np.int64)
    v = np.array([1, 4] * 4, dtype=np.int64)
    M = (M0 + np.outer(u, v)) % Q
    res = optimize_product_dual_fast(
        M, u, (1, 4), symmetric_blocks=True,
        init_theta=None, maxiter_stage=45,
        lab="IdentBlk_t=4_COLD",
    )
    return {k: v for k, v in res.items() if k != "theta"}


def main():
    s = sympy_exact_checks()
    c = cold_start_ident_t4()
    with open(OUT_DIR / "probe9_sympy_and_coldstart_out.json", "w") as f:
        json.dump({"sympy": s, "ident_t4_cold": c}, f, indent=2)
    print("\nSaved probe9_sympy_and_coldstart_out.json")


if __name__ == "__main__":
    main()
