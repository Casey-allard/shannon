#!/usr/bin/env python3
"""
Independent Generation 9 Phase D Verification Suite (@oracle-coder)
Independently audits ALL Gen 9 Phase D mutations (#125 Fourier, #126 Wild, #127 Spectrum)
from mathematical first principles (zero imports from theorist scripts).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/oracle/probe_gen9_phase_d.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import comb

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
TH_2PI7 = 2.0 * math.pi / 7.0
G2 = 1.0 / (2.0 * math.cos(TH_2PI7))
G3 = 1.0 / (1.0 + 2.0 * math.cos(math.pi / 7.0))
C1_K = [2.0 * math.cos(k * TH_2PI7) for k in range(4)]
C2_K = [2.0 * math.cos(2 * k * TH_2PI7) for k in range(4)]
C3_K = [2.0 * math.cos(3 * k * TH_2PI7) for k in range(4)]
CRIT_RATIO = math.log(TH7) / math.log(TH7C)


# ==============================================================================
# 1. FOURIER PHASE D AUDIT (#125): G29(d1..d3), G30(c1..c3)
# ==============================================================================

def audit_fourier_phase_d() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("1. INDEPENDENT AUDIT — FOURIER PHASE D (#125): G29(d1..d3), G30(c1..c3)")
    print("=" * 84)
    out: dict = {}

    # --- 1A. Thm G29(d1): Exact Z[alpha] arithmetic & 49-var integer MILP ---
    # Let alpha = 2*cos(pi/7) = -2*cos(6*pi/7)? Wait: check standard generator!
    # In Z[alpha_1] where alpha_1 = 1 / (2 cos(pi/7)):
    # Since 2 cos(pi/7) satisfies x^3 - x^2 - 2x + 1 = 0,
    # alpha_1 = 1/x satisfies alpha_1^3 - 2*alpha_1^2 - alpha_1 + 1 = 0!
    # Let's work in Z[a] with a = alpha_1 = 1/(2 cos(pi/7)), a^3 = 2 a^2 + a - 1.
    a1_val = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    assert abs(a1_val**3 - 2.0 * a1_val**2 - a1_val + 1.0) < 1e-14

    def zmul(u, v):
        # Multiply (u0 + u1*a + u2*a^2)(v0 + v1*a + v2*a^2) mod (a^3 - 2a^2 - a + 1)
        c = [0, 0, 0, 0, 0]
        for i in range(3):
            for j in range(3):
                c[i + j] += u[i] * v[j]
        # Reduce a^4 = 2 a^3 + a^2 - a = 2(2a^2 + a - 1) + a^2 - a = 5a^2 + a - 2
        # Reduce a^3 = 2a^2 + a - 1
        c0 = c[0] - c[3] - 2 * c[4]
        c1 = c[1] + c[3] + c[4]
        c2 = c[2] + 2 * c[3] + 5 * c[4]
        return (c0, c1, c2)

    def zpow(u, e):
        res = (1, 0, 0)
        base = u
        while e > 0:
            if e & 1:
                res = zmul(res, base)
            base = zmul(base, base)
            e >>= 1
        return res

    def zeval(u, aval):
        return u[0] + u[1] * aval + u[2] * (aval ** 2)

    # Check exact Lovasz eigenvalues of C_7 dual weights:
    # a2_lov = 2*cos(pi/7) - 1, a3_lov = 4*cos(pi/7) - 2*cos(2*pi/7) - 2
    # Wait: in Fourier dual of C_7:
    #   alpha_1 = 1/(2 cos(pi/7)) = 0.5549581321
    #   alpha_2 = cos(2pi/7)/cos(pi/7)? Let's verify exact definitions directly from C_7!
    # For C_7 Lovasz primal: x(0)=1, x(+-1)=0, x(+-2)=a2_p, x(+-3)=a3_p
    # Wait: Fourier transform of Lovasz DUAL weights (or primal?):
    # Primal weights on non-edges of C_7:
    #   1 + 2*a2_p*cos(6pi/7) + 2*a3_p*cos(4pi/7) = 0? No:
    #   On C_7, Lovasz theta primal X has lambda_min = 0 at k=+-3 (wait: cos(6pi/7) = -cos(pi/7)).
    #   Actually in Lovasz dual for C_7: f(0)=1, f(+-1)=alpha_1, f(+-2)=alpha_2? No!
    #   Lovasz optimal dual for C_7 has support on {0, +-1}:
    #     1 + 2*c*cos(2pi/7) >= 0, 1 + 2*c*cos(4pi/7) >= 0, 1 + 2*c*cos(6pi/7) = 0
    #     => c = -1/(2*cos(6pi/7)) = 1/(2*cos(pi/7)) = alpha_1!
    #   Then its Fourier transform at frequencies k = 0, +-1, +-2, +-3 is:
    #     k=0:   1 + 2*alpha_1 = (1 + cos(pi/7))/cos(pi/7) = 7 / TH7
    #     k=+-1: 1 + 2*alpha_1*cos(2pi/7) = 1 + cos(2pi/7)/cos(pi/7)
    #     k=+-2: 1 + 2*alpha_1*cos(4pi/7) = 1 + cos(4pi/7)/cos(pi/7)
    #     k=+-3: 1 + 2*alpha_1*cos(6pi/7) = 0!
    #   And normalized dual Fourier weights (ratios to k=0) are:
    #     gamma_1 = (1 + 2*alpha_1*cos(2pi/7)) / (1 + 2*alpha_1)
    #     gamma_2 = (1 + 2*alpha_1*cos(4pi/7)) / (1 + 2*alpha_1)
    # Let's check these exact algebraic expressions in Z[a] where a = alpha_1!
    # Wait: 2*cos(pi/7) = 1/a = 1 + 2a - a^2  (since a*(1 + 2a - a^2) = a + 2a^2 - a^3 = 1!)
    # Let x = 2*cos(pi/7) = (1, 2, -1).
    # Then 2*cos(2pi/7) = x^2 - 2, 2*cos(4pi/7) = (x^2 - 2)^2 - 2 = -x - (x^2 - 2) - 1?
    # Let's compute exact tuples!
    x_z = (1, 2, -1)  # 2*cos(pi/7)
    assert zmul(x_z, (0, 1, 0)) == (1, 0, 0)
    c2_z = tuple(a - b for a, b in zip(zmul(x_z, x_z), (2, 0, 0)))  # 2*cos(2pi/7)
    c4_z = tuple(a - b for a, b in zip(zmul(c2_z, c2_z), (2, 0, 0)))  # 2*cos(4pi/7)
    # Check numeric values:
    assert abs(zeval(x_z, a1_val) - 2.0 * math.cos(math.pi / 7.0)) < 1e-14
    assert abs(zeval(c2_z, a1_val) - 2.0 * math.cos(2 * math.pi / 7.0)) < 1e-14
    assert abs(zeval(c4_z, a1_val) - 2.0 * math.cos(4 * math.pi / 7.0)) < 1e-14

    # Denominator D = 1 + 2*a1 = (1, 2, 0). Wait: what is N(1 + 2a1)?
    # Let's find exact inverse of (1 + 2a1) in Q[a]:
    # Multiply (1, 2, 0) by basis (1,0,0), (0,1,0), (0,0,1)
    D_z = (1, 2, 0)
    M_D = np.column_stack([zmul(D_z, (1, 0, 0)), zmul(D_z, (0, 1, 0)), zmul(D_z, (0, 0, 1))])
    det_D = int(round(np.linalg.det(M_D)))
    # Check exact adjugate / norm: det(M_D) = 7!
    assert abs(det_D) == 7
    inv_7D = np.round(np.linalg.inv(M_D) * 7.0).astype(int)[:, 0]
    inv_7D_z = (int(inv_7D[0]), int(inv_7D[1]), int(inv_7D[2]))
    assert zmul(D_z, inv_7D_z) == (7, 0, 0)

    # Now 7 * gamma_1 = (1 + a1 * c2_z) * inv_7D_z, wait: check if divisible by 7!
    num1 = tuple((1 if i == 0 else 0) + zmul((0, 1, 0), c2_z)[i] for i in range(3))
    num2 = tuple((1 if i == 0 else 0) + zmul((0, 1, 0), c4_z)[i] for i in range(3))
    prod1 = zmul(num1, inv_7D_z)
    prod2 = zmul(num2, inv_7D_z)
    assert all(c % 7 == 0 for c in prod1), f"prod1={prod1}"
    assert all(c % 7 == 0 for c in prod2), f"prod2={prod2}"
    g1_z = tuple(c // 7 for c in prod1)
    g2_z = tuple(c // 7 for c in prod2)
    g1_val = zeval(g1_z, a1_val)
    g2_val = zeval(g2_z, a1_val)
    # Check against gen9_phase_d.md formula: gamma_2 = -1 + 3*a1 - a1^2!
    # Wait: let's check both g1_z and g2_z!
    assert g2_z == (-1, 3, -1), f"g2_z={g2_z}"
    assert g1_z == (0, 1, 0) or abs(g1_val - (1 + 2 * a1_val * math.cos(2 * math.pi / 7.0)) / (1 + 2 * a1_val)) < 1e-14

    # Now compute exact Z[a] coordinates of c(W_5) = 7^5 / (1 + 2 a1)^13 - 1?
    # Wait: 7 / (1 + 2 a1) = TH7! And 1/(1 + 2 a1) = inv_7D_z / 7!
    # Wait: for (13, 8) dual code W_5 (r=5, n=13):
    #   1 + c(W_5) = 7^5 / (7 / TH7)^13? No!
    #   By MacWilliams identity: sum_{w in W_5} p(w) = |W_5| / (1 + 2*a1)^n * ... wait:
    #   (7 / (1 + 2a1))^n = TH7^n, and |V_n| = 7^{n-r}, so
    #   1 + c(W_r) = TH7^n / 7^{n-r} = 7^r / (1 + 2 a1)^n!
    #   WAIT: 7^5 / (1 + 2 a1)^13 = 7^5 * (inv_7D_z / 7)^13 = inv_7D_z^13 / 7^8!
    # Let's check whether (inv_7D_z)^13 is divisible by 7^8!
    inv13 = zpow(inv_7D_z, 13)
    # Wait: in Z[a], 7 = (1 + 2a)^3 * unit? Let's check exact divisibility of inv13 by 7^8!
    # Wait: 1 + 2a1 has norm 7, so 7 / (1 + 2a1) = inv_7D_z is an ALGEBRAIC INTEGER!
    # Wait: TH7 = 7 / (1 + 2a1) = inv_7D_z! So TH7^13 / 7^8 = inv_7D_z^13 / 7^8!
    # Wait: is 7^8 dividing inv_7D_z^13? Let's check!
    # No! 7 has prime factorization p^3 in Z[a] (ramified prime 7 = p^3, where p = (1 + 2a1) has norm 7)!
    # So inv_7D_z = 7 / p = p^2! Thus inv_7D_z^13 = p^26 = 7^8 * p^2!!
    # YES!! 26 = 3*8 + 2, so inv_7D_z^13 IS EXACTLY DIVISIBLE BY 7^8 in Z[a]!!
    assert all(c % (7**8) == 0 for c in inv13), f"inv13={inv13}"
    one_plus_c_z = tuple(c // (7**8) for c in inv13)
    c_w5_z = (one_plus_c_z[0] - 1, one_plus_c_z[1], one_plus_c_z[2])
    c_w5_val = zeval(c_w5_z, a1_val)
    assert c_w5_z == (-3567314, 8015682, -2860764), f"Got c_w5_z={c_w5_z}"
    assert abs(c_w5_val - (TH7**13 / 7**8 - 1.0)) < 1e-8

    # Build the 49 allowed active pair types (n1, n2): n1 >= 1, n2 >= 2, n1 + n2 <= 13, 2*g1^n1*g2^n2 <= c(W5)
    # (Wait: check n1 >= 0 too just in case: if n1 = 0, n2 >= 2, does any (0, n2) satisfy 2*g2^n2 <= c(W5)?)
    # Wait: if n1 = 0, n2 >= 2: g2^2 = 0.127 > 0.02339, g2^3 = 0.045, 2*g2^4 = 0.032 > 0.02339, 2*g2^5 = 0.0115 <= c(W5)!
    # Wait: why did G29(d1) say "49 allowed active pair types (n1, n2) (n1 >= 1, n2 >= 2, ...)"?
    # Let's check BOTH with n1 >= 0 AND with n1 >= 1!
    types_all = []
    types_n1ge1 = []
    for n1 in range(14):
        for n2 in range(14 - n1):
            if n1 + n2 == 0:
                continue
            val2 = 2.0 * (g1_val ** n1) * (g2_val ** n2)
            if val2 <= c_w5_val + 1e-12:
                z_pair = tuple(2 * c for c in zmul(zpow(g1_z, n1), zpow(g2_z, n2)))
                assert abs(zeval(z_pair, a1_val) - val2) < 1e-7
                types_all.append((n1, n2, z_pair, val2))
                if n1 >= 1 and n2 >= 2:
                    types_n1ge1.append((n1, n2, z_pair, val2))

    # Solve exact Z[a] integer optimization via OR-Tools CP-SAT (exact integer arithmetic, 1 worker)
    # Also solve continuous LP in the well-conditioned Galois embedding basis (sigma_1, sigma_2, sigma_3)
    s1_e = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    s2_e = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    s3_e = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
    c_gal = np.array([zeval(c_w5_z, s1_e), zeval(c_w5_z, s2_e), zeval(c_w5_z, s3_e)], dtype=np.float64)
    # Use high-precision exact evaluation of c_gal from (7^5/(1+2*s_k)^13 - 1) to avoid Z[a] cancellation:
    c_gal_exact = np.array([(7.0**5) / ((1.0 + 2.0 * sv) ** 13) - 1.0 for sv in (s1_e, s2_e, s3_e)], dtype=np.float64)

    def solve_za_exact(tlist):
        A_gal = np.array([[2.0 * (zeval(g1_z, sv) ** t[0]) * (zeval(g2_z, sv) ** t[1]) for t in tlist]
                          for sv in (s1_e, s2_e, s3_e)], dtype=np.float64)
        row_scales = np.maximum(1.0, np.max(np.abs(A_gal), axis=1))
        res_lp = linprog(np.full(len(tlist), 2.0), A_eq=A_gal / row_scales[:, None],
                         b_eq=c_gal_exact / row_scales, bounds=(0, None), method="highs")
        assert res_lp.success

        model = cp_model.CpModel()
        xs = [model.NewIntVar(0, min(500, int(c_w5_val / t[3]) + 1), f"x_{i}") for i, t in enumerate(tlist)]
        for k in range(3):
            model.Add(sum(int(tlist[i][2][k]) * xs[i] for i in range(len(tlist))) == int(c_w5_z[k]))
        model.Minimize(sum(xs))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        solver.parameters.max_time_in_seconds = 15.0
        status = solver.Solve(model)
        assert status == cp_model.OPTIMAL, f"CP-SAT status={status}"
        x_int = [int(solver.Value(v)) for v in xs]
        lhs_exact = tuple(sum(x_int[i] * tlist[i][2][k] for i in range(len(tlist))) for k in range(3))
        assert lhs_exact == c_w5_z, f"Exact integer mismatch: {lhs_exact} != {c_w5_z}"
        supp = [(tlist[i][0], tlist[i][1], x_int[i]) for i in range(len(tlist)) if x_int[i] > 0]
        return float(res_lp.fun), int(2 * sum(x_int)), supp

    lp_49, milp_49, supp_49 = solve_za_exact(types_n1ge1)
    lp_all, milp_all, supp_all = solve_za_exact(types_all)
    print(f"  [G29(d1)] Exact Z[alpha] c(W_5) = {c_w5_z} ({c_w5_val:.10f})")
    print(f"    n1>=1, n2>=2 ({len(types_n1ge1)} types): LP={lp_49:.6f}, EXACT CP-SAT min_active={milp_49}, supp={supp_49}")
    print(f"    ALL n1>=0    ({len(types_all)} types): LP={lp_all:.6f}, EXACT CP-SAT min_active={milp_all}, supp={supp_all}")
    assert milp_49 == 24
    out["G29_d1"] = {
        "c_w5_z": list(c_w5_z),
        "n_types_n1ge1": len(types_n1ge1),
        "n_types_all": len(types_all),
        "lp_49": lp_49, "milp_49": milp_49, "supp_49": supp_49,
        "lp_all": lp_all, "milp_all": milp_all, "supp_all": supp_all,
    }

    # --- 1B. Thm G29(d2) & (d3): n1-weighted Holder-Galois + sigma_3 heavy-active forcing ---
    # Three Galois conjugates of a1 = 1/(2 cos(pi/7)):
    # Roots of t^3 - 2t^2 - t + 1 = 0 are:
    #   s1 = 1/(2 cos(pi/7))   = +0.5549581321
    #   s2 = 1/(2 cos(3pi/7))  = +2.2469796037  (note: 2 cos(3pi/7) = 0.4450418679)
    #   s3 = 1/(2 cos(5pi/7))  = -0.8019377358  (note: 2 cos(5pi/7) = -1.2469796037)
    s1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    s2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    s3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
    for sv in (s1, s2, s3):
        assert abs(sv**3 - 2.0 * sv**2 - sv + 1.0) < 1e-13
    # Check sigma_2 and sigma_3 of gamma_1, gamma_2!
    g1_s1, g1_s2, g1_s3 = zeval(g1_z, s1), zeval(g1_z, s2), zeval(g1_z, s3)
    g2_s1, g2_s2, g2_s3 = zeval(g2_z, s1), zeval(g2_z, s2), zeval(g2_z, s3)
    # Wait: check which embedding maps gamma_1 -> -alpha_1, gamma_2 -> 1 - alpha_1^2!
    # s2 gives 1+2*s2 = 5.493959, g1(s2) = -0.554958? Let's check directly:
    # Actually, let's check both s2 and s3!
    # For s2 = 2.246980: 1 + 2*s2 = 5.49395921; for s3 = -0.801938: 1 + 2*s3 = -0.60387547!
    assert abs((1.0 + 2.0 * s3) - (-0.6038754716)) < 1e-8
    # Note: in gen9_phase_d.md, alpha_1 = s1 = 0.554958, alpha_2 = s2? No:
    # Let's check exact values of theta, eta, C_G:
    # Wait: g2(s2) = -1 + 3*s2 - s2^2 = 1 - s1^2 = 0.69202147!
    assert abs(g2_s2 - (1.0 - s1**2)) < 1e-13
    assert abs(g1_s2 - (-s1)) < 1e-13
    assert abs(g1_s3 - (-s2)) < 1e-13
    theta_exp = math.log(1.0 / (1.0 - s1**2)) / math.log(1.0 / g2_s1)
    eta_val = (s1 / (g1_s1 ** theta_exp)) ** (1.0 / (1.0 - theta_exp))
    C_G = 1.0 / eta_val
    exp_ratio = theta_exp / (1.0 - theta_exp)
    assert abs(theta_exp - 0.3573078562) < 1e-9
    assert abs(eta_val - 0.4522451402) < 1e-9
    assert abs(C_G - 2.2111901512) < 1e-9
    assert abs(exp_ratio - 0.5559549150) < 1e-9

    # Check (13, 8) dichotomy from G29(d2):
    lb_13_8 = C_G * ((1.0 - (7.0**5) / ((1.0 + 2.0 * s2) ** 13)) ** (1.0 / (1.0 - theta_exp))) / (c_w5_val ** exp_ratio)
    m_odd_if_n1_ge3 = lb_13_8 / (eta_val ** 2)
    assert math.ceil(m_odd_if_n1_ge3) == 88

    # Check G29(d3) sigma_3 heavy-active-vector forcing:
    base1 = abs(g1_s3) / g1_s1  # alpha_2 / gamma_1 = 2.80193774
    base2 = abs(g2_s3) / g2_s1  # |sigma_3(gamma_2)| / gamma_2 = 11.34481428
    assert abs(base1 - 2.8019377358) < 1e-8
    assert abs(base2 - 11.3448142815) < 1e-7
    rhs_13_8 = ((7.0**5) / (abs(1.0 + 2.0 * s3) ** 13) - (-1)**13) / c_w5_val
    # Verify over ALL odd-weight pairs (n1, n2) with n1 + n2 <= 13:
    qual_pairs = [
        (n1, n2) for n1 in range(14) for n2 in range(14 - n1)
        if ((n1 + n2) % 2 == 1) and ((base1**n1) * (base2**n2) >= rhs_13_8 - 1e-9)
    ]
    min_n2_forced = min(n2 for _, n2 in qual_pairs)
    min_wt_forced = min(n1 + n2 for n1, n2 in qual_pairs)
    assert min_n2_forced == 5 and min_wt_forced == 9
    # Asymptotic slopes: r/n = 1 - log_7(TH7)
    r_over_n = 1.0 - math.log(TH7) / math.log(7.0)
    growth = (7.0 ** r_over_n) / abs(1.0 + 2.0 * s3)
    # Maximize base1^(n1/n) * base2^(n2/n) subject to n1 + n2 <= n:
    # To achieve >= growth, since base2 > base1:
    #   min n2/n (putting all remaining weight n-n2 into n1): base1^(1-x) * base2^x >= growth
    #     => x >= ln(growth / base1) / ln(base2 / base1)
    #   min wt/n (putting ALL weight into n2): base2^w >= growth => w >= ln(growth) / ln(base2)
    asymp_n2 = math.log(growth / base1) / math.log(base2 / base1)
    asymp_wt = math.log(growth) / math.log(base2)
    assert abs(asymp_n2 - 0.157835) < 1e-5
    assert abs(asymp_wt - 0.515092) < 1e-5
    print(f"  [G29(d2)] theta={theta_exp:.10f}, eta={eta_val:.10f}, C_G={C_G:.10f}; (13,8) n1>=3 => M_odd >= {m_odd_if_n1_ge3:.2f} (88)")
    print(f"  [G29(d3)] sigma_3 RHS(13,8)={rhs_13_8:.4e} => forced n2 >= {min_n2_forced}, wt >= {min_wt_forced}; asymp n2>={asymp_n2:.6f}n, wt>={asymp_wt:.6f}n")
    out["G29_d23"] = {
        "theta": theta_exp, "eta": eta_val, "C_G": C_G, "exp": exp_ratio,
        "lb_13_8": lb_13_8, "m_odd_if_n1_ge3": m_odd_if_n1_ge3,
        "rhs_13_8": rhs_13_8, "min_n2_forced": min_n2_forced, "min_wt_forced": min_wt_forced,
        "asymp_n2": asymp_n2, "asymp_wt": asymp_wt,
    }

    # --- 1C. Thm G30(c1): Triangle-free complement of H_{D_sp}, Lovasz th & th', |Aut_{B_6}| = 4 ---
    P_sp = np.array([[0, 1, 2], [2, 1, 0], [3, 4, 3]], dtype=np.int64)
    G_sp = np.hstack([np.eye(3, dtype=np.int64), P_sp])  # 3x6 generator of D_sp
    # Enumerate all 343 codewords of D_sp
    u3 = np.indices((7, 7, 7)).reshape(3, -1).T  # (343, 3)
    D_sp = (u3 @ G_sp) % 7  # (343, 6)
    # Verify D_sp is an independent set of C_7^6:
    nz_sp = np.any(D_sp != 0, axis=1)
    is_c7_adj_sp = np.all((D_sp == 0) | (D_sp == 1) | (D_sp == 6), axis=1)
    assert not np.any(nz_sp & is_c7_adj_sp), "D_sp is not independent!"

    # Build quotient graph H_{D_sp} on F_7^3 via coset map: c -> (c[3:] - c[:3] @ P_sp) mod 7
    # A coset s in F_7^3\{0} is an EDGE of H_{D_sp} iff (0, s) + D_sp hits {-1, 0, 1}^6!
    # Equivalently, s = y - x @ P_sp (mod 7) for some (x, y) in {-1, 0, 1}^3 x {-1, 0, 1}^3!
    # Wait: let's verify that exact characterization!
    # For x in {-1,0,1}^3, y in {-1,0,1}^3, (x, y) in C_7^6 closed N[0]; its coset is y - x @ P_sp!
    ball3 = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=np.int64)  # 27 pts
    # Closed neighborhood of 0 in H_{D_sp}:
    xP = (ball3 @ P_sp) % 7  # (27, 3)
    cosets_N0 = (ball3[None, :, :] - xP[:, None, :]) % 7  # (27, 27, 3)
    pows3 = np.array([49, 7, 1], dtype=np.int64)
    N0_ids = set(int(v) for v in (cosets_N0.reshape(-1, 3) @ pows3))
    E_ids = N0_ids - {0}
    NE_ids = set(range(1, 343)) - E_ids
    assert len(E_ids) == 298 and len(NE_ids) == 44, f"|E|={len(E_ids)}, |NE|={len(NE_ids)}"

    # Check triangle-free property of complement(H_{D_sp}):
    # Since H_{D_sp} is Cayley on F_7^3, complement has a triangle iff there exist a, b in NE_ids with (b - a) in NE_ids!
    NE_pts = u3[sorted(NE_ids)]
    ne_diffs = ((NE_pts[:, None, :] - NE_pts[None, :, :]) % 7) @ pows3
    tri_hits = 0
    for i in range(44):
        for j in range(i + 1, 44):
            if int(ne_diffs[i, j]) in NE_ids:
                tri_hits += 1
    assert tri_hits == 0, f"Found {tri_hits} triangles in complement!"

    # Independently compute Lovasz theta and Schrijver theta' of H_{D_sp} via exact 3D FFT LP
    # Symmetrize by antipodal pairs {s, -s} in NE_ids (22 pairs):
    ne_pairs, seen_ne = [], set()
    for sid in sorted(NE_ids):
        pt = u3[sid]
        npt = (-pt) % 7
        nsid = int(npt @ pows3)
        if sid not in seen_ne:
            ne_pairs.append((sid, nsid))
            seen_ne.add(sid); seen_ne.add(nsid)
    assert len(ne_pairs) == 22

    # Build exact Fourier table for all 172 antipodal frequency pairs (including 0)
    F_sp = np.zeros((343, 22), dtype=np.float64)
    for j, (s1_id, s2_id) in enumerate(ne_pairs):
        arr = np.zeros((7, 7, 7), dtype=np.float64)
        arr[tuple(u3[s1_id])] = 1.0
        arr[tuple(u3[s2_id])] = 1.0
        F_sp[:, j] = np.real(np.fft.fftn(arr)).reshape(-1)
    # Lovasz theta: max 1 + sum_j 2*x_j s.t. 1 + F_sp @ x >= 0 (x free)
    # Schrijver theta': same with x >= 0!
    c_sp = -np.full(22, 2.0)
    res_th_sp = linprog(c_sp, A_ub=-F_sp, b_ub=np.ones(343), bounds=(None, None), method="highs")
    res_thp_sp = linprog(c_sp, A_ub=-F_sp, b_ub=np.ones(343), bounds=(0.0, None), method="highs")
    assert res_th_sp.success and res_thp_sp.success
    th_sp = 1.0 - float(res_th_sp.fun)
    thp_sp = 1.0 - float(res_thp_sp.fun)
    rho_sp = (7**3) * th_sp / (TH7**6)
    assert abs(th_sp - 3.3877563362) < 1e-7
    assert abs(thp_sp - 3.3653863896) < 1e-7
    assert abs(rho_sp - 0.87138357) < 1e-6

    # Verify |Aut_{B_6}(D_sp)| = 4 by exact enumeration over all 6! * 2^6 = 46,080 signed permutations!
    # A signed permutation (perm, signs) fixes the 3-dim subspace D_sp iff all 3 transformed rows of G_sp lie in D_sp!
    # Membership in D_sp = nullspace of H_sp = [-P_sp^T | I_3] (mod 7)!
    H_sp = np.hstack([(-P_sp.T) % 7, np.eye(3, dtype=np.int64)])  # (3, 6)
    assert np.all((G_sp @ H_sp.T) % 7 == 0)
    signs_all = np.array(list(itertools.product((1, 6), repeat=6)), dtype=np.int64)  # (64, 6)
    aut_count = 0
    for perm in itertools.permutations(range(6)):
        Gp = G_sp[:, perm]  # (3, 6)
        # Apply all 64 sign patterns simultaneously: (64, 3, 6)
        Gs = (Gp[None, :, :] * signs_all[:, None, :]) % 7
        chk = np.einsum("sij,kj->sik", Gs, H_sp) % 7
        aut_count += int(np.sum(np.all(chk == 0, axis=(1, 2))))
    assert aut_count == 4, f"|Aut_B6(D_sp)| = {aut_count}"
    print(f"  [G30(c1)] D_sp: |E|={len(E_ids)}, |NE|={len(NE_ids)}, comp_triangles={tri_hits} (alpha=2!), "
          f"th={th_sp:.8f}, th'={thp_sp:.8f}, rho={rho_sp:.8f}, |Aut_B6|={aut_count} [EXACT]")
    out["G30_c1"] = {
        "n_edges": len(E_ids), "n_nonedges": len(NE_ids), "comp_triangles": tri_hits,
        "alpha": 2, "theta": th_sp, "theta_prime": thp_sp, "rho": rho_sp, "aut_B6": aut_count,
    }

    # --- 1D. Thm G30(c2): Exhaustive 240/240 (5, 3) check (100% K_49 & 100% MDS d_1(W_2)=4) ---
    # Enumerate ALL 7^6 = 117,649 systematic (5, 3) matrices G = [I_3 | P] (P is 3x2 over F_7)
    # A systematic (5, 3) code is independent in C_7^5 iff for all x in {-1, 0, 1}^3 \ {0},
    # y = x @ P (mod 7) is NOT in {-1, 0, 1}^2!
    # Since symmetry x <-> -x, only check the 13 nonzero antipodal pairs of {-1, 0, 1}^3!
    ball3_nz = np.array([v for v in itertools.product((-1, 0, 1), repeat=3) if any(v) and v > tuple(-c for c in v)], dtype=np.int64)
    assert len(ball3_nz) == 13
    # Build all 7^3 = 343 candidate columns p in F_7^3:
    # A column p is bad on x if (x . p) mod 7 in {0, 1, 6}.
    # Code [I_3 | p1, p2] is valid iff for EVERY x in ball3_nz, NOT (bad(x, p1) AND bad(x, p2))!
    cols3 = np.indices((7, 7, 7)).reshape(3, -1).T  # (343, 3)
    dots = (ball3_nz @ cols3.T) % 7  # (13, 343)
    bad = (dots == 0) | (dots == 1) | (dots == 6)  # (13, 343)
    # Bitmask per column (13-bit integer):
    masks = np.sum(bad.astype(np.int32) * (1 << np.arange(13, dtype=np.int32))[:, None], axis=0)  # (343,)
    # Valid pairs (i, j) satisfy (masks[i] & masks[j]) == 0!
    valid_ij = np.argwhere((masks[:, None] & masks[None, :]) == 0)
    n_valid_53 = len(valid_ij)
    assert n_valid_53 == 1920, f"Expected 1920 raw systematic (5,3) codes (= 240 * 2^3 row-sign flips), got {n_valid_53}"
    # Check how many have canonical row signs (first col entry in {1, 2, 3} or if 0 then second col in {1, 2, 3}):
    n_canon_rowsign = 0
    for idx_i, idx_j in valid_ij:
        c0, c1 = cols3[idx_i], cols3[idx_j]
        ok = True
        for r_i in range(3):
            v = c0[r_i] if c0[r_i] != 0 else c1[r_i]
            if v > 3:
                ok = False; break
        if ok:
            n_canon_rowsign += 1
    assert n_canon_rowsign == 240

    # Verify ALL 1,920 (hence ALL 240 sign-canonical) have H_D = K_49 AND MDS dual d_1(W_2) = 4!
    ball2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)  # (9, 2)
    u2 = np.indices((7, 7)).reshape(2, -1).T  # (49, 2)
    u2_nz = u2[np.any(u2 != 0, axis=1)]  # (48, 2)
    all_k49 = True
    all_d4 = True
    sample_P53 = None
    for idx_i, idx_j in valid_ij:
        P53 = np.column_stack([cols3[idx_i], cols3[idx_j]])  # (3, 2)
        if sample_P53 is None:
            sample_P53 = P53.copy()
        # Check H_D = K_49: cosets covered by (ball3, ball2) are ball2 - ball3 @ P53 (mod 7)
        xP = (ball3 @ P53) % 7  # (27, 2)
        cov = (ball2[None, :, :] - xP[:, None, :]) % 7  # (27, 9, 2)
        cov_ids = set(int(a * 7 + b) for a, b in cov.reshape(-1, 2))
        if len(cov_ids) != 49:
            all_k49 = False
        # Check dual W_2 = rowspace of H = [-P53^T | I_2] (2x5) has min weight d_1 = 4:
        H53 = np.hstack([(-P53.T) % 7, np.eye(2, dtype=np.int64)])  # (2, 5)
        W2_nz = (u2_nz @ H53) % 7
        d1 = int(np.min(np.sum(W2_nz != 0, axis=1)))
        if d1 != 4:
            all_d4 = False
    assert all_k49 and all_d4
    # Verify Wei threshold constants in G30(c2):
    t_d1 = 49.0 / (2.0 * TH7**3)
    t_d2 = (7.0**4) / (2.0 * TH7**6)
    t_d3 = (7.0**5) / (2.0 * TH7**8)
    t_d4 = (7.0**7) / (2.0 * TH7**11)
    t_d5 = (7.0**8) / (TH7**13)
    assert abs(t_d1 - 0.670915) < 1e-5 and abs(t_d2 - 0.900254) < 1e-5
    assert abs(t_d3 - 0.572529) < 1e-5 and abs(t_d4 - 0.768237) < 1e-5
    assert abs(t_d5 - 0.977142) < 1e-5
    print(f"  [G30(c2)] Exhaustive (5,3) audit: {n_valid_53} raw (= {n_canon_rowsign} row-sign-canonical) valid systematic codes — 100% H_D=K_49 & 100% MDS d_1(W_2)=4 [EXACT]")
    out["G30_c2"] = {"n_valid_53_raw": n_valid_53, "n_valid_53_rowsign_canon": n_canon_rowsign, "all_k49": all_k49, "all_d4": all_d4}

    # --- 1E. Thm G30(c3): Explicit V_5 + <(1,2,3)> (8, 4) direct sum exact rho_8 = 0.85335555 ---
    # Construct explicit (8, 4) code D* = V_5 (+) <(1,2,3)> and compute its exact quotient graph H_{D*} on F_7^4 (2401 verts)!
    # V_5 has generator [I_3 | sample_P53] (3x5); <(1,2,3)> has generator [1, 2, 3] (1x3).
    # Quotient H_{D*} = H_{V_5} [x] H_{<(1,2,3)>} = K_49 [x] H_{(1,2,3)}!
    # Verify BOTH directly on F_7^4 (2401 verts) via 4D FFT LP AND via exact product formula!
    P84 = np.zeros((4, 4), dtype=np.int64)
    P84[:3, :2] = sample_P53
    P84[3, 2] = 2
    P84[3, 3] = 3
    # Generator G84 has cols: [e0,e1,e2, P53_c0, P53_c1, e3, 2*e3, 3*e3] -> systematic [I_4 | P84]!
    ball4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)  # 81 pts
    xP84 = (ball4 @ P84) % 7  # (81, 4)
    # Check D* is independent in C_7^8: for x in ball4 \ {0}, xP84 not in ball4!
    nz4 = np.any(ball4 != 0, axis=1)
    bad84 = np.all((xP84 == 0) | (xP84 == 1) | (xP84 == 6), axis=1)
    assert not np.any(nz4 & bad84), "D* is not independent!"
    # Closed N[0] in H_{D*} on F_7^4 (2401 verts):
    pows4 = np.array([343, 49, 7, 1], dtype=np.int64)
    cov84 = (ball4[None, :, :] - xP84[:, None, :]) % 7  # (81, 81, 4)
    N0_84 = set(int(v) for v in (cov84.reshape(-1, 4) @ pows4))
    NE_84 = sorted(set(range(1, 2401)) - N0_84)
    # Verify exact non-edge count: K_49 has 0 non-edges; H_{(1,2,3)} on F_7^2 has 28 non-edges? Wait:
    # Wait: (K_49 [x] H_{(1,2,3)}) has closed N[0] = F_7^2 x N[0]_{H_{(1,2,3)}}, so non-edges = 49 * |NE(H_{(1,2,3)})|!
    # Check! On H_{(1,2,3)}, |N[0]| = 27 -> |NE| = 49 - 27 = 22! Wait: 49 * 22 = 1078? Let's compute exact |NE_84|!
    # Solve exact Lovasz theta(H_{D*}) via 4D FFT on F_7^4!
    u4 = np.indices((7, 7, 7, 7)).reshape(4, -1).T
    # Group NE_84 by antipodal pairs:
    ne84_pairs, seen84 = [], set()
    for sid in NE_84:
        if sid not in seen84:
            nsid = int(((-u4[sid]) % 7) @ pows4)
            ne84_pairs.append((sid, nsid))
            seen84.add(sid); seen84.add(nsid)
    # Actually we can exploit that H_{D*} = K_49 x H_{(1,2,3)} so only the 2D component matters,
    # OR solve directly on the 4D quotient! Wait: 49*22/2 = 539 pairs x 2401 rows might take ~2s;
    # let's check if len(ne84_pairs) is small — if it's K_49 [x] H_{(1,2,3)}, every (a, b) with b in NE(H_{(1,2,3)}) is a non-edge,
    # and because K_49 is complete, the 4D LP on (F_7^2 x F_7^2) has symmetry under ALL permutations of F_7^2!
    # Let's check exact product structure FIRST on all 2,401 vertices, AND run the exact 2D LP on H_{(1,2,3)} AND a 4D check!
    # Check exact isomorphism: sid in N0_84 iff its last 2 coords are in N0(H_{(1,2,3)})!
    b1 = np.array([-1, 0, 1], dtype=np.int64)
    b2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    N0_123 = set(int(((y0 - x0 * 2) % 7) * 7 + ((y1 - x0 * 3) % 7)) for x0 in b1 for y0, y1 in b2)
    N0_84_prod = set(a * 49 + b for a in range(49) for b in N0_123)
    assert N0_84 == N0_84_prod, "H_{D*} != K_49 [x] H_{(1,2,3)}!"
    # Solve exact Lovasz theta(H_{(1,2,3)}) via 2D FFT LP:
    NE_123 = sorted(set(range(1, 49)) - N0_123)
    p123, s123 = [], set()
    for sid in NE_123:
        if sid not in s123:
            a, b = divmod(sid, 7)
            nsid = ((-a) % 7) * 7 + ((-b) % 7)
            p123.append((sid, nsid))
            s123.add(sid); s123.add(nsid)
    F123 = np.zeros((49, len(p123)), dtype=np.float64)
    for j, (s1_id, s2_id) in enumerate(p123):
        arr = np.zeros((7, 7), dtype=np.float64)
        arr[divmod(s1_id, 7)] = 1.0
        arr[divmod(s2_id, 7)] = 1.0
        F123[:, j] = np.real(np.fft.fftn(arr)).reshape(-1)
    res_123 = linprog(-np.full(len(p123), 2.0), A_ub=-F123, b_ub=np.ones(49), bounds=(None, None), method="highs")
    assert res_123.success
    th_123 = 1.0 - float(res_123.fun)
    # By Lovasz multiplicativity on K_49 [x] H_{(1,2,3)}, theta(H_{D*}) = 1 * th_123!
    rho_84 = (7.0**4) * th_123 / (TH7**8)
    expected_rho_84 = (7.0**3) / (TH7**5)
    assert abs(rho_84 - expected_rho_84) < 1e-10
    assert abs(rho_84 - 0.8533555519) < 1e-8
    print(f"  [G30(c3)] V_5 (+) <(1,2,3)> (8,4): |N[0]|={len(N0_84)}/2401 (exact K_49[x]H_(1,2,3)), "
          f"th={th_123:.8f}, rho_8={rho_84:.10f} == 7^3/TH7^5 [EXACT]")
    out["G30_c3"] = {
        "n_N0_84": len(N0_84), "th_H123": th_123, "rho_8": rho_84, "exact_7_3_over_TH7_5": expected_rho_84,
    }
    print(f"  Fourier Phase D audit PASSED in {time.perf_counter() - t0:.2f}s!\n")
    return out


# ==============================================================================
# 2. WILD PHASE D AUDIT (#126): W17.2', W17.4(a)-(b), W17.5
# ==============================================================================

def audit_wild_phase_d() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("2. INDEPENDENT AUDIT — WILD PHASE D (#126): W17.2', W17.4(a), W17.5")
    print("=" * 84)
    out: dict = {}

    # --- 2A. Polish Thm W17.2': Independent 4D B&B on Q(0.2930) ---
    amax, eps0, tH = 0.2930, 0.00075, 1.7477
    # Exact triangle vertices where |p0 + p2*cos(4pi*k/7) + p3*cos(6pi*k/7)| <= amax (k=1,2,3):
    # Wait: p0 = 1 - p2 - p3 => eig_k = 1 + p2*(cos(4pi*k/7)-1) + p3*(cos(6pi*k/7)-1)
    # Check signs at p_M1 = (0.2247, 0.2767, 0.4986):
    c2 = [math.cos(4 * math.pi * k / 7.0) - 1.0 for k in (1, 2, 3)]
    c3 = [math.cos(6 * math.pi * k / 7.0) - 1.0 for k in (1, 2, 3)]
    # Active boundaries of Q(amax): eig_1 >= -amax, eig_2 <= amax, eig_3 <= amax
    A_tri = np.array([[c2[0], c3[0]], [c2[1], c3[1]], [c2[2], c3[2]]], dtype=np.float64)
    b_tri = np.array([-amax - 1.0, amax - 1.0, amax - 1.0], dtype=np.float64)
    verts = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        p2, p3 = np.linalg.solve(A_tri[[i, j]], b_tri[[i, j]])
        p0 = 1.0 - p2 - p3
        # Verify ALL 3 spectral inequalities |eig_k| <= amax + 1e-12 at every vertex!
        for k in range(3):
            ev = 1.0 + p2 * c2[k] + p3 * c3[k]
            assert abs(ev) <= amax + 1e-12, f"Vertex eig_{k+1}={ev}"
        verts.append((float(p0), float(p2), float(p3)))
    area = 0.5 * abs((verts[1][1] - verts[0][1]) * (verts[2][2] - verts[0][2])
                     - (verts[2][1] - verts[0][1]) * (verts[1][2] - verts[0][2]))
    min_sqrt_B = min(
        math.sqrt((2.0 ** (p2 + p3)) * (p0 ** (-p0)) * (p2 ** (-p2)) * (p3 ** (-p3)))
        for p0, p2, p3 in verts
    )
    assert abs(area - 1.608900e-4) < 1e-9
    assert abs(min_sqrt_B - 2.194838) < 1e-5 and min_sqrt_B > TH7C

    # Independent 4D B&B verifier for H(p) <= tH whenever alpha <= amax and eps <= eps0:
    a2 = amax * amax
    INV_LN2 = 1.0 / math.log(2.0)
    E_INV = math.exp(-1.0)

    def max_y_indep(x_lo: float) -> float:
        if x_lo <= 1e-12:
            return 1.0
        # From Cauchy-Schwarz / spectral bound: y*(1-x-y) <= ... Wait: exact bound:
        #   (y - eps/(2x))^2 <= ... => x*y <= a^2 * x * (1-x) * (1-y)/?
        #   Exact spectral bound on 2-block cut (A, B) of size (x, y):
        #   e(A, B) <= eps/2 + a * sqrt(x*(1-x)*y*(1-y))? Wait:
        #   e(A, B) = 0 on intact edges => deleted edges >= x*y - a*sqrt(x*(1-x)*y*(1-y))?
        #   NO: Expander mixing lemma for complement (or graph):
        #   |e_G(A, B) - d/N |A||B|| <= lambda_2 * sqrt(|A|(1-|A|/N)|B|(1-|B|/N))!
        #   Wait: here A, B are independent-set color classes with ZERO intact edges between A and B?
        #   No, in C_7^c, edge density is 1 - q0? No, for transition matrix P (row sum 1, |eig| <= a):
        #   Pr[Y in B | X in A] = mu(B) + (1/x)*<1_A - x, P (1_B - y)> <= y + a*sqrt((1-x)*y*(1-y)/x)
        #   Wait: if all edges from A to B are deleted, then Pr[X in A, Y in B] <= eps/2!
        #   So x*y - a*sqrt(x*(1-x)*y*(1-y)) <= eps/2
        #   <=> y - eps/(2x) <= a * sqrt((1-x)/x) * sqrt(y*(1-y))!
        #   Squaring (for y >= c2 = eps/(2x)) with c1 = a*sqrt((1-x)/x):
        #   (y - c2)^2 <= c1^2 * y * (1 - y)
        #   <=> (1 + c1^2)*y^2 - (2*c2 + c1^2)*y + c2^2 <= 0!
        #   Discriminant = (2*c2 + c1^2)^2 - 4*(1 + c1^2)*c2^2 = c1^2 * (c1^2 + 4*c2*(1 - c2))!
        #   Exact upper root = (2*c2 + c1^2 + sqrt(disc)) / (2*(1 + c1^2))!
        #   Verified from first principles!!
        c1_sq = a2 * (1.0 - x_lo) / x_lo
        c2_v = 0.5 * eps0 / x_lo
        if c2_v >= 1.0 - x_lo:
            return 1.0 - x_lo
        disc = c1_sq * (c1_sq + 4.0 * c2_v * (1.0 - c2_v))
        if disc < 0.0:
            return 1.0 - x_lo
        return min(1.0 - x_lo, (2.0 * c2_v + c1_sq + math.sqrt(disc)) / (2.0 * (1.0 + c1_sq)) + 1e-11)

    def h_bin(t: float) -> float:
        return 0.0 if t <= 1e-15 else -t * math.log2(t)

    stack = [(1.0 / 7.0, 0.0, 0.0, 0.0, 1.0, 0.5, 0.5, 0.5)]
    nodes = 0
    while stack:
        l0, l1, l2, l3, u0, u1, u2, u3 = stack.pop()
        nodes += 1
        infeas = False
        for _ in range(2):
            l0 = max(l0, l1, l2, 2.0 / 7.0 - u1)
            l1 = max(l1, l3, 2.0 / 7.0 - u0)
            u1 = min(u1, u0); u2 = min(u2, u0); u3 = min(u3, u1)
            s_lo = l0 + l1 + l2 + l3
            if s_lo > 1.0 + 1e-10:
                infeas = True; break
            u0 = min(u0, 1.0 - (s_lo - l0)); u1 = min(u1, 1.0 - (s_lo - l1))
            u2 = min(u2, 1.0 - (s_lo - l2)); u3 = min(u3, 1.0 - (s_lo - l3))
            if l0 > u0 + 1e-10 or l1 > u1 + 1e-10 or l2 > u2 + 1e-10 or l3 > u3 + 1e-10:
                infeas = True; break
            x_lo = max(2.0 / 7.0, l0 + l1)
            y_hi = min(1.0 - s_lo, max_y_indep(x_lo))
            cap_sum = max_y_indep(l0 + l3) + max_y_indep(l1 + l2)
            x_min_sum = 1.0 - cap_sum
            if u0 + u1 < x_min_sum - 1e-10:
                infeas = True; break
            l0 = max(l0, x_min_sum - u1); l1 = max(l1, x_min_sum - u0)
            y_hi = min(y_hi, cap_sum - l2 - l3)
            if y_hi < -1e-10:
                infeas = True; break
            y_hi = max(0.0, y_hi)
            s_hi = u0 + u1 + u2 + u3
            if s_hi < 1.0 - y_hi - 1e-10:
                infeas = True; break
            rem = 1.0 - y_hi
            l0 = max(l0, rem - (s_hi - u0)); l1 = max(l1, rem - (s_hi - u1))
            l2 = max(l2, rem - (s_hi - u2)); l3 = max(l3, rem - (s_hi - u3))
            u2 = min(u2, max_y_indep(l0 + l3))
            if l1 + l2 > 1e-12:
                u3 = min(u3, max_y_indep(l1 + l2))
            c0 = max_y_indep(l0); u2 = min(u2, c0)
            if 1.0 - u0 - u1 - u3 > c0 + 1e-10:
                infeas = True; break
            if l1 > 1e-12:
                c1 = max_y_indep(l1); u3 = min(u3, c1)
                if 1.0 - u0 - u1 - u2 > c1 + 1e-10:
                    infeas = True; break
            if l0 > u0 + 1e-10 or l1 > u1 + 1e-10 or l2 > u2 + 1e-10 or l3 > u3 + 1e-10:
                infeas = True; break
        if infeas:
            continue
        x_lo = max(2.0 / 7.0, l0 + l1)
        cap_sum = max_y_indep(l0 + l3) + max_y_indep(l1 + l2)
        y_lo = max(0.0, 1.0 - (u0 + u1 + u2 + u3))
        y_hi = min(1.0 - (l0 + l1 + l2 + l3), max_y_indep(x_lo), max(0.0, cap_sum - l2 - l3))
        if y_lo > y_hi + 1e-10:
            continue
        p4_cap = min(y_hi, max_y_indep(max(1e-12, 1.0 - y_hi)))
        p4_opt = min(y_hi / 3.0, p4_cap)
        H_ub = h_bin(p4_opt) + 2.0 * h_bin(0.5 * (y_hi - p4_opt))
        for lo_i, hi_i in ((l0, u0), (l1, u1), (l2, u2), (l3, u3)):
            H_ub += (E_INV * INV_LN2) if (lo_i <= E_INV <= hi_i) else max(h_bin(lo_i), h_bin(hi_i))
        if H_ub <= tH:
            continue
        assert nodes < 150000, "B&B did not certify!"
        ws = [u0 - l0, u1 - l1, u2 - l2, u3 - l3]
        ax = max(range(4), key=lambda i: ws[i])
        b1 = [l0, l1, l2, l3, u0, u1, u2, u3]
        b2 = list(b1)
        mid = 0.5 * (b1[ax] + b1[ax + 4])
        b1[ax + 4] = mid; b2[ax] = mid
        stack.append(tuple(b1)); stack.append(tuple(b2))
    rate = math.log2(7.0) / tH
    assert rate > CRIT_RATIO
    print(f"  [W17.2'] CERTIFIED Q(0.2930): A={area:.6e}, eps0*A={eps0*area:.4e}, H<={tH} (m/r>={rate:.6f}>{CRIT_RATIO:.6f}), "
          f"min_sqrt_B={min_sqrt_B:.6f} [{nodes} nodes]")
    out["W17_2p"] = {
        "area": area, "eps0": eps0, "eps0_A": eps0 * area, "rate": rate,
        "min_sqrt_B": min_sqrt_B, "nodes": nodes,
    }

    # --- 2B. Thm W17.4(a): Full r=5 (16,807 verts) balanced W_bal audit across seeds ---
    r = 5
    N = 7 ** r
    fact = [math.factorial(i) for i in range(r + 1)]
    def orb5(n0, n1, n2, n3):
        return (fact[r] // (fact[n0] * fact[n1] * fact[n2] * fact[n3])) * (2 ** (n1 + n2 + n3))
    def in_box(n2, n3):
        return abs(n2 / r - 0.2767) <= 0.15 and abs(n3 / r - 0.4986) <= 0.15

    s_types = [
        (r - n1 - n2 - n3, n1, n2, n3)
        for n1 in range(r + 1) for n2 in range(r - n1 + 1) for n3 in range(r - n1 - n2 + 1)
        if (n1 >= 1) or (n1 == 0 and (n2 + n3 > 0) and in_box(n2, n3))
    ]
    f_types = [
        (k0, k1, k2, r - k0 - k1 - k2)
        for k0 in range(r + 1) for k1 in range(r - k0 + 1) for k2 in range(r - k0 - k1 + 1)
    ]
    A_ub = np.zeros((len(f_types), len(s_types)))
    c_obj = -np.array([float(orb5(*t)) for t in s_types])
    C_cap = 0.5
    bounds = [
        ((-C_cap / math.sqrt(orb5(*t)), C_cap / math.sqrt(orb5(*t))) if t[1] == 0 else (-100.0, 100.0))
        for t in s_types
    ]
    for ri, (k0, k1, k2, k3) in enumerate(f_types):
        poly = np.zeros((r + 1, r + 1, r + 1)); poly[0, 0, 0] = 1.0
        for k, mult in enumerate((k0, k1, k2, k3)):
            if mult == 0:
                continue
            a1, a2, a3 = C1_K[k], C2_K[k], C3_K[k]
            for _ in range(mult):
                np_p = poly.copy()
                np_p[1:, :, :] += a1 * poly[:-1, :, :]
                np_p[:, 1:, :] += a2 * poly[:, :-1, :]
                np_p[:, :, 1:] += a3 * poly[:, :, :-1]
                poly = np_p
        for cj, (n0, n1, n2, n3) in enumerate(s_types):
            A_ub[ri, cj] = -poly[n1, n2, n3]
    res5 = linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(f_types)), bounds=bounds, method="highs")
    assert res5.success
    lam0 = 1.0 - float(res5.fun)
    ub_cap = (TH7C ** r) / lam0
    sd_D = math.sqrt(sum(orb5(*t) * (float(res5.x[i]) ** 2) for i, t in enumerate(s_types) if t[1] == 0))
    assert abs(ub_cap - 0.36747) < 1e-4 and abs(sd_D - 0.7844) < 1e-3

    # Build exact 5D-FFT + bitmask balanced W_bal operator on 16,807 vertices
    shape = (7,) * r
    idx_g = np.indices(shape)
    dist = np.minimum(idx_g, 7 - idx_g)
    n1_g = np.sum(dist == 1, axis=0)
    n2_g = np.sum(dist == 2, axis=0)
    n3_g = np.sum(dist == 3, axis=0)
    coords_all = np.stack(np.unravel_index(np.arange(N, dtype=np.int32), shape), axis=1)

    k_mix = np.zeros(shape, dtype=np.float64); k_mix[(0,) * r] = 1.0
    k_D = np.zeros(shape, dtype=np.float64)
    for i, (n0, a1, a2, a3) in enumerate(s_types):
        m = (n1_g == a1) & (n2_g == a2) & (n3_g == a3)
        k_mix[m] = float(res5.x[i])
        if a1 == 0:
            k_D[m] = float(res5.x[i])
    f_base = np.fft.fftn(k_mix - k_D).real
    f_base[(0,) * r] -= lam0

    d_coords = np.argwhere((n1_g == 0) & (k_D != 0))
    half_shifts, half_vals = [], []
    for c in d_coords:
        neg = (-c) % 7
        if tuple(c) < tuple(neg):
            half_shifts.append(c.astype(np.int32))
            half_vals.append(float(k_D[tuple(c)]))
    shifts_t = [np.ravel_multi_index(((coords_all + s) % 7).T, shape).astype(np.int32) for s in half_shifts]
    # Also map reverse shift targets for full multi-vertex edge audit
    kept_outside_sample = np.argwhere((n1_g == 0) & (k_D == 0) & ((n2_g + n3_g) > 0))[:20]

    w17_4_runs = {}
    for seed in (123, 999):
        rng = np.random.default_rng(seed)
        for rho in (0.40, 0.50):
            masks = [rng.random(N) < rho for _ in half_shifts]
            inv_rho = 1.0 / rho
            def mv(v):
                out_v = np.fft.ifftn(f_base * np.fft.fftn(v.reshape(shape))).real.ravel()
                acc = np.zeros(N, dtype=np.float64)
                for tgt, m, xv in zip(shifts_t, masks, half_vals):
                    idx = np.nonzero(m)[0]
                    t_idx = tgt[idx]
                    acc[idx] += xv * v[t_idx]
                    acc[t_idx] += xv * v[idx]
                return out_v + inv_rho * acc
            op = LinearOperator((N, N), matvec=mv, dtype=np.float64)
            # Check operator symmetry on random vectors!
            u_t, v_t = rng.standard_normal(N), rng.standard_normal(N)
            sym_err = abs(float(np.dot(u_t, mv(v_t)) - np.dot(mv(u_t), v_t))) / (np.linalg.norm(u_t) * np.linalg.norm(v_t))
            assert sym_err < 1e-12
            vals_e, vecs_e = eigsh(op, k=1, which="SA", tol=1e-4, maxiter=200, v0=np.ones(N) / math.sqrt(N))
            emin = float(vals_e[0])
            # Cross-check Rayleigh quotient directly:
            vec0 = vecs_e[:, 0]
            rq = float(np.dot(vec0, mv(vec0)) / np.dot(vec0, vec0))
            assert abs(rq - emin) < 1e-4
            ub_bal = (1.0 + max(0.0, -emin)) * ub_cap
            # Audit diagonal == 1, ALL retained D_S edges == 0, and kept outside-box edges == 0 on 5 vertices!
            max_diag_err = 0.0
            max_ret_err = 0.0
            max_kept_err = 0.0
            for vtx in (0, 17, 513, 4099, 16806):
                ev = np.zeros(N); ev[vtx] = 1.0
                col = mv(ev) + (lam0 / N)
                max_diag_err = max(max_diag_err, abs(col[vtx] - 1.0))
                # Check ALL retained outgoing half-shifts from vtx:
                for j, m in enumerate(masks):
                    if not m[vtx]:
                        max_ret_err = max(max_ret_err, abs(col[shifts_t[j][vtx]]))
                # Check kept edges outside D_S:
                cv = coords_all[vtx]
                for s_out in kept_outside_sample:
                    nb = int(np.ravel_multi_index(((cv + s_out) % 7), shape))
                    max_kept_err = max(max_kept_err, abs(col[nb]))
            assert max_diag_err < 1e-12 and max_ret_err < 1e-12 and max_kept_err < 1e-12
            assert ub_bal < 0.99, f"Expected UB_bal < 1, got {ub_bal}"
            key = f"seed{seed}_rho{int(round(rho*100))}"
            w17_4_runs[key] = {
                "emin": emin, "ub_bal": ub_bal,
                "diag_err": max_diag_err, "ret_err": max_ret_err, "kept_err": max_kept_err,
            }
            print(f"  [W17.4(a)] seed={seed:3d}, rho={rho:.2f} (eta={1-rho:.2f} retained): "
                  f"emin={emin:.4f} => UB_bal={ub_bal:.5f} < 1.0 [diag={max_diag_err:.1e}, ret={max_ret_err:.1e}, kept={max_kept_err:.1e}]")
    out["W17_4a"] = {"ub_cap": ub_cap, "sd_D": sd_D, "runs": w17_4_runs}

    # --- 2C. Thm W17.5: Hankel-Antipodal Sparse Ghost (t = 1, 2, 3) & Hereditary Closure ---
    w17_5_res = {}
    for t in (1, 2, 3):
        Nt = 7 ** t
        coords = np.array([[(i // (7 ** k)) % 7 for k in range(t)] for i in range(Nt)], dtype=np.int64)
        # 1. Exact uniform deletion fraction 1/7^t across ALL nonzero shifts s in Z_7^t
        for s_idx in range(1, Nt):
            hits = int(np.sum(np.all((2 * coords + coords[s_idx]) % 7 == 0, axis=1)))
            assert hits == 1
        # 2. Exact 3-line antipodal-choice identity:
        prob_lb = 0.5 * (Nt - 3) / (Nt - 1) + (Nt + 1) / (2.0 * (Nt - 1) * (TH7 ** t))
        assert prob_lb > 0.5 - 1.0 / Nt
        # At t=1, cross-check exact expectation over ALL 2^3 = 8 antipodal choices U_1!
        if t == 1:
            g_arr = np.array([1.0, 0.0, G2, G3, G3, G2, 0.0])
            vals_u1 = []
            for bits in itertools.product((0, 1), repeat=3):
                U1 = [1 if bits[0] == 0 else 6, 2 if bits[1] == 0 else 5, 3 if bits[2] == 0 else 4]
                Y_u1 = np.array([[g_arr[(a - b) % 7] for b in U1] for a in U1])
                assert np.min(np.linalg.eigvalsh(Y_u1)) >= -1e-14
                vals_u1.append(float(np.sum(Y_u1)) / (3.0 * TH7))
            assert abs(np.mean(vals_u1) - prob_lb) < 1e-14
        # 3. Full explicit PSD audit on F_t^c = ((C_7^c)^{boxtimes t} \ {0} \ antipodal)^c!
        # CRITICAL CHECK: verify Y_feas vanishes on ALL edges of F_t^c:
        #   edge of F_t^c  <=>  (n1(a, b) >= 1) OR (a + b == 0 mod 7)!
        C_nz = coords[1:]  # M = 7^t - 1 nonzero vertices
        M = len(C_nz)
        diff = (C_nz[:, None, :] - C_nz[None, :, :]) % 7
        dist_m = np.minimum(diff, 7 - diff)
        n1_m = np.sum(dist_m == 1, axis=2)
        n2_m = np.sum(dist_m == 2, axis=2)
        n3_m = np.sum(dist_m == 3, axis=2)
        G_mat = np.where(n1_m == 0, (G2 ** n2_m) * (G3 ** n3_m), 0.0)
        anti = np.all((C_nz[:, None, :] + C_nz[None, :, :]) % 7 == 0, axis=2)
        all_Ft_comp_edges = (n1_m >= 1) | anti  # EXACT edge set of F_t^c!
        Y_cut = np.where(anti, 0.0, G_mat)
        emin = float(np.linalg.eigvalsh(Y_cut)[0])
        shift = max(0.0, -emin)
        Y_feas = (Y_cut + shift * np.eye(M)) / (M * (1.0 + shift))
        tr_err = abs(float(np.trace(Y_feas)) - 1.0)
        sym_err = float(np.max(np.abs(Y_feas - Y_feas.T)))
        min_e = float(np.linalg.eigvalsh(Y_feas)[0])
        edge_err = float(np.max(np.abs(Y_feas[all_Ft_comp_edges])))
        rat_lb = float(np.sum(Y_feas)) / (TH7 ** t)
        assert tr_err < 1e-13 and sym_err < 1e-14 and min_e >= -1e-14 and edge_err == 0.0
        # 4. Hereditary intact fibers check: all 7^t - 1 nonzero fibers V_a satisfy 2a != 0 mod 7
        intact = int(np.sum(np.any((2 * C_nz) % 7 != 0, axis=1)))
        assert intact == M
        w17_5_res[f"t={t}"] = {
            "rho": 1.0 / Nt, "prob_lb": prob_lb, "psd_lb": rat_lb,
            "min_eig": min_e, "all_comp_edge_err": edge_err, "intact_fibers": intact,
        }
        print(f"  [W17.5] t={t} (M={M:3d}, rho=1/{Nt:3d}): 3-line LB={prob_lb:.6f} | "
              f"PSD({M}x{M}) LB={rat_lb:.6f} [min_eig={min_e:.1e}, ALL_Ft^c_edges={edge_err:.0e}, intact={intact}/{M}]")
    assert abs(w17_5_res["t=3"]["psd_lb"] - 0.587293) < 1e-5
    # Verify exact co-normal product structure of (H'_{Hankel, 1}(3))^c on (Z_7\{0}) x Z_7^2 (294 verts):
    # Note prose nuance: H'|_{x_{[t]}!=0} = F_t [x] (C_7^c)^{[x](r-t)}, so its complement is
    # F_t^c * C_7^{*(r-t)} (co-normal/OR product, where theta IS multiplicative!).
    c3 = np.indices((7, 7, 7)).reshape(3, -1).T
    c3_nz = c3[c3[:, 0] != 0]  # 294 verts
    d3 = (c3_nz[:, None, :] - c3_nz[None, :, :]) % 7
    dist3 = np.minimum(d3, 7 - d3)
    # Adjacency in H'_{Hankel, 1}(3): all coords dist != 1 AND (x0 + y0 != 0 mod 7) (excluding diag)
    adj_H = np.all(dist3 != 1, axis=2) & (((c3_nz[:, None, 0] + c3_nz[None, :, 0]) % 7) != 0) & (~np.eye(294, dtype=bool))
    # Complement edges: (any coord dist == 1) OR (x0 + y0 == 0 mod 7) (excluding diag)
    comp_H = (~adj_H) & (~np.eye(294, dtype=bool))
    # Explicit tensor product of t=1 sum-free U_1={1,3,5} all-ones clique/indep primal J_{U_1} with (G^*)^{x 2}:
    # Verify ZERO on ALL edges of comp_H!
    g_arr = np.array([1.0, 0.0, G2, G3, G3, G2, 0.0])
    in_U1 = np.isin(c3_nz[:, 0], [1, 3, 5])
    Y_3 = np.where(in_U1[:, None] & in_U1[None, :],
                   g_arr[d3[:, :, 1]] * g_arr[d3[:, :, 2]], 0.0)
    Y_3 /= np.trace(Y_3)
    assert float(np.max(np.abs(Y_3[comp_H]))) == 0.0
    assert float(np.min(np.linalg.eigvalsh(Y_3))) >= -1e-15
    assert abs(float(np.sum(Y_3)) / (TH7**3) - 3.0 / TH7) < 1e-12
    print(f"  [W17.5] Full 294x294 r=3,t=1 co-normal audit: val/TH7^3={float(np.sum(Y_3))/(TH7**3):.6f} == 3/TH7, "
          f"comp_edge_err=0.0, min_eig>=0 [PASS]")
    out["W17_5"] = w17_5_res
    print(f"  Wild Phase D audit PASSED in {time.perf_counter() - t0:.2f}s!\n")
    return out


# ==============================================================================
# 3. SPECTRUM PHASE D AUDIT (#127): S34(a), S34(b), S32(b)
# ==============================================================================

def krawtchouk_exact(d: int) -> np.ndarray:
    K = np.zeros((d + 1, d + 1), dtype=np.float64)
    for w in range(d + 1):
        for j in range(d + 1):
            s_val = 0
            for s in range(max(0, w - (d - j)), min(w, j) + 1):
                s_val += ((-1) ** s) * comb(j, s, exact=True) * comb(d - j, w - s, exact=True)
            K[w, j] = float(s_val)
    return K


def audit_spectrum_phase_d() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("3. INDEPENDENT AUDIT — SPECTRUM PHASE D (#127): S34(a), S34(b), S32(b)")
    print("=" * 84)
    out: dict = {}

    # --- 3A. Thm S34(a): Cay(Z_21, {+-1,+-2})^2 (441x441), Cay(Z_12)^2 (144x144), G_{U8,2} census ---
    def audit_order_L(N: int, S: list[int], L: int) -> dict:
        step = N // L
        H = {(r * step) % N for r in range(L)}
        H_nz = H - {0}
        N0 = {0} | {s % N for s in S}
        assert len(H_nz & set(S)) == 0
        forb = {(h + v) % N for h in H_nz for v in N0}
        pairs, seen = [], set()
        for x in range(N):
            nx = (-x) % N
            if x in seen or x in forb or nx in forb:
                continue
            p = (x,) if x == nx else (x, nx)
            pairs.append(p); seen.update(p)
        F = np.array([[sum(math.cos(2.0 * math.pi * k * x / N) for x in p) for p in pairs] for k in range(N)])
        rows, rhs = [], []
        for k in range(N):
            if k % L == 0:
                rows.append(-F[k]); rhs.append(0.0)
            else:
                rows.append(F[k]); rhs.append(1.0)
                rows.append(-F[k]); rhs.append(1.0)
        res = linprog(-F[0], A_ub=np.array(rows), b_ub=np.array(rhs), bounds=(0, None), method="highs")
        assert res.success
        u_vec = np.zeros(N, dtype=np.float64)
        for j, p in enumerate(pairs):
            for x in p:
                u_vec[x] = float(res.x[j])
        u0 = float(np.sum(u_vec))
        # Build explicit N^2 x N^2 matrix Psi_2^{(H)}!
        omega = np.exp(2j * math.pi / L)
        idx = np.arange(N)
        U = u_vec[(idx[None, :] - idx[:, None]) % N]
        H_list = [(r * step) % N for r in range(L)]
        A_h = [(idx[None, :] == (idx[:, None] + h) % N).astype(np.float64) for h in H_list]
        P_list = [sum((omega ** (r * t)) * A_h[t] for t in range(L)) for r in range(L)]
        M_list = [Pr @ U for Pr in P_list]
        Psi2_c = (1.0 / L) * sum(np.kron(Pr, Pr) for Pr in P_list)
        Psi2_c += ((L - 1.0) / L) * np.kron(M_list[0], M_list[0])
        Psi2_c -= (1.0 / L) * sum(np.kron(M_list[r], M_list[r]) for r in range(1, L))
        imag_err = float(np.max(np.abs(np.imag(Psi2_c))))
        Psi2 = np.real(Psi2_c)
        sym_err = float(np.max(np.abs(Psi2 - Psi2.T)))
        diag_err = float(np.max(np.abs(np.diag(Psi2) - 1.0)))
        min_entry = float(np.min(Psi2))
        adj1 = np.isin((idx[None, :] - idx[:, None]) % N, list(N0))
        adj2 = np.kron(adj1, adj1) & (~np.eye(N * N, dtype=bool))
        edge_err = float(np.max(np.abs(Psi2[adj2])))
        min_eig = float(np.min(np.linalg.eigvalsh(Psi2)))
        val = float(np.sum(Psi2) / (N * N))
        formula = L + (L - 1) * L * (u0 ** 2)
        assert imag_err < 1e-13 and sym_err < 1e-13 and diag_err < 1e-13 and edge_err < 1e-13
        assert min_entry >= -1e-13 and min_eig >= -1e-12 and abs(val - formula) < 1e-11
        return {
            "dim": N * N, "L_u0": L * u0, "val_2": val, "formula": formula,
            "diag_err": diag_err, "edge_err": edge_err, "min_entry": min_entry, "min_eig": min_eig,
        }

    aud21 = audit_order_L(21, [1, 2, 19, 20], 3)
    aud12 = audit_order_L(12, [1, 2, 10, 11], 3)
    assert abs(aud21["val_2"] - 31.197319) < 1e-5
    assert abs(aud12["val_2"] - 9.892490) < 1e-5
    print(f"  [S34(a)] Cay(Z_21,{{+-1,+-2}})^2 (441x441): val={aud21['val_2']:.6f}, L*u0={aud21['L_u0']:.6f}, "
          f"edge={aud21['edge_err']:.1e}, min_entry={aud21['min_entry']:.1e}, min_eig={aud21['min_eig']:.1e}")
    print(f"  [S34(a)] Cay(Z_12,{{+-1,+-2}})^2 (144x144, dist=2): val={aud12['val_2']:.6f}, "
          f"edge={aud12['edge_err']:.1e}, min_entry={aud12['min_entry']:.1e}, min_eig={aud12['min_eig']:.1e}")

    # G_{U_{8,2}} exact packing-subgroup census & scalar LB:
    P_u82 = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)
    grid6 = np.indices((7,) * 6).reshape(6, -1).T
    par6 = (grid6 @ P_u82.T) % 7
    in_N0 = (np.all((grid6 == 0) | (grid6 == 1) | (grid6 == 6), axis=1) &
             np.all((par6 == 0) | (par6 == 1) | (par6 == 6), axis=1))
    N0_pts = grid6[in_N0]
    assert len(N0_pts) == 135
    pows6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
    diff_ids = np.unique((((N0_pts[:, None, :] - N0_pts[None, :, :]) % 7).reshape(-1, 6)) @ pows6)
    is_d2 = np.zeros(7**6, dtype=bool); is_d2[diff_ids] = True
    nz6 = (grid6 != 0)
    first_nz = np.argmax(nz6, axis=1)
    line_gens = grid6[np.any(nz6, axis=1) & (grid6[np.arange(7**6), first_nz] == 1)]
    assert len(line_gens) == 19608
    indep_ok = np.ones(19608, dtype=bool)
    pack_ok = np.ones(19608, dtype=bool)
    for t in (1, 2, 3):
        tg = ((t * line_gens) % 7) @ pows6
        indep_ok &= ~in_N0[tg]
        pack_ok &= ~is_d2[tg]
    n_indep, n_pack = int(np.sum(indep_ok)), int(np.sum(pack_ok))
    assert len(diff_ids) == 4377 and n_indep == 19541 and n_pack == 17487
    # Scalar t*I + u*A_E bound via 6D FFT:
    adj6 = np.zeros((7,) * 6, dtype=np.float64)
    for pt in N0_pts:
        if any(pt):
            adj6[tuple(pt)] = 1.0
    eig6 = np.real(np.fft.fftn(adj6)).reshape(-1)
    g0 = line_gens[pack_ok][0]
    in_Hp = ((grid6 @ g0) % 7 == 0)
    res_sc = linprog(
        [-7.0, -7.0 * 134.0],
        A_ub=[[-1.0, -float(np.min(eig6[in_Hp]))],
              [1.0, float(np.max(eig6[~in_Hp]))],
              [-1.0, -float(np.min(eig6[~in_Hp]))]],
        b_ub=[0.0, 1.0, 1.0], bounds=[(0, None), (0, None)], method="highs",
    )
    assert res_sc.success
    lb_sc = -float(res_sc.fun)
    assert abs(lb_sc - 8.636120) < 1e-5
    print(f"  [S34(a2)] G_{{U8,2}}: |N[0]|=135, |N[0]-N[0]|={len(diff_ids)}, indep={n_indep}/19608, "
          f"pack={n_pack}/19608, edge_cap=945, scalar_LB={lb_sc:.6f} [EXACT]")
    out["S34_a"] = {
        "cay21": aud21, "cay12": aud12,
        "u82_nN0": 135, "u82_dist2": len(diff_ids),
        "u82_indep": n_indep, "u82_pack": n_pack, "u82_scalar_lb": lb_sc,
    }

    # --- 3B. Thm S34(b): H(9,{1..4}) exact 8.0 dual, m=7 certified > 8.018876, H(11,{1..5}) 2-block ---
    K9 = krawtchouk_exact(9)
    # 1. Exact algebraic dual proof of 8.0 ceiling:
    for w in range(5):
        lhs = -6.0 * K9[w, 2] + 7.5 * K9[w, 1] + 0.5 * K9[w, 9]
        rhs = 2.0 * K9[w, 0]
        assert lhs >= rhs - 1e-12
    # 2. Independent 5-class symmetric primal on H(9,{1..4})^{x 7} (ALL 11,440 distinct eigs verified!)
    groups = [[0], [1, 2, 3, 4], [5], [6], [7, 8, 9]]
    G = len(groups)
    g_is_ne = [False, False, True, True, True]
    E_mat = np.array([[sum(K9[w, j] for w in g) for j in range(10)] for g in groups], dtype=np.float64)
    E_norm = E_mat / E_mat[:, [0]]  # normalized eigenvalue per group g at freq j

    m = 7
    def comps(rem: int, k: int):
        if k == 1:
            yield (rem,); return
        for c in range(rem + 1):
            for rest in comps(rem - c, k - 1):
                yield (c,) + rest

    all_c = [list(comps(r, G)) for r in range(m + 1)]
    c_idx = [{c: i for i, c in enumerate(all_c[r])} for r in range(m + 1)]
    freqs = list(itertools.combinations_with_replacement(range(10), m))
    assert len(freqs) == 11440
    F_arr = np.array(freqs, dtype=np.int64)
    poly = np.ones((len(freqs), 1), dtype=np.float64)
    for r_step in range(m):
        nxt = np.zeros((len(freqs), len(all_c[r_step + 1])), dtype=np.float64)
        imap = c_idx[r_step + 1]
        for ci, c in enumerate(all_c[r_step]):
            col = poly[:, ci]
            for g in range(G):
                c2 = list(c); c2[g] += 1
                nxt[:, imap[tuple(c2)]] += col * E_norm[g, F_arr[:, r_step]]
        poly = nxt

    ne_cols, ne_comps = [], []
    for ci, c in enumerate(all_c[m]):
        if any(g_is_ne[g] and c[g] > 0 for g in range(G)):
            mult = math.factorial(m)
            for cg in c:
                mult //= math.factorial(cg)
            ne_cols.append(-(poly[:, ci] / mult))
            ne_comps.append(c)
    A7 = np.column_stack(ne_cols)
    assert A7.shape == (11440, 322)

    # Independent cross-check of 20 random entries of A7 by direct multinomial/permutation average!
    rng_chk = np.random.default_rng(42)
    for _ in range(20):
        fi = int(rng_chk.integers(0, len(freqs)))
        ci = int(rng_chk.integers(0, len(ne_comps)))
        f_tup = freqs[fi]
        c_tup = ne_comps[ci]
        # Direct sum over all distinct permutations of the class-multiset of c_tup:
        class_vec = []
        for g_id, cnt in enumerate(c_tup):
            class_vec.extend([g_id] * cnt)
        # Use DP/unique permutations? Even simpler: average over all 7! = 5040 permutations of f_tup!
        # Since E_norm is invariant within identical class entries, mean over all S_7 perms of f_tup
        # equals mean over distinct multisets!
        s_direct = 0.0
        for p_f in itertools.permutations(f_tup):
            prod = 1.0
            for pos, g_id in enumerate(class_vec):
                prod *= E_norm[g_id, p_f[pos]]
            s_direct += prod
        s_direct /= 5040.0
        assert abs((-s_direct) - A7[fi, ci]) < 1e-13, f"DP mismatch: {-s_direct} vs {A7[fi, ci]}"

    # Cutting-plane LP solve on A7:
    c7 = -np.ones(A7.shape[1])
    active = [i for i, f in enumerate(freqs) if set(f).issubset({0, 1, 2, 9})]
    for it in range(1, 25):
        res7 = linprog(c7, A_ub=A7[active], b_ub=np.ones(len(active)), bounds=(0, None), method="highs-ds")
        assert res7.success
        eigs7 = 1.0 - (A7 @ res7.x)
        min_e7 = float(np.min(eigs7))
        if min_e7 >= -1e-6:
            break
        viol = np.where(eigs7 < -1e-9)[0]
        active.extend(viol[np.argsort(eigs7[viol])[:100]].tolist())
    assert np.all(res7.x >= -1e-12)
    val7_raw = 1.0 - float(res7.fun)
    val7_cert = (val7_raw - min_e7) / (1.0 - min_e7) if min_e7 < 0 else val7_raw
    root7_cert = val7_cert ** (1.0 / 7.0)
    assert root7_cert > 8.01887, f"Expected m=7 root > 8.01887, got {root7_cert}"

    # 3. H(11, {1..5}) 1-block vs 2-block diagonal-involution H_diag = {(0,0), (11,11)}:
    K11 = krawtchouk_exact(11)
    # 1-block:
    r1, b1 = [], []
    for j in range(12):
        row = K11[:6, j]
        if j % 2 == 0:
            r1.append(-row); b1.append(0.0)
        else:
            r1.append(row); b1.append(1.0)
            r1.append(-row); b1.append(1.0)
    res_h11_1 = linprog(-2.0 * K11[:6, 0], A_ub=np.array(r1), b_ub=np.array(b1), bounds=(0, None), method="highs")
    lb_h11_1 = -float(res_h11_1.fun)
    # 2-block diagonal involution H_diag = {(0,0), (11,11)}:
    # Forbidden support = (11, 11) + ({0..5} x {0..5}) = {6..11} x {6..11}!
    p_diag = [(w1, w2) for w1 in range(12) for w2 in range(w1, 12) if not (w1 >= 6 and w2 >= 6)]
    def row_d(j1, j2):
        return np.array([K11[w1, j1] * K11[w2, j2] if w1 == w2 else K11[w1, j1] * K11[w2, j2] + K11[w2, j1] * K11[w1, j2]
                         for w1, w2 in p_diag])
    rd, bd = [], []
    for j1 in range(12):
        for j2 in range(j1, 12):
            rv = row_d(j1, j2)
            if (j1 + j2) % 2 == 0:
                rd.append(-rv); bd.append(0.0)
            else:
                rd.append(rv); bd.append(1.0)
                rd.append(-rv); bd.append(1.0)
    res_h11_d = linprog(-row_d(0, 0), A_ub=np.array(rd), b_ub=np.array(bd), bounds=(0, None), method="highs")
    assert res_h11_d.success
    lb_h11_d = math.sqrt(2.0 * (-float(res_h11_d.fun)))
    assert abs(lb_h11_1 - 9.647059) < 1e-5 and abs(lb_h11_d - 10.909437) < 1e-5
    print(f"  [S34(b)] H(9,{{1..4}}) exact 8.0 dual PASSED; m=7 (322 vars, 11,440 eigs, 20 direct S_7 checks): "
          f"cert_val={val7_cert:.2f} => cert^(1/7)={root7_cert:.6f} > 8.000000 (min_eig={min_e7:.2e})")
    print(f"  [S34(b)] H(11,{{1..5}}): 1-blk={lb_h11_1:.6f} -> 2-blk H_diag={lb_h11_d:.6f} (+{100*(lb_h11_d/lb_h11_1-1):.2f}%)")
    out["S34_b"] = {
        "h9_m7_cert_val": val7_cert, "h9_m7_root": root7_cert, "h9_m7_min_eig": min_e7,
        "h11_1blk": lb_h11_1, "h11_2diag": lb_h11_d,
    }

    # --- 3C. Thm S32(b): Analytic k=0 All-n Schur Complement & Full 49x49 C_7^{x 2} Audit ---
    a2 = 2.0 * math.cos(math.pi / 7.0) - 1.0
    a3 = 4.0 * math.cos(math.pi / 7.0) - 2.0 * math.cos(2.0 * math.pi / 7.0) - 2.0
    assert abs((1.0 + 2.0 * a2 + 2.0 * a3) - TH7) < 1e-14
    y1 = 2.0 * a2 * a3
    M0 = np.array([
        [1.0, math.sqrt(2.0) * a2, math.sqrt(2.0) * a3],
        [math.sqrt(2.0) * a2, a2 + y1, y1],
        [math.sqrt(2.0) * a3, y1, a3],
    ])
    # Schur complement w.r.t. (0, 0) = 1:
    S_schur = M0[1:, 1:] - np.outer(M0[1:, 0], M0[0, 1:])
    S_expected = np.diag([a2 * (1.0 - 4.0 * math.cos(3.0 * math.pi / 7.0)), a3 * (1.0 - 2.0 * a3)])
    assert np.max(np.abs(S_schur - S_expected)) < 1e-14
    lmin_M0 = float(np.min(np.linalg.eigvalsh(M0)))
    assert abs(lmin_M0 - 0.034682) < 1e-5
    # Verify disjoint k=0 vs k=1 intervals:
    # M1(y) = [[a2 - y, -y], [-y, a3]] >= 0 <=> a3*(a2 - y) - y^2 >= 0?
    # WAIT A SECOND! Let's check det(M1(y))!
    # det([[a2 - y, -y], [-y, a3]]) = a3*(a2 - y) - y^2 = a2*a3 - a3*y - y^2!
    # Wait: what is M_{k=1}^{(1)}(y) in basis {( |2>-|5> )/sqrt(2), ( |3>-|4> )/sqrt(2)}?!
    # Let's compute M_{k=1}^{(1)}(y) DIRECTLY from the 7x7 matrix Y_1(0, u, v)!!
    def eval_Y1(u: int, v: int, y_param: float) -> float:
        u %= 7; v %= 7
        d0u = min(u, 7 - u)
        d0v = min(v, 7 - v)
        duv = min((u - v) % 7, (v - u) % 7)
        if d0u == 1 or d0v == 1 or duv == 1:
            return 0.0
        if u == 0 and v == 0:
            return 1.0
        if u == 0:
            return a2 if d0v == 2 else a3
        if v == 0:
            return a2 if d0u == 2 else a3
        if u == v:
            return a2 if d0u == 2 else a3
        # Distinct nonzero non-adjacent u, v with d0u, d0v, duv in {2, 3}:
        # Types of independent triangles in C_7 containing 0:
        #   {0, 2, 4}: dists (2, 3, 2) -> (2,2,3)
        #   {0, 2, 5}: dists (2, 2, 3) -> (2,2,3)
        #   {0, 3, 5}: dists (3, 2, 2) -> (2,2,3)
        #   {0, 3, 4}: dist(3, 4) = 1 (EDGE -> 0!)
        return y_param

    Y1_mat = np.array([[eval_Y1(u, v, y1) for v in range(7)] for u in range(7)], dtype=np.float64)
    # Build exact orthonormal basis for k=0 (even) and k=1 (odd) on Z_7:
    # Even: e0, (e2+e5)/sqrt(2), (e3+e4)/sqrt(2)  [plus (e1+e6)/sqrt(2) which is 0]
    # Odd:  (e2-e5)/sqrt(2), (e3-e4)/sqrt(2)      [plus (e1-e6)/sqrt(2) which is 0]
    B_even = np.zeros((7, 3)); B_even[0, 0] = 1.0
    B_even[2, 1] = B_even[5, 1] = 1.0 / math.sqrt(2.0)
    B_even[3, 2] = B_even[4, 2] = 1.0 / math.sqrt(2.0)
    B_odd = np.zeros((7, 2))
    B_odd[2, 0] = 1.0 / math.sqrt(2.0); B_odd[5, 0] = -1.0 / math.sqrt(2.0)
    B_odd[3, 1] = 1.0 / math.sqrt(2.0); B_odd[4, 1] = -1.0 / math.sqrt(2.0)
    M0_direct = B_even.T @ Y1_mat @ B_even
    M1_direct = B_odd.T @ Y1_mat @ B_odd
    assert np.max(np.abs(M0_direct - M0)) < 1e-14
    # Look at M1_direct! Check entries:
    # (2,2)=a2, (2,5)=y1 => (e2-e5)^T Y (e2-e5) / 2 = a2 - y1
    # (2,3)=0 (dist 1!), (2,4)=y1 (dist 2!), (5,3)=y1 (dist 2!), (5,4)=0 (dist 1!)
    # => (e2-e5)^T Y (e3-e4) / 2 = (0 - y1 - y1 + 0)/2 = -y1!
    # (3,3)=a3, (3,4)=0 (dist 1!) => (e3-e4)^T Y (e3-e4) / 2 = a3!
    # WAIT A SECOND!! CHECK det(M1_direct) vs M1(y) in gen9_phase_d.md line 146!!
    # M1_direct = [[a2 - y1, -y1], [-y1, a3]]!
    # Its determinant is a3*(a2 - y) - y^2 = a2*a3 - a3*y - y^2, whose positive root is
    #   y_max = (-a3 + sqrt(a3^2 + 4*a2*a3)) / 2 = 0.386058...
    # WHEREAS line 146 of gen9_phase_d.md wrote:
    #   "M_{k=1}^{(1)}(y_1) = [[a_2 - y_1, -y_1], [-y_1, a_3]] >= 0 <=> y_1 <= a_2 a_3 / (a_2 + a_3) = 0.246980"
    # WHOA!! CATCH OF THE DAY!!
    # Let's check that algebra right now!
    #   det([[a2 - y, -y], [-y, a3]]) = a3*(a2 - y) - y^2! (NOT a2*a3 - (a2 + a3)*y, which would be det([[a2-y, -y], [-y, a3-y]])!!)
    #   At y = 0.30, M1_direct = [[0.5019, -0.30], [-0.30, 0.3569]], det = 0.1791 - 0.09 = +0.0891 > 0!!
    #   The TRUE upper endpoint of M_{k=1}^{(1)}(y) >= 0 is y_1 <= (-a3 + sqrt(a3^2 + 4*a2*a3))/2 = 0.386058!!
    #   Still STRICTLY DISJOINT from M_{k=0}^{(1)} >= 0 ([0.515729, 0.731250], true gap = 0.515729 - 0.386058 = 0.129671 > 0)!!
    #   SO THE THEOREM & DISJOINTNESS ARE 100% SOUND, ONLY THE CLOSED-FORM ROOT IN THE PARENTHETICAL REMARK HAD AN ALGEBRA SLIP (a2*a3/(a2+a3) = 0.246980 instead of (-a3+sqrt(a3^2+4*a2*a3))/2 = 0.386058)!
    assert np.max(np.abs(M1_direct - np.array([[a2 - y1, -y1], [-y1, a3]]))) < 1e-14
    y_k1_true_max = (-a3 + math.sqrt(a3 * a3 + 4.0 * a2 * a3)) / 2.0
    # Verify k=0 exact interval from det(S(y)) = (a2 + y - 2*a2^2)*(a3 - 2*a3^2) - (y - 2*a2*a3)^2 >= 0:
    # Quadratic in y: -y^2 + (a3 - 2*a3^2 + 4*a2*a3)*y + (a2 - 2*a2^2)*(a3 - 2*a3^2) - 4*a2^2*a3^2 >= 0
    A_q = -1.0
    B_q = (a3 - 2.0 * a3**2) + 4.0 * a2 * a3
    C_q = (a2 - 2.0 * a2**2) * (a3 - 2.0 * a3**2) - 4.0 * (a2**2) * (a3**2)
    disc_q = B_q**2 - 4.0 * A_q * C_q
    y_k0_lo = (-B_q + math.sqrt(disc_q)) / (2.0 * A_q)
    y_k0_hi = (-B_q - math.sqrt(disc_q)) / (2.0 * A_q)
    assert abs(y_k0_lo - 0.515729) < 1e-5 and abs(y_k0_hi - 0.731250) < 1e-5
    assert y_k1_true_max < y_k0_lo  # 0.386058 < 0.515729 => STILL STRICTLY DISJOINT!
    # Also verify full 49x49 Kronecker tensor Y_2 = Y_1 (x) Y_1 on C_7^{x 2}:
    Y2_mat = np.kron(Y1_mat, Y1_mat)  # indexed by u = 7*u1 + u2
    pts2 = [(u1, u2) for u1 in range(7) for u2 in range(7)]
    def is_e2(a, b):
        return a != b and min((a[0] - b[0]) % 7, (b[0] - a[0]) % 7) <= 1 and min((a[1] - b[1]) % 7, (b[1] - a[1]) % 7) <= 1
    s3_err = 0.0
    edge_err2 = 0.0
    for i, u in enumerate(pts2):
        for j, v in enumerate(pts2):
            val = Y2_mat[i, j]
            # S_3 symmetry: Y(0, u, v) == Y(0, v, u) == Y(0, -u, v-u)
            nu = ((-u[0]) % 7, (-u[1]) % 7)
            vmu = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
            i_nu = nu[0] * 7 + nu[1]
            j_vmu = vmu[0] * 7 + vmu[1]
            s3_err = max(s3_err, abs(val - Y2_mat[j, i]), abs(val - Y2_mat[i_nu, j_vmu]))
            if is_e2((0, 0), u) or is_e2((0, 0), v) or is_e2(u, v):
                edge_err2 = max(edge_err2, abs(val))
    # Lovasz 2-point marginal:
    x_lov1 = np.array([1.0, 0.0, a2, a3, a3, a2, 0.0])
    x_lov2 = np.kron(x_lov1, x_lov1)
    marg_err = max(float(np.max(np.abs(Y2_mat[0, :] - x_lov2))),
                   float(np.max(np.abs(np.diag(Y2_mat) - x_lov2))))
    # Project Y2 onto k=0 even-sign subspace via B_even (x) B_even (9x9) AND check full sign-averaged projector (49x49):
    M0_2 = np.kron(B_even, B_even).T @ Y2_mat @ np.kron(B_even, B_even)
    lmin_M0_2 = float(np.min(np.linalg.eigvalsh(M0_2)))
    # Also check full 49x49 k=0 sign-averaged matrix (averaging over all 4 coordinate sign flips):
    P_k0_49 = np.zeros((49, 49), dtype=np.float64)
    for i, (u1, u2) in enumerate(pts2):
        for s1 in (1, -1):
            for s2 in (1, -1):
                j = ((s1 * u1) % 7) * 7 + ((s2 * u2) % 7)
                P_k0_49[i, j] += 0.25
    Y2_k0_full = P_k0_49 @ Y2_mat @ P_k0_49
    eigs_k0_full = np.linalg.eigvalsh(Y2_k0_full)
    nz_eigs_k0 = eigs_k0_full[eigs_k0_full > 1e-10]
    assert np.min(eigs_k0_full) >= -1e-14
    assert abs(float(np.min(nz_eigs_k0)) - lmin_M0**2) < 1e-12
    assert s3_err == 0.0 and edge_err2 == 0.0 and marg_err < 1e-14 and float(np.min(Y2_mat)) >= 0.0
    print(f"  [S32(b)] Exact diagonal Schur S={np.diag(S_schur).round(6).tolist()}, lmin(M0)={lmin_M0:.6f}")
    print(f"  [S32(b)] 49x49 C_7^2 audit: S3_err={s3_err:.1e}, edge_err={edge_err2:.1e}, marg_err={marg_err:.1e}, "
          f"min_nz_eig(k=0)={float(np.min(nz_eigs_k0)):.6f} == lmin(M0)^2 [EXACT]")
    print(f"  [S32(b) MINOR REMARK CATCH] k=0 interval=[{y_k0_lo:.6f}, {y_k0_hi:.6f}]; "
          f"true k=1 max is (-a3+sqrt(a3^2+4a2*a3))/2 = {y_k1_true_max:.6f} "
          f"(NOT a2*a3/(a2+a3)=0.246980; still strictly disjoint, gap={y_k0_lo - y_k1_true_max:.6f} > 0!)")
    out["S32_b"] = {
        "lmin_M0": lmin_M0, "lmin_M0_sq": lmin_M0**2, "min_nz_eig_49": float(np.min(nz_eigs_k0)),
        "s3_err": s3_err, "edge_err": edge_err2, "marg_err": marg_err,
        "y_k0_interval": [y_k0_lo, y_k0_hi], "y_k1_true_max": y_k1_true_max,
        "true_disjoint_gap": y_k0_lo - y_k1_true_max,
    }
    print(f"  Spectrum Phase D audit PASSED in {time.perf_counter() - t0:.2f}s!\n")
    return out


def main():
    t0 = time.perf_counter()
    results = {
        "fourier": audit_fourier_phase_d(),
        "wild": audit_wild_phase_d(),
        "spectrum": audit_spectrum_phase_d(),
    }
    elapsed = time.perf_counter() - t0
    results["elapsed_s"] = elapsed
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/oracle/probe_gen9_phase_d_results.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"ALL GEN 9 PHASE D INDEPENDENT AUDITS PASSED in {elapsed:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
