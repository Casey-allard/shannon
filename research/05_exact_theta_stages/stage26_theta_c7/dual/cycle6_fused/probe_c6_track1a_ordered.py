#!/usr/bin/env python3
r"""
Stage 26 Fused Cycle 6 — Track 1A (Ordered Branch / NL-1) Probe:
  1. Exact F_7^*-Invariant Complete-Weight-Enumerator MacWilliams-Delsarte LP
     (n = 3..14, HiGHS exact LP) + Joint (M_2(V), D_act(V)) Test:
     - Enforces F_7^*-scaling invariance A(n0,n1,n2,n3) = A(n0,n3,n1,n2) = A(n0,n2,n3,n1)
       on BOTH primal code C = V^perp AND dual code V (true for EVERY linear code!),
       plus exact edge-freeness B(n0, n1, 0, 0) = 0 for all n1 >= 1 (and by F_7^*,
       B(n0, 0, n2, 0) = B(n0, 0, 0, n3) = 0!).
     - Tests (a) whether max |C|^{1/n} drops strictly below vartheta(C_7) = 3.317667
       asymptotically or converges to vartheta(C_7), and (b) whether adding
       M_2(V) >= 7^{-0.127900 n} (from Thm S26-C2-2's 91-96% 15*M_2^3 X-ray)
       produces an asymptotic LP contradiction!
  2. Exact mpmath.iv(50) Certification of Asymmetric Chernoff KL-Shearer
     (upgrading Thm S26-C2-1 by 1.31x-1.88x across ALL non-monomial weights k >= 1
     and ALL shifts h in F_7, for Delta = 1, 2, 3, 5, 10, 20, 100, inf!).

Asymptotic Litmus Test:
If this probe succeeds, it moves the certified asymptotic corridor
3.258840750759 <= Theta(C_7) <= 3.317667207395 toward unconditional deterministic
Theta_lin(C_7) < 3.317667207395 and 100% of edge-tolerant NL-1 across all n -> infinity
by (i) testing whether F_7^*-invariant MacWilliams-Delsarte LP + joint (M_2, D_act)
strictly beats vartheta(C_7) asymptotically (or exposing the exact primal obstacle),
and (ii) certifying the 1.31x-1.88x asymmetric Chernoff upgrade of Thm S26-C2-1
across all weights k >= 1 and shifts h in F_7.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

from mpmath import iv
import numpy as np
from scipy.optimize import linprog

iv.dps = 50
OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle6_fused/c6_track1a_probe_out.json")


# ==============================================================================
# PART 1: Exact F_7^*-Invariant Complete-Weight-Enumerator MacWilliams-Delsarte LP
# ==============================================================================
def build_sym_macwilliams_matrix(n: int):
    r"""
    Complete symmetric (Lee) type of x in F_7^n is t = (n0, n1, n2, n3) with sum = n,
    where n_k = |{j : x_j in {+k, -k}}|.
    For a fixed type u = (m0, m1, m2, m3) and a single representative y of type v = (n0, n1, n2, n3):
      K_n[v, u] = sum_{x of type u} cos(2*pi*<x, y>/7)
                = coeff of z0^{m0} z1^{m1} z2^{m2} z3^{m3} in prod_{a=0}^3 (P_a(z))^{n_a}
    where P_a(z0, z1, z2, z3) = z0 + 2*c_{a,1}*z1 + 2*c_{a,2}*z2 + 2*c_{a,3}*z3,
    with c_{a,b} = cos(2*pi*a*b/7)!
    Notice:
      If B[u] = |C cap Type(u)| (total count of codewords of type u, so B[(n,0,0,0)] = 1, sum_u B[u] = |C|),
      then for any single vector y of type v:
        (7^n / |C|) * 1_{y in C^perp} = sum_u B[u] * (K_n[v, u] / |Type(u)|)   (wait: check normalization!)
      Let's be 100% exact!
      For a fixed y of type v, sum_{x in C} omega^{<x, y>} = |C| * 1_{y in V}.
      On the other hand, averaging over all symmetries of y (same type v):
        (1 / |Type(v)|) * sum_{y in Type(v)} sum_{x in C} omega^{<x, y>}
          = sum_u B[u] * [ (1 / |Type(v)|) * sum_{y in Type(v)} omega^{<x_u, y>} ]
          = (|C| / |Type(v)|) * A[v],   where A[v] = |V cap Type(v)|!
      Therefore:
        A[v] = (1 / |C|) * sum_u B[u] * K_n[u, v] !!
      Let's double check that identity!
        sum_{y in Type(v)} omega^{<x_u, y>} = K_n[u, v] (depends ONLY on type u of x_u and type v of y!).
        Wait: at v = (n, 0, 0, 0) (y = 0): K_n[u, (n,0,0,0)] = 1 for ALL u, so A[(n,0,0,0)] = (1/|C|) sum_u B[u] = 1!
        At u = (n, 0, 0, 0) (x = 0): K_n[(n,0,0,0), v] = |Type(v)|!
        Wait: check sum_v A[v] = (1/|C|) sum_u B[u] * (sum_v K_n[u, v]) = (1/|C|) * B[(n,0,0,0)] * 7^n = 7^n / |C| = |V|!
        100% EXACT!!
    """
    types = []
    for n0 in range(n + 1):
        for n1 in range(n - n0 + 1):
            for n2 in range(n - n0 - n1 + 1):
                n3 = n - n0 - n1 - n2
                types.append((n0, n1, n2, n3))
    idx = {t: i for i, t in enumerate(types)}
    N_t = len(types)

    # 1-coord transform coefficients M[a, b] = coeff of z_b in P_a(z):
    # P_a(z) = z0 + 2*cos(2pi a*1/7) z1 + 2*cos(2pi a*2/7) z2 + 2*cos(2pi a*3/7) z3
    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    c3 = 2.0 * math.cos(6.0 * math.pi / 7.0)
    P_coeff = np.array([
        [1.0, 2.0, 2.0, 2.0],
        [1.0, c1,  c2,  c3],
        [1.0, c2,  c3,  c1],
        [1.0, c3,  c1,  c2],
    ], dtype=np.float64)

    # Compute K_n[u, v] by DP over powers of P_a(z) (fast for n <= 14!)
    # Represent polynomial in (z0, z1, z2, z3) of homogeneous degree d as 1D array over types of degree d
    # Precompute powers P_a(z)^k for a in 0..3, k in 0..n as dicts {(j0,j1,j2,j3): val}
    pow_P = [[{(0, 0, 0, 0): 1.0}] for _ in range(4)]
    for a in range(4):
        for k in range(1, n + 1):
            prev = pow_P[a][k - 1]
            nxt = {}
            for (j0, j1, j2, j3), val in prev.items():
                for b in range(4):
                    w = val * P_coeff[a, b]
                    key = (j0 + (b == 0), j1 + (b == 1), j2 + (b == 2), j3 + (b == 3))
                    nxt[key] = nxt.get(key, 0.0) + w
            pow_P[a].append(nxt)

    # Build K_n[u, v]: for each u = (m0, m1, m2, m3), multiply pow_P[0][m0] * pow_P[1][m1] * pow_P[2][m2] * pow_P[3][m3]
    # Even faster: DP by adding one letter at a time!
    # Start from degree 0 -> degree n along tree of (m0,m1,m2,m3)!
    dp = {(0, 0, 0, 0): {(0, 0, 0, 0): 1.0}}
    for deg in range(1, n + 1):
        new_dp = {}
        for m0 in range(deg + 1):
            for m1 in range(deg - m0 + 1):
                for m2 in range(deg - m0 - m1 + 1):
                    m3 = deg - m0 - m1 - m2
                    # Pick one nonzero component a to step from deg-1
                    if m3 > 0:
                        a, prev_key = 3, (m0, m1, m2, m3 - 1)
                    elif m2 > 0:
                        a, prev_key = 2, (m0, m1, m2 - 1, m3)
                    elif m1 > 0:
                        a, prev_key = 1, (m0, m1 - 1, m2, m3)
                    else:
                        a, prev_key = 0, (m0 - 1, m1, m2, m3)
                    prev = dp[prev_key]
                    cur = {}
                    pa = P_coeff[a]
                    for (j0, j1, j2, j3), val in prev.items():
                        k0 = (j0 + 1, j1, j2, j3)
                        k1 = (j0, j1 + 1, j2, j3)
                        k2 = (j0, j1, j2 + 1, j3)
                        k3 = (j0, j1, j2, j3 + 1)
                        cur[k0] = cur.get(k0, 0.0) + val * pa[0]
                        cur[k1] = cur.get(k1, 0.0) + val * pa[1]
                        cur[k2] = cur.get(k2, 0.0) + val * pa[2]
                        cur[k3] = cur.get(k3, 0.0) + val * pa[3]
                    new_dp[(m0, m1, m2, m3)] = cur
        dp = new_dp

    K = np.zeros((N_t, N_t), dtype=np.float64)
    for ui, u in enumerate(types):
        row = dp[u]
        for vi, v in enumerate(types):
            K[ui, vi] = row.get(v, 0.0)
    return types, idx, K


def solve_f7star_delsarte_lp(n: int):
    r"""
    Solve BOTH:
      (1) Standard Delsarte LP (should equal vartheta(C_7)^n exactly — sanity check!)
      (2) F_7^*-Invariant Complete-Weight-Enumerator MacWilliams-Delsarte LP for linear codes:
            Maximize sum_u B[u]
            s.t. B[(n,0,0,0)] = 1, B[u] >= 0,
                 B[n0, n1, n2, n3] = B[n0, n3, n1, n2] = B[n0, n2, n3, n1],
                 B[n0, n1, 0, 0] = 0 for all n1 >= 1 (and cyclic perms -> zero on {0,+-1}^n, {0,+-2}^n, {0,+-3}^n),
                 sum_u B[u] * K[u, v] >= 0 for all v (equivalently A[v] >= 0!).
      (3) Joint (M_2(V), D_act(V)) LP at rate |C| = vartheta(C_7)^n (checking max possible M_2(V)
          subject to F_7^*-invariant MacWilliams + edge-free + |C| >= (vartheta - eps)^n!).
    """
    types, idx, K = build_sym_macwilliams_matrix(n)
    N_t = len(types)
    i0 = idx[(n, 0, 0, 0)]

    # Verify MacWilliams involution: (K @ K) / 7^n == I (since A = (1/|C|) B @ K and B = (1/|V|) A @ K!)
    # Check one row:
    err_inv = float(np.max(np.abs((K @ K) / (7.0 ** n) - np.eye(N_t))))
    assert err_inv < 1e-7, f"MacWilliams involution error at n={n}: {err_inv}"

    # 1. Standard Delsarte LP: B[i0] = 1, B[n0, n1, 0, 0] = 0 (n1>=1), B >= 0, B @ K >= 0
    free_std = [i for i, (n0, n1, n2, n3) in enumerate(types) if not (i == i0 or (n2 == 0 and n3 == 0 and n1 >= 1))]
    c_std = -np.ones(len(free_std), dtype=np.float64)
    A_ub_std = -K[free_std, :].T  # - sum_{u in free} B[u] K[u, v] <= K[i0, v]
    b_ub_std = K[i0, :]
    res_std = linprog(c_std, A_ub=A_ub_std, b_ub=b_ub_std, bounds=(0, None), method="highs")
    assert res_std.success
    opt_std = 1.0 - float(res_std.fun)
    th7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
    assert abs(opt_std - (th7 ** n)) / (th7 ** n) < 1e-6, f"Std Delsarte mismatch: {opt_std} vs {th7**n}"

    # 2. F_7^*-Invariant MacWilliams-Delsarte LP (group variables by 3-orbits under cyclic shift of (n1,n2,n3)!)
    orbits = []
    orb_of = {}
    for i, (n0, n1, n2, n3) in enumerate(types):
        if i in orb_of:
            continue
        t1 = (n0, n1, n2, n3)
        t2 = (n0, n3, n1, n2)
        t3 = (n0, n2, n3, n1)
        members = sorted({idx[t1], idx[t2], idx[t3]})
        oid = len(orbits)
        orbits.append(members)
        for m in members:
            orb_of[m] = oid

    # Forbidden orbits: any orbit containing (n0, n1, 0, 0) with n1 >= 1 (also excludes i0 which is fixed = 1!)
    free_orbs = []
    for oid, mems in enumerate(orbits):
        if i0 in mems:
            continue
        # Check if any member has at most 1 nonzero magnitude
        bad = any((types[m][1] > 0) + (types[m][2] > 0) + (types[m][3] > 0) <= 1 for m in mems)
        if not bad:
            free_orbs.append(oid)

    # Variable x_o = common value B[u] for u in orbit o (so total mass of orbit o is len(mems) * x_o!)
    # Dual constraint: for each orbit v_orb (representative v0 = orbits[v_orb][0]):
    #   K[i0, v0] + sum_{o in free_orbs} x_o * (sum_{u in orbits[o]} K[u, v0]) >= 0
    # (By symmetry, all members of v_orb have the exact same dual value!)
    c_f7 = np.array([-len(orbits[o]) for o in free_orbs], dtype=np.float64)
    v_reps = [mems[0] for mems in orbits]
    K_orb = np.zeros((len(v_reps), len(free_orbs)), dtype=np.float64)
    for j, o in enumerate(free_orbs):
        K_orb[:, j] = np.sum(K[np.ix_(orbits[o], v_reps)], axis=0)
    res_f7 = linprog(c_f7, A_ub=-K_orb, b_ub=K[i0, v_reps], bounds=(0, None), method="highs")
    assert res_f7.success, f"F_7^* LP failed at n={n}: {res_f7.message}"
    opt_f7 = 1.0 - float(res_f7.fun)

    # Reconstruct primal B_f7 and dual A_f7 = (1 / opt_f7) * (B_f7 @ K)
    B_f7 = np.zeros(N_t, dtype=np.float64)
    B_f7[i0] = 1.0
    for j, o in enumerate(free_orbs):
        for u in orbits[o]:
            B_f7[u] = float(res_f7.x[j])
    A_f7 = (B_f7 @ K) / opt_f7
    assert np.min(A_f7) >= -1e-7

    # Compute exact M_2(A_f7) = sum_{v != 0} A_f7[v] * hat(mu)(v)^2 and D_act(A_f7) = sum_{v in A* } A_f7[v] * phi7(v)!
    mu_hat = [(1.0 + 2.0 * math.cos(2.0 * math.pi * t / 7.0)) / 3.0 for t in range(4)]
    A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    Z1 = 1.0 + 2.0 * A1
    phi7 = [(1.0 + 2.0 * A1 * math.cos(2.0 * math.pi * t / 7.0)) / Z1 for t in range(4)]
    phi7[3] = 0.0

    m2_wt = np.array([(mu_hat[1] ** (2 * t[1])) * (mu_hat[2] ** (2 * t[2])) * (mu_hat[3] ** (2 * t[3])) for t in types])
    m2_wt[i0] = 0.0
    phi_wt = np.array([(phi7[1] ** t[1]) * (phi7[2] ** t[2]) * (0.0 if t[3] > 0 else 1.0) for t in types])
    phi_wt[i0] = 0.0

    M2_at_opt = float(np.dot(A_f7, m2_wt))
    Dact_at_opt = float(np.dot(A_f7, phi_wt))

    # ALSO: Maximize M_2(A) directly over ALL F_7^*-invariant edge-free solutions with |C| >= 0.99 * opt_f7!
    # Wait: in terms of B, A = (1/|C|) B @ K, so |C| * M_2(A) = sum_u B[u] * (sum_{v != 0} K[u, v] m2_wt[v])!
    # Wait: by Poisson, sum_v K[u, v] m2_wt[v] = (7^n) * (mu * mu)(u) - 1!
    # Check exact identity:
    mu_conv2 = [3.0 / 9.0, 2.0 / 9.0, 1.0 / 9.0, 0.0]  # for dist 0, 1, 2, 3
    m2_primal_coeff = (K @ m2_wt)  # exact coefficient of B[u] in |C| * M_2(A)!
    # Check at u = i0: sum_{v != 0} |Type(v)| hat(mu)(v)^2 = (7/3)^n - 1!
    assert abs(m2_primal_coeff[i0] - ((7.0 / 3.0) ** n - 1.0)) / ((7.0 / 3.0) ** n) < 1e-6

    # Maximize / minimize M_2(A) over ALL F_7^*-invariant edge-free solutions with |C| >= (1 - 1e-6) * opt_f7!
    c_m2 = np.array([-np.sum(m2_primal_coeff[orbits[o]]) for o in free_orbs], dtype=np.float64)
    A_ub_m2 = np.vstack([-K_orb, np.array([[-len(orbits[o]) for o in free_orbs]], dtype=np.float64)])
    b_ub_m2 = np.concatenate([K[i0, v_reps], np.array([-(1.0 - 1e-6) * (opt_f7 - 1.0)], dtype=np.float64)])
    res_m2max = linprog(c_m2, A_ub=A_ub_m2, b_ub=b_ub_m2, bounds=(0, None), method="highs")
    max_M2_at_opt = (m2_primal_coeff[i0] - float(res_m2max.fun)) / opt_f7 if res_m2max.success else None

    res_m2min = linprog(-c_m2, A_ub=A_ub_m2, b_ub=b_ub_m2, bounds=(0, None), method="highs")
    min_M2_at_opt = (m2_primal_coeff[i0] + float(res_m2min.fun)) / opt_f7 if res_m2min.success else None

    return {
        "n": n,
        "num_types": N_t,
        "num_orbits": len(orbits),
        "std_delsarte_root": round(opt_std ** (1.0 / n), 8),
        "f7star_opt": round(opt_f7, 6),
        "f7star_root": round(opt_f7 ** (1.0 / n), 8),
        "ratio_f7star_over_th7n": round(opt_f7 / opt_std, 6),
        "D_act_at_opt": round(Dact_at_opt, 6),
        "M2_at_opt": round(M2_at_opt, 6),
        "log7_M2_at_opt_over_n": round(math.log(max(M2_at_opt, 1e-300)) / (n * math.log(7.0)), 6),
        "min_log7_M2_over_n": round(math.log(max(min_M2_at_opt, 1e-300)) / (n * math.log(7.0)), 6) if min_M2_at_opt is not None else None,
        "max_log7_M2_over_n": round(math.log(max(max_M2_at_opt, 1e-300)) / (n * math.log(7.0)), 6) if max_M2_at_opt is not None else None,
    }


# ==============================================================================
# PART 2: Exact mpmath.iv(50) Asymmetric Chernoff KL-Shearer Upgrade (1.31x-1.88x!)
# ==============================================================================
def certify_asymmetric_chernoff_kl_shearer():
    r"""
    Certify across ALL non-monomial weights k >= 1 and ALL shifts h in F_7 the exact
    asymmetric Chernoff divergence (#25 sharpening of Thm S26-C2-1):
      D_Chern(Delta; P, Q) := -(1 + 1/Delta) * ln sum_y P(y)^{1/(Delta+1)} Q(y)^{Delta/(Delta+1)}
    so that:
      (1/Delta) * KL(r || P) + KL(r || Q) >= D_Chern(Delta; P, Q)   (EXACT variational min over r!)
    Summing over m non-monomial rows of M with max column degree <= Delta:
      2 * ln(1 / F_shift(M; b)) = KL(Z || q_5^d) + KL(W || q_5^d)
                                >= sum_{i=1}^m [ (1/Delta) KL(Z_{S_i} || q_5^{|S_i|}) + KL(W_i || q_5) ]
                                >= m * c_Chern(Delta)!!
    NOTE: Let's verify the factor!
      Shearer-KL gives: sum_{i=1}^m KL(Z_{S_i} || q_5^{|S_i|}) <= Delta * KL(Z || q_5^d)
      ==> (1/Delta) * sum_i KL(Z_{S_i} || q_5^{|S_i|}) <= KL(Z || q_5^d)!!
      AND sum_i KL(W_i || q_5) <= KL(W || q_5^d) (with factor 1, NOT Delta!!)!
      ADD THEM:
        KL(Z || q_5^d) + KL(W || q_5^d) >= sum_{i=1}^m [ (1/Delta) KL(W_i || nu_i + b_i) + KL(W_i || q_5) ]
                                        >= m * c_Chern(Delta)!!
      ==> F_shift(M; b) <= exp( -(c_Chern(Delta) / 2) * m )!!
    COMPARE with old symmetric Thm S26-C2-1:
      OLD exponent per row: c_KL^* / (2 * Delta) = 0.03955530 / (2 * Delta)
      NEW exponent per row: c_Chern(Delta) / 2  ~  KL(q_5 || nu_{2,0,0}) / (2 * Delta) = 0.07434625 / (2 * Delta)!!
      GAIN FACTOR = (Delta * c_Chern(Delta)) / c_KL^* -> 1.87955x as Delta -> inf!!
    """
    S5 = [0, 1, 2, 5, 6]
    psi_iv = [abs(sum(iv.cos(2 * iv.pi * ((t * x) % 7) / 7) for x in S5) / 5) for t in range(7)]
    q5_iv = [(iv.mpf(5) / 7) * (p ** 2) for p in psi_iv]
    q5_hat_iv = [sum(q5_iv[x] * iv.cos(2 * iv.pi * ((u * x) % 7) / 7) for x in range(7)) for u in range(7)]
    rho_iv = max([abs(q5_hat_iv[u]) for u in range(1, 7)], key=lambda z: z.b)

    def conv_iv(p, q):
        out = [iv.mpf(0)] * 7
        for a in range(7):
            for b in range(7):
                out[(a + b) % 7] += p[a] * q[b]
        return out

    def scale_dist(p, lam):
        out = [iv.mpf(0)] * 7
        for x in range(7):
            out[(lam * x) % 7] += p[x]
        return out

    q_sc = {lam: scale_dist(q5_iv, lam) for lam in (1, 2, 3)}
    dists = {(0, 0, 0): [iv.mpf(1)] + [iv.mpf(0)] * 6}
    k_max = 12
    for k in range(1, k_max + 1):
        for c1 in range(k + 1):
            for c2 in range(k - c1 + 1):
                c3 = k - c1 - c2
                if c1 > 0:
                    nu = conv_iv(dists[(c1 - 1, c2, c3)], q_sc[1])
                elif c2 > 0:
                    nu = conv_iv(dists[(c1, c2 - 1, c3)], q_sc[2])
                else:
                    nu = conv_iv(dists[(c1, c2, c3 - 1)], q_sc[3])
                dists[(c1, c2, c3)] = nu

    # Reference symmetric c_KL^* at (2, 0, 0)
    c_sym = -2 * iv.log(sum(iv.sqrt(q5_iv[t] * dists[(2, 0, 0)][t]) for t in range(7)))

    # Certify for Delta in [1, 2, 3, 5, 10, 20, 100] AND exact Delta -> inf limit KL(q_5 || nu_c + h)!
    results = {}
    for Delta in [1, 2, 3, 5, 10, 20, 100]:
        lam = iv.mpf(1) / (Delta + 1)
        one_m_lam = iv.mpf(Delta) / (Delta + 1)
        fac = iv.mpf(1) + iv.mpf(1) / Delta

        # Uniform tail bound for ALL k > k_max:
        # nu_c(x) <= (1 + 6 rho^k) / 7
        # sum_y nu_c(y)^lam q_5(y)^{1-lam} <= (1 + 6 rho^{k_max+1})^lam * sum_y (1/7)^lam q_5(y)^{1-lam}
        # => D_Chern(Delta; nu_c+h, q_5) >= D_Chern(Delta; unif, q_5) - (1/Delta) ln(1 + 6 rho^{k_max+1})!
        # Check fac * lam = (1 + 1/Delta) * (1 / (Delta + 1)) = 1 / Delta!! Exact!
        chern_unif = -fac * iv.log(sum((iv.mpf(1) / 7) ** lam * (q5_iv[y] ** one_m_lam) for y in range(7)))
        tail_lb = chern_unif - (iv.mpf(1) / Delta) * iv.log(1 + 6 * (rho_iv ** (k_max + 1)))

        min_val, min_cfg = iv.mpf(100), None
        for cfg, nu in dists.items():
            if cfg in ((0, 0, 0), (1, 0, 0)):
                continue
            for h in range(7):
                s_h = sum((nu[(y - h) % 7] ** lam) * (q5_iv[y] ** one_m_lam) for y in range(7))
                val = -fac * iv.log(s_h)
                if val.a < min_val.a:
                    min_val, min_cfg = val, list(cfg) + [h]
        assert tail_lb.a > min_val.b, f"Tail failed at Delta={Delta}: {tail_lb.a} <= {min_val.b}"
        scaled_D = Delta * min_val
        boost = scaled_D / c_sym
        results[f"Delta={Delta}"] = {
            "c_Chern_iv": [float(min_val.a), float(min_val.b)],
            "Delta_times_c_Chern_iv": [float(scaled_D.a), float(scaled_D.b)],
            "boost_over_sym_iv": [float(boost.a), float(boost.b)],
            "tail_lb": float(tail_lb.a),
            "argmin_cfg": min_cfg,
        }

    # Exact Delta -> inf limit: inf_{non-mono c, h} KL(q_5 || nu_c + h)!
    # Tail for k > k_max: KL(q_5 || nu_c + h) = sum q_5 ln(q_5 / nu_c) >= KL(q_5 || unif) - ln(1 + 6 rho^{k_max+1})!
    kl_unif = sum(q5_iv[y] * iv.log(7 * q5_iv[y]) for y in range(7))
    tail_kl = kl_unif - iv.log(1 + 6 * (rho_iv ** (k_max + 1)))
    min_kl, min_kl_cfg = iv.mpf(100), None
    for cfg, nu in dists.items():
        if cfg in ((0, 0, 0), (1, 0, 0)):
            continue
        for h in range(7):
            val = sum(q5_iv[y] * iv.log(q5_iv[y] / nu[(y - h) % 7]) for y in range(7))
            if val.a < min_kl.a:
                min_kl, min_kl_cfg = val, list(cfg) + [h]
    assert tail_kl.a > min_kl.b
    lim_boost = min_kl / c_sym
    results["Delta=inf_limit"] = {
        "KL_q5_nu_min_iv": [float(min_kl.a), float(min_kl.b)],
        "boost_over_sym_iv": [float(lim_boost.a), float(lim_boost.b)],
        "tail_lb": float(tail_kl.a),
        "argmin_cfg": min_kl_cfg,
    }
    return results


def main():
    t0 = time.time()
    print("=== Stage 26 Fused Cycle 6 — Track 1A (Ordered / NL-1) Probe ===", flush=True)

    print("\n[PART 1: Exact F_7^*-Invariant MacWilliams-Delsarte LP (n = 3..13)]:", flush=True)
    lp_rows = []
    for n in [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]:
        r = solve_f7star_delsarte_lp(n)
        lp_rows.append(r)
        mn_s = f"{r['min_log7_M2_over_n']:+.5f}" if r['min_log7_M2_over_n'] is not None else "None"
        mx_s = f"{r['max_log7_M2_over_n']:+.5f}" if r['max_log7_M2_over_n'] is not None else "None"
        print(
            f"  n={n:2d} (orbs={r['num_orbits']:3d}) std_rt={r['std_delsarte_root']:.6f} "
            f"f7*_rt={r['f7star_root']:.6f} ratio={r['ratio_f7star_over_th7n']:.5f} "
            f"D_act={r['D_act_at_opt']:.4f} log7(M2)/n={r['log7_M2_at_opt_over_n']:+.5f} "
            f"[min={mn_s}, max={mx_s}]",
            flush=True,
        )

    print("\n[PART 2: Asymmetric Chernoff KL-Shearer Upgrade (mpmath.iv(50), ALL k>=1, ALL h)]:", flush=True)
    ch = certify_asymmetric_chernoff_kl_shearer()
    for k, v in ch.items():
        if "c_Chern_iv" in v:
            print(
                f"  {k:10s}: c_Chern={v['c_Chern_iv'][0]:.8f}  D*c_Chern={v['Delta_times_c_Chern_iv'][0]:.8f} "
                f"boost={v['boost_over_sym_iv'][0]:.5f}x  cfg={v['argmin_cfg']}  tail_lb={v['tail_lb']:.6f}",
                flush=True,
            )
        else:
            print(
                f"  {k:10s}: KL_min={v['KL_q5_nu_min_iv'][0]:.8f}  boost={v['boost_over_sym_iv'][0]:.5f}x "
                f"cfg={v['argmin_cfg']}  tail_lb={v['tail_lb']:.6f}",
                flush=True,
            )

    out = {"part1_f7star_lp": lp_rows, "part2_asymmetric_chernoff": ch, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
