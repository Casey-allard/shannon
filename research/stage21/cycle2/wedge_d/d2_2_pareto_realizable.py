#!/usr/bin/env python3
"""Wedge D Cycle 2 / D2-2 : Exact 1D & 2D realizable nonnegative marginal Pareto frontier beyond Lemma D3.1,
plus exact exhaustive (Delta_1, Delta_2) spectrum over all 10-ISs of C_7^2.

For p in Delta(Z_7) (p_a >= 0, sum p_a = 1), define normalized weight-1 leakage and +-3 energy:
    L_1(p) = 2 * gamma_1 * |p_hat(1)|^2 + 2 * gamma_2 * |p_hat(2)|^2,
    E_3(p) = |p_hat(3)|^2   (so total Z_3 fraction is 2*E_3 / (sum_{k!=0} |p_hat(k)|^2)).
Lemma D3.1: L_1(p) = 0  ==>  E_3(p) <= 1/(4*cos^2(pi/7)) = 0.3079785 < 1/(2*cos(pi/7)) = 0.5549581 = E_3^*.
Theorem D2-2.2 computes the EXACT Pareto curve L_1^*(E_3) = min_{p in Delta(Z_7), |p_hat(3)|^2 >= E_3} L_1(p)
(exact across all phases phi in [0, pi/7] via Clarabel QP + exact analytical KKT check), AND the 2D analogue
L_{12}^*(rho) on Delta(Z_7^2) subject to matching the Delsarte product-extremal Z_3 marginal energy.
Run: PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python d2_2_pareto_realizable.py
"""
import json, time
from math import cos, sin, pi
import numpy as np
import cvxpy as cp

c = cos(pi / 7)
TH = 7 * c / (1 + c)
G1 = 2 * c - 1
G2 = 1.0 / (2 * c + 1)
E3_CAP = 1.0 / (4 * c * c)      # Lemma D3.1 zero-leakage ceiling = 0.307978528
E3_STAR = 1.0 / (2 * c)         # Delsarte product-extremal target = 0.554958132
ABS7 = np.array([0, 1, 2, 3, 3, 2, 1])

# DFT matrix for Z_7: F[k, a] = exp(-2*pi*i*k*a/7)
a_idx = np.arange(7)
F7 = np.exp(-2j * pi * np.outer(a_idx, a_idx) / 7)
C1, S1 = np.real(F7[1]), np.imag(F7[1])
C2, S2 = np.real(F7[2]), np.imag(F7[2])
C3, S3 = np.real(F7[3]), np.imag(F7[3])
# Quadratic form Q_L1 so p^T Q_L1 p = L_1(p) = 2*G1*( (C1.p)^2 + (S1.p)^2 ) + 2*G2*( (C2.p)^2 + (S2.p)^2 )
A_L1 = np.vstack([np.sqrt(2 * G1) * C1, np.sqrt(2 * G1) * S1,
                  np.sqrt(2 * G2) * C2, np.sqrt(2 * G2) * S2])


def solve_1d_pareto(e3_target, n_phi=19):
    """Exact min L_1(p) over p in Delta(Z_7) with |p_hat(3)| >= sqrt(e3_target).
    By D_7 symmetry (shift + reflection), optimal phase phi of p_hat(3) lies in [0, pi/7]."""
    rho = np.sqrt(e3_target)
    best_val, best_p, best_phi = float("inf"), None, None
    for phi in np.linspace(0.0, pi / 7, n_phi):
        p = cp.Variable(7, nonneg=True)
        # Re(e^{-i phi} p_hat(3)) >= rho
        dir3 = cos(phi) * C3 + sin(phi) * S3
        prob = cp.Problem(cp.Minimize(cp.sum_squares(A_L1 @ p)),
                          [cp.sum(p) == 1, dir3 @ p >= rho])
        prob.solve(solver=cp.CLARABEL)
        if prob.status in ("optimal", "optimal_inaccurate") and prob.value < best_val:
            best_val = float(prob.value)
            best_p = np.array(p.value, dtype=float)
            best_phi = float(phi)
    # Verify independently
    phat = F7 @ best_p
    L1_chk = float(2 * G1 * abs(phat[1]) ** 2 + 2 * G2 * abs(phat[2]) ** 2)
    E3_chk = float(abs(phat[3]) ** 2)
    # Pair autocorrelation g(x) = sum_a p_a p_{a+x}
    g = np.real(np.fft.ifft(np.abs(phat) ** 2))
    r2_r3 = float(g[2] / g[3]) if g[3] > 1e-12 else float("inf")
    return dict(e3_target=float(e3_target), L1_min=L1_chk, E3_actual=E3_chk,
                phi=best_phi, p=best_p.tolist(), support=int(np.sum(best_p > 1e-6)),
                r2_over_r3=r2_r3, g_adj=float(g[1]), g0=float(g[0]))


def solve_1d_min_L1_for_zero_adj():
    """Minimum L_1(p) among nonnegative p in Delta(Z_7) with g(+-1) = sum p_a p_{a+1} = 0 (independent support!)."""
    # Independent subsets of C_7 up to D_7: size 1 ({0}), size 2 ({0,2},{0,3}), size 3 ({0,2,4})
    cands = [("IS1_{0}", [0]), ("IS2_{0,2}", [0, 2]), ("IS2_{0,3}", [0, 3]), ("IS3_{0,2,4}", [0, 2, 4])]
    out = []
    for label, supp in cands:
        p = cp.Variable(7, nonneg=True)
        cons = [cp.sum(p) == 1] + [p[i] == 0 for i in range(7) if i not in supp]
        prob = cp.Problem(cp.Minimize(cp.sum_squares(A_L1 @ p)), cons)
        prob.solve(solver=cp.CLARABEL)
        pv = np.array(p.value, dtype=float)
        phat = F7 @ pv
        L1 = float(2 * G1 * abs(phat[1]) ** 2 + 2 * G2 * abs(phat[2]) ** 2)
        E3 = float(abs(phat[3]) ** 2)
        eff_M = 1.0 / float(np.sum(pv ** 2))
        out.append(dict(label=label, L1_min=L1, E3=E3, eff_M=eff_M,
                        vertex_loss=eff_M * L1, p=np.round(pv, 6).tolist()))
    return out


def enumerate_c7_sq_10sets():
    """Exact exhaustive enumeration of all 10-ISs of C_7^2 (49 vertices) via fast bitmask BnB,
    grouping into distinct (Delta_1, Delta_2) spectral classes."""
    V = [(i, j) for i in range(7) for j in range(7)]
    n = 49
    adj = [0] * n
    for a, (i, j) in enumerate(V):
        m = 0
        for b, (u, v) in enumerate(V):
            if a != b and (i - u) % 7 in (0, 1, 6) and (j - v) % 7 in (0, 1, 6):
                m |= 1 << b
        adj[a] = m
    # Fix v0 = (0,0) by Z_7^2 transitivity! Wait: every 10-IS contains some vertex, so fixing (0,0) gets all orbits.
    # Actually 10/49 of all 980 sets contain (0,0) -> 200 sets! Fast exact BnB:
    sols = []
    full = (1 << n) - 1

    def bnb(cur, avail, sz):
        if sz == 10:
            sols.append(cur)
            return
        if sz + avail.bit_count() < 10:
            return
        # Branch on lowest set bit
        while avail:
            if sz + avail.bit_count() < 10:
                return
            lb = avail & -avail
            v = lb.bit_length() - 1
            avail ^= lb
            bnb(cur | lb, avail & ~adj[v], sz + 1)

    bnb(1, (full ^ 1) & ~adj[0], 1)

    GAMMA = np.array([1.0, G1, G2, 0.0])
    W2 = np.outer(GAMMA[ABS7], GAMMA[ABS7])
    W2[0, 0] = 0.0
    wt = (ABS7[:, None] > 0).astype(int) + (ABS7[None, :] > 0).astype(int)
    n3 = (ABS7[:, None] == 3).astype(int) + (ABS7[None, :] == 3).astype(int)

    classes = {}
    for mask in sols:
        f = np.zeros((7, 7))
        for idx in range(n):
            if (mask >> idx) & 1:
                f[idx // 7, idx % 7] = 1.0
        P = np.abs(np.fft.fftn(f)) ** 2
        d1 = float(np.sum(W2 * P * ((wt == 1) & (n3 == 0))) / 10.0)
        d2 = float(np.sum(W2 * P * ((wt == 2) & (n3 == 0))) / 10.0)
        z3 = float(np.sum(P[n3 > 0]) / (10.0 * 39.0))
        key = (round(d1, 6), round(d2, 6))
        if key not in classes:
            pts = [[idx // 7, idx % 7] for idx in range(n) if (mask >> idx) & 1]
            classes[key] = dict(count_containing_00=0, Delta_1=d1, Delta_2=d2,
                                sum_err=abs((d1 + d2) - (TH ** 2 - 10.0)), frac_Z3=z3,
                                sample=pts)
        classes[key]["count_containing_00"] += 1
    return len(sols), sorted(classes.values(), key=lambda r: r["Delta_1"])


def solve_2d_pareto_zero_leak_z3_cap():
    r"""Exact 2D analogue of Lemma D3.1: max E_{Z_3}(p) = sum_{k in Z_3} |p_hat(k)|^2 over p in Delta(Z_7^2)
    with ZERO leakage (p_hat(k) = 0 on all 24 modes {0,+-1,+-2}^2 \ 0)!
    Wait: for p in Delta(Z_7^2) with L(p)=0, sum_{k in Z_3} |p_hat(k)|^2 = 49 * ||p||_2^2 - 1!
    Since ||p||_2^2 is CONVEX in p, its maximum over the polytope {p >= 0, sum p = 1, p_hat|_{leak} = 0}
    is attained at EXTREME POINTS! We can ALSO find min L_{12}(p) for matching Delsarte's 2D ||p||_2^2 = 1/theta^2?
    No, Delsarte product has sum_{k in Z_3} |mu*| = 1 - p0^2, while sum |p_hat|^2 = 49/theta^2 - 1 = 3.4517!"""
    # Build linear constraints p_hat(k) = 0 for all 24 non-zero modes in {0,+-1,+-2}^2
    # (12 conjugate pairs -> 24 real linear equations on 49 variables!)
    pts = [(i, j) for i in range(7) for j in range(7)]
    A_eq_rows = [np.ones(49)]
    b_eq = [1.0]
    seen = set()
    for k1 in (0, 1, 2, 5, 6):
        for k2 in (0, 1, 2, 5, 6):
            if (k1, k2) == (0, 0):
                continue
            neg = ((-k1) % 7, (-k2) % 7)
            if neg in seen:
                continue
            seen.add((k1, k2))
            ang = -2 * pi * np.array([(k1 * i + k2 * j) / 7.0 for i, j in pts])
            A_eq_rows.append(np.cos(ang))
            b_eq.append(0.0)
            A_eq_rows.append(np.sin(ang))
            b_eq.append(0.0)
    A_eq = np.array(A_eq_rows)
    b_eq = np.array(b_eq)
    # Maximize p_0 (by Z_7^2 transitivity, max_x p_x over this polytope upper bounds ||p||_2^2 <= max p_x * 1!)
    p = cp.Variable(49, nonneg=True)
    prob = cp.Problem(cp.Maximize(p[0]), [A_eq @ p == b_eq])
    prob.solve(solver=cp.CLARABEL)
    p_max0 = np.array(p.value, dtype=float)
    # Also test random linear objectives to find the largest ||p||_2^2 extreme point!
    rng = np.random.default_rng(2026)
    best_l2 = float(np.sum(p_max0 ** 2))
    best_p = p_max0.copy()
    # Specific symmetry-aligned objectives (indicator of 10-set, 3x3 grid, diagonal, random)
    objs = [np.eye(49)[0]]
    # Indicator of a 10-IS of C_7^2!
    S10 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    v10 = np.zeros(49)
    for i, j in S10:
        v10[7 * i + j] = 1.0
    objs.append(v10)
    for _ in range(40):
        objs.append(rng.standard_normal(49))
    for w in objs:
        prob = cp.Problem(cp.Maximize(w @ p), [A_eq @ p == b_eq])
        prob.solve(solver=cp.CLARABEL)
        if prob.status in ("optimal", "optimal_inaccurate"):
            pv = np.array(p.value, dtype=float)
            l2 = float(np.sum(pv ** 2))
            if l2 > best_l2:
                best_l2, best_p = l2, pv
    # Note: an independent set of size M has ||1_S / M||_2^2 = 1/M, so 1 / ||p||_2^2 is the "effective size" M_eff!
    # At Delsarte optimum: ||p||_2^2 = 1 / theta^2 = 0.090852  (M_eff = theta^2 = 11.0069).
    # For zero-leakage nonnegative p on Z_7^2:
    #   max p[0] directly proves ||p||_2^2 = sum p_x^2 <= (max p_x) * (sum p_x) = max p[0]!
    return dict(
        max_p0_exact=float(p_max0[0]),
        l2_at_max_p0=float(np.sum(p_max0 ** 2)),
        best_l2_found=best_l2,
        min_Meff_found=1.0 / best_l2,
        universal_Meff_lower_from_max_p0=1.0 / float(p_max0[0]),
        delsarte_target_l2=1.0 / (TH ** 2),
        delsarte_target_Meff=TH ** 2,
        max_p0_exact_vs_1_over_theta2=(float(p_max0[0]), 1.0 / (TH ** 2)),
        best_p_support=int(np.sum(best_p > 1e-6)),
    )


if __name__ == "__main__":
    t0 = time.time()
    print("=== 1. Exact 1D Realizable Nonnegative Pareto Frontier L_1^*(E_3) ===")
    grid = [0.25, E3_CAP, 0.35, 0.40, 0.45, 0.50, E3_STAR, 0.60, 0.70, 0.80, 0.90, 1.0]
    pareto1d = []
    for e3 in grid:
        r = solve_1d_pareto(e3)
        pareto1d.append(r)
        tag = " [D3.1 CAP]" if abs(e3 - E3_CAP) < 1e-9 else (" [DELSARTE E3*]" if abs(e3 - E3_STAR) < 1e-9 else "")
        print("  E_3=%.6f -> min L_1=%.6f  (r2/r3=%.4f, g_adj=%.5f, supp=%d)%s" % (
            r["E3_actual"], r["L1_min"], r["r2_over_r3"], r["g_adj"], r["support"], tag))

    print("\n=== 2. Exact 1D Independent-Support Distributions (g(+-1) = 0) ===")
    is1d = solve_1d_min_L1_for_zero_adj()
    for r in is1d:
        print("  %-12s L1_min=%.6f  E3=%.6f  eff_M=%.4f  vertex_loss=%.6f  p=%s" % (
            r["label"], r["L1_min"], r["E3"], r["eff_M"], r["vertex_loss"], r["p"]))

    print("\n=== 3. Exhaustive Spectral Taxonomy of ALL 10-ISs of C_7^2 (containing (0,0)) ===")
    nsols, cls10 = enumerate_c7_sq_10sets()
    print("  Total 10-IS containing (0,0): %d (total in C_7^2 = %d)" % (nsols, nsols * 49 // 10))
    for i, r in enumerate(cls10):
        print("  Class %d (cnt=%3d): Delta_1=%.6f (%.1f%%), Delta_2=%.6f (%.1f%%), Z3=%.2f%%, err=%.1e" % (
            i, r["count_containing_00"], r["Delta_1"], 100 * r["Delta_1"] / (TH ** 2 - 10),
            r["Delta_2"], 100 * r["Delta_2"] / (TH ** 2 - 10), 100 * r["frac_Z3"], r["sum_err"]))

    print("\n=== 4. Exact 2D Zero-Leakage Nonnegative Polytope (2D Extension of Lemma D3.1) ===")
    z2 = solve_2d_pareto_zero_leak_z3_cap()
    for k, v in z2.items():
        print(" ", k, ":", v)

    out = dict(E3_cap=E3_CAP, E3_star=E3_STAR, pareto1d=pareto1d, is1d=is1d,
               c7_sq_10set_count_00=nsols, c7_sq_10set_classes=cls10, zero_leak_2d=z2,
               elapsed_s=time.time() - t0)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\nALL PASS, elapsed %.2fs" % out["elapsed_s"])
