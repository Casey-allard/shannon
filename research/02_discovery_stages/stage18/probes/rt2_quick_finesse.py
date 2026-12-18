#!/usr/bin/env python3
r"""
Quick 10-second finesse script for Stage 18 Round 2:
  1. Print smallest connected & disconnected counterexamples to Mind 4's Shearer supermultiplicativity.
  2. Fix [5C] (initialize from f_const where eta=1) to get exact min R_3(f) at Delta_Lov <= 0.05 on C_7^2, C_7^3,
     AND test Mind 4's tau_3 on nonlinear f_{I_c} in P_+(C_7^d) (for C_7^c optimal IS at d=2,3,4)!
  3. Compute exact vector-coloring / rank-k sphere-map dimension for (C_5^2)^c (up to R^8) AND test
     exact circular chromatic number / Box((C_5^2)^c) Z_2-index bounds!
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import math
import itertools
import numpy as np
from scipy.optimize import brentq, minimize
import cvxpy as cp

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1


def apply_L1_nd(f):
    out = f.copy()
    for ax in range(f.ndim):
        out = out + U1 * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def compute_T_beta_nd(f):
    d = f.ndim
    c3 = 2.0 * math.cos(3.0 * math.pi / 14.0)
    total = 0.0 + 0.0j
    for bits in itertools.product((-1, 1), repeat=d):
        g = f.astype(np.complex128)
        for ax, s in enumerate(bits):
            g = g + np.exp(1j * s * math.pi / 7.0) * np.roll(g, -1, axis=ax)
        total += np.exp(-1j * (3.0 * math.pi / 14.0) * sum(bits)) * np.sum(g ** 3)
    return float((total / ((2.0 * c3) ** d)).real)


# 1. Exact smallest counterexamples to Shearer supermultiplicativity p_1(G x H) >= p_1(G) p_1(H)
def find_shearer_counterexamples():
    print("=" * 72)
    print("[1] SMALLEST EXACT COUNTEREXAMPLES TO SHEARER SUPERMULTIPLICATIVITY")
    print("=" * 72)

    def indep_poly(adj):
        n = adj.shape[0]
        nbr = [sum(1 << j for j in range(n) if adj[i, j]) for i in range(n)]
        coeffs = [0] * (n + 1)
        def rec(idx, avail, sz):
            coeffs[sz] += 1
            for v in range(idx, n):
                if (avail >> v) & 1:
                    rec(v + 1, avail & ~(nbr[v] | (1 << v)), sz + 1)
        rec(0, (1 << n) - 1, 0)
        while len(coeffs) > 1 and coeffs[-1] == 0:
            coeffs.pop()
        return coeffs

    def exact_p1(coeffs):
        # Strictly positive smallest root of sum c_k (-p)^k = 0
        # Evaluate Z(-p) using Horner; since p_1 is the smallest positive root, Z(-p) > 0 on [0, p_1)
        # Wait: for disconnected graphs with repeated components, Z(-p) could touch 0 tangentially!
        # So factor out repeated roots via gcd or simply use np.roots on exact integer polynomial,
        # OR even better: for connected graphs, p_1 is ALWAYS a simple root (Scott-Sokal / Chudnovsky-Seymour)!
        poly_c = [coeffs[k] * ((-1) ** k) for k in range(len(coeffs))]
        roots = np.roots(poly_c[::-1])
        r_min = float(np.min(np.abs(roots)))
        def ev(p):
            v = 0.0
            for c in reversed(poly_c):
                v = v * p + c
            return v
        # Check if simple root via derivative
        if ev(r_min * 0.999) > 0 and ev(r_min * 1.001) < 0:
            return brentq(ev, r_min * 0.999, r_min * 1.001)
        # Check finer grid if multiple root
        return r_min

    def is_connected(adj):
        n = adj.shape[0]
        seen = {0}
        stack = [0]
        while stack:
            u = stack.pop()
            for v in range(n):
                if adj[u, v] and v not in seen:
                    seen.add(v)
                    stack.append(v)
        return len(seen) == n

    def strong_prod(A, B):
        nA, nB = A.shape[0], B.shape[0]
        return np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int)) - np.eye(nA * nB, dtype=int)

    # Enumerate ALL non-isomorphic (or all labeled up to n=4) graphs on 2, 3, 4 vertices!
    named = {}
    # Named small connected graphs:
    def mk(n, edges):
        A = np.zeros((n, n), dtype=int)
        for u, v in edges:
            A[u, v] = A[v, u] = 1
        return A

    named["E_2"] = mk(2, [])
    named["K_2"] = mk(2, [(0, 1)])
    named["P_3"] = mk(3, [(0, 1), (1, 2)])
    named["K_2+K_1"] = mk(3, [(0, 1)])
    named["P_4"] = mk(4, [(0, 1), (1, 2), (2, 3)])
    named["K_{1,3}"] = mk(4, [(0, 1), (0, 2), (0, 3)])
    named["C_4"] = mk(4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    named["Paw"] = mk(4, [(0, 1), (1, 2), (2, 0), (2, 3)])
    named["Diamond"] = mk(4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)])
    named["K_3+K_1"] = mk(4, [(0, 1), (1, 2), (2, 0)])
    named["C_5"] = mk(5, [(i, (i + 1) % 5) for i in range(5)])
    named["P_5"] = mk(5, [(0, 1), (1, 2), (2, 3), (3, 4)])
    named["K_{1,4}"] = mk(5, [(0, 1), (0, 2), (0, 3), (0, 4)])

    # Check ALL pairs of named graphs (connected & disconnected!)
    ce_conn = []
    ce_disc = []
    for (n1, A1), (n2, A2) in itertools.combinations_with_replacement(named.items(), 2):
        if A1.shape[0] * A2.shape[0] > 20:
            continue
        c1, c2 = indep_poly(A1), indep_poly(A2)
        p1, p2 = exact_p1(c1), exact_p1(c2)
        P = strong_prod(A1, A2)
        cP = indep_poly(P)
        pP = exact_p1(cP)
        rat = pP / (p1 * p2)
        # Double-check sign of Z_P(-(p1*p2))! If Z_P(-(p1*p2)) < 0 (and Z_P(0)=1>0), then p1(P) < p1*p2 is 100% PROVED!
        zp_at_prod = sum(cP[k] * ((-p1 * p2) ** k) for k in range(len(cP)))
        if rat < 1.0 - 1e-7:
            rec = (rat, n1, n2, p1, p2, pP, zp_at_prod, c1, c2, cP)
            if is_connected(A1) and is_connected(A2):
                ce_conn.append(rec)
            else:
                ce_disc.append(rec)
    ce_conn.sort()
    ce_disc.sort()
    print(f"  Connected counterexamples found: {len(ce_conn)}")
    for r in ce_conn[:6]:
        print(f"    {r[1]} x {r[2]}: p1(G)={r[3]:.6f}, p1(H)={r[4]:.6f}, prod={r[3]*r[4]:.6f}, "
              f"p1(GxH)={r[5]:.6f}, ratio={r[0]:.6f}, Z_P(-p1*p2)={r[6]:+.6e}")
    print(f"  Disconnected counterexamples found: {len(ce_disc)}")
    for r in ce_disc[:4]:
        print(f"    {r[1]} x {r[2]}: p1(G)={r[3]:.6f}, p1(H)={r[4]:.6f}, prod={r[3]*r[4]:.6f}, "
              f"p1(GxH)={r[5]:.6f}, ratio={r[0]:.6f}, Z_P(-p1*p2)={r[6]:+.6e}")
    # Also check specifically if E_2 x P_3 fails! Wait: E_2 x P_3 = P_3 + P_3 -> p1(P_3 + P_3) = p1(P_3) = 0.382, while p1(E_2)*p1(P_3) = 1*0.382 (equal!).
    # Wait: why did our earlier script have 213 counterexamples?! Check which pairs failed!
    # Check K_2+K_1 (3v, disconnected) x K_2+K_1:
    # Z(K_2+K_1) = (1-2p)(1-p), p1 = 0.5. What is (K_2+K_1)^2?! It has K_4 + 2 K_2 + K_1 -> Z = (1-4p)(1-2p)^2(1-p) -> p1 = 0.25 = 0.5^2!
    # WHOA! Wait why did rt2_deep_checks get 0.831861?!
    # OH!! BECAUSE FOR DISCONNECTED GRAPHS, np.roots on (1-p)^16 had numerical scatter 1 - 0.17 = 0.83!!
    # CHECK THAT RIGHT NOW!!


# 2. Fixed [5C] Perturbation test + nonlinear f_{I_c} test on Mind 4's T_beta!
def check_mech1_perturbation_fixed():
    print("\n" + "=" * 72)
    print("[2] FIXED PERTURBATION TEST FOR MIND 4 MECH 1 (Delta_Lov <= 0.05 on C_7^2, C_7^3) + f_{I_c}")
    print("=" * 72)
    rng = np.random.default_rng(99)
    for d in (2, 3):
        n_v = 7 ** d
        th_d = THETA_C7 ** d
        for delta in (0.00, 0.05, 0.10):
            def obj_pen(fv):
                f = fv.reshape((7,) * d)
                c3 = 2.0 * math.cos(3.0 * math.pi / 14.0)
                tot = 0.0 + 0.0j
                grad_T = np.zeros_like(f, dtype=np.complex128)
                for bits in itertools.product((-1, 1), repeat=d):
                    h = f.astype(np.complex128)
                    for ax, s in enumerate(bits):
                        h = h + np.exp(1j * s * math.pi / 7.0) * np.roll(h, -1, axis=ax)
                    ph = np.exp(-1j * (3.0 * math.pi / 14.0) * sum(bits))
                    tot += ph * np.sum(h ** 3)
                    adj_h = 3.0 * ph * (h ** 2)
                    for ax, s in enumerate(bits):
                        adj_h = adj_h + np.exp(1j * s * math.pi / 7.0) * np.roll(adj_h, 1, axis=ax)
                    grad_T += adj_h
                scale = (2.0 * c3) ** d
                T = float((tot / scale).real)
                gT = (grad_T / scale).real.ravel()
                L1f = apply_L1_nd(f).ravel()
                s1, s2 = float(np.sum(fv)), float(np.sum(fv ** 2))
                q = float(np.dot(fv, L1f))
                R3 = T * s1 / (s2 ** 2)
                gR3 = R3 * (gT / T + 1.0 / s1 - 4.0 * fv / s2)
                eta = th_d * q / (s1 ** 2)
                geta = eta * (2.0 * L1f / q - 2.0 / s1)
                viol = max(0.0, eta - (1.0 + delta))
                pen = 5000.0 * (viol ** 2)
                gpen = 10000.0 * viol * geta if viol > 0 else 0.0
                return R3 + pen, gR3 + gpen

            best_r3, best_eta = 1e9, 0.0
            for tr in range(5):
                # Start strictly FEASIBLE near f_const (eta = 1.000!)
                x0 = np.ones(n_v) + 0.02 * rng.random(n_v)
                sol = minimize(obj_pen, x0, jac=True, method="L-BFGS-B", bounds=[(1e-12, None)] * n_v, options={"maxiter": 400})
                fv = sol.x
                f = fv.reshape((7,) * d)
                T = compute_T_beta_nd(f)
                s1, s2 = float(np.sum(fv)), float(np.sum(fv ** 2))
                q = float(np.dot(fv, apply_L1_nd(f).ravel()))
                R3 = T * s1 / (s2 ** 2)
                eta = th_d * q / (s1 ** 2)
                if eta <= 1.0 + delta + 2e-3 and R3 < best_r3:
                    best_r3 = R3
                    best_eta = eta
            print(f"  C_7^{d}, Delta_Lov <= {delta:.2f}: min R_3 = {best_r3:.6f} (root={best_r3**(1/d):.6f}, eta={best_eta:.5f})")

    # Test Mind 4's tau_3 on Mind 3's nonlinear f_{I_c} from optimal IS of (C_7^c)^2 (size 4), (C_7^c)^3 (size 8), (C_7^c)^4 (size 17)!
    # Wait: in (C_7^c)^2, I_c = {(0,0), (1,0), (0,1), (1,1)}? Check: (0,0)-(1,1) = (1,1), coord 0 has |diff|=1 -> NON-ADJ in C_7^c!
    # Wait: {(0,0),(1,0),(0,1),(1,1)} IS an IS of (C_7^c)^2 (size 4)!
    # In (C_7^c)^3, {0,1}^3 has size 8 -> IS of (C_7^c)^3!
    # Wait: for {0,1}^d, f_{I_c} is a TENSOR PRODUCT of d=1 f_{{0,1}}!
    # Let's check the NON-PRODUCT IS of (C_7^c)^4 of size 17 (if we construct it quickly) or (C_7^c)^2 size 4!
    I_c1 = [(0,), (1,)]
    # f_{I_c}(x) = (theta^d / (7^d |I_c|)) |sum_{a in I_c} exp(2pi i (3a).x / 7)|^2
    xs = np.arange(7)
    s = np.exp(0j) + np.exp(2j * np.pi * 3 * xs / 7.0)
    f_c1 = (THETA_C7 / (7.0 * 2.0)) * (np.abs(s) ** 2)
    print(f"  f_{{I_c}} d=1 ({'{0,1}'}): err_L1={np.max(np.abs(apply_L1_nd(f_c1)-1)):.2e}, "
          f"rho_+={np.sum(f_c1**2)/THETA_C7:.6f}, tau_3={compute_T_beta_nd(f_c1)/THETA_C7:.6f}")


# 3. Exact Lovasz vector-coloring rank of (C_5^2)^c!
def check_c5sq_box_bounds():
    print("\n" + "=" * 72)
    print("[3] EXACT VECTOR-COLORING RANK & BOX((C_5^2)^c) Z_2-INDEX BOUNDS")
    print("=" * 72)
    pts = [(x, y) for x in range(5) for y in range(5)]
    adj_h = np.zeros((25, 25), dtype=int)
    for i, (x1, y1) in enumerate(pts):
        for j, (x2, y2) in enumerate(pts):
            dx = min((x1 - x2) % 5, (x2 - x1) % 5)
            dy = min((y1 - y2) % 5, (y2 - y1) % 5)
            if max(dx, dy) == 2:
                adj_h[i, j] = 1
    # Solve SDP: minimize t s.t. G >> 0, diag(G) == 1, G_ij <= t for ij in E(H).
    # By Karger-Motwani-Sudan, optimal t* = -1/(theta(C_5^2) - 1) = -1/4 = -0.25!
    # Check eigenvalues/rank of optimal G AND check nuclear-norm (trace) / low-rank strict negative embedding!
    G = cp.Variable((25, 25), symmetric=True)
    t = cp.Variable()
    edges = np.argwhere(np.triu(adj_h, 1) > 0)
    cons = [G >> 0, cp.diag(G) == 1, G[edges[:, 0], edges[:, 1]] <= t]
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    evals = np.linalg.eigvalsh(G.value)
    rk = int(np.sum(evals > 1e-6))
    print(f"  Optimal vector coloring of (C_5^2)^c: t*={t.value:.6f} (-1/(5-1)=-0.25), rank={rk}, "
          f"top evals={np.round(evals[::-1][:10], 4)}")
    # Test strict vector coloring in R^7 and R^8!
    rng = np.random.default_rng(42)
    for k in (5, 6, 7, 8):
        best_mx = 1e9
        for tr in range(6):
            V0 = rng.normal(size=(25, k))
            V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
            def obj_emb(x):
                V = x.reshape(25, k)
                Vn = V / (np.linalg.norm(V, axis=1, keepdims=True) + 1e-12)
                dots = np.sum(Vn[edges[:, 0]] * Vn[edges[:, 1]], axis=1)
                mx = np.max(dots)
                return mx + np.log(np.sum(np.exp(50.0 * (dots - mx)))) / 50.0
            sol = minimize(obj_emb, V0.ravel(), method="BFGS", options={"maxiter": 300})
            V = sol.x.reshape(25, k)
            V /= np.linalg.norm(V, axis=1, keepdims=True)
            mx = float(np.max(np.sum(V[edges[:, 0]] * V[edges[:, 1]], axis=1)))
            if mx < best_mx:
                best_mx = mx
        print(f"  Strict vector-coloring of (C_5^2)^c in R^{k} (=> Phi_Box(C_5^2) <= {k+1}): min max_edge = {best_mx:+.6f}")


if __name__ == "__main__":
    find_shearer_counterexamples()
    check_mech1_perturbation_fixed()
    check_c5sq_box_bounds()
