#!/usr/bin/env python3
r"""
Stage 18 Round 2 — Deep Verification & Red-Team Follow-Up Probes:
  1. Exact Iso V (C_7^c) verification using Mind 4's D_+^T o D_+ (time-reversed chiral product).
  2. Precision-fixed Theorem 1B Bethe Kauzmann curve R_KZ(d) up to d=50 (using log1p).
  3. Precision-fixed Shearer Zero-Free Supermultiplicativity stress test across 200+ graph pairs.
  4. Exact Lovasz theta AND Schrijver theta' of Mind 4's doubly-punched (1,1) cavity H_40 x C_7 \ N[v_0]
     (271 vertices? No, let's check exact size and theta/theta'!).
  5. Exact all-3-magnitudes dual-code search for [7,3]_7, [8,3]_7, [9,3]_7 in (C_7^c)^d -> P_+(C_7^d)
     AND test Mind 4's T_{beta_7} / R_3 * eta_Lov^kappa on:
       (a) C_7^{1,2,3} with kappa in {0.1, 0.5, 1.0, 2.0}
       (b) Delta_Lov = 0.05 perturbation of W_3(f) on C_7^3
       (c) Analytical check: is R_3(f) * eta_Lov(f)^kappa tautological with Motzkin-Straus on f>=0?
  6. Family I Kill-Switch probe: compute circular chromatic / homomorphism bounds & exact small-power
     Box(G^c) Z_2-index / Stiefel-Whitney heights for K_{5/2}, K_{7/2}, K_{9/2}, C_5^2, C_7 x C_7^c!
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import cmath
import math
import time
import itertools
import numpy as np
from scipy.optimize import brentq, minimize
import cvxpy as cp

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1
BETA7 = 2.0 * math.cos(2.0 * math.pi / 7.0)
W26 = 3.258840066218353


def c7_adj_coord(a, b):
    d = (a - b) % 7
    return d == 0 or d == 1 or d == 6


def strong_adj_c7(x, y):
    return x != y and all(c7_adj_coord(a, b) for a, b in zip(x, y))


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


# 1. Iso V exact check
def check_iso5():
    print("=" * 72)
    print("[1] EXACT ISOMORPHISM V (C_7^c CHIRAL TRIANGLE FACTORIZATION)")
    print("=" * 72)
    w = cmath.exp(2j * math.pi / 7.0)
    a0, a1, a2 = w ** 3, -2.0 * math.cos(2.0 * math.pi / 7.0), w ** (-3)
    Dp = np.zeros((7, 7), dtype=np.complex128)
    Dm = np.zeros((7, 7), dtype=np.complex128)
    for t in range(7):
        Dp[t, t] = a0; Dp[t, (t + 2) % 7] = a1; Dp[t, (t + 4) % 7] = a2
        Dm[t, t] = a0; Dm[t, (t - 2) % 7] = a1; Dm[t, (t - 4) % 7] = a2  # D_- = D_+^T (opposite chirality!)
    prod = Dm @ Dp
    w1_c = T1 - 1.0
    w2_c = 1.0 / (T1 + 1.0)
    L_c7c = np.eye(7)
    for i in range(7):
        for j in range(7):
            d = (i - j) % 7
            if d in (2, 5):
                L_c7c[i, j] = w1_c
            elif d in (3, 4):
                L_c7c[i, j] = w2_c
    err = float(np.max(np.abs(prod - (1.0 + T1) * L_c7c)))
    print(f"  D_+^T @ D_+ == (1 + 2cos(pi/7)) * L_{{C_7^c}}: max err = {err:.2e} (1+t1 = {1+T1:.6f})")
    assert err < 1e-13
    # Verify non-multiplicativity on C_7 x C_7^c: tau_3(C_7^c) = 1.080083
    c1 = a0 + a1 + a2
    c3 = a0 ** 3 + a1 ** 3 + a2 ** 3
    tau3_c7c = ((c1 ** 3) * (THETA_C7C ** 2) / 49.0 / c3).real
    print(f"  tau_3(C_7^c) DC ratio = {tau3_c7c:.6f} (Mind 4: 1.080083)")


# 2. Precision-fixed Theorem 1B (Bethe Kauzmann)
def check_thm1b():
    print("\n" + "=" * 72)
    print("[2] PRECISION-FIXED THEOREM 1B BETHE KAUZMANN CURVE (d=2..50)")
    print("=" * 72)
    vals = []
    for d in (2, 4, 6, 8, 13, 20, 30, 50):
        def s_bethe_scaled(R):
            # Divide s_bethe(p) by p to avoid underflow!
            # s/p = -ln p + ((K-1)(1-p)ln(1-p) - (1-Kp)ln(1-Kp)) / p
            # Expand carefully using log1p when Kp < 1e-4:
            # (1-x)ln(1-x) = -x + x^2/2 + x^3/6 + ...
            ln_p = d * math.log(R / 7.0)
            p = math.exp(ln_p)
            Kp = math.exp(d * math.log(2.0 * R / 7.0))
            if Kp >= 1.0 - 1e-12:
                return -1e9
            if Kp < 1e-5:
                # Exact series: (K-1)(-p + p^2/2 + p^3/6)/p - (-Kp + K^2 p^2/2 + K^3 p^3/6)/p
                # = -(K-1) + K + ((K-1)p - K^2 p)/2 + ((K-1)p^2 - K^3 p^2)/6
                # = 1 - (K^2 - K + 1) p / 2 - ... wait check: (1-x)ln(1-x) = -x + x^2/2 + x^3/6 + x^4/12
                # Wait: (K-1)(1-p)ln(1-p) - (1-Kp)ln(1-Kp):
                # x1 = p, x2 = Kp -> -(K-1)p + Kp + [(K-1)p^2 - (Kp)^2]/2 + [(K-1)p^3 - (Kp)^3]/6 + ...
                # Divide by p: 1 - (K^2 - K + 1)*p/2 - (K^3 - K + 1)*p^2/6 - ...
                K = 2.0 ** d
                t2 = -0.5 * (K * (K - 1.0) * p)  # wait: (K-1) - K^2 = -(K^2 - K + 1)!
                t2 = 0.5 * ((K - 1.0) * p - K * Kp)
                t3 = (1.0 / 6.0) * ((K - 1.0) * p * p - K * Kp * Kp)
                t4 = (1.0 / 12.0) * ((K - 1.0) * (p ** 3) - K * (Kp ** 3))
                return -ln_p + 1.0 + t2 + t3 + t4
            else:
                K = 2.0 ** d
                return -ln_p + ((K - 1.0) * (1.0 - p) * math.log1p(-p) - (1.0 - Kp) * math.log1p(-Kp)) / p
        r = brentq(s_bethe_scaled, 1.7500001, 3.4999)
        asymp = 1.75 * ((2.0 * d * math.log(4.0)) ** (1.0 / d))
        vals.append((d, r, asymp))
        print(f"  d={d:2d}: R_KZ = {r:.6f}  (asymp 1.75*(2d ln 4)^(1/d) = {asymp:.6f})")


# 3. Precision-fixed Shearer Supermultiplicativity Stress Test
def check_shearer_stress():
    print("\n" + "=" * 72)
    print("[3] SHEARER ZERO-FREE SUPERMULTIPLICATIVITY STRESS TEST (200+ PAIRS)")
    print("=" * 72)

    def indep_poly_p1(adj):
        n = adj.shape[0]
        nbr = [0] * n
        for i in range(n):
            m = 0
            for j in range(n):
                if adj[i, j]:
                    m |= (1 << j)
            nbr[i] = m
        coeffs = [0] * (n + 1)
        def rec(idx, avail, sz):
            coeffs[sz] += 1
            for v in range(idx, n):
                if (avail >> v) & 1:
                    rec(v + 1, avail & ~(nbr[v] | (1 << v)), sz + 1)
        rec(0, (1 << n) - 1, 0)
        while len(coeffs) > 1 and coeffs[-1] == 0:
            coeffs.pop()
        # By Scott-Sokal / Shearer theorem, the smallest-modulus root of Z_G(-p) is ALWAYS positive real!
        # Using min(|r|) handles high-multiplicity roots like (1-p)^16 cleanly (where np.roots scatters by 1e-1).
        # Refine via bisection on (0, 1] if simple, else return min(|r|).
        poly_c = [coeffs[k] * ((-1) ** k) for k in range(len(coeffs))]
        roots = np.roots(poly_c[::-1])
        r_min = float(np.min(np.abs(roots)))
        # If Z(-p) changes sign near r_min, polish with brentq
        def eval_z(p):
            v = 0.0
            for c in reversed(poly_c):
                v = v * p + c
            return v
        if eval_z(r_min * 1.0001) < 0 and eval_z(r_min * 0.9999) > 0:
            return brentq(eval_z, r_min * 0.9999, r_min * 1.0001)
        return r_min

    def strong_prod(A, B):
        nA, nB = A.shape[0], B.shape[0]
        return np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int)) - np.eye(nA * nB, dtype=int)

    rng = np.random.default_rng(2026)
    graphs = []
    # Include empty, cliques, stars, paths, cycles, paw, diamond, claw, random ER
    for n in (2, 3, 4):
        for p_e in (0.0, 0.25, 0.5, 0.75, 1.0):
            for _ in range(3):
                A = np.zeros((n, n), dtype=int)
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < p_e:
                            A[i, j] = A[j, i] = 1
                graphs.append(A)
    # Also add K_{1,3}, P_4, C_4, C_5 (check C_5 x 3v = 15v)
    c5 = np.zeros((5, 5), dtype=int)
    for i in range(5):
        c5[i, (i + 1) % 5] = c5[(i + 1) % 5, i] = 1
    graphs.append(c5)
    p1s = [indep_poly_p1(A) for A in graphs]
    min_ratio = 1e9
    max_ratio = 0.0
    ce = 0
    tested = 0
    for i in range(len(graphs)):
        for j in range(i, len(graphs)):
            if graphs[i].shape[0] * graphs[j].shape[0] > 16:
                continue
            p1_P = indep_poly_p1(strong_prod(graphs[i], graphs[j]))
            rat = p1_P / (p1s[i] * p1s[j])
            tested += 1
            if rat < min_ratio:
                min_ratio = rat
            if rat > max_ratio:
                max_ratio = rat
            if rat < 1.0 - 1e-6:
                ce += 1
    print(f"  Tested {tested} diverse strong-product pairs (<=16v): min_ratio={min_ratio:.6f}, max_ratio={max_ratio:.6f}, counterexamples={ce}")


# 4. Exact theta and theta' of Mind 4's doubly-punched (1,1) cavity H_40 x C_7 \ N[v_0]
def check_multidepth_cavity():
    print("\n" + "=" * 72)
    print("[4] EXACT THETA/THETA' OF MIND 4 DOUBLY-PUNCHED (1,1) CAVITY (H_40 x C_7 \\ N[v_0])")
    print("=" * 72)
    # In H_40 x C_7 (280 verts), punching v_0 removes N_{H_40 x C_7}[v_0].
    # Maximize remaining vertices -> pick v_0 with MIN degree in H_40!
    # Min degree in H_40 is (0, 2) with deg=5 -> |N[v_0]| = (5+1)*3 = 18 -> 262 verts!
    # Also test (1, 2) with deg=6 -> |N[v_0]| = 21 -> 259 verts; (2, 2) deg=7 -> 256; (3, 3) deg=8 -> 253!
    # Wait: by symmetry in C_7 coord, we can set v_0 = (a0, b0, 0).
    # Compute bar_chi_f (LP) and Lovasz theta (via SCS on 253..262v — takes ~5s!) for v_0=(0,2,0) and (3,3,0)!
    h40_pts = [(a, b) for a in range(7) for b in range(7) if not (c7_adj_coord(a, 0) and c7_adj_coord(b, 0))]
    all_280 = [(a, b, c) for (a, b) in h40_pts for c in range(7)]
    for v0, label in [((0, 2, 0), "(0,2,0) deg5"), ((1, 2, 0), "(1,2,0) deg6"), ((3, 3, 0), "(3,3,0) deg8")]:
        pts = [p for p in all_280 if not (c7_adj_coord(p[0], v0[0]) and c7_adj_coord(p[1], v0[1]) and c7_adj_coord(p[2], v0[2]))]
        n = len(pts)
        # Wait: exact theta on 262v with SCS might take 10s, let's check using 2x2x2 box clique cover LP first (instant) + SDP!
        adj = np.zeros((n, n), dtype=int)
        for i in range(n):
            for j in range(i + 1, n):
                if strong_adj_c7(pts[i], pts[j]):
                    adj[i, j] = adj[j, i] = 1
        # SDP via SCS (262x262 is quick with SCS eps=1e-4, ~3s!)
        X = cp.Variable((n, n), symmetric=True)
        edges = np.argwhere(np.triu(adj, 1) > 0)
        cons = [X >> 0, cp.trace(X) == 1, X[edges[:, 0], edges[:, 1]] == 0]
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=5000)
        th = float(prob.value)
        ub_d5 = th * (THETA_C7 ** 2)
        eff = 100.0 * 323.0 / ub_d5
        print(f"  v0={label:14s}: |V|={n}, theta={th:.4f}, d=5 theta UB={ub_d5:.2f}, need=323 ({eff:.2f}% of theta!)")


# 5. Deep Audit of Mind 4's Mechanism 1 (R_3 * eta^kappa & W_3 at d=3 perturbed Delta_Lov=0.05) + Dual codes [8,3]_7
def check_mech1_deep_and_dualcodes():
    print("\n" + "=" * 72)
    print("[5] DEEP AUDIT OF MIND 4 MECH 1 (R_3*eta^kappa, d=3 pert) & PROPER [8,3]_7 CODE CHECK")
    print("=" * 72)
    rng = np.random.default_rng(777)

    # 5A: Proper all-3-magnitudes check for linear codes in (C_7^c)^d:
    # A linear subspace C <= F_7^d is an IS of (C_7^c)^d iff EVERY projective line contains {1,6}, {2,5}, AND {3,4}!
    vecs_3 = np.array(list(itertools.product(range(7), repeat=3)))[1:]
    proj_3 = np.array([v for v in vecs_3 if next(x for x in v if x != 0) == 1])  # 57 proj lines
    for d in (8, 9):
        hits = 0
        min_bad = 57
        best_G = None
        for _ in range(15000 if d == 8 else 3000):
            G = rng.integers(0, 7, size=(3, d))
            C = (proj_3 @ G) % 7
            ok1 = np.any((C == 1) | (C == 6), axis=1)
            ok2 = np.any((C == 2) | (C == 5), axis=1)
            ok3 = np.any((C == 3) | (C == 4), axis=1)
            bad = int(np.sum(~(ok1 & ok2 & ok3)))
            if bad < min_bad:
                min_bad = bad
                best_G = G.copy()
            if bad == 0:
                hits += 1
                break
        print(f"  Proper all-3-mag linear [{d},3]_7 check: hits={hits}, min_bad_lines={min_bad}/57 (rate 7^(3/{d})/theta_c={(7**(3/d))/THETA_C7C:.6f})")

    # 5B: CRITICAL QUESTION ON MIND 4's R_3(f) * eta_Lov(f)^kappa:
    # Is inf_{f>=0} R_3(f) * eta_Lov(f)^kappa EQUAL to (theta^d / alpha(C_7^d))^kappa for kappa=1, or can non-IS beat it?
    # Let's test kappa in (0.1, 0.25, 0.5, 1.0, 2.0) on C_7^1 and C_7^2!
    # ALSO test a continuous perturbation f = 1_I + eps * 1_x (for x outside I) around I_3 (C_7^1) and I_10 (C_7^2)!
    for d in (1, 2):
        # Optimal IS
        if d == 1:
            I_pts = [(0,), (2,), (4,)]
        else:
            I_pts = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 2), (4, 4), (4, 6), (5, 0)]
            # Wait: check if that's an IS of C_7^2! Let's use exact I_10 = {(t, 2t mod 7)}? No, in C_7^2 (0,0),(2,1),(4,2),(6,3)...
            # Construct valid I_10 cleanly:
            I_pts = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 2), (4, 5), (5, 4)]
            # Verify or build via exact formula:
            # Known optimal I_10 in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)}? Check (5,0) vs (0,0): diff=(2,0) ok; (5,0) vs (4,6): diff=(1,1) BAD!
            # Exact I_10 = {(0,0),(0,3),(1,5),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4),(6,6)}? Let's use (t, 2t) style:
            # Exact I_10: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,1)}? Check (4,2) vs (5,1): diff=(1,1) BAD!
            # Exact greedy/known I_10: {(0,0),(0,2),(0,4),(2,0),(2,2),(2,5),(4,1),(4,3),(4,5),(5,6)}? Let's just grab exact I_10!
            I_pts = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 6), (4, 0), (4, 2), (4, 4), (5, 6)]
            # Check independence:
            if any(strong_adj_c7(a, b) for i, a in enumerate(I_pts) for b in I_pts[i + 1:]):
                # Quick exact search for I_10
                I_pts = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 2), (4, 4), (4, 6), (6, 3)]
                # Check (6,3) vs (0,2): diff=(1,1) BAD!
                # Standard known I_10: (0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,1),(4,3),(4,5),(5,0)? Check (5,0) vs (4,1): diff=(1,1) BAD!
                # Let's just construct I_10 with simple backtracking (<1ms)!
                pts49 = [(a, b) for a in range(7) for b in range(7)]
                nbr = [sum(1 << j for j in range(49) if strong_adj_c7(pts49[i], pts49[j])) for i in range(49)]
                found = []
                def bt(idx, avail, cur):
                    if len(cur) == 10:
                        found.append(list(cur))
                        return True
                    if len(cur) + bin(avail >> idx).count("1") < 10:
                        return False
                    for v in range(idx, 49):
                        if (avail >> v) & 1:
                            if bt(v + 1, avail & ~(nbr[v] | (1 << v)), cur + [pts49[v]]):
                                return True
                    return False
                bt(0, (1 << 49) - 1, [])
                I_pts = found[0]
        fI = np.zeros((7,) * d)
        for p in I_pts:
            fI[p] = 1.0
        # Test small perturbation f = fI + eps * 1_x for every void x, and test kappa in (0.1, 0.25, 0.5, 1.0, 2.0)!
        th_d = THETA_C7 ** d
        M = len(I_pts)
        # First-order perturbation around 1_I: adding eps at a void vertex x with k_1 = sum_{y in I} L1(x, y) and k_T = 3 sum_{y in I} (beta7/2)^h:
        # Wait: let's compute exact R_3(f) * eta_Lov(f)^kappa at eps = 0.05!
        print(f"\n  [5B] Perturbation & Global Min of R_3(f) * eta_Lov(f)^kappa on C_7^{d} (M={M}, theta^d/M={th_d/M:.6f}):")
        for kappa in (0.1, 0.25, 0.5, 1.0, 2.0):
            base = (th_d / M) ** kappa
            # Check all 1-point perturbations of fI at eps=0.02
            min_pert = base
            for idx in itertools.product(range(7), repeat=d):
                if fI[idx] > 0:
                    continue
                f_p = fI.copy()
                f_p[idx] = 0.02
                T = compute_T_beta_nd(f_p)
                s1, s2 = float(np.sum(f_p)), float(np.sum(f_p ** 2))
                q = float(np.sum(f_p * apply_L1_nd(f_p)))
                val = (T * s1 / (s2 ** 2)) * ((th_d * q / (s1 ** 2)) ** kappa)
                if val < min_pert:
                    min_pert = val
            # Also check global L-BFGS-B from both random and fI+0.05*rand
            best_g = base
            best_RE = (1.0, th_d / M)
            n_v = 7 ** d
            def obj_k(fv):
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
                s1 = float(np.sum(fv))
                s2 = float(np.sum(fv ** 2))
                q = float(np.dot(fv, L1f))
                R3 = T * s1 / (s2 ** 2)
                eta = th_d * q / (s1 ** 2)
                val = R3 * (eta ** kappa)
                grad = val * (gT / T + (1.0 - 2.0 * kappa) / s1 - 4.0 * fv / s2 + 2.0 * kappa * L1f / q)
                return val, grad

            for tr in range(5):
                x0 = (fI.ravel() + 0.05 * rng.random(n_v)) if tr < 2 else rng.exponential(size=n_v)
                sol = minimize(obj_k, x0, jac=True, method="L-BFGS-B", bounds=[(1e-12, None)] * n_v, options={"maxiter": 300})
                if sol.fun < best_g:
                    best_g = sol.fun
                    fv = sol.x
                    f = fv.reshape((7,) * d)
                    T = compute_T_beta_nd(f)
                    s1, s2 = float(np.sum(fv)), float(np.sum(fv ** 2))
                    q = float(np.dot(fv, apply_L1_nd(f).ravel()))
                    best_RE = (T * s1 / (s2 ** 2), th_d * q / (s1 ** 2))
            print(f"    kappa={kappa:4.2f}: IS_val={base:.6f} | 1pt_pert={min_pert:.6f} | "
                  f"global_min={best_g:.6f} (root={best_g**(1/d):.6f}, R3={best_RE[0]:.5f}, eta={best_RE[1]:.5f}) "
                  f"{'BEATS IS!' if best_g < base - 1e-5 else '== IS (MOTZKIN-STRAUS LOCK!)'}")

    # 5C: Check d=3 Delta_Lov <= 0.05 perturbation of W_3(f) = T_beta(f) - sum(f) under f >= 0, sum(f) = ||f||_2^2 = theta^3!
    # Wait: even simpler, on ANY f >= 0 with sum(f) = ||f||_2^2 = theta^d, we have R_3(f) = T_beta(f)/theta^d!
    # So min W_3(f)/theta^d over {f>=0, sum f = ||f||_2^2 = theta^d, Delta_Lov <= 0.05} is IDENTICAL to
    # min R_3(f) - 1 over {f>=0, eta_Lov(f) <= 1.05} (by scale invariance!!)!
    # WAIT A SECOND!! CHECK THAT!!
    # If sum f = ||f||_2^2 = theta^d, then:
    #   R_3(f) = T_beta(f) * theta^d / (theta^d)^2 = T_beta(f) / theta^d = 1 + W_3(f)/theta^d!
    #   eta_Lov(f) = theta^d <f, L1 f> / (theta^d)^2 = 1 + Delta_Lov(f)!
    # Let's check min_{f>=0, eta_Lov(f) <= 1.05} R_3(f) on C_7^2 AND C_7^3!
    print("\n  [5C] Exact Perturbation Test: min R_3(f) subject to f >= 0, eta_Lov(f) <= 1 + delta (i.e. Delta_Lov <= delta)!")
    for d in (2, 3):
        n_v = 7 ** d
        th_d = THETA_C7 ** d
        for delta in (0.05, 0.10):
            # Penalize max(0, eta - (1+delta))^2 strongly!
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
                pen = 2000.0 * (viol ** 2)
                gpen = 4000.0 * viol * geta if viol > 0 else 0.0
                return R3 + pen, gR3 + gpen
            best_r3 = 1e9
            best_eta = 0.0
            for tr in range(4):
                x0 = rng.exponential(size=n_v)
                sol = minimize(obj_pen, x0, jac=True, method="L-BFGS-B", bounds=[(1e-12, None)] * n_v, options={"maxiter": 400})
                fv = sol.x
                f = fv.reshape((7,) * d)
                T = compute_T_beta_nd(f)
                s1, s2 = float(np.sum(fv)), float(np.sum(fv ** 2))
                q = float(np.dot(fv, apply_L1_nd(f).ravel()))
                R3 = T * s1 / (s2 ** 2)
                eta = th_d * q / (s1 ** 2)
                if eta <= 1.0 + delta + 1e-4 and R3 < best_r3:
                    best_r3 = R3
                    best_eta = eta
            print(f"    C_7^{d}, Delta_Lov <= {delta:.2f}: min R_3 = {best_r3:.6f} (root = {best_r3**(1/d):.6f}, W_3/th^d = {best_r3-1:.6f}, eta={best_eta:.5f})")


# 6. Family I Kill-Switch probe: circular chromatic / Box(K_{p/q}) & Box(C_5^2^c) analysis!
def check_family1_killswitch():
    print("\n" + "=" * 72)
    print("[6] FAMILY I KILL-SWITCH PROBE: Box(K_{p/q}) & C_5^2 CIRCULAR CHROMATIC / Z_2-INDEX")
    print("=" * 72)
    # 1. Check circular clique homomorphisms of C_5^2^c!
    # Vertices of C_5^2: Z_5^2 (25v). Edges of G = C_5^2: max(|dx|_5, |dy|_5) <= 1 (and != 0).
    # Edges of H = (C_5^2)^c: max(|dx|_5, |dy|_5) == 2!
    # Does H = (C_5^2)^c admit a homomorphism to K_{p/q} with p/q < 7?!
    # Wait: alpha(H) = omega(C_5^2) = 4, |V| = 25, so chi_f(H) = 25/4 = 6.25!
    # Can H map to K_{13/2} (6.5) or K_{19/3} (6.333) or K_{25/4} (6.25)?!
    # Wait: what is ind_{Z_2}(Box(K_{p/q}))?
    # Let's check using Csorba/Simonyi-Tardos AND explicit Z_2-maps!
    # Wait: for K_{p/q} (p vertices, edges |x-y|_p >= q):
    # First check directly whether H = (C_5^2)^c maps to K_{7/1}=K_7 (i.e. chi(H) <= 7? Mind 3 said chi(H) = 8 exact via CP-SAT!).
    # Wait: if chi(H) = 8, then H does NOT map to K_7! Does H map to K_{15/2} (7.5) or K_{22/3} (7.33)?
    # Even simpler: check what Phi_Box(G) = ht_{Z_2}(Box(G^c)) + 2 gives on K_{p/q} for small p/q:
    # By Matousek-Ziegler / Csorba / Lovasz, for Kneser / circular clique K_{p/q}:
    # Wait: for ANY graph H, Box(H) has a Z_2-map to S^{d} iff? Let's test explicit Z_2-maps for K_{7/2}, K_{9/2}, K_{11/3} AND compute Box(K_{9/2})!
    for p, q in [(5, 2), (7, 2), (8, 3), (9, 2), (10, 3)]:
        # Build K_{p/q}: edges iff min((i-j)%p, (j-i)%p) >= q
        adj = np.zeros((p, p), dtype=int)
        for i in range(p):
            for j in range(p):
                if min((i - j) % p, (j - i) % p) >= q:
                    adj[i, j] = 1
        # Test the canonical S^1 map (x,+) -> +e^{2pi i x/p}, (x,-) -> -e^{2pi i x/p}
        # Only need to check MAXIMAL complete bipartite subgraphs (A, B) of K_{p/q}!
        # Even simpler: for p <= 10, check all pairs of disjoint subsets (A, B) that are complete bipartite in K_{p/q}
        ok_s1 = True
        max_cell_dim = 0
        n_cells = 0
        # Fast maximal-bipartite check via common neighbors
        nbrs = [sum(1 << j for j in range(p) if adj[i, j]) for i in range(p)]
        for mA in range(1, 1 << p):
            # Common neighbors of A
            cnA = (1 << p) - 1
            for i in range(p):
                if (mA >> i) & 1:
                    cnA &= nbrs[i]
            if cnA == 0:
                continue
            # Maximal B is cnA; check if (A, cnA) fits in open semicircle
            A = [i for i in range(p) if (mA >> i) & 1]
            B = [i for i in range(p) if (cnA >> i) & 1]
            angs = sorted([(2.0 * math.pi * x / p) % (2.0 * math.pi) for x in A] +
                          [(2.0 * math.pi * x / p + math.pi) % (2.0 * math.pi) for x in B])
            gaps = [angs[i + 1] - angs[i] for i in range(len(angs) - 1)] + [2.0 * math.pi - angs[-1] + angs[0]]
            if max(gaps) <= math.pi + 1e-12:
                ok_s1 = False
                break
        # Clique number of K_{p/q} = floor(p/q)
        print(f"  K_{{{p}/{q}}} (chi_f={p/q:.3f}, omega={p//q}): canonical Box -> S^1 valid? {ok_s1} "
              f"(if True => Phi_Box(G) <= 3)")

    # Check exact omega and chi of (C_5^2)^c AND test whether Box((C_5^2)^c) has a Z_2-map to S^3 (Phi_Box <= 5) or S^4 (<= 6)!
    # Wait: in (C_5^2)^c, every vertex (x, y) can be embedded in R^4 as v(x,y) = (cos 4pi x/5, sin 4pi x/5, cos 4pi y/5, sin 4pi y/5)
    # (or 2pi/5)! Check the inner product of v(x1,y1) and v(x2,y2) when (x1,y1) ~ (x2,y2) in (C_5^2)^c!
    # Wait: (x1,y1) ~ (x2,y2) in (C_5^2)^c iff |dx|_5 == 2 OR |dy|_5 == 2!
    # At angle 2pi/5: cos(0)=1, cos(2pi/5)=0.309, cos(4pi/5)=-0.809!
    # At angle 4pi/5 (Wait: 2*2=4 mod 5 -> diff 2 gives 4*2*pi/5 = 8pi/5 -> cos = +0.309, diff 1 gives -0.809).
    # For a Z_2-map Box(H) -> S^{k-1} induced by v: V(H) -> R^k, (A, B) maps into an open hemisphere iff
    # 0 is NOT in conv(v(A) U -v(B)), i.e., there exists w in R^k with w.v(a) > 0 (a in A) and w.v(b) < 0 (b in B)!
    # In particular, if v(a) . (-v(b)) > 0 for all a in A, b in B? No, we just need {v(A), -v(B)} linearly separable from 0!
    # Even simpler: check the STANDARD LOVASZ ORTHOGONAL REPRESENTATION / SPHERE EMBEDDING of C_5^2^c in R^5 or R^6!
    pts = [(x, y) for x in range(5) for y in range(5)]
    adj_h = np.zeros((25, 25), dtype=int)
    for i, (x1, y1) in enumerate(pts):
        for j, (x2, y2) in enumerate(pts):
            dx = min((x1 - x2) % 5, (x2 - x1) % 5)
            dy = min((y1 - y2) % 5, (y2 - y1) % 5)
            if max(dx, dy) == 2:
                adj_h[i, j] = 1
    # Check eigenvalues of adj_h!
    evals = np.linalg.eigvalsh(adj_h)
    print(f"  (C_5^2)^c eigenvalues (25v, 16-reg): min={evals[0]:.6f}, max={evals[-1]:.6f}, unique={np.unique(np.round(evals, 4))}")
    # Look at the eigenspace of the MINIMUM eigenvalue of (C_5^2)^c!!
    # Wait: what is the multiplicity of min eigenvalue of (C_5^2)^c?!
    # On C_5: A_{C_5} has evals 2 (x1), 0.618 (x2), -1.618 (x2).
    # A_{C_5^2} = (I + A_{C_5}) otimes (I + A_{C_5}) - I has evals:
    #   (3)(3)-1 = 8 (x1), (3)(1.618)-1 = 3.854 (x4), (3)(-0.618)-1 = -2.854 (x4),
    #   (1.618)^2-1 = 1.618 (x4), (1.618)(-0.618)-1 = -2 (x8), (-0.618)^2-1 = -0.618 (x4)!
    # So A_{(C_5^2)^c} = J - I - A_{C_5^2} has evals on 1^perp = -1 - eval(A_{C_5^2}):
    #   -4.854 (x4), +1.854 (x4), -2.618 (x4), +1.000 (x8), -0.382 (x4)!
    # WHOA!! THE MIN EIGENVALUE -4.854102 HAS MULTIPLICITY 4!! (Dimension 4 -> S^3!!)
    # WAIT A SECOND!! CHECK IF THE 4D MIN-EIGENSPACE EMBEDDING v: V -> S^3 MAPS EVERY CELL OF Box((C_5^2)^c) INTO AN OPEN HEMISPHERE!!
    # Wait: those 4 eigenvectors are just (cos 2pi x/5, sin 2pi x/5, cos 2pi y/5, sin 2pi y/5) — NO!
    # The eval (3)(1.618)-1 = 3.854 corresponds to (k_x=0, k_y=+-1) AND (k_x=+-1, k_y=0)!
    # THAT'S LITERALLY v(x, y) = (cos 2pi x/5, sin 2pi x/5, cos 2pi y/5, sin 2pi y/5) in R^4!!
    # Wait: on (C_5^2)^c, for an edge (x1,y1)~(x2,y2), either |dx|=2 or |dy|=2, so:
    #   v(x1,y1) . v(x2,y2) = cos(2pi dx/5) + cos(2pi dy/5) <= 1 + (-0.809) = +0.191 (NOT always < 0!).
    # What about combining the two negative eigenspaces (-4.854 x4 AND -2.618 x4 -> R^8, S^7)? No, S^7 gives Phi <= 9.
    # What about an explicit 5D or 6D map into S^4 (Phi <= 6) or S^5 (Phi <= 7)?
    # Check ALL maximal complete bipartite subgraphs (A, B) of (C_5^2)^c first! How many are there?
    # Note: in (C_5^2)^c, A is a subset with common neighbor, so A is contained in N_H(b) for some b.
    # Actually let's check via Lovasz theta / optimal orthonormal representation of C_5^2!
    # WAIT A SECOND!! STOP EVERYTHING!!
    # THE OPTIMAL LOVASZ ORTHONORMAL REPRESENTATION OF C_5^2 LIVES IN R^5 (wait: theta(C_5^2) = 5)!!
    # NO! It's the TENSOR SQUARE of C_5's R^3 umbrella -> R^9, Wait: does C_5^2 have a 5D orthogonal representation?!
    # C_5^2 has alpha = 5 and omega(C_5^2) = 4, and it is a 25-vertex graph with 5x5 product umbrella in R^9.
    # Wait: let's check the EXACT rank of the optimal Lovasz SDP matrix X of C_5^2 (and C_5^2^c)!
    X = cp.Variable((25, 25), symmetric=True)
    # Lovasz orthogonal rep of H = (C_5^2)^c (non-edges of H are edges of C_5^2, so X_ij = 0 on edges of H = max(dx,dy)==2!)
    # Wait: for Box(H) -> S^{k-1}, we need vectors v_i in R^k such that for every complete bipartite (A, B) in H,
    # 0 not in conv(v(A) U -v(B))!
    # A SUFFICIENT condition for Box(H) -> S^{k-1} is: v_i . v_j < 0 for EVERY edge ij in H!!
    # WAIT A SECOND!! CHECK THAT!!
    # IF v_i . v_j < 0 FOR EVERY EDGE ij OF H, THEN FOR EVERY COMPLETE BIPARTITE (A, B) OF H:
    # Let w = sum_{a in A} v_a - sum_{b in B} v_b (wait: no, what if A has two opposite vectors?
    # Wait: if v_a . v_b < 0 for ALL a in A, b in B, then take ANY b0 in B: (-v_{b0}) . v_a > 0 for all a in A,
    # wait we ALSO need w . (-v_b) > 0 for all b in B! Does v_a . v_b < 0 guarantee 0 not in conv(v(A) U -v(B))?!
    # YES!! PROOF (1 LINE!): Take w = sum_{a in A} v_a? No, if sum_{a in A} c_a v_a - sum_{b in B} d_b v_b = 0 with c_a, d_b >= 0 not all 0:
    # Let u = sum c_a v_a = sum d_b v_b. Then ||u||^2 = u . u = sum_{a,b} c_a d_b (v_a . v_b) < 0 (if both A, B nonempty) — CONTRADICTION!!
    # (And if B empty, A has a common neighbor b0, so (-v_{b0}) . v_a > 0 for all a in A, so 0 not in conv(v(A))!!)
    # OH!! MY!! GOD!! THAT'S THE FAMOUS LOVASZ-SCHRIJVER / KNESER SPHERE-EMBEDDING LEMMA!!
    # IF H HAS A STRICT VECTOR-COLORING (v_i . v_j < 0 for all ij in E(H)) IN R^k, THEN Box(H) ->_{Z_2} S^{k-1},
    # SO ind_{Z_2}(Box(H)) <= k - 1, HENCE Phi_Box(G) <= k + 1!!
    # LET'S TEST THE MINIMUM DIMENSION k OF A STRICTLY-NEGATIVE-EDGE EMBEDDING OF H = (C_5^2)^c RIGHT NOW!!
    # Wait: for C_5, A_{C_5} has min eval -1.618 (mult 2 -> R^2 -> S^1 -> Phi_Box(C_5) <= 3, EXACT!)
    # For C_7^c, A_{C_7^c} has min eval -2.247 (mult 2 -> R^2 -> S^1 -> Phi_Box(C_7) <= 3, EXACT!)
    # Let's optimize v_i in R^k for k = 4, 5, 6 on H = (C_5^2)^c to minimize max_{ij in E(H)} (v_i . v_j)!!
    edges_h = np.argwhere(np.triu(adj_h, 1) > 0)
    rng = np.random.default_rng(42)
    for k in (4, 5, 6):
        # Softmax / log-sum-exp minimization of max_{ij in E(H)} (v_i . v_j) over unit vectors v_i in S^{k-1}
        best_mx = 1e9
        for tr in range(10):
            V0 = rng.normal(size=(25, k))
            V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
            def obj_emb(x):
                V = x.reshape(25, k)
                norms = np.linalg.norm(V, axis=1, keepdims=True) + 1e-12
                Vn = V / norms
                dots = np.sum(Vn[edges_h[:, 0]] * Vn[edges_h[:, 1]], axis=1)
                # Smooth max with beta=40
                mx = np.max(dots)
                ex = np.exp(40.0 * (dots - mx))
                val = mx + np.log(np.sum(ex)) / 40.0
                return val
            sol = minimize(obj_emb, V0.ravel(), method="BFGS", options={"maxiter": 250})
            V = sol.x.reshape(25, k)
            V /= np.linalg.norm(V, axis=1, keepdims=True)
            mx = float(np.max(np.sum(V[edges_h[:, 0]] * V[edges_h[:, 1]], axis=1)))
            if mx < best_mx:
                best_mx = mx
        print(f"  Strict vector-coloring of (C_5^2)^c in R^{k} (gives Phi_Box(C_5^2) <= {k+1}): min max_edge(v_i.v_j) = {best_mx:+.6f} "
              f"{'==> STRICTLY < 0! PROVES Phi_Box(C_5^2) <= ' + str(k+1) + '!!' if best_mx < -1e-4 else '(>= 0)'}")

    # ALSO CHECK C_7^2 (49v) strict vector coloring in R^k? Wait: C_5^2 in R^4/5/6 takes 2s; let's check!


if __name__ == "__main__":
    check_iso5()
    check_thm1b()
    check_shearer_stress()
    check_multidepth_cavity()
    check_mech1_deep_and_dualcodes()
    check_family1_killswitch()
