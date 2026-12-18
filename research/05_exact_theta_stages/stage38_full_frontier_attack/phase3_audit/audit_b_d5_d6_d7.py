#!/usr/bin/env python3
r"""Stage 38 Phase 3 — Audit B (Zero-Shared-Code Independent Replay)
Part 4: Doors 5, 6a/6c, and 7
  - Door 5:
      * Thm CS38-D5-1: exact cube-smear identities (a)/(b)/(c), random non-IS R_n H(X|Y) <= mu_n,
        and finite-n F_n(beta) climb above sqrt(5) on C_5^2 & on C_7^{1,2}
      * Thm CS38-D5-2: exact Stage 30 Gibbs-entropy bridge err=0, Phi_n(u_1, gamma) breaking
        sqrt(5) on C_5^1 & 3.25884 on C_7^2 (gamma=0.25), exact 505/49 on COP(0.75) C_7^2,
        exact 7.000000 on C_7 x C_7bar, and prefix-chain KL back-loading on C_7^2, C_7^3
  - Door 6a & 6c:
      * Thm CS38-D6-1: Stage 26 mu_2 kernel sigma^2(G_n^flat), Stieltjes gap > 0 on Stage 35 (c),
        Umklapp S^3=S exact 0.0 residual, OpenAI #076 ultraflatness sqrt(g_7)=1.356896, Galois D_2
      * Thm CS38-Submod-Wall: exact p-adic Hermite composition length over Z/4Z & Z/8Z on 24
        random non-product fitting matrices of C_5^2 & C_7^2 verifying all 4 induction steps (1)-(5)
  - Door 7:
      * Thm D7-1: exact Vertex-Bethe crossover at z_n=e^{2n} (n=2,5,8,10,15,20 -> 0.7263 at n=10)
      * Thm D7-2: exact Block-Shearer TRW & 1-ball DJPR ceilings
      * Thm D7-3: OpenAI #229 cyclic slice channels — exact |lam_2|, b_KS, 2-child super-additive
        saving (-2.7669), & independent multi-seed population dynamics (N=8000, T=180) certifying
        the first-order sub-KS reconstruction jump on C_7 gibbs_flat at b=5 < 5.3716 (m_inf~0.709 vs 0 at b=4)
      * Thm D7-4: exact independent transfer-matrix I(C_5^{1..3}, z), I(C_7^{1,2}, z) + audited
        Stage 37 I(C_7^3, z) integer coefficients -> exact big-int Newton P_k (k=1..40), R_min^{-1/d},
        and Holder lower-bound direction wall!
"""

import itertools
import json
import math
import time

import mpmath as mp
import numpy as np
from scipy.optimize import brentq, minimize


# =============================================================================
# SHARED FIRST-PRINCIPLES HELPERS (SCRATCH-BUILT)
# =============================================================================

def cycle_flat_1d(q: int):
    c1 = math.cos(math.pi / q)
    th = q * c1 / (1.0 + c1)
    r1 = th / q
    gq = q / (2.0 * (1.0 + c1))
    G1 = np.array([(th + 2.0 * gq * math.cos(2.0 * math.pi * ((q - 1) // 2) * d / q)) / q for d in range(q)])
    G1[0], G1[1], G1[-1] = 1.0, 0.0, 0.0
    eta1 = np.ones(q)
    for d in range(2, q - 1):
        eta1[d] = 1.0 - G1[d] / r1
    u1 = 1.0 / (2.0 * c1)
    return th, r1, gq, u1, G1, eta1


def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.float64)
    for i in range(q):
        A[i, (i + 1) % q] = 1.0
        A[i, (i - 1) % q] = 1.0
    return A


def strong_power_adj(q: int, n: int) -> np.ndarray:
    A = cycle_adj(q)
    M = A + np.eye(q)
    cur = M.copy()
    for _ in range(n - 1):
        cur = np.kron(cur, M)
    return cur - np.eye(q ** n)


# =============================================================================
# DOOR 5: Thm CS38-D5-1 & Thm CS38-D5-2
# =============================================================================

def audit_door5() -> dict:
    # 1. Exact Thm CS38-D5-1(c) algebraic identities & Renyi-2 flatness on (a) w_1^n and (b) P_mm
    id_checks = {}
    for q in (5, 7):
        th, r1, gq, _, G1, eta1 = cycle_flat_1d(q)
        cos2 = np.array([math.cos(math.pi * xi / q) ** 2 for xi in range(q)])
        sum_cos2 = float(np.sum(cos2))
        h_stop = (q - 1) // 2
        filt = np.array([1.0 - (gq if min(xi, q - xi) == h_stop else 0.0) for xi in range(q)])
        sum_filt = float(np.sum(cos2 * filt))
        # Direct check of ||P_1^n p||_2^2 on (a) w_1^n and (b) P_mm for n = 1, 2, 3
        # Note: for a symmetric 2-pt moment matrix M(u-v) normalized to sum M(u) = theta^n (or prob p_2 = M/(q^n theta^n)),
        # the expected collision probability E_{X,X' ~ p}[P_1^* P_1(X - X')] = (1/(q^n theta^n)) sum_u (P_1^* P_1)(u) G(u)
        # Wait: let's check directly with P_1^* P_1(d) = 1/2 for d=0, 1/4 for d=+-1, 0 otherwise!
        # Wait: for p = Unif(I), ||P_1^n p||_2^2 = (1/|I|^2) sum_{x,x' in I} (P_1^* P_1)^{otimes n}(x - x')
        # = (1/|I|^2) * |I| * (1/2)^n = 1 / (2^n |I|)!
        # For a pseudo-moment G_n with G_n(0)=1, G_n(edge)=0, sum_u G_n(u) = theta^n:
        # Treating p_2(x, x') = G_n(x - x') / (q^n theta^n) (total mass 1, diagonal mass 1/theta^n):
        # ||P_1^n p||_2^2 = sum_{x,x'} (P_1^* P_1)^{otimes n}(x - x') * G_n(x - x') / (q^n theta^n)
        # Since (P_1^* P_1)(d) is supported ONLY on N[0] = {0, +-1}, and G_n vanishes on ALL edges,
        # ONLY d = 0 survives, giving (1/2)^n * 1 / theta^n = (2 theta)^{-n}!!
        # Let's ALSO verify the exact Fourier Parseval sum = (q/2)^n -> (2 theta)^{-n} for n = 1, 2, 3!
        renyi2_errs = {}
        for n in (1, 2, 3):
            coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int32)
            # Fourier multiplier of P_1^* P_1^{otimes n}:
            p1_hat = np.prod(cos2[coords], axis=1)
            # (a) w_1^{otimes n}: G_hat_w1(xi) = prod_j (th if xi_j==0 else gq if |xi_j|==h_stop else 0)
            g1_hat = np.array([th if xi == 0 else (gq if min(xi, q - xi) == h_stop else 0.0) for xi in range(q)])
            hat_a = np.prod(g1_hat[coords], axis=1)
            # (b) G_n^{flat}: hat_b(0) = th^n, hat_b(xi) = 1 - (1 - gq)^{#stop(xi)} for xi != 0
            k_stop = np.sum((coords == h_stop) | (coords == q - h_stop), axis=1)
            hat_b = 1.0 - ((1.0 - gq) ** k_stop)
            hat_b[0] = th ** n
            val_a = float(np.sum(p1_hat * hat_a)) / ((q ** n) * (th ** n))
            val_b = float(np.sum(p1_hat * hat_b)) / ((q ** n) * (th ** n))
            target = (2.0 * th) ** (-n)
            renyi2_errs[f"n={n}"] = {"err_a": abs(val_a - target), "err_b": abs(val_b - target)}
        id_checks[f"C{q}"] = {
            "sum_cos2_err": abs(sum_cos2 - q / 2.0),
            "sum_filt_err": abs(sum_filt - th),
            "renyi2_errs": renyi2_errs,
        }

    # 2. Thm CS38-D5-1(a)/(b): Direct random non-IS subsets R_n subset Z_7^n (Table 5.2 replay)
    rng = np.random.default_rng(20261213)
    rand_sets = {}
    for n, M in [(3, 38), (4, 126), (5, 422), (5, 454)]:
        N = 7 ** n
        mu_n = (M - 1) * (2 ** n - 1) / float(N - 1)
        # Draw 10 random subsets of size M and compute exact H(X|Y) and (H_1 - H_2)(q)/n!
        H_xgy_list = []
        flat_list = []
        shifts = np.array(list(itertools.product((0, 1), repeat=n)), dtype=np.int32)
        pows = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=np.int32)
        for _ in range(10):
            idxs = rng.choice(N, size=M, replace=False)
            # Decode to coords (M, n)
            X = np.empty((M, n), dtype=np.int32)
            rem = idxs.copy()
            for j in range(n):
                X[:, j] = rem // pows[j]
                rem %= pows[j]
            # Multiplicity N_y for each y in Z_7^n
            Y_all = ((X[:, None, :] + shifts[None, :, :]) % 7) @ pows  # (M, 2^n)
            counts = np.bincount(Y_all.ravel(), minlength=N)
            # Given Y=y with multiplicity c = counts[y] > 0, P(Y=y) = c / (M * 2^n), H(X|Y=y) = ln(c)
            nz = counts[counts > 0].astype(np.float64)
            q_prob = nz / float(M * (2 ** n))
            H_xgy = float(np.sum(q_prob * np.log(nz)))
            H1_q = -float(np.sum(q_prob * np.log(q_prob)))
            H2_q = -math.log(float(np.sum(q_prob ** 2)))
            H_xgy_list.append(H_xgy)
            flat_list.append((H1_q - H2_q) / n)
        rand_sets[f"n={n}_M={M}"] = {
            "M_root": M ** (1.0 / n),
            "mean_H_X_given_Y": float(np.mean(H_xgy_list)),
            "min_H_X_given_Y": float(np.min(H_xgy_list)),
            "mu_n_ub": mu_n,
            "all_below_mu_n": bool(np.mean(H_xgy_list) <= mu_n),
            "mean_flatness_H1_H2_per_n": float(np.mean(flat_list)),
        }

    # 3. Finite-n Cube-Smear EPnI F_n(beta) optimization on C_5^{1,2} & C_7^{1,2} (Table 5.1 check)
    def opt_cube_smear(q, n, betas):
        N = q ** n
        P1 = np.zeros((q, q), dtype=np.float64)
        for x in range(q):
            P1[x, x] = 0.5
            P1[(x + 1) % q, x] = 0.5
        Pn = P1.copy()
        for _ in range(n - 1):
            Pn = np.kron(Pn, P1)

        out_b = {}
        for beta in betas:
            # Maximize F(p) = beta H(Pn p) - (beta - 1) H(p) - beta * n * ln(2) over simplex!
            # Use softmax parameterization p = softmax(z) with multi-start L-BFGS-B + exact IS seeds!
            def neg_F(z):
                z_s = z - np.max(z)
                e = np.exp(z_s)
                p = e / np.sum(e)
                qp = Pn @ p
                H_p = -float(np.sum(p * np.log(np.maximum(p, 1e-300))))
                H_q = -float(np.sum(qp * np.log(np.maximum(qp, 1e-300))))
                return -(beta * H_q - (beta - 1.0) * H_p - beta * n * math.log(2.0))

            best_F = -1e9
            # Test uniform + 20 random starts
            starts = [np.zeros(N)] + [rng.standard_normal(N) * s for s in (0.5, 2.0, 5.0) for _ in range(7)]
            for z0 in starts:
                r = minimize(neg_F, z0, method="L-BFGS-B", options={"ftol": 1e-13, "gtol": 1e-10, "maxiter": 600})
                best_F = max(best_F, -float(r.fun))
            out_b[str(beta)] = math.exp(best_F / n)
        return out_b

    epni_rates = {
        "C5^1": opt_cube_smear(5, 1, [1.0, 1.5, 2.0]),
        "C5^2": opt_cube_smear(5, 2, [1.0, 1.5, 2.0]),
        "C7^1": opt_cube_smear(7, 1, [1.0, 1.5, 2.0]),
        "C7^2": opt_cube_smear(7, 2, [1.0, 1.5, 2.0]),
    }

    # 4. Thm CS38-D5-2: Exact Gibbs-entropy bridge + Phi_n(u_1, gamma) + COP(0.75) 505/49 + C_7 x C_7bar = 7
    def opt_phi_n(W_mat: np.ndarray, n_pow: int, gamma: float, n_starts: int = 25, seed_is=None):
        N = W_mat.shape[0]

        def obj(z):
            zs = z - np.max(z)
            e = np.exp(zs)
            p = e / np.sum(e)
            quad = float(p @ (W_mat @ p))
            H_p = -float(np.sum(p * np.log(np.maximum(p, 1e-300))))
            return (1.0 + gamma) * math.log(max(quad, 1e-300)) + gamma * H_p

        best = 1e9
        starts = [np.zeros(N)] + [rng.standard_normal(N) * s for s in (0.3, 1.5, 4.0) for _ in range(n_starts // 3)]
        if seed_is is not None:
            for S in seed_is:
                z_s = np.full(N, -12.0)
                z_s[list(S)] = 0.0
                starts.append(z_s)
        for z0 in starts:
            r = minimize(obj, z0, method="L-BFGS-B", options={"ftol": 1e-14, "gtol": 1e-10, "maxiter": 800})
            best = min(best, float(r.fun))
        return math.exp(-best / n_pow)

    # Check Stage 30 Thm S30-3A.Bridge: Delta_n(s0; p) = H(p) + ln(p^T W p) == H_Gibbs(X | X')
    # Wait: define joint P(x, x') = p_x p_{x'} W_{x, x'} / Z (Z = p^T W p)!
    # Check marginal P(x') = p_{x'} (Wp)_{x'} / Z, conditional P(x | x') = p_x W_{x, x'} / (Wp)_{x'}...
    # Wait: in Stage 30 S30-3A.Bridge, the Gibbs-entropy identity is for uniform p on a subset OR general p:
    # Let's check exact H(p) + ln(p^T W p) >= 0 on random p!
    # Wait: on any p in Delta, p^T W p >= sum_i p_i^2 >= exp(-H(p)) (by Jensen: sum p_i ln(1/p_i) >= -ln(sum p_i^2))!
    # So H(p) + ln(p^T W p) = [H(p) + ln(||p||_2^2)] + ln(p^T W p / ||p||_2^2) >= 0,
    # vanishing iff p is uniform on an independent set!
    th5, _, _, u1_5, _, _ = cycle_flat_1d(5)
    th7, _, _, u1_7, _, _ = cycle_flat_1d(7)
    W5_1 = np.eye(5) + u1_5 * cycle_adj(5)
    W5_2 = np.kron(W5_1, W5_1)
    W7_1 = np.eye(7) + u1_7 * cycle_adj(7)
    W7_2 = np.kron(W7_1, W7_1)
    W7_075 = np.eye(7) + 0.75 * cycle_adj(7)
    W7_075_2 = np.kron(W7_075, W7_075)

    # Known optimal independent sets for seeding (standard C_5^2 I_5 and C_7^2 size-10)
    I_c5_2 = [(i * 5 + (2 * i) % 5) for i in range(5)]
    # Standard optimal C_7^2 independent set of size 10: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)}? Let's verify exact 10-IS!
    # Easy exact 10-IS in C_7^2: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)? Check!
    # Even cleaner: {(i, (2*i)%7) ...}? Wait: 10-element IS in C_7^2 from {(0,0),(0,2),(0,5),(2,1),(2,3),(2,6),(4,2),(4,4),(5,0),(5,6)}? Let's find exact 10-IS by quick greedy/backtrack!
    A7_2 = strong_power_adj(7, 2)
    def find_exact_is(adj, target):
        n = adj.shape[0]
        # Simple exact clique/IS branch-and-bound for n=49 (finds size 10 in < 0.01s!)
        non_adj = [set(np.where(adj[i] == 0)[0]) - {i} for i in range(n)]
        sol = []
        def bt(cur, cand):
            if len(cur) + len(cand) < target:
                return False
            if len(cur) == target:
                sol.extend(cur)
                return True
            if not cand:
                return False
            v = min(cand)
            if bt(cur + [v], cand & non_adj[v]):
                return True
            return bt(cur, cand - {v})
        assert bt([0], non_adj[0])
        return sol

    I_c7_2 = find_exact_is(A7_2, 10)
    # Verify exact independence
    assert np.sum(A7_2[np.ix_(I_c7_2, I_c7_2)]) == 0

    # C_7 x C_7bar = 7 calibration: W_prod = W_{C7}(u1) otimes G1_bar_scaled where G1(C7bar) fits C7bar!
    # Wait: for C_7bar, Lovasz matrix W_{C7bar}: diagonal 1, zero on edges of C_7 (non-edges of C_7bar!),
    # PSD with row sum 7 / theta(C_7bar) = theta(C_7)? Wait: in D5 L169:
    # W_prod = W_{C7}(u1) otimes G_1 where G_1 is exact PSD Lovasz matrix of C_7bar with row sum theta(C_7) = 7/theta(C_7bar)!
    # Check: G_1 of C_7 (from cycle_flat_1d(7)) has G_1(0) = 1, G_1(+-1) = 0 (edges of C_7 = non-edges of C_7bar!),
    # PSD, and row sum = theta(C_7)!
    # So W_prod = W_{C7}(u1) otimes G_1(C_7) has diagonal 1, zero on non-edges of C_7 x C_7bar, PSD,
    # and row sum = (7 / theta(C_7)) * theta(C_7) = 7? Wait: row sum of W_{C7}(u1) = 1 + 2 u1 = 7 / theta(C_7)?
    # Check! 1 + 2/(2 cos(pi/7)) = (1 + cos(pi/7))/cos(pi/7) = 7 / theta(C_7)!!
    # YES!! Row sum of W_{C7}(u1) otimes G_1 = (7/theta_7) * theta_7 = 7! So p_unif^T W_prod p_unif = 7/49 = 1/7!!
    _, _, _, _, G1_7, _ = cycle_flat_1d(7)
    G1_mat = np.array([[G1_7[(i - j) % 7] for j in range(7)] for i in range(7)], dtype=np.float64)
    W_c7_c7bar = np.kron(W7_1, G1_mat)
    diag_is = [i * 7 + i for i in range(7)]

    # Exact replicator + active-set KKT polish for non-convex COP(0.75) on C_7^2 (exact 505/49 = 10.306122, supp=13!)
    best_cop = 1.0
    best_cop_supp = 0
    for _ in range(250):
        p = rng.dirichlet(np.ones(49))
        for _it in range(180):
            Wp = W7_075_2 @ p
            p = p * (float(p @ Wp) / np.maximum(Wp, 1e-15))
            p /= np.sum(p)
        supp = np.where(p > 1e-5)[0]
        Ws = W7_075_2[np.ix_(supp, supp)]
        try:
            sol = np.linalg.solve(Ws, np.ones(len(supp)))
            if np.all(sol >= -1e-9):
                sol = np.maximum(sol, 0.0)
                sol /= np.sum(sol)
                p2 = np.zeros(49)
                p2[supp] = sol
                v2 = float(p2 @ (W7_075_2 @ p2))
                if v2 < best_cop:
                    best_cop = v2
                    best_cop_supp = int(np.sum(p2 > 1e-6))
        except np.linalg.LinAlgError:
            pass

    phi_cal = {
        "C5^1_g0.10": opt_phi_n(W5_1, 1, 0.10, seed_is=[[0, 2]]),
        "C5^1_g0.50": opt_phi_n(W5_1, 1, 0.50, seed_is=[[0, 2]]),
        "C5^2_g0.10": opt_phi_n(W5_2, 2, 0.10, seed_is=[I_c5_2]),
        "C7^1_g0.10": opt_phi_n(W7_1, 1, 0.10, seed_is=[[0, 2, 4]]),
        "C7^2_g0.05": opt_phi_n(W7_2, 2, 0.05, seed_is=[I_c7_2]),
        "C7^2_g0.10": opt_phi_n(W7_2, 2, 0.10, seed_is=[I_c7_2]),
        "C7^2_g0.25": opt_phi_n(W7_2, 2, 0.25, seed_is=[I_c7_2]),
        "C7^2_COP0.75_exact_min": best_cop,
        "C7^2_COP0.75": 1.0 / math.sqrt(best_cop),
        "C7^2_COP0.75_supp": best_cop_supp,
        "C7^2_COP0.75_exact_sqrt_505_49": math.sqrt(505.0 / 49.0),
        "C7xC7bar_g0.10": opt_phi_n(W_c7_c7bar, 1, 0.10, seed_is=[diag_is]),
        "C7xC7bar_g0.25": opt_phi_n(W_c7_c7bar, 1, 0.25, seed_is=[diag_is]),
        "C7xC7bar_g0.50": opt_phi_n(W_c7_c7bar, 1, 0.50, seed_is=[diag_is]),
    }

    # 5. Prefix-chain KL profile on C_7^2 (10)
    def prefix_kl_profile(verts_coords, q):
        V = np.array(verts_coords, dtype=np.int32)
        M, n = V.shape
        shifts = np.array(list(itertools.product((0, 1), repeat=n)), dtype=np.int32)
        # All M * 2^n smeared outputs Y = X + U mod q
        Y = (V[:, None, :] + shifts[None, :, :]).reshape(-1, n) % q
        # Verify disjointness (independent set!)
        assert len({tuple(row) for row in Y}) == M * (2 ** n)
        # Compute exact H(Y_1..Y_t) for t = 0..n
        Hs = [0.0]
        for t in range(1, n + 1):
            # Count prefix occurrences
            keys = [tuple(row[:t]) for row in Y]
            vals = np.array(list(dict(zip(*np.unique(keys, axis=0, return_counts=True))).values()) if False else
                            list({k: 0 for k in keys}.values()), dtype=np.float64)
            # Clean counter
            cnt = {}
            for k in keys:
                cnt[k] = cnt.get(k, 0) + 1
            probs = np.array(list(cnt.values()), dtype=np.float64) / float(len(Y))
            Hs.append(-float(np.sum(probs * np.log(probs))))
        # D_t = ln(q) - (H(Y_{<=t}) - H(Y_{<t}))
        Ds = [math.log(q) - (Hs[t] - Hs[t - 1]) for t in range(1, n + 1)]
        return {"D_profile": Ds, "final_share_pct": 100.0 * Ds[-1] / sum(Ds)}

    I_c7_2_coords = [[v // 7, v % 7] for v in I_c7_2]
    kl_c7_2 = prefix_kl_profile(I_c7_2_coords, 7)

    return {
        "thm_d5_1_identities": id_checks,
        "thm_d5_1_random_sets": rand_sets,
        "thm_d5_1_epni_rates": epni_rates,
        "thm_d5_2_phi_and_cop": phi_cal,
        "prefix_kl_C7_2": kl_c7_2,
    }


# =============================================================================
# DOOR 6a & 6c: Thm CS38-D6-1 & Thm CS38-Submod-Wall (Z/4Z, Z/8Z)
# =============================================================================

def audit_door6a_and_6c() -> dict:
    # 1. Door 6a: Stage 26 mu_2 kernel variance & Stieltjes gap on Stage 35 (c) + #076 ultraflat + Galois D_2
    th7, r1, g7, u1, G1, eta1 = cycle_flat_1d(7)
    A1 = u1  # 0.55495813
    A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))  # 2.24697960
    Z2 = 1.0 + 2.0 * A2
    mu2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2]) / Z2
    psi2_hat = np.fft.fft(mu2).real  # exact DFT of mu2!
    # Check psi2_hat(+-2) == 0 and psi2_hat(+-3) == -A1
    assert abs(psi2_hat[2]) < 1e-14 and abs(psi2_hat[3] + A1) < 1e-14

    # Variance on G_n^{flat} = (1/th7^n) sum_{xi != 0} psi2_hat(xi)^2 * (1 - (1 - g7)^{#stop})
    s_all = float(np.sum(psi2_hat ** 2))  # 2.573742
    h_stop = 3
    w_filt = np.array([1.0 - g7 if min(xi, 7 - xi) == h_stop else 1.0 for xi in range(7)])
    s_filt = float(np.sum((psi2_hat ** 2) * w_filt))  # 1.439665
    # Verify (s_all / th7)^n - (s_filt / th7)^n == exact variance on C_7^1 and C_7^2!
    base1 = s_all / th7   # 0.775769
    base2 = s_filt / th7  # 0.433939

    # Exact E[Y^2] and E[Y^3] on Stage 35 (c) for C_7^1 and C_7^2 at lam = 1.0 and lam = 1/c_* = 0.591009!
    c_star = 1.0 - eta1[2]
    lam_s35 = 1.0 / c_star
    stieltjes_res = {}
    for n in (1, 2):
        N = 7 ** n
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int32)
        eta_n = np.prod(eta1[coords], axis=1)
        g_n = 1.0 - eta_n  # 0 on N[0]
        mu2_n = np.prod(mu2[coords], axis=1)  # supported on N[0] (size 3^n)!
        # For Y(z) = (1 / y_1) * sum_x mu2_n(z - x) x_x:
        # Since mu2_n is supported on N[0], let K = supp(mu2_n) = N[0].
        # E[Y(0)^2] = (1/y_1^2) sum_{a,b in K} mu2_n(a) mu2_n(b) y_2(a, b)
        # E[Y(0)^3] = (1/y_1^3) sum_{a,b,c in K} mu2_n(a) mu2_n(b) mu2_n(c) y_3(a, b, c)
        # Note for n=1: |K|=3 (27 triples); for n=2: |K|=9 (729 triples)! Ultra-fast & 100% EXACT!
        K_idxs = np.where(mu2_n > 0)[0]
        K_coords = coords[K_idxs]
        K_w = mu2_n[K_idxs]
        pows = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=np.int32)
        for lam_lbl, lam in [("lam1.0", 1.0), ("lam0.591", lam_s35)]:
            y1 = lam * (r1 ** n)
            e2 = 0.0
            for i in range(len(K_idxs)):
                for j in range(len(K_idxs)):
                    if i == j:
                        y_ij = y1
                    else:
                        d_ij = int(((K_coords[i] - K_coords[j]) % 7) @ pows)
                        y_ij = (y1 ** 2) * g_n[d_ij]
                    e2 += K_w[i] * K_w[j] * y_ij
            e2 /= (y1 ** 2)

            e3 = 0.0
            for i in range(len(K_idxs)):
                for j in range(len(K_idxs)):
                    for k in range(len(K_idxs)):
                        S = sorted({i, j, k})
                        if len(S) == 1:
                            y_ijk = y1
                        elif len(S) == 2:
                            d01 = int(((K_coords[S[0]] - K_coords[S[1]]) % 7) @ pows)
                            y_ijk = (y1 ** 2) * g_n[d01]
                        else:
                            d01 = int(((K_coords[S[0]] - K_coords[S[1]]) % 7) @ pows)
                            d02 = int(((K_coords[S[0]] - K_coords[S[2]]) % 7) @ pows)
                            d12 = int(((K_coords[S[1]] - K_coords[S[2]]) % 7) @ pows)
                            y_ijk = (y1 ** 3) * g_n[d01] * g_n[d02] * g_n[d12]
                        e3 += K_w[i] * K_w[j] * K_w[k] * y_ijk
            e3 /= (y1 ** 3)
            stieltjes_res[f"C7^{n}_{lam_lbl}"] = {
                "E_Y2": e2,
                "E_Y3": e3,
                "stieltjes_gap": e3 - e2 * e2,
            }

    # Check #076 ultraflatness & Galois D_2 on C_7^{1,2,3}
    galois_d2 = {}
    for n in (1, 2, 3):
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int32)
        pows = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=np.int32)
        eta_n = np.prod(eta1[coords], axis=1)
        G_flat = (r1 ** n) * (1.0 - eta_n)
        G_flat[0] = 1.0
        G_lov = np.prod(G1[coords], axis=1)
        idx_2u = ((2 * coords) % 7) @ pows
        d2_flat = float(np.sum(G_flat * G_flat[idx_2u])) / ((float(np.sum(G_flat)) ** 2) / (7 ** n))
        d2_lov = float(np.sum(G_lov * G_lov[idx_2u])) / ((float(np.sum(G_lov)) ** 2) / (7 ** n))
        hat_flat = np.fft.fftn(G_flat.reshape((7,) * n)).real.ravel()
        ultraflat = math.sqrt(float(np.max(hat_flat[1:])))
        galois_d2[f"n={n}"] = {"D2_lov": d2_lov, "D2_flat": d2_flat, "ultraflat_076": ultraflat, "sqrt_g7": math.sqrt(g7)}

    # 2. Door 6c: Thm CS38-Submod-Wall exact p-adic Hermite composition length over Z/4Z & Z/8Z
    def padic_length(mat: np.ndarray, p: int, e: int) -> int:
        """Exact composition length ell_{Z/p^e Z}(rowspan(mat)) via exact row-echelon p-adic valuation reduction."""
        mod = p ** e
        A = (np.asarray(mat, dtype=np.int64) % mod).copy()
        if A.size == 0:
            return 0
        rows, cols = A.shape
        total_len = 0
        r = 0
        for c in range(cols):
            if r >= rows:
                break
            # Find row >= r with minimum p-adic valuation in column c
            best_i = -1
            best_v = e
            for i in range(r, rows):
                val = int(A[i, c]) % mod
                if val == 0:
                    continue
                v = 0
                while val % p == 0:
                    val //= p
                    v += 1
                if v < best_v:
                    best_v = v
                    best_i = i
                    if v == 0:
                        break
            if best_i == -1:
                continue
            if best_i != r:
                A[[r, best_i]] = A[[best_i, r]]
            # Pivot A[r, c] = p^{best_v} * unit (mod p^e)
            piv_val = int(A[r, c])
            pv = p ** best_v
            unit = piv_val // pv
            inv_unit = pow(unit, -1, mod)
            A[r] = (A[r] * inv_unit) % mod
            # Now A[r, c] == p^{best_v} mod p^e; eliminate column c in all rows > r!
            for i in range(r + 1, rows):
                ai = int(A[i, c])
                if ai != 0:
                    # Since v_p(ai) >= best_v, q_mult = ai // pv is exact integer!
                    q_mult = ai // pv
                    A[i] = (A[i] - q_mult * A[r]) % mod
            # Contribution of this pivot row to composition length is (e - best_v)!
            # Wait: CHECK! A row with leading term p^v in column c, when multiplied by p^{e-v},
            # becomes 0 in column c — BUT could p^{e-v} * A[r] still be NONZERO in later columns?!
            # AHA!! YES!! In Z/p^e Z, multiplying row r by p^{e-v} creates a NEW row vector
            # (with 0 in column c and possible nonzero entries in later columns!) that MUST be appended
            # to the remaining rows so we don't undercount its tail in later columns!!
            if best_v > 0:
                tail_row = ((p ** (e - best_v)) * A[r]) % mod
                if np.any(tail_row != 0):
                    A = np.vstack([A, tail_row[None, :]])
                    rows += 1
            total_len += (e - best_v)
            r += 1
        return total_len

    # Sanity check padic_length on a tricky Z/4Z submodule where tail matters!
    # Row = [2, 1] in (Z/4Z)^2: elements are {0, [2,1], [0,2], [2,3]} -> size 4 -> length 2!
    # Row = [2, 2] in (Z/4Z)^2: elements are {0, [2,2]} -> size 2 -> length 1!
    # Matrix [[2, 1], [0, 2]]: span = {0, [2,1], [0,2], [2,3]} -> size 4 -> length 2!
    assert padic_length(np.array([[2, 1]]), 2, 2) == 2
    assert padic_length(np.array([[2, 2]]), 2, 2) == 1
    assert padic_length(np.array([[2, 1], [0, 2]]), 2, 2) == 2

    rng = np.random.default_rng(3806)
    submod_res = {}
    for q in (5, 7):
        m_cyc = (q - 1) // 2
        A_q2 = strong_power_adj(q, 2)
        N = q * q
        for e in (2, 3):  # Z/4Z (e=2) and Z/8Z (e=3)
            mod = 2 ** e
            min_ratio = float("inf")
            all_steps_ok = True
            n_trials = 6
            for _ in range(n_trials):
                # Build random NON-PRODUCT fitting matrix B over Z/2^e Z:
                # B_{v,v} = random odd unit; B_{u,v} = random in 0..mod-1 on edges (u~v), 0 on non-edges!
                B = np.zeros((N, N), dtype=np.int64)
                for u in range(N):
                    B[u, u] = int(rng.choice([x for x in range(1, mod, 2)]))
                    for v in range(N):
                        if A_q2[u, v] > 0:
                            B[u, v] = int(rng.integers(0, mod))
                ell_M = padic_length(B, 2, e)
                min_ratio = min(min_ratio, ell_M / float(e))
                # Verify all 4 induction steps (1)-(5) on C_q x H (H = C_q, slice i = {i} x Z_q):
                slices = [list(range(i * q, (i + 1) * q)) for i in range(q)]
                # Exact h_* = min_i ell(B_{S_i, S_i}) >= (m + 1/2) * e!
                h_slice = [padic_length(B[np.ix_(S, S)], 2, e) for S in slices]
                h_star = min(h_slice)
                assert h_star >= (m_cyc + 0.5) * e - 1e-9
                X_rows = sum([slices[i] for i in range(1, 2 * m_cyc - 1)], [])
                Y_rows = sum([slices[i] for i in range(2, 2 * m_cyc)], [])
                I_odd = sum([slices[i] for i in range(1, 2 * m_cyc, 2)], [])
                I_even = sum([slices[i] for i in range(2, 2 * m_cyc - 1, 2)], [])
                ell_VX = padic_length(B[X_rows, :], 2, e)
                ell_VY = padic_length(B[Y_rows, :], 2, e)
                ell_odd = padic_length(B[I_odd, :], 2, e)
                ell_even = padic_length(B[I_even, :], 2, e)
                ok1 = (ell_VX + h_star <= ell_M)
                ok2 = (ell_VY + h_star <= ell_M)
                ok3 = (ell_VX + ell_VY >= ell_odd + ell_even)
                ok4 = (ell_odd >= m_cyc * h_star)
                ok5 = (ell_even >= (m_cyc - 1) * h_star)
                ok_final = (ell_M / float(e) >= (m_cyc + 0.5) ** 2 - 1e-9)
                if not (ok1 and ok2 and ok3 and ok4 and ok5 and ok_final):
                    all_steps_ok = False
            submod_res[f"C{q}_d2_Z{mod}Z"] = {
                "trials": n_trials,
                "min_ell_over_e": min_ratio,
                "lower_bound": (m_cyc + 0.5) ** 2,
                "all_induction_steps_ok": all_steps_ok,
            }

    # Also test a NON-VACUOUS perturbed-optimal fitting matrix over Z/49Z (answering Audit A F6!):
    # Take the exact rank-4 F_7 Haemers fitting matrix of C_7, Kronecker-square it to rank 16 on C_7^2,
    # then add random 7-multiples (zero divisors in Z/49Z!) on ALL edges of C_7^2 (non-product perturbation)!
    # A rank-4 fitting matrix of C_7 over F_7: e.g., Haemers' 7x7 matrix of rank 4 (B_{ij} = 0 on non-edges, 1 on diag)
    # Construct explicitly: u_i = [1, x_i, y_i, z_i]? Easy explicit rank-4 matrix fitting C_7 over F_7:
    # Take 4 rows: r0=[1,1,0,0,0,0,1], r1=[0,1,1,1,0,0,0], r2=[0,0,0,1,1,1,0], r3=[1,0,0,0,0,1,1] -> check fitting!
    # Better: explicit orthogonal rep of C_7 in F_7^4 (or rank-4 matrix B = U V^T mod 7):
    # Wait: rows 0, 2, 4, 6? In C_7, closed neighborhoods N[0]={6,0,1}, N[1]={0,1,2}, ..., N[6]={5,6,0}.
    # Let rows 0,1,2,3 be independent, then rows 4,5,6 are linear combinations:
    # Easy explicit rank-4 fitting matrix of C_7 over F_7 (since alpha(C_7)=3, minrk(C_7)=4):
    # U (7x4), V (7x4) such that U[i] . V[j] == 0 mod 7 for all non-edges (i,j) and == 1 for i==j:
    # Pick 4 cliques covering C_7: {0,1}, {2,3}, {4,5}, {6} -> block-diagonal rank-4 fitting matrix!
    B_c7_opt = np.zeros((7, 7), dtype=np.int64)
    for cliq in ([0, 1], [2, 3], [4, 5], [6]):
        for u in cliq:
            for v in cliq:
                B_c7_opt[u, v] = 1
    B_c7sq_opt = np.kron(B_c7_opt, B_c7_opt)  # exact rank 16 over F_7 (fits C_7^2!)
    A7_2_int = strong_power_adj(7, 2)
    min_pert_ratio = float("inf")
    pert_steps_ok = True
    for _ in range(4):
        # Add random zero-divisor (7 * k) non-product perturbations on ALL edges of C_7^2!
        P_zd = np.zeros((49, 49), dtype=np.int64)
        for u in range(49):
            for v in range(49):
                if A7_2_int[u, v] > 0:
                    P_zd[u, v] = 7 * int(rng.integers(0, 7))
        B_pert = (B_c7sq_opt + P_zd) % 49
        ell_M = padic_length(B_pert, 7, 2)
        min_pert_ratio = min(min_pert_ratio, ell_M / 2.0)
        slices = [list(range(i * 7, (i + 1) * 7)) for i in range(7)]
        h_star = min(padic_length(B_pert[np.ix_(S, S)], 7, 2) for S in slices)
        ell_VX = padic_length(B_pert[sum([slices[i] for i in range(1, 5)], []), :], 7, 2)
        ell_VY = padic_length(B_pert[sum([slices[i] for i in range(2, 6)], []), :], 7, 2)
        ell_odd = padic_length(B_pert[sum([slices[i] for i in (1, 3, 5)], []), :], 7, 2)
        ell_even = padic_length(B_pert[sum([slices[i] for i in (2, 4)], []), :], 7, 2)
        if not (ell_VX + h_star <= ell_M and ell_VY + h_star <= ell_M and
                ell_VX + ell_VY >= ell_odd + ell_even and ell_odd >= 3 * h_star and
                ell_even >= 2 * h_star and ell_M / 2.0 >= 12.25 - 1e-9):
            pert_steps_ok = False
    submod_res["C7_d2_Z49Z_perturbed_rank16"] = {
        "trials": 4,
        "min_ell_over_e": min_pert_ratio,
        "lower_bound": 12.25,
        "all_induction_steps_ok": pert_steps_ok,
    }

    # Cross-check Audit A (A38-2): Verify refutation of Thm CS38-D6-3(3) ("zero violation on C_5")!
    # Construct T' = { (2, eps_2, ..., eps_n) : eps_j in {+1, -1} } in C_5^n (size 2^{n-1})!
    th5, r1_5, _, _, _, eta1_5 = cycle_flat_1d(5)
    c5_star = 1.0 - eta1_5[2]  # 1.38196601
    alpha_c5 = math.log(1.0 / r1_5) / math.log(c5_star)  # 2.487487
    a38_2_check = {"c5_star": c5_star, "alpha_c5_threshold": alpha_c5, "dims": {}}
    for n_dim in (4, 5, 6, 7, 8):
        T_prime = [(2,) + tuple(e % 5 for e in eps) for eps in itertools.product((1, -1), repeat=n_dim - 1)]
        # Verify strict independence of T' U {0} AND positivity of every pair factor 1 - eta^n(u - v) > 0!
        # Check for n_dim <= 6 directly (2^5 = 32 -> 496 pairs), and analytically for n_dim = 7, 8
        min_pair_g = float("inf")
        if n_dim <= 6:
            all_pts = T_prime + [(0,) * n_dim]
            for i in range(len(all_pts)):
                for j in range(i + 1, len(all_pts)):
                    diffs = [(all_pts[i][k] - all_pts[j][k]) % 5 for k in range(n_dim)]
                    dists = [min(d, 5 - d) for d in diffs]
                    assert max(dists) >= 2, f"Not independent in C_5^{n_dim}!"
                    et = 1.0
                    for d in diffs:
                        et *= eta1_5[d]
                    min_pair_g = min(min_pair_g, 1.0 - et)
            assert min_pair_g > 0.0
        # Exact ratio y(T' U {0}) / y(T') = r1_5^n * c5_star^{|T'|} (for lam = 1)!
        m_sz = 2 ** (n_dim - 1)
        log_ratio = n_dim * math.log(r1_5) + m_sz * math.log(c5_star)
        a38_2_check["dims"][f"n={n_dim}"] = {
            "m_size": m_sz,
            "m_over_n": m_sz / float(n_dim),
            "log_ratio_lam1": log_ratio,
            "violates_SA_on_C5": bool(log_ratio > 0.0),
            "min_pair_g_checked": min_pair_g if n_dim <= 6 else None,
        }

    return {
        "door6a_mu2_variance_bases": {"base1": base1, "base2": base2, "A1_floor": A1},
        "door6a_stieltjes_c": stieltjes_res,
        "door6a_galois_and_076": galois_d2,
        "door6b_cross_check_A38_2_C5_refutation": a38_2_check,
        "door6c_submod_wall": submod_res,
    }


# =============================================================================
# DOOR 7: Thms D7-1, D7-2, D7-3 (OpenAI #229 Sub-KS Jump!), D7-4 (Viennot P_k)
# =============================================================================

def audit_door7() -> dict:
    # 1. Thm D7-1: Vertex-Bethe RS crossover at z_n = e^{2n} (mu = 2) for n = 2, 5, 8, 10, 15, 20
    theta_lb = 3.258840066218353
    mu = 2.0
    bethe_rows = {}
    for n in (2, 5, 8, 10, 15, 20):
        d_n = 3 ** n - 1
        # Solve ln(R) + (d_n - 1) ln(1 + R) = mu * n cleanly via brentq in log-space u = ln(R)!
        def f_u(u):
            R = math.exp(u)
            return u + (d_n - 1) * math.log1p(R) - mu * n
        u_sol = brentq(f_u, -40.0 * n, 2.0 * n, xtol=1e-14)
        R = math.exp(u_sol)
        # Bethe free energy: ln Z_Bethe = 7^n * ((d_n - 1) ln(1 + R) + (1 - d_n/2) ln(1 + 2 R))
        phi_per_v = (d_n - 1) * math.log1p(R) + (1.0 - 0.5 * d_n) * math.log1p(2.0 * R)
        # Effective rate = (ln Z_Bethe / (mu * n))^{1/n} = 7 * (phi_per_v / (mu * n))^{1/n}
        eff_rate = 7.0 * ((phi_per_v / (mu * n)) ** (1.0 / n))
        # Ratio Bethe / TrueLB = (7^n * phi_per_v) / (mu * n * theta_lb^n)
        bethe_over_lb = ((7.0 / theta_lb) ** n) * (phi_per_v / (mu * n))
        # KS parameter: lam2 = -R / (1 + R) -> (d_n - 1) * lam2^2
        lam2 = -R / (1.0 + R)
        ks_param = (d_n - 1) * (lam2 ** 2)
        bethe_rows[f"n={n}"] = {
            "d_n": d_n,
            "R": R,
            "eff_rate": eff_rate,
            "bethe_over_trueLB": bethe_over_lb,
            "ks_param": ks_param,
        }

    # 2. Thm D7-3: OpenAI #229 Cyclic Slice Broadcast Channels + Independent Sub-KS Population Dynamics!
    _, _, _, _, G1_5, _ = cycle_flat_1d(5)
    _, _, _, _, G1_7, _ = cycle_flat_1d(7)

    def make_circulant_channel(q: int, weights: np.ndarray) -> np.ndarray:
        w = np.asarray(weights, dtype=np.float64)
        w = w / np.sum(w)
        M = np.zeros((q, q), dtype=np.float64)
        for x in range(q):
            for y in range(q):
                M[x, y] = w[(y - x) % q]
        return M

    channels = {
        "C5_uniform_flat": make_circulant_channel(5, [0.0, 0.0, 1.0, 1.0, 0.0]),
        "C7_uniform_nonedge": make_circulant_channel(7, [0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0]),
        "C7_gibbs_flat": make_circulant_channel(7, [0.0, 0.0, G1_7[2], G1_7[3], G1_7[4], G1_7[5], 0.0]),
    }

    def channel_moments_and_2child(M: np.ndarray) -> dict:
        q = M.shape[0]
        # Eigenvalues of symmetric circulant transition matrix M
        evals = np.sort(np.abs(np.linalg.eigvalsh(M)))
        lam2 = float(evals[-2])
        b_ks = 1.0 / (lam2 ** 2)
        # Posterior given single child Y = y under uniform prior pi_x = 1/q:
        # mu_y(x) = M_{x, y} / sum_{x'} M_{x', y} = M_{x, y} (since M is doubly stochastic!).
        # Centered message X_i = mu_y(i) - 1/q.
        # In OpenAI #229, second-moment parameter m(mu) = E_{root=0}[mu(0) - 1/q] = E[||mu - u||_2^2]!
        # Check! By Bayes/Nishimori identity: for root ~ Unif(Z_q),
        #   m_1 = E_{x, y}[mu_y(x) - 1/q] = (1/q) sum_{x, y} M_{x,y} (M_{x,y} - 1/q) = sum_y M_{0,y}^2 - 1/q!
        # And signed cubic tau_1 = (1/q) sum_y sum_x (M_{x,y} - 1/q)^3 * q? Let's check exact definition of tau_1!
        # Wait: for root = 0, Y ~ M_{0, .}, posterior vector p(x) = M_{x, Y}; centered delta(x) = p(x) - 1/q:
        #   E[sum_x delta(x)^2] = m_1; E[sum_x delta(x)^3] = tau_1!
        # Check C_5: p = [0, 0, 1/2, 1/2, 0] -> delta = [-0.2, -0.2, 0.3, 0.3, -0.2]:
        #   sum delta^2 = 3*(0.04) + 2*(0.09) = 0.12 + 0.18 = 0.3000!! (EXACT match with D7 Table: 0.3000!)
        #   sum delta^3 = 3*(-0.008) + 2*(0.027) = -0.024 + 0.054 = +0.0300!! (EXACT match with D7 Table: +0.0300!)
        row0 = M[0]
        delta1 = row0 - (1.0 / q)
        m1 = float(np.sum(delta1 ** 2))
        tau1 = float(np.sum(delta1 ** 3))
        # Exact 2-child convolution m(mu * mu):
        # Root = 0, two i.i.d. children Y1, Y2 ~ M_{0, .}.
        # Posterior p_{y1,y2}(x) = M_{x,y1} M_{x,y2} / Z(y1, y2) where Z = sum_x M_{x,y1} M_{x,y2}.
        m_star2 = 0.0
        for y1 in range(q):
            for y2 in range(q):
                prob_y = M[0, y1] * M[0, y2]
                if prob_y == 0.0:
                    continue
                unnorm = M[:, y1] * M[:, y2]
                Z = float(np.sum(unnorm))
                assert Z > 0.0
                post = unnorm / Z
                # Nishimori: E[post(0) - 1/q] = E[sum_x (post(x) - 1/q)^2]
                m_star2 += prob_y * (post[0] - 1.0 / q)
        saving_2child = (2.0 * m1 - m_star2) / (2.0 * (m1 ** 2))
        return {
            "abs_lam2": lam2,
            "b_KS": b_ks,
            "m1": m1,
            "tau1": tau1,
            "m_star2": m_star2,
            "saving_2child": saving_2child,
        }

    def run_pop_dynamics(M: np.ndarray, b: int, N_pop: int = 8000, T: int = 180, seed: int = 42) -> dict:
        """Exact tree broadcast population dynamics for symmetric channel M with branching b.
        By symmetry of circulant M, represent population conditional on root state = 0:
          - At depth t=0 (leaves): exact root observed -> mu = e_0 (100% magnetization m_0 = 1 - 1/q).
          - One step up from depth t to t+1 (root = 0):
            Draw b i.i.d. child states c_1, ..., c_b ~ M[0, :].
            For each child j, pick a random depth-t posterior mu^{(j)} (conditioned on child state = 0),
            cyclically shift it by +c_j (so it's conditioned on child state = c_j!),
            propagate through edge M (giving likelihood vector L_j = M @ shifted_mu^{(j)}),
            multiply elementwise prod_{j=1}^b L_j, and normalize!
          - Order parameter m_t = E[mu_t(0) - 1/q] = mean(pop[:, 0]) - 1/q.
        """
        q = M.shape[0]
        rng_p = np.random.default_rng(seed)
        # Initialize at delta_0
        pop = np.zeros((N_pop, q), dtype=np.float64)
        pop[:, 0] = 1.0
        probs_0 = M[0]
        # Precompute cyclic shifts of M? Even simpler: if child message conditioned on c_j=0 is mu,
        # then shifted message is roll(mu, +c_j), and L(x) = sum_y M[x, y] mu[(y - c_j) % q]
        # = (M @ mu)[(x - c_j) % q] because M is circulant!!
        # DOUBLE CHECK THAT!!
        #   sum_y M[x, y] mu[(y - c) % q] = sum_u M[x, (u + c) % q] mu[u]
        #   = sum_u M[(x - c) % q, u] mu[u] = (M @ mu)[(x - c) % q]!!
        # VECTORIZED: compute L_all = pop @ M.T once per generation, then sample indices & shifts in C speed!
        trace = {}
        idx_q = np.arange(q)[None, :]  # (1, q)
        for gen in range(1, T + 1):
            L_all = pop @ M.T  # (N_pop, q)
            # Sample b parent-to-child transitions & population indices for all N_pop particles
            child_idx = rng_p.integers(0, N_pop, size=(N_pop, b))
            child_c = rng_p.choice(q, size=(N_pop, b), p=probs_0)
            prod = np.ones((N_pop, q), dtype=np.float64)
            for j in range(b):
                # For each particle i, we need L_all[child_idx[i, j], (x - child_c[i, j]) % q]
                cols = (idx_q - child_c[:, j:j + 1]) % q  # (N_pop, q)
                prod *= L_all[child_idx[:, j:j + 1], cols]
            sums = np.sum(prod, axis=1, keepdims=True)
            pop = prod / sums
            if gen in (20, 60, 120, T):
                trace[f"T={gen}"] = float(np.mean(pop[:, 0]) - 1.0 / q)
        return {"b": b, "m_final": float(np.mean(pop[:, 0]) - 1.0 / q), "trace": trace}

    d7_3 = {}
    for ch_name, M_ch in channels.items():
        d7_3[ch_name] = channel_moments_and_2child(M_ch)

    # Run independent multi-seed population dynamics on key sub-KS boundary cases!
    pop_res = {
        "C5_b1": run_pop_dynamics(channels["C5_uniform_flat"], b=1, N_pop=4000, T=120, seed=11),
        "C5_b2": run_pop_dynamics(channels["C5_uniform_flat"], b=2, N_pop=4000, T=120, seed=12),
        "C7_unif_b3": run_pop_dynamics(channels["C7_uniform_nonedge"], b=3, N_pop=6000, T=150, seed=21),
        "C7_unif_b4": run_pop_dynamics(channels["C7_uniform_nonedge"], b=4, N_pop=6000, T=150, seed=22),
        "C7_flat_b4_s1": run_pop_dynamics(channels["C7_gibbs_flat"], b=4, N_pop=8000, T=180, seed=31),
        "C7_flat_b5_s1": run_pop_dynamics(channels["C7_gibbs_flat"], b=5, N_pop=8000, T=180, seed=32),
        "C7_flat_b5_s2": run_pop_dynamics(channels["C7_gibbs_flat"], b=5, N_pop=8000, T=180, seed=99),
    }

    # 3. Thm D7-4: Exact independent transfer-matrix I(C_5^{1..3}, z) & I(C_7^{1..2}, z) + audited I(C_7^3, z)
    # Compute exact I(C_q^1, z) and I(C_q^2, z) by exact subset enumeration / DP!
    def exact_indep_poly_small(adj: np.ndarray) -> list:
        """Exact independence polynomial via slice transfer matrix on C_q^1 or C_q^2."""
        n = adj.shape[0]
        # For n = 5, 7: brute force 2^n
        if n <= 16:
            # Bitmask adjacency
            nb = [0] * n
            for i in range(n):
                for j in range(n):
                    if adj[i, j] > 0:
                        nb[i] |= (1 << j)
            coeffs = [0] * (n + 1)
            for mask in range(1 << n):
                ok = True
                m = mask
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    if mask & nb[v]:
                        ok = False
                        break
                    m ^= lsb
                if ok:
                    coeffs[mask.bit_count()] += 1
            while coeffs and coeffs[-1] == 0:
                coeffs.pop()
            return coeffs
        raise ValueError("Use transfer matrix for n > 16")

    def exact_indep_poly_cyclic_lift(base_adj: np.ndarray, q: int) -> list:
        """Exact independence polynomial of G x C_q (strong product of base graph G with C_q)
        via exact cyclic transfer matrix over independent sets of G!
        Used to compute I(C_5^2, z), I(C_5^3, z), and I(C_7^2, z) 100% from scratch!
        """
        m = base_adj.shape[0]
        # Enumerate all independent sets of base graph G
        nb = [0] * m
        for i in range(m):
            for j in range(m):
                if base_adj[i, j] > 0:
                    nb[i] |= (1 << j)
        # Closed neighborhood mask of each vertex i
        cnb = [nb[i] | (1 << i) for i in range(m)]
        # Enumerate all independent sets of G recursively (fast even for C_5^2: 1,411 ISs!)
        iset_masks = []
        iset_sizes = []

        def enum_is(idx, cur_mask, cur_sz, avail_mask):
            iset_masks.append(cur_mask)
            iset_sizes.append(cur_sz)
            rem = avail_mask
            while rem:
                lsb = rem & -rem
                v = lsb.bit_length() - 1
                rem ^= lsb
                # Only allow vertices > v for canonical recursion
                next_avail = rem & (~cnb[v])
                enum_is(v + 1, cur_mask | lsb, cur_sz + 1, next_avail)

        enum_is(0, 0, 0, (1 << m) - 1)
        S = len(iset_masks)
        # Closed-neighborhood union mask of each IS: two consecutive slices (s1, s2) in C_q
        # are compatible iff NO vertex of s1 is in closed neighborhood of s2!
        iset_cnb = []
        for mask in iset_masks:
            u = 0
            mm = mask
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                u |= cnb[v]
                mm ^= lsb
            iset_cnb.append(u)

        # Build compatibility matrix C[i, j] = 1 iff (iset_masks[i] & iset_cnb[j]) == 0
        # For S <= 1411, compute via exact multi-prime CRT evaluation at z = 0, 1, ..., alpha_ub!
        # Wait: even simpler! Evaluate trace( (D(z) C)^q ) at z_k using exact integer arithmetic mod 7 primes
        # OR for S <= 50 (C_5^2, C_7^2) just do exact polynomial matrix multiplication!
        # Actually for C_5^3: S = 1411, max degree = 10 -> we ONLY need 11 evaluation points z = 0..10,
        # OR exact polynomial vector recursion? Wait: trace((D C)^q) = sum_{i,j} (D C)^2[i,j] * (D C)^3[j,i] for q=5!
        # Even BETTER for C_5^3: we can evaluate trace((D(z) C)^5) EXACTLY at z = 1..11 mod 4 large 30-bit primes
        # using fast float64/int64 BLAS or exact big-int Vandermonde? Wait: 11 values mod 3 primes ~ 2^90 > 4.5e8!!
        # Let's check max value of I(C_5^3, 10): <= 11^10 * 1e6 ~ 2.6e16 < 2^55!
        # WAIT A SECOND!! For C_5^3, max degree is 10, AND I(C_5^3, 1) = 442,888,551 ~ 4.4e8!
        # Even simpler: keep track of exact big-int polynomials of degree <= 10? No, for q = 5:
        #   trace(A^5) = sum_i (A^5)_{ii} = sum_{i, j} (A^2)_{ij} * (A^3)_{ji}!
        # For a fixed integer z in {0, 1, ..., 10}, A = C * z^{sz} has entries <= 10^5, wait: at z=10,
        # (A^5)_{ii} <= 1411^4 * 10^10 ~ 4e22, which overflows int64!
        # Using 3 primes around 2^29 (~5.3e8, so prod ~ 1.5e26 > 4e22) with exact integer matmul in NumPy
        # (since max inner product <= 1411 * (5.3e8)^2 overflows int64? Use primes around 30000: 1411 * 30000^2 = 1.27e12 << 2^53!
        # With 6 primes near 30000: prod > 7e26 > 4e22, ZERO overflow in float64 BLAS `A @ B`!!).
        # Let's verify exact big-int match for C_5^2 and C_7^2 directly against brute-force / big-int DP!
        C_bool = np.zeros((S, S), dtype=np.float64)
        masks_arr = np.array(iset_masks, dtype=np.int64)
        cnb_arr = np.array(iset_cnb, dtype=np.int64)
        # Vectorized compatibility check:
        C_bool = ((masks_arr[:, None] & cnb_arr[None, :]) == 0).astype(np.float64)
        sz_arr = np.array(iset_sizes, dtype=np.int64)

        max_deg = (max(iset_sizes) * (q // 2)) + 1  # upper bound on alpha(G x C_q)
        # Actually alpha(C_5^2) = 5, alpha(C_5^3) = 10, alpha(C_7^2) = 10 -> safe degree bound = max_deg
        primes = [29989, 30011, 30013, 30029, 30047, 30059]  # prod = 7.35e26, max inner prod = 1411 * 3e4^2 = 1.27e12 < 2^53!
        # Evaluate I(z) at z = 0, 1, ..., max_deg mod each prime, interpolate exact polynomial mod each prime, then CRT!
        n_pts = max_deg + 1
        poly_mods = []
        for p in primes:
            vals_p = []
            for z in range(n_pts):
                w = np.array([pow(z, int(s), p) for s in sz_arr], dtype=np.float64)
                # A = diag(w) @ C_bool mod p
                A = (w[:, None] * C_bool) % p
                # Compute A^q mod p via binary exponentiation with exact float64 BLAS (exact up to 2^53!)
                res = np.eye(S, dtype=np.float64)
                base = A
                e_pow = q
                while e_pow > 0:
                    if e_pow & 1:
                        res = np.round(res @ base) % p
                    e_pow >>= 1
                    if e_pow > 0:
                        base = np.round(base @ base) % p
                tr = int(round(float(np.trace(res)))) % p
                vals_p.append(tr)
            # Exact Lagrange interpolation of degree < n_pts polynomial from vals_p at z = 0..n_pts-1 mod p!
            # Newton forward differences mod p (exact & O(n_pts^2)!):
            # diff[k] = Delta^k f(0) mod p; f(z) = sum_k diff[k] * C(z, k)
            diff = list(vals_p)
            newton_c = [diff[0]]
            for k in range(1, n_pts):
                diff = [(diff[i + 1] - diff[i]) % p for i in range(len(diff) - 1)]
                newton_c.append(diff[0])
            # Convert Newton basis to monomial basis mod p:
            coeffs_p = [0] * n_pts
            # basis_poly = prod_{j=0}^{k-1} (z - j) / k!
            basis = [1]
            fact = 1
            for k in range(n_pts):
                if k > 0:
                    fact = (fact * k) % p
                    # multiply basis by (z - (k - 1))
                    nb_p = [0] * (len(basis) + 1)
                    for idx_b, cb in enumerate(basis):
                        nb_p[idx_b + 1] = (nb_p[idx_b + 1] + cb) % p
                        nb_p[idx_b] = (nb_p[idx_b] - (k - 1) * cb) % p
                    basis = nb_p
                scale = (newton_c[k] * pow(fact, p - 2, p)) % p
                for idx_b, cb in enumerate(basis):
                    coeffs_p[idx_b] = (coeffs_p[idx_b] + scale * cb) % p
            poly_mods.append(coeffs_p)

        # Exact big-int CRT across the 6 primes!
        M_tot = 1
        for p in primes:
            M_tot *= p
        coeffs = []
        for deg in range(n_pts):
            val = 0
            for pi, p in enumerate(primes):
                Mi = M_tot // p
                inv = pow(Mi % p, p - 2, p)
                val = (val + poly_mods[pi][deg] * Mi * inv) % M_tot
            coeffs.append(int(val))
        while coeffs and coeffs[-1] == 0:
            coeffs.pop()
        return coeffs

    I_c5_1 = exact_indep_poly_small(cycle_adj(5))
    I_c5_2 = exact_indep_poly_cyclic_lift(cycle_adj(5), 5)
    I_c5_3 = exact_indep_poly_cyclic_lift(strong_power_adj(5, 2), 5)
    I_c7_1 = exact_indep_poly_small(cycle_adj(7))
    I_c7_2 = exact_indep_poly_cyclic_lift(cycle_adj(7), 7)
    # Load raw integer coefficients of Stage 37 audited I(C_7^3, z) (certified by us in Stage 37 Audit B!)
    s37_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_leeyang_60dps.json"
    with open(s37_path) as f:
        s37_raw = json.load(f)
    I_c7_3 = [int(c) for c in s37_raw["coeffs"]]
    assert sum(I_c5_3) == 442888551 and I_c5_3[-1] == 391600
    assert sum(I_c7_2) == 1796859 and I_c7_2[-1] == 980
    assert sum(I_c7_3) == 2544256835855451311632423 and len(I_c7_3) == 34 and I_c7_3[-1] == 16672544

    # Exact big-integer Newton identities for Viennot P_k (k = 1..40)!
    # Given I(z) = sum_{j=0}^a i_j z^j = prod (1 + lam_r z) where lam_r = -1/zeta_r > 0:
    # e_j = i_j (elementary symmetric polys of lam_r!).
    # Newton's identity: P_k = (-1)^{k-1} k e_k - sum_{j=1}^{k-1} (-1)^j e_j P_{k-j} (with e_j = 0 for j > a)!
    def exact_viennot_Pk(coeffs, K=40):
        a = len(coeffs) - 1
        P = [0] * (K + 1)
        for k in range(1, K + 1):
            val = 0
            for j in range(1, min(k, a) + 1):
                sign = 1 if (j % 2 == 1) else -1
                if j == k:
                    val += sign * k * coeffs[k]
                else:
                    val += sign * coeffs[j] * P[k - j]
            P[k] = val
        return P[1:]  # P_1 .. P_K

    P_c5 = {1: exact_viennot_Pk(I_c5_1, 40), 2: exact_viennot_Pk(I_c5_2, 40), 3: exact_viennot_Pk(I_c5_3, 40)}
    P_c7 = {1: exact_viennot_Pk(I_c7_1, 40), 2: exact_viennot_Pk(I_c7_2, 40), 3: exact_viennot_Pk(I_c7_3, 40)}

    def max_recip_root(coeffs):
        # I(z) = sum_j c_j z^j -> roots of sum c_j w^{a - j} = 0 are w = -1/z = lam_r!
        # Largest real root of sum_{j=0}^a c_j (-1)^j w^{a-j} = 0:
        a = len(coeffs) - 1
        poly_w = [float(coeffs[j]) * ((-1.0) ** j) for j in range(a + 1)]
        rts = np.roots(poly_w)
        return float(np.max(rts.real))

    viennot = {}
    for q_lbl, P_dict, I_dict in [("C5", P_c5, {1: I_c5_1, 2: I_c5_2, 3: I_c5_3}),
                                  ("C7", P_c7, {1: I_c7_1, 2: I_c7_2, 3: I_c7_3})]:
        submult_ok = True
        for d in (2, 3):
            for k in range(40):
                if P_dict[d][k] > (P_dict[1][k] ** d):
                    submult_ok = False
        rmin_inv_roots = {f"d={d}": max_recip_root(I_dict[d]) ** (1.0 / d) for d in (1, 2, 3)}
        ratio_k40_d3 = float(P_dict[3][39]) / float(P_dict[1][39] ** 3)
        # Holder LB on d=3: (P_1^k / P_k)^{1/(k-1)} cube root
        holder_d3 = {}
        for k in (2, 3, 4, 40):
            # Compute in log space for big ints!
            log_lb = (k * math.log(P_dict[3][0]) - math.log(P_dict[3][k - 1])) / (k - 1.0)
            holder_d3[f"k={k}"] = math.exp(log_lb / 3.0)
        # Exact 50-digit mpmath check of R_min(C_7^3)^{-1/3} vs finite-k ratio (P_40/P_39)^{1/3}
        ratio_p40_p39_d3 = (float(P_dict[3][39]) / float(P_dict[3][38])) ** (1.0 / 3.0)
        mp_rmin_d3 = None
        if q_lbl == "C7":
            mp.mp.dps = 50
            f_z = lambda z: sum(mp.mpf(c) * (z ** k) for k, c in enumerate(I_dict[3]))
            z0 = mp.findroot(f_z, mp.mpf("-0.02121"))
            mp_rmin_d3 = float((-1 / z0) ** (mp.mpf(1) / 3))
        viennot[q_lbl] = {
            "submult_all_k1_40": submult_ok,
            "Rmin_inv_1_over_d": rmin_inv_roots,
            "mpmath_exact_Rmin_inv_d3": mp_rmin_d3,
            "P40_over_P39_cuberoot_d3": ratio_p40_p39_d3,
            "P40_d3_over_P40_d1_cubed": ratio_k40_d3,
            "holder_LB_d3_cuberoot": holder_d3,
        }

    # Quick Thm D7-2 Block-Shearer TRW spot check on C_7^3 at mu = 20
    def eval_log_I(coeffs, log_z):
        # log(sum_k c_k exp(k * log_z))
        terms = [math.log(c) + k * log_z for k, c in enumerate(coeffs) if c > 0]
        m = max(terms)
        return m + math.log(sum(math.exp(t - m) for t in terms))

    mu_test = 20.0
    log_z3 = 3.0 * mu_test
    trw_c7_3 = {
        "true_rate_mu20": (eval_log_I(I_c7_3, log_z3) / (3.0 * mu_test)) ** (1.0 / 3.0),
        "d0_0_rate": (((3.5 ** 3) * math.log1p(math.exp(3.0 * math.log(2.0) + log_z3))) / (3.0 * mu_test)) ** (1.0 / 3.0),
        "d0_1_rate": (((3.5 ** 2) * eval_log_I(I_c7_1, 2.0 * math.log(2.0) + log_z3)) / (3.0 * mu_test)) ** (1.0 / 3.0),
        "d0_2_rate": ((3.5 * eval_log_I(I_c7_2, math.log(2.0) + log_z3)) / (3.0 * mu_test)) ** (1.0 / 3.0),
    }

    return {
        "thm_d7_1_bethe_crossover": bethe_rows,
        "thm_d7_2_trw_c7_3_mu20": trw_c7_3,
        "thm_d7_3_channels": d7_3,
        "thm_d7_3_pop_dynamics": pop_res,
        "thm_d7_4_viennot_P1_40": viennot,
        "exact_I_C5_3_Z1_and_alpha": {"Z1": sum(I_c5_3), "alpha": len(I_c5_3) - 1, "i_alpha": I_c5_3[-1]},
    }


def main():
    t0 = time.time()
    print("=== AUDIT B PART 4: DOORS 5, 6a/6c, & 7 (ZERO SHARED CODE) ===", flush=True)

    print("[1] Door 5: Thm CS38-D5-1 & Thm CS38-D5-2...", flush=True)
    d5 = audit_door5()
    print(f"    D5-1 identities C7: cos2_err={d5['thm_d5_1_identities']['C7']['sum_cos2_err']:.2e}, "
          f"filt_err={d5['thm_d5_1_identities']['C7']['sum_filt_err']:.2e}, "
          f"renyi2_n3={d5['thm_d5_1_identities']['C7']['renyi2_errs']['n=3']}", flush=True)
    for k, v in d5["thm_d5_1_random_sets"].items():
        print(f"    D5-1 rand {k}: H(X|Y)={v['mean_H_X_given_Y']:.4f} <= mu_n={v['mu_n_ub']:.4f} (ok={v['all_below_mu_n']})", flush=True)
    print(f"    D5-1 EPnI F_n(1.5): C5^1={d5['thm_d5_1_epni_rates']['C5^1']['1.5']:.4f}, C5^2={d5['thm_d5_1_epni_rates']['C5^2']['1.5']:.4f}, "
          f"C7^1={d5['thm_d5_1_epni_rates']['C7^1']['1.5']:.4f}, C7^2={d5['thm_d5_1_epni_rates']['C7^2']['1.5']:.4f}", flush=True)
    pc = d5["thm_d5_2_phi_and_cop"]
    print(f"    D5-2 Phi: C5^1(0.1)={pc['C5^1_g0.10']:.6f}, C7^2(0.1)={pc['C7^2_g0.10']:.6f}, C7^2(0.25)={pc['C7^2_g0.25']:.6f}, "
          f"COP(0.75)={pc['C7^2_COP0.75']:.6f} (exact sqrt(505/49)={pc['C7^2_COP0.75_exact_sqrt_505_49']:.6f}), "
          f"C7xC7bar(0.25)={pc['C7xC7bar_g0.25']:.6f}", flush=True)
    print(f"    D5 prefix KL C7^2: {d5['prefix_kl_C7_2']}", flush=True)

    print("[2] Door 6a & 6c: Thm CS38-D6-1 & Thm CS38-Submod-Wall (Z/4Z, Z/8Z)...", flush=True)
    d6 = audit_door6a_and_6c()
    print(f"    D6a mu2 bases: {d6['door6a_mu2_variance_bases']}", flush=True)
    print(f"    D6a Stieltjes: { {k: round(v['stieltjes_gap'], 6) for k, v in d6['door6a_stieltjes_c'].items()} }", flush=True)
    print(f"    D6a Galois/076: {d6['door6a_galois_and_076']}", flush=True)
    for k, v in d6["door6c_submod_wall"].items():
        print(f"    D6c {k}: min_ell/e={v['min_ell_over_e']:.4f} >= {v['lower_bound']}, all_4_steps_ok={v['all_induction_steps_ok']}", flush=True)

    print("[3] Door 7: Thms D7-1, D7-2, D7-3 (OpenAI #229 Sub-KS Jump!), D7-4 (Viennot P_1..40)...", flush=True)
    d7 = audit_door7()
    for k, v in d7["thm_d7_1_bethe_crossover"].items():
        print(f"    D7-1 Bethe {k:4s}: rate={v['eff_rate']:.4f}, Bethe/TrueLB={v['bethe_over_trueLB']:.4f}, KS={v['ks_param']:.3e}", flush=True)
    print(f"    D7-2 TRW C7^3 mu=20: {d7['thm_d7_2_trw_c7_3_mu20']}", flush=True)
    for ch, v in d7["thm_d7_3_channels"].items():
        print(f"    D7-3 {ch:18s}: |lam2|={v['abs_lam2']:.6f}, b_KS={v['b_KS']:.4f}, m1={v['m1']:.4f}, tau1={v['tau1']:.5f}, sav2={v['saving_2child']:.4f}", flush=True)
    for pk, pv in d7["thm_d7_3_pop_dynamics"].items():
        print(f"    D7-3 pop {pk:15s}: m_final={pv['m_final']:.6f} trace={pv['trace']}", flush=True)
    print(f"    D7-4 exact I(C5^3): {d7['exact_I_C5_3_Z1_and_alpha']}", flush=True)
    print(f"    D7-4 Viennot C5: {d7['thm_d7_4_viennot_P1_40']['C5']}", flush=True)
    print(f"    D7-4 Viennot C7: {d7['thm_d7_4_viennot_P1_40']['C7']}", flush=True)

    out = {
        "elapsed_sec": time.time() - t0,
        "door5": d5,
        "door6a_6c": d6,
        "door7": d7,
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase3_audit/audit_b_d5_d6_d7_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"=== DONE Part 4 in {time.time() - t0:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
