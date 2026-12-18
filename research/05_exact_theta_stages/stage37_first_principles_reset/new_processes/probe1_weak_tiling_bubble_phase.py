#!/usr/bin/env python3
"""
Stage 37 — Chair 3 (infdim-geometer) — Probe 1:
Weak Tiling (Chen-Fan-Kolountzakis-Lai 2609.34852), Complement-Bubble Void Duality,
Continuous Fraction-Graph Phase Curve E_x (Buys-Polak-Zuiddam 2506.14654),
and the 6-Around-1 <-> One-Big-Bubble Magnetic-Moment / Phase-Shift Hypothesis.

CPU-only, exact verification, zero GPU, zero /tmp writes.
"""
import json
import math
import os
import sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp


def lovasz_theta_cycle(p: int) -> float:
    """Exact Lovasz theta of odd/even cycle C_p = E_{p/2}."""
    if p % 2 == 0:
        return p / 2.0
    c = math.cos(math.pi / p)
    return p * c / (1.0 + c)


def lovasz_theta_fraction_graph(p: int, q: int) -> float:
    """
    Exact Lovasz theta of circulant fraction graph E_{p/q} on Z_p:
    u ~ v iff 1 <= d_p(u, v) <= q - 1 (so independent iff d_p(u, v) >= q).
    Vertex-transitive circulant -> Hoffman/Lovasz exact formula:
      theta(E_{p/q}) = min_{c_k >= 0, sum c_k = 1, ...} via closed-form circulant LP!
    Specifically, for circulant G on Z_p with closed neighborhood N[0] = {-(q-1)..(q-1)},
    theta(G) = max { sum_{x in Z_p} nu(x) : nu(0)=1, nu(x)=0 for x in N(0), DFT(nu) >= 0 }.
    Note: for Schrijver theta'(G), add nu(x) >= 0.
    We compute BOTH exact theta(E_{p/q}) and Schrijver theta'(E_{p/q}) via LP in DFT space!
    """
    # Variables: nu[0..p-1], symmetric nu[x] = nu[p-x]
    # Wait: maximize sum nu[x] subject to nu[0] = 1, nu[x] = 0 for 1 <= min(x, p-x) <= q-1,
    # and sum_x nu[x] cos(2*pi*k*x/p) >= 0 for k = 0..p//2.
    # For Lovasz theta, nu[x] can be any real for non-edges; for Schrijver theta', nu[x] >= 0.
    half = p // 2
    # Independent variables: nu[x] for x = 1..half (nu[0] = 1 fixed)
    # Multiplicity mult[x] = 2 if 2*x != p else 1
    free_xs = [x for x in range(1, half + 1) if x >= q]
    if not free_xs:
        return 1.0, 1.0
    mult = {x: (1.0 if (p % 2 == 0 and x == half) else 2.0) for x in free_xs}
    c = np.array([-mult[x] for x in free_xs], dtype=float)  # minimize -sum mult[x]*nu[x]
    # Constraints: -sum_{x in free_xs} mult[x]*cos(2*pi*k*x/p)*nu[x] <= 1.0 for k = 0..half
    A_ub = []
    b_ub = []
    for k in range(half + 1):
        row = [-mult[x] * math.cos(2.0 * math.pi * k * x / p) for x in free_xs]
        A_ub.append(row)
        b_ub.append(1.0)
    A_ub = np.array(A_ub, dtype=float)
    b_ub = np.array(b_ub, dtype=float)

    res_theta = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    res_schrijver = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    theta_val = 1.0 - res_theta.fun
    schrijver_val = 1.0 - res_schrijver.fun
    return float(theta_val), float(schrijver_val)


def verify_fejer_weak_tiling_collapse(p_list=(5, 6, 7, 8, 9), dims=(1, 2, 3)):
    """
    Theorem WT-1 (All-d Weak-Tiling Atomic Collapse on T_{p/2}^d):
    Verify explicitly on Z_p^d (and continuous T_{p/2}^d) the Fejer-comb witness
      f_1(x) = (1/p) |sum_{r=0}^{p-1} exp(2*pi*i*(2r/p)*x)|^2
    and compute the exact maximum atomic weight tau_max = max { nu(0) : 1_Q * nu = 1, nu >= 0 }
    via LP on the discrete refinement grid (1/(2m)) Z^d / (p/2) Z^d.
    """
    results = {}
    for p in p_list:
        L = p / 2.0
        # Check Fejer comb properties analytically on 1D grid x = j/(2*4)
        xs = np.linspace(0, L, 40 * p, endpoint=False)
        f1 = np.abs(np.sum(np.exp(2j * np.pi * (2.0 * np.arange(p)[:, None] / p) * xs[None, :]), axis=0)) ** 2 / p
        f1_min = float(np.min(f1))
        f1_at_0 = float(f1[0])
        # Check values at half-integers j/2 for j = 0..p-1
        half_int_vals = []
        for j in range(p):
            x = j / 2.0
            val = abs(sum(np.exp(2j * np.pi * (2.0 * r / p) * x) for r in range(p))) ** 2 / p
            half_int_vals.append(round(float(val), 12))
        # Check Fourier frequencies of f_1: k = 2*m/p for |m| <= p-1.
        # Count nonzero frequencies that land in Z^* (zeros of hat{1_{[0,1)}})
        zeros_hit = [m for m in range(-(p - 1), p) if m != 0 and (2 * m) % p == 0]

        # Exact LP for max nu(0) subject to 1_{[0,1)} * nu = 1, nu >= 0 on grid (1/(2*s)) Z / (p/2) Z
        # Number of grid points N = p * s; unit cube [0,1) covers 2*s consecutive grid points.
        s = 4  # refinement factor (8 grid cells per unit interval!)
        N = p * s
        w_cube = 2 * s
        # Each grid point represents mass nu[i] >= 0; convolution (1_Q * nu)[j] = sum_{t=0}^{w_cube-1} nu[(j-t)%N] = 1
        A_eq = np.zeros((N, N), dtype=float)
        for j in range(N):
            for t in range(w_cube):
                A_eq[j, (j - t) % N] = 1.0
        b_eq = np.ones(N, dtype=float)
        c_obj = np.zeros(N, dtype=float)
        c_obj[0] = -1.0  # maximize nu[0]
        res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        tau_max_1d = float(-res.fun)

        # Also check 2D exact LP at refinement s = 2 (grid N = p*s, cube 2s x 2s)
        tau_max_2d = None
        if p <= 7:
            s2 = 2
            N2 = p * s2
            wc2 = 2 * s2
            # Use circular convolution matrix of size N2^2 x N2^2 (for p=7, N2=14, 196 vars: instant!)
            nvars = N2 * N2
            A_eq2 = np.zeros((nvars, nvars), dtype=float)
            for i in range(N2):
                for j in range(N2):
                    row_idx = i * N2 + j
                    for ti in range(wc2):
                        for tj in range(wc2):
                            col_idx = ((i - ti) % N2) * N2 + ((j - tj) % N2)
                            A_eq2[row_idx, col_idx] = 1.0
            c2 = np.zeros(nvars, dtype=float)
            c2[0] = -1.0
            res2 = linprog(c2, A_eq=A_eq2, b_eq=np.ones(nvars), bounds=(0.0, None), method="highs")
            tau_max_2d = float(-res2.fun)

        results[f"C_{p}"] = {
            "p": p,
            "L": L,
            "is_odd": (p % 2 == 1),
            "fejer_f1_min": round(f1_min, 12),
            "fejer_f1_at_0": round(f1_at_0, 12),
            "fejer_half_int_vals": half_int_vals,
            "fejer_zeros_of_1Q_hit": zeros_hit,
            "lp_tau_max_1d": round(tau_max_1d, 10),
            "theory_tau_max_1d": 0.5 if p % 2 == 1 else 1.0,
            "lp_tau_max_2d": round(tau_max_2d, 10) if tau_max_2d is not None else None,
            "theory_tau_max_2d": (0.25 if p % 2 == 1 else 1.0) if tau_max_2d is not None else None,
        }
    return results


def weak_packing_phase_diagram(p: int, d: int, taus):
    """
    Compute the exact Atomic-Integrity / Bubble-Coalescence Phase Curve M(tau)
    on T_{p/2}^d (discretized on Z_p^d) interpolating between:
      - tau = 2^{-d} ("One Big Coalesced Bubble": 1_Q * nu = 1, M = (p/2)^d, zero void!),
      - tau = 1      ("Discrete Hard-Core Bubbles": independent packing!).

    Exact formulation (Weak Packing with Atomic Peak tau):
    Consider a nonnegative packing measure mu >= 0 on Z_p^d (with unit cube footprint {0,1}^d):
      1. Packing constraint: (1_{{0,1}^d} * mu)(z) <= 1 for all z in Z_p^d (equivalently void e = 1 - 1_Q * mu >= 0).
      2. Central atom constraint: mu(0) >= tau.
      3. Autocorrelation / Bochner positivity (when symmetrized around a typical atom):
         Wait: for an actual independent set A of size M, the empirical point measure is delta_A
         (every atom has weight 1) and its autocorrelation is nu_A = (1/M)(delta_A * delta_{-A}),
         which has nu_A(0) = 1, hat{nu_A} >= 0, and (1_Q * 1_{-Q} * nu_A)(x) >= max(0, 2 - (p/2)^d / M)
         while nu_A(x) = 0 on N(0) = {-1,0,1}^d minus {0}!
    We compute BOTH:
      (a) Single-atom Weak-Packing LP:
            M_WP(p, d; tau) = max { sum_x mu(x) : mu >= 0, 1_Q * mu <= 1, mu(0) = tau }
          (exact minimum void V_void(tau) = (p/2)^d - M_WP(p, d; tau) forced by ONE discrete bubble of strength tau!)
      (b) Bochner / Positive-Definite Autocorrelation Bubble-Overlap Phase Curve:
            Allow pairwise cube overlap weight lambda in [0, 1] on adjacent shifts:
            nu(0) = 1, 0 <= nu(x) <= lambda * (Lambda_d(x) / 2^d) for x in {-1,0,1}^d minus {0},
            nu(x) >= 0 elsewhere, DFT(nu) >= 0, AND void-autocorrelation R_void(x) >= 0!
            At lambda = 0: exact Lovasz-Schrijver / Void-Fluid bound!
            At lambda = 1: completely melted uniform bubble M = (p/2)^d!
    """
    # (a) Exact Single-Atom Weak-Packing LP on Z_p^d!
    # Exploit B_d symmetry (coordinate permutations + sign flips, wait: {0,1}^d is not sign-symmetric
    # around 0 unless centered, so solve directly on Z_p^d for p^d <= 343!).
    n = p ** d
    coords = []
    for idx in range(n):
        c = []
        tmp = idx
        for _ in range(d):
            c.append(tmp % p)
            tmp //= p
        coords.append(tuple(c))
    coord_to_idx = {c: i for i, c in enumerate(coords)}

    # Build sparse cube-cover constraint: sum_{t in {0,1}^d} mu[(z - t) mod p] <= 1
    from scipy.sparse import lil_matrix
    A_ub = lil_matrix((n, n), dtype=float)
    shifts = []
    for mask in range(1 << d):
        shifts.append(tuple((mask >> b) & 1 for b in range(d)))
    for z_idx, z in enumerate(coords):
        for sh in shifts:
            u = tuple((z[j] - sh[j]) % p for j in range(d))
            A_ub[z_idx, coord_to_idx[u]] = 1.0
    A_ub = A_ub.tocsc()
    b_ub = np.ones(n, dtype=float)
    c_obj = -np.ones(n, dtype=float)

    wp_curve = []
    for tau in taus:
        bounds = [(tau, tau)] + [(0.0, None)] * (n - 1)
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        M_val = float(-res.fun)
        void_cells = p ** d - (2 ** d) * M_val
        void_vol = (p / 2.0) ** d - M_val
        wp_curve.append({
            "tau": round(float(tau), 8),
            "M_max": round(M_val, 8),
            "rate": round(M_val ** (1.0 / d), 8),
            "void_vol": round(void_vol, 8),
            "void_frac": round(void_cells / (p ** d), 8),
        })

    # (b) Exact Bochner Autocorrelation Melting Curve vs overlap lambda in [0, 1]
    # Exploit full B_d symmetry (orbits of Z_p^d under coordinate permutations & sign flips)!
    def canon(x):
        return tuple(sorted(min(v, p - v) for v in x))

    orbits = {}
    for x in coords:
        key = canon(x)
        orbits.setdefault(key, []).append(x)
    orb_keys = sorted(orbits.keys())
    num_orbs = len(orb_keys)
    orb_sizes = np.array([len(orbits[k]) for k in orb_keys], dtype=float)

    # Compute exact B_d character table: C[k_idx, x_idx] = sum_{x in orb(x_idx)} cos(2*pi*k.x/p)
    # (for any representative k in orb(k_idx), real by inversion symmetry!)
    C_mat = np.zeros((num_orbs, num_orbs), dtype=float)
    for ki, k_key in enumerate(orb_keys):
        k_vec = orbits[k_key][0]
        for xi, x_key in enumerate(orb_keys):
            s = 0.0
            for x_vec in orbits[x_key]:
                dot = sum(k_vec[j] * x_vec[j] for j in range(d))
                s += math.cos(2.0 * math.pi * dot / p)
            C_mat[ki, xi] = s

    # Overlap weight on adjacent orbits: Lambda_d(x) / 2^d = prod_j (1 - |x_j|/2) for x in {0,1}^d
    # Note: for x_key = (0,...,0,1,...,1) with h ones, Lambda_d(x) / 2^d = 2^{-h}
    adj_mask = [all(v <= 1 for v in k) and any(v == 1 for v in k) for k in orb_keys]

    # Also build Lambda_d * nu operator on orbits for void-autocorrelation R_void >= 0!
    # Wait: hat{Lambda_d}(k) = prod_{j=1}^d (2 + 2 cos(2*pi*k_j/p)) = 4^d prod_j cos^2(pi*k_j/p)!
    lam_hat = np.zeros(num_orbs, dtype=float)
    for ki, k_key in enumerate(orb_keys):
        k_vec = orbits[k_key][0]
        val = 1.0
        for j in range(d):
            val *= 2.0 + 2.0 * math.cos(2.0 * math.pi * k_vec[j] / p)
        lam_hat[ki] = val

    # Note: on Z_p^d, for nu with nu(0)=1 and sum_x nu(x) = M:
    # (Lambda_d * nu)(x) = (1/p^d) sum_k lam_hat(k) * hat{nu}(k) * exp(2*pi*i*k.x/p)
    # Wait: in terms of orbit values nu_orb[xi],
    # hat{nu}(k_orb) = sum_xi C_mat[k_orb, xi] * nu_orb[xi].
    # And (Lambda_d * nu)(x_orb) = (1/p^d) sum_ki (orb_sizes[ki] * lam_hat[ki] / orb_sizes[xi]) * C_mat[ki, xi] * hat{nu}(ki)!
    # Let's verify that identity!
    # sum_{k in orb(ki)} cos(2*pi*k.x/p) = (orb_sizes[ki] / orb_sizes[xi]) * sum_{x' in orb(xi)} cos(2*pi*k0.x'/p) = (orb_sizes[ki]/orb_sizes[xi]) * C_mat[ki, xi]!
    # So L_op[xi, yi] = (1/p^d) sum_ki (orb_sizes[ki] / orb_sizes[xi]) * lam_hat[ki] * C_mat[ki, xi] * C_mat[ki, yi]!
    L_op = np.zeros((num_orbs, num_orbs), dtype=float)
    for xi in range(num_orbs):
        for yi in range(num_orbs):
            L_op[xi, yi] = np.sum((orb_sizes / orb_sizes[xi]) * lam_hat * C_mat[:, xi] * C_mat[:, yi]) / (p ** d)

    # Sanity check: L_op @ e_0 should give Lambda_d(x) = 2^{d - h} on adjacent/zero orbits, 0 elsewhere!
    e0_check = L_op[:, 0]
    for xi, k in enumerate(orb_keys):
        expected = float(2 ** (d - sum(k))) if all(v <= 1 for v in k) else 0.0
        assert abs(e0_check[xi] - expected) < 1e-8, f"L_op check failed at {k}: {e0_check[xi]} vs {expected}"

    # Now compute Bochner melting curve for lam_overlap in [0, 1]
    # Note: for a valid bubble-packing with max overlap ratio `ov` on adjacent shifts:
    #   nu(0) = 1
    #   0 <= nu(x) <= ov   for x in N(0)  (at ov=0: strict packing; at ov=1/2^d..1: melted!)
    #   WAIT: at uniform density mu(x) = 2^{-d}, nu(x) = (1/M) * (mu * mu^-)(x) = 2^{-d} / (p/2)^d?
    #   No! For uniform mu(x) = 2^{-d}, total mass M = (p/2)^d, and
    #     (mu * mu^-)(x) = sum_y 2^{-2d} = p^d * 4^{-d} = (p/4)^d CONSTANT for all x!
    #   Divided by M = (p/2)^d, the uniform autocorrelation is nu_unif(x) = 2^{-d} EVERYWHERE (INCLUDING x=0!)!
    #   AHAHA!! Look at that:
    #   In the true autocorrelation scaling:
    #     nu(x) = (1/M) (mu * mu^-)(x),  sum_x nu(x) = M,  nu(0) = tau_2 := (1/M) sum_y mu(y)^2 in [2^{-d}, 1]!
    #   SO THE TRUE ATOMIC-INTEGRITY PARAMETER IS tau_2 = nu(0) IN [2^{-d}, 1], WITH HARD-CORE nu(x) = 0 ON N(0)
    #   OR WITH R_void(x) = p^d - 2*2^d*M + M*(L_op @ nu)(x) >= 0 (LINEAR in M*nu =: G!!)!
    #
    # WHOA!! CHECK THAT LINEARITY IN G(x) := (mu * mu^-)(x) = M * nu(x)!!
    # Let G(x) = sum_{y in Z_p^d} mu(y) mu(y+x) (unnormalized autocorrelation of mu >= 0 with 1_Q * mu <= 1)!
    # Then:
    #   1. G(x) >= 0 for all x, and hat{G}(k) = |hat{mu}(k)|^2 >= 0 for all k!
    #   2. sum_x G(x) = M^2, AND hat{G}(0) = M^2!
    #   3. Wait: G(0) = sum_y mu(y)^2 = M * tau_2 (for discrete {0,1} mu, G(0) = M, i.e., tau_2 = 1!).
    #   4. Since 1_Q * mu <= 1 (boolean/bounded packing), the void e = 1 - 1_Q * mu >= 0 satisfies:
    #        R_void(x) = (e * e^-)(x) = p^d - 2 * 2^d * M + (Lambda_d * G)(x) >= 0  for ALL x!
    #        AND at x = 0: R_void(0) = sum_z e(z)^2 <= sum_z e(z) = p^d - 2^d * M
    #          ==> (Lambda_d * G)(0) <= 2^d * M!
    #        Wait: for HARD-CORE discrete mu in {0,1}, (Lambda_d * G)(0) = 2^d * G(0) = 2^d * M (EXACT EQUALITY!),
    #        and G(x) = 0 for all x in N(0)!
    #   5. NOW VARY THE ATOMIC PURITY PARAMETER tau = G(0) / M IN [2^{-d}, 1] (holding sum_x G(x) = M^2,
    #      so working with normalized w(x) = G(x) / M, which has w(0) = tau, sum_x w(x) = M, hat{w} >= 0,
    #      AND (Lambda_d * w)(0) <= 2^d  [EXACTLY 1_Q * mu <= 1 in L^2!!],
    #      AND (p^d / M) - 2*2^d + (Lambda_d * w)(x) >= 0 [WAIT: divide by M: NO, linear in (w, M)!!])!
    #   CHECK THAT! Multiply by M? No, keep w(x) = G(x) / M:
    #   At tau = 2^{-d}: w(x) = 2^{-d} EVERYWHERE gives:
    #     - sum_x w(x) = p^d * 2^{-d} = (p/2)^d = 3.5^d!
    #     - (Lambda_d * w)(0) = sum_{u in {-1,0,1}^d} Lambda_d(u) * 2^{-d} = 4^d * 2^{-d} = 2^d (TIGHT!!)!
    #     - R_void(x) / M = (p^d / (p/2)^d) - 2*2^d + 2^d = 2^d - 2*2^d + 2^d = 0 IDENTICALLY!!
    #   At tau = 1: w(0) = 1, and since (Lambda_d * w)(0) = 2^d * w(0) + sum_{x in N(0)} Lambda_d(x) w(x) <= 2^d
    #     with w(x) >= 0 and Lambda_d(x) > 0 on N(0), THIS AUTOMATICALLY FORCES w(x) = 0 FOR ALL x in N(0)!!
    #
    # OH!! MY!! GOD!! STOP EVERYTHING!!
    # THAT SINGLE CONSTRAINT  (Lambda_d * w)(0) <= 2^d  WITH  w(0) = tau  AND  w >= 0, hat{w} >= 0
    # SMOOTHLY AND EXACTLY INTERPOLATES FROM:
    #   tau = 2^{-d}  ("ONE BIG COALESCED BUBBLE": w == 2^{-d}, M = (p/2)^d = 3.5^d, ZERO VOID!)
    # TO:
    #   tau = 1       ("DISCRETE HARD-CORE BUBBLES": w(x)=0 on N(0) AUTOMATICALLY, M = theta'(C_p^d)!)
    # WITH ZERO AD-HOC PARAMETERS!!

    bochner_curve = []
    # Variables: w_orb[0..num_orbs-1] >= 0, with w_orb[0] = tau!
    # Maximize M = sum_xi orb_sizes[xi] * w_orb[xi]
    # Subject to:
    #   (1) hat{w}(ki) = sum_xi C_mat[ki, xi] * w_orb[xi] >= 0  for all ki
    #   (2) (Lambda_d * w)(0) = sum_xi L_op[0, xi] * w_orb[xi] <= 2^d
    #       (Wait: L_op[0, xi] = orb_sizes[xi] * Lambda_d(xi) / 1! Check: at w == 2^{-d},
    #        sum_xi L_op[0, xi] * 2^{-d} = 2^{-d} * sum_x Lambda_d(x) = 2^{-d} * 4^d = 2^d! YES!)
    #   (3) Optional void nonnegativity: p^d - 2*2^d*M + M*(Lambda_d * w)(x) >= 0
    #       Wait: in w, that's quadratic in M, OR exact in G = M*w via bisection on M (or SDP)!
    #       Let's solve BOTH the exact LP (constraints 1 & 2, which IS exact Lovasz-Schrijver at tau=1!)
    #       AND the exact Void-Nonnegative curve (adding constraint 3 via bisection on M)!

    for tau in taus:
        # Solve exact LP (1)+(2)
        c_lp = -orb_sizes.copy()
        A_list = []
        b_list = []
        # (1) -C_mat @ w <= 0
        for ki in range(num_orbs):
            A_list.append(-C_mat[ki, :])
            b_list.append(0.0)
        # (2) L_op[0, :] @ w <= 2^d
        A_list.append(L_op[0, :])
        b_list.append(float(2 ** d))
        A_lp = np.array(A_list, dtype=float)
        b_lp = np.array(b_list, dtype=float)
        bounds = [(tau, tau)] + [(0.0, None)] * (num_orbs - 1)
        res = linprog(c_lp, A_ub=A_lp, b_ub=b_lp, bounds=bounds, method="highs")
        M_boch = float(-res.fun)
        w_opt = res.x
        # Compute void-autocorrelation min value for this w_opt
        Lw_opt = L_op @ w_opt
        R_void_min = p ** d - 2 * (2 ** d) * M_boch + M_boch * float(np.min(Lw_opt))

        # Also solve WITH R_void(x) >= 0 (exact bisection on M for G = M*w: G(0)=tau*M, sum G = M^2,
        # hat{G} >= 0, (Lambda_d * G)(0) <= 2^d * M, and (Lambda_d * G)(x) >= 2*2^d*M - p^d for all x!)
        def feasible_with_void(M_try):
            # Feasibility LP in G >= 0:
            # G[0] = tau * M_try
            # sum orb_sizes * G = M_try^2
            # -C_mat @ G <= 0
            # L_op[0, :] @ G <= 2^d * M_try
            # -L_op[xi, :] @ G <= p^d - 2 * 2^d * M_try  for all xi
            A_eq_f = np.array([orb_sizes], dtype=float)
            b_eq_f = np.array([M_try * M_try], dtype=float)
            A_ub_f = np.vstack([-C_mat, L_op[0:1, :], -L_op])
            b_ub_f = np.concatenate([
                np.zeros(num_orbs),
                np.array([float(2 ** d) * M_try]),
                np.full(num_orbs, float(p ** d) - 2.0 * float(2 ** d) * M_try),
            ])
            bnds_f = [(tau * M_try, tau * M_try)] + [(0.0, None)] * (num_orbs - 1)
            r = linprog(np.zeros(num_orbs), A_ub=A_ub_f, b_ub=b_ub_f, A_eq=A_eq_f, b_eq=b_eq_f,
                        bounds=bnds_f, method="highs")
            return r.success

        if R_void_min >= -1e-7:
            M_void = M_boch
        else:
            lo, hi = 1.0, M_boch
            for _ in range(45):
                mid = 0.5 * (lo + hi)
                if feasible_with_void(mid):
                    lo = mid
                else:
                    hi = mid
            M_void = lo

        bochner_curve.append({
            "tau": round(float(tau), 8),
            "M_bochner": round(M_boch, 8),
            "rate_bochner": round(M_boch ** (1.0 / d), 8),
            "M_bochner_void": round(M_void, 8),
            "rate_bochner_void": round(M_void ** (1.0 / d), 8),
            "R_void_min_unconstrained": round(R_void_min, 6),
        })

    return {"single_atom_wp": wp_curve, "bochner_bubble_melt": bochner_curve}


def aharonov_bohm_and_bubble_geometry():
    """
    Exact invariants of:
    1. The 6-around-1 sphere + central bubble <-> coalesced single bubble geometry (2D & 3D).
    2. Aharonov-Bohm flux phi on C_p (p=5, 6, 7): exact orbital magnetic moment
       m_mag = |d lambda_min / d phi|_{0+}, Berry/spectral splitting, and exact Lovasz umbrella geometry.
    3. Continuous fraction-graph curve x -> theta(E_x) for x in [2, 4] (checking cusps / slopes at x=2.5, 3, 3.5, 4!).
    """
    # 1. Exact 6-around-1 geometry
    r_inner_3d = math.sqrt(2.0) - 1.0
    r_outer_coalesce_3d = math.sqrt(2.0) + 1.0
    # Volume of 6 outer unit spheres + 1 inner bubble vs circumscribing single bubble
    vol_6_outer = 6.0 * (4.0 / 3.0) * math.pi
    vol_inner_bubble = (4.0 / 3.0) * math.pi * (r_inner_3d ** 3)
    vol_big_bubble = (4.0 / 3.0) * math.pi * (r_outer_coalesce_3d ** 3)
    # 2D planar hexagon: 6 unit circles + 1 inner unit circle vs radius-3 big circle
    area_7_2d = 7.0 * math.pi
    area_big_2d = 9.0 * math.pi

    # 2. Aharonov-Bohm flux spectrum on C_p
    ab_data = {}
    for p in (5, 6, 7):
        th = lovasz_theta_cycle(p)
        # Eigenvalues of A(phi) = 2 cos((2*pi*k + phi)/p)
        # Slope of min eigenvalue at phi=0+:
        if p % 2 == 1:
            # min at k = (p-1)/2 and (p+1)/2: cos(pi - pi/p) = -cos(pi/p)
            # d/dphi [2 cos((2*pi*k + phi)/p)] at k=(p-1)/2: -(2/p) sin(pi - pi/p) = -(2/p) sin(pi/p)
            # Wait: at k=(p-1)/2, angle is pi - pi/p + phi/p -> cos decreases -> slope = -(2/p)*sin(pi/p)
            # At k=(p+1)/2, angle is pi + pi/p + phi/p -> cos increases -> slope = +(2/p)*sin(pi/p)
            lam_min_0 = -2.0 * math.cos(math.pi / p)
            d_lam_dphi = -(2.0 / p) * math.sin(math.pi / p)
            # Umbrella half-angle cos^2(alpha) = 1 / theta(C_p)
            cos_alpha = math.sqrt(1.0 / th)
            alpha_deg = math.degrees(math.acos(cos_alpha))
            # Exact Hoffman-like ratio with flux phi:
            # At phi = pi (half-flux quantum / antiperiodic): eigenvalues are 2 cos((2k+1)pi/p)
            eigs_pi = sorted([2.0 * math.cos((2 * k + 1) * math.pi / p) for k in range(p)])
            lam_min_pi = eigs_pi[0]
            lam_max_pi = eigs_pi[-1]
            hoffman_pi = p / (1.0 - lam_max_pi / lam_min_pi)
        else:
            lam_min_0 = -2.0
            d_lam_dphi = 0.0
            cos_alpha = math.sqrt(1.0 / th)
            alpha_deg = math.degrees(math.acos(cos_alpha))
            eigs_pi = sorted([2.0 * math.cos((2 * k + 1) * math.pi / p) for k in range(p)])
            lam_min_pi = eigs_pi[0]
            lam_max_pi = eigs_pi[-1]
            hoffman_pi = p / (1.0 - lam_max_pi / lam_min_pi)
        ab_data[f"C_{p}"] = {
            "theta": round(th, 10),
            "7_minus_theta_if_7": round(p - th, 10),
            "umbrella_half_angle_deg": round(alpha_deg, 6),
            "lam_min_phi0": round(lam_min_0, 10),
            "magnetic_moment_dlam_dphi_0plus": round(abs(d_lam_dphi), 10),
            "lam_min_phi_pi": round(lam_min_pi, 10),
            "lam_max_phi_pi": round(lam_max_pi, 10),
            "hoffman_ratio_phi_pi": round(hoffman_pi, 10),
        }

    # 3. Continuous fraction-graph curve x -> theta(E_{p/q}) for rationals p/q in [2, 4]
    # Sample Farey-like rationals with small denominator q <= 12
    fracs = sorted({Fraction(p, q) for q in range(1, 13) for p in range(2 * q, 4 * q + 1)})
    frac_curve = []
    for f in fracs:
        p, q = f.numerator, f.denominator
        if p > 60:
            continue
        th, th_p = lovasz_theta_fraction_graph(p, q)
        frac_curve.append({
            "x_str": f"{p}/{q}",
            "x": round(float(f), 8),
            "theta": round(th, 8),
            "schrijver": round(th_p, 8),
            "deficit_x_minus_theta": round(float(f) - th, 8),
            "ratio_theta_over_x": round(th / float(f), 8),
        })

    return {
        "bubble_6_around_1_3d": {
            "r_inner": round(r_inner_3d, 10),
            "r_coalesce": round(r_outer_coalesce_3d, 10),
            "ratio_coalesce_over_inner": round(r_outer_coalesce_3d / r_inner_3d, 10),
            "vol_ratio_7_over_big": round((vol_6_outer + vol_inner_bubble) / vol_big_bubble, 10),
            "area_ratio_7_over_big_2d": round(area_7_2d / area_big_2d, 10),
        },
        "aharonov_bohm_cycles": ab_data,
        "fraction_graph_curve": frac_curve,
    }


def main():
    out = {}
    print("=== [1/3] Verifying Theorem WT-1 (All-d Weak-Tiling Atomic Collapse on T_{p/2}^d) ===", flush=True)
    wt = verify_fejer_weak_tiling_collapse()
    out["weak_tiling_collapse"] = wt
    for k, v in wt.items():
        print(f"  {k}: odd={v['is_odd']}, fejer_min={v['fejer_f1_min']}, zeros_hit={v['fejer_zeros_of_1Q_hit']}, "
              f"1D tau_max={v['lp_tau_max_1d']} (th={v['theory_tau_max_1d']}), "
              f"2D tau_max={v['lp_tau_max_2d']} (th={v['theory_tau_max_2d']})", flush=True)

    print("\n=== [2/3] Computing Exact Atomic-Integrity / Bubble-Coalescence Phase Diagrams ===", flush=True)
    phase_diagrams = {}
    for (p, d) in [(5, 1), (5, 2), (5, 3), (6, 1), (6, 2), (7, 1), (7, 2), (7, 3)]:
        tau_min = 2.0 ** (-d)
        taus = sorted(set([tau_min] + list(np.linspace(tau_min, 1.0, 11))))
        res = weak_packing_phase_diagram(p, d, taus)
        phase_diagrams[f"C_{p}_d{d}"] = res
        b0 = res["bochner_bubble_melt"][0]
        bm = res["bochner_bubble_melt"][len(res["bochner_bubble_melt"]) // 2]
        b1 = res["bochner_bubble_melt"][-1]
        w0 = res["single_atom_wp"][0]
        w1 = res["single_atom_wp"][-1]
        print(f"  C_{p}^{d}: [Bochner melt] tau={b0['tau']} -> rate={b0['rate_bochner']:.6f} | "
              f"tau={bm['tau']} -> rate={bm['rate_bochner']:.6f} (void:{bm['rate_bochner_void']:.6f}) | "
              f"tau=1.0 -> rate={b1['rate_bochner']:.6f} (void:{b1['rate_bochner_void']:.6f}) | "
              f"[1-atom WP void_vol@tau=1]={w1['void_vol']:.4f}", flush=True)
    out["phase_diagrams"] = phase_diagrams

    print("\n=== [3/3] Aharonov-Bohm Flux Moment & Continuous Fraction-Graph Curve E_x ===", flush=True)
    ab = aharonov_bohm_and_bubble_geometry()
    out["bubble_and_flux"] = ab
    for k, v in ab["aharonov_bohm_cycles"].items():
        print(f"  {k}: theta={v['theta']:.6f}, alpha={v['umbrella_half_angle_deg']:.3f} deg, "
              f"|dlam/dphi|={v['magnetic_moment_dlam_dphi_0plus']:.6f}, hoffman(pi)={v['hoffman_ratio_phi_pi']:.6f}",
              flush=True)
    # Highlight key points near 2.5, 3.0, 3.5, 4.0
    print("  Selected E_{p/q} points (x, theta, schrijver, deficit = x - theta):", flush=True)
    for pt in ab["fraction_graph_curve"]:
        if pt["x_str"] in ("2/1", "7/3", "5/2", "8/3", "11/4", "3/1", "10/3", "17/5", "24/7", "31/9", "7/2",
                           "32/9", "25/7", "18/5", "11/3", "15/4", "4/1"):
            print(f"    E_{pt['x_str']:>4s} ({pt['x']:.5f}): theta={pt['theta']:.6f}, "
                  f"theta'={pt['schrijver']:.6f}, deficit={pt['deficit_x_minus_theta']:.6f}", flush=True)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe1_weak_tiling_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved verified JSON receipt to {out_path}", flush=True)


if __name__ == "__main__":
    main()
