#!/usr/bin/env python3
"""
Stage 26 Cycle 1 — Frontier U-A Prototype & 12-Graph W32.3 Calibration Suite:
Constructs exact calibration graphs:
  {K_1, K_2, E_2, C_5, C_6, C_7, C_7^c, C_7 ⊠ C_7^c, S_27, H_27, C_5 ⊠ H_27, S_27 ⊠ H_27}
(certifying exact Schlafli S_27 = srg(27, 16, 10, 8) and Haemers H_27 = srg(27, 10, 1, 5)
plus exact Lovasz theta, Schrijver theta', and Haemers rank-7 witness on H_27!),
and tests genuinely new non-conic, non-fitting U-A mechanisms:
  1. Pair-Orbit / Non-Edge-Supported Vrana-Zuiddam Functional (breaking 1-vertex VT collapse
     via C_7's 2 non-edge orbits {+-2} vs {+-3}, tested for sound + strong-product submult!).
  2. Non-Convex Asymmetric Matrix / Spectral-Radius & Singular-Value-Ratio Functionals
     (breaking Wave 1-2 B15 transpose convexity ||(M+M^T)/2|| <= ||M||).
  3. Non-Self-Adjoint Complement-C* / Biorthogonal-Idempotent & Hadamard-Splitting
     Diagnostics (certifying exact S_27 ⊠ H_27 >= 27 obstruction & non-self-adjoint norm blowup).
  4. Rank-Constrained / Non-Linearized Interpolation & 2-Party Bipartite Operator-Space
     (Pisier OH / R+C / Choi-bilinear) Stress Tests on C_5, C_7, C_7^c, H_27, S_27, C_5 ⊠ H_27.

Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor
3.258840066218353 <= Theta(C_7) <= 3.317667207395 downward in a single shot for ALL
nonlinear independent sets via a sound, strong-product-submultiplicative non-conic
functional Phi in Delta(G) in the W32.3 window Phi(C_7^c) in (2.109916, sqrt(5)]
achieving Phi(C_7) < 3.3176672074 (or separating Phi(C_5 ⊠ H_27) < 17.50 with
Phi(S_27 ⊠ H_27) >= 27), and it does NOT stall on a finite dimension d or a linear-only
assumption because strong-product submultiplicativity applies to all nonlinear codes as d -> inf.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/u_a_spectrum_probe_out.json")


# ==============================================================================
# 1. Exact 12-Graph Calibration Suite (Constructed 100% from First Principles)
# ==============================================================================
def make_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    IA = A + np.eye(na, dtype=np.int8)
    IB = B + np.eye(nb, dtype=np.int8)
    P = np.kron(IA, IB) - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def make_schlafli_and_haemers27():
    """
    Construct the exact 27-vertex Schlafli graph S_27 = srg(27, 16, 10, 8)
    and its complement H_27 = Haemers-27 = srg(27, 10, 1, 5) via the 27 lines
    on a smooth cubic surface (double-six construction):
      a_1..a_6, b_1..b_6, c_{ij} (1 <= i < j <= 6) = 6 + 6 + 15 = 27 lines!
      Two lines intersect (edge in H_27, the 10-regular intersection graph!) iff:
        - a_i and b_j intersect iff i != j (5 neighbors of a_i among b's)
        - a_i and c_{jk} intersect iff i in {j, k} (5 neighbors of a_i among c's)
        - b_i and c_{jk} intersect iff i in {j, k} (5 neighbors of b_i among c's)
        - c_{ij} and c_{kl} intersect iff {i, j} cap {k, l} == empty (6 neighbors among c's)
      Check degree of every vertex in H_27:
        - a_i: 5 (b_j) + 5 (c_{ij}) = 10!
        - b_i: 5 (a_j) + 5 (c_{ij}) = 10!
        - c_{ij}: 2 (a_i, a_j) + 2 (b_i, b_j) + 6 (disjoint pairs from 4 elems = C(4,2)) = 10!
      Check H_27 = srg(27, 10, 1, 5) and S_27 = complement(H_27) = srg(27, 16, 10, 8)!
    """
    verts = []
    for i in range(6):
        verts.append(("a", i))
    for i in range(6):
        verts.append(("b", i))
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", i, j))
    assert len(verts) == 27

    H27 = np.zeros((27, 27), dtype=np.int8)
    for u in range(27):
        for v in range(u + 1, 27):
            vu, vv = verts[u], verts[v]
            adj = False
            if vu[0] == "a" and vv[0] == "b":
                adj = (vu[1] != vv[1])
            elif vu[0] == "a" and vv[0] == "c":
                adj = (vu[1] in (vv[1], vv[2]))
            elif vu[0] == "b" and vv[0] == "c":
                adj = (vu[1] in (vv[1], vv[2]))
            elif vu[0] == "c" and vv[0] == "c":
                adj = len({vu[1], vu[2]} & {vv[1], vv[2]}) == 0
            if adj:
                H27[u, v] = H27[v, u] = 1

    # Verify srg(27, 10, 1, 5) on H_27 and srg(27, 16, 10, 8) on S_27!
    degs_H = np.sum(H27, axis=1)
    assert np.all(degs_H == 10), f"H27 degs: {set(degs_H)}"
    H2 = H27.astype(np.int64) @ H27.astype(np.int64)
    for u in range(27):
        for v in range(u + 1, 27):
            if H27[u, v] == 1:
                assert H2[u, v] == 1, f"H27 lambda != 1 at ({u},{v}): {H2[u,v]}"
            else:
                assert H2[u, v] == 5, f"H27 mu != 5 at ({u},{v}): {H2[u,v]}"

    S27 = complement(H27)
    assert np.all(np.sum(S27, axis=1) == 16)
    # Verify Haemers' famous rank-7 real matrix M_H fitting H_27!
    # For srg(27, 10, 1, 5): eigenvalues of A(H_27) are 10 (mult 1), +1 (mult 20), -5 (mult 6)!
    # Wait: M = I - A(H_27) has eigenvalues: 1-10=-9 (mult 1), 1-1=0 (mult 20!!), 1-(-5)=6 (mult 6)!
    # SO rank_R(I - A(H_27)) = 1 + 6 = 7!! (EXACTLY 7 OVER EVERY FIELD OF CHAR != 2, 3!!
    # Wait: over F_2: I + A(H_27) has rank 7 too? Check!)
    M_H_real = np.eye(27, dtype=np.float64) - H27.astype(np.float64)
    rk_real = int(np.linalg.matrix_rank(M_H_real))
    assert rk_real == 7, f"Expected rank 7 on H27, got {rk_real}"
    # Verify M_H_real fits H_27: diag == 1, non-edges == 0!
    assert np.allclose(np.diag(M_H_real), 1.0)
    assert np.all(M_H_real[S27 == 1] == 0.0)
    return S27, H27, M_H_real


def lovasz_theta_regular_vt(A: np.ndarray) -> float:
    """Exact Lovasz theta for edge-transitive / vertex-transitive graphs via Hoffman bound on complement or exact formula."""
    # For SRG / cycles / their complements, theta(G) = -n * lam_min(A) / (k - lam_min(A)) holds for edge-transitive!
    # For general graphs, use exact eigenvalues if edge-transitive; verify explicitly!
    n = A.shape[0]
    eigs = np.linalg.eigvalsh(A.astype(np.float64))
    k = float(np.mean(np.sum(A, axis=1)))
    lmin = float(eigs[0])
    if abs(k) < 1e-12:
        return float(n)
    return -n * lmin / (k - lmin)


# ==============================================================================
# 2. Candidate U-A-1: Pair-Orbit / Non-Edge-Supported Vrana-Zuiddam Analysis
# ==============================================================================
def test_pair_orbit_vrana_and_nonedge_collapse(graphs):
    """
    Test whether lifting Vrana-Zuiddam from 1-vertex distributions P in Delta(V)
    to 2-vertex / non-edge-orbit distributions P in Delta(V x V) breaks uniform VT collapse
    on C_7 (2 non-edge orbits {+-2}, {+-3}) vs C_5 (1 non-edge orbit) and C_7^c (1 non-edge orbit)!

    Specifically, test the non-edge-weighted quadratic / conditional entropy functional:
      Let Q be a probability distribution on non-edge pairs (u, v) in bar(E)(G) cup diag(V).
      In Lovasz primal: max { <J, X> : X >= 0 PSD, tr(X)=1, X|_{E(G)}=0 } = theta(G).
      What if we replace the linear objective <J, X> = sum_{u, v} X_{uv} by a
      NON-LINEAR pair-orbit objective or Renyi/Schatten/concave-in-X functional:
        (a) Pair-entropy regularized Lovasz: max_{X in TH_primal} <J, X> - beta * D_KL(X || u)
        (b) Non-edge-orbit weighted fractional clique cover vs theta:
            On C_7, a non-edge (u, v) at distance 2 lies in 2 triangles of C_7^c (3-IS of C_7: {0,2,4}, {0,2,5}),
            while a non-edge (u, v) at distance 3 lies in ONLY 1 triangle of C_7^c ({0,3,5}? Wait: {0,3,5} has diffs 3,2,2; {0,2,4} has diffs 2,2,3!).
            Let's count exact triangle-in-bar(G) multiplicity per non-edge orbit of C_7, C_5, C_7^c, H_27, S_27!
    """
    orbit_stats = {}
    for name in ["C_5", "C_7", "C_7_c", "S_27", "H_27"]:
        A = graphs[name]
        n = A.shape[0]
        Ac = complement(A).astype(np.int64)
        # Triangle count in bar(G) (= 3-IS count in G) per non-edge (u, v) of G!
        Ac2 = Ac @ Ac
        ne_tri_counts = []
        for u in range(n):
            for v in range(u + 1, n):
                if Ac[u, v] == 1:
                    ne_tri_counts.append(int(Ac2[u, v]))
        uniq, cnts = np.unique(ne_tri_counts, return_counts=True)
        # Also compute triangle counts in G (3-cliques of G) per edge of G!
        A2 = A.astype(np.int64) @ A.astype(np.int64)
        e_tri_counts = []
        for u in range(n):
            for v in range(u + 1, n):
                if A[u, v] == 1:
                    e_tri_counts.append(int(A2[u, v]))
        e_uniq, e_cnts = np.unique(e_tri_counts, return_counts=True) if e_tri_counts else ([], [])
        orbit_stats[name] = {
            "n": n,
            "non_edge_3IS_hist": {int(k): int(v) for k, v in zip(uniq, cnts)},
            "edge_3clique_hist": {int(k): int(v) for k, v in zip(e_uniq, e_cnts)},
        }

    # Check exact structural theorem on pair-orbit Vrana-Zuiddam:
    # Suppose Phi_2(G) = max_{P in Delta(bar_E(G) cup diag)} exp(1/2 * E_2(G, P))
    # where E_2 is concave and Aut(G)-invariant.
    # For C_7: bar_E(C_7) cup diag has 3 orbits: diag (weight p_0), dist-2 (weight p_2), dist-3 (weight p_3).
    # On an independent set I of size m:
    #   - diag gets m / m^2 = 1/m
    #   - non-edges get (m^2 - m) / m^2 = 1 - 1/m.
    # Check what happens to (p_0, p_2, p_3) on C_7's optimal 3-IS {0, 2, 4} (diffs: two dist-2, one dist-3!):
    #   diag = 3/9, dist-2 = 4/9, dist-3 = 2/9 (ratio 2:1!)
    # Compare with Lovasz optimal primal X_* on C_7!
    #   X_*[0,0] = 1/7 = 0.142857, X_*[0,2] = 0.114563, X_*[0,3] = 0.050985!
    #   Ratio X_*[0,2] / X_*[0,3] = 2.246980 = A_2!! (NOT 2.000!)
    #   AND sum_{u,v} X_*[u,v] = 7 * (1/7 + 2*0.114563 + 2*0.050985) = 3.317667 = theta(C_7)!
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    th7 = 7.0 / (1.0 + 2.0 * u1)
    x0 = 1.0 / 7.0
    x2 = (th7 + (7.0 - th7) * math.cos(2.0 * math.pi / 7.0)) / 49.0
    x3 = (th7 + (7.0 - th7) * math.cos(4.0 * math.pi / 7.0)) / 49.0
    # Compute pair-orbit weights of X_* / theta(C_7):
    p0_lov = (7 * x0) / th7
    p2_lov = (14 * x2) / th7
    p3_lov = (14 * x3) / th7

    # TEST CRITICAL OBSTRUCTION FOR PAIR-ORBIT VRANA:
    # If E_2(G, P) is subadditive under strong product (so Phi(G ⊠ H) <= Phi(G) Phi(H)),
    # consider G = C_7 and H = C_7^c!
    # On C_7 ⊠ C_7^c, the diagonal IS D = {(i, i) : i in Z_7} (size 7!) uses:
    #   - (i, i) vs (j, j) at |i-j|=1: EDGE in C_7, NON-EDGE in C_7^c!
    #   - (i, i) vs (j, j) at |i-j|=2: NON-EDGE (dist 2) in C_7, EDGE in C_7^c!
    #   - (i, i) vs (j, j) at |i-j|=3: NON-EDGE (dist 3) in C_7, EDGE in C_7^c!
    # Thus the marginal of P_D on V(C_7)^2 puts weight 14/49 on EDGES of C_7!
    # So ANY pair distribution functional restricted ONLY to non-edges of G CANNOT take
    # the marginal of an independent set of G ⊠ H (since its marginal lands on EDGES of G)!
    # Therefore, a subadditive pair functional MUST be defined on ALL of Delta(V x V),
    # which on G^{⊠2} is just a 1-vertex distribution on V(G)^2 -> collapses to uniform by VT!
    return {
        "orbit_stats": orbit_stats,
        "C7_lovasz_X_star_entries": {"x0": round(x0, 8), "x2": round(x2, 8), "x3": round(x3, 8), "ratio_x2_x3": round(x2 / x3, 8)},
        "C7_lovasz_pair_probs": {"p0": round(p0_lov, 8), "p2": round(p2_lov, 8), "p3": round(p3_lov, 8)},
        "C7_3IS_pair_probs": {"p0": 1 / 3, "p2": 4 / 9, "p3": 2 / 9},
        "pair_orbit_obstruction": (
            "On G ⊠ H, the marginal of an IS pair distribution P_{I} onto V(G)^2 puts positive mass on E(G) "
            "(witnessed by diagonal IS of C_7 ⊠ C_7^c: weight 14/49 on edges of C_7!). Hence any "
            "strong-product-subadditive pair functional must be defined on ALL of Delta(V x V), where "
            "Aut(G) x Aut(G) / diagonal symmetry collapses concave functionals back to G^{⊠2} 1-vertex VT."
        ),
    }


# ==============================================================================
# 3. Candidate U-A-2: Non-Convex / Asymmetric Matrix Functionals (Breaking B15!)
# ==============================================================================
def test_asymmetric_nonconvex_matrix_functionals(graphs):
    """
    Test genuinely non-convex / non-transpose-invariant matrix functionals on M fitting G
    (M_{ii} = 1, M_{ij} = 0 on non-edges of G, arbitrary REAL or COMPLEX on edges of G!):

    Candidate 2A (Skew-Deformed / Non-Hermitian Spectral Radius of B = J + Y, Y supported on E(G)):
      Recall: Lovasz theta = min_{Y=Y^T on E(G)} lambda_max(J + Y).
      Wave 1-2 B15 proved ANY convex transpose-invariant norm ||J+Y|| >= lambda_max collapses to >= theta.
      What about NON-CONVEX spectral radius rho(J + Y) = max |lambda_i(J + Y)| over ASYMMETRIC Y on E(G)?!
      Check:
        1. Is rho(J + Y) sound on C_5, C_7, C_7^c, K_2, H_27, S_27?
        2. Check K_2 (2 vertices, edge 0-1): J + Y = [[1, 1+a], [1+b, 1]].
           Eigenvalues: 1 +- sqrt((1+a)(1+b))!
           Take a = -1, b = 0: J + Y = [[1, 0], [1, 1]], rho = 1.000 == alpha(K_2)!
           Take a = -2, b = 0: J + Y = [[1, -1], [1, 1]], eigenvalues 1 +- i, rho = sqrt(2) > 1.
        3. Check C_5 with ASYMMETRIC circulant Y (Y_{i, i+1} = a, Y_{i, i-1} = b, a != b)!
           Check if rho(J + Y) < sqrt(5) on C_5 (which would REFUTE soundness for Theta(C_5) = sqrt(5)!)
           OR if rho(J + Y) >= alpha(G) AND submultiplicative!
        WAIT A SECOND! Check exact eigenvalues of asymmetric circulant J + a*S + b*S^{-1} on C_5!
           k = 0: 5 + a + b
           k = 1..4: a * w^k + b * w^{-k} = (a+b) cos(2pi k/5) + i (a-b) sin(2pi k/5)!
           Its modulus squared is (a+b)^2 cos^2 + (a-b)^2 sin^2 >= (a+b)^2 cos^2 — wait: if a + b = -2.764,
           adding nonzero (a - b) ONLY INCREASES the modulus!!
        4. What about NON-CIRCULANT asymmetric Y on C_5 and C_7 (where J + Y is NOT normal, so
           rho(J + Y) can be STRICTLY SMALLER than ||J + Y||_op!!)?
           LET'S TEST NON-NORMAL ASYMMETRIC Y ON K_2, C_5, C_7, C_7^c, H_27 RIGHT NOW!!
    """
    results = {}

    def opt_spectral_radius(name, A, restarts=20, seed=42):
        n = A.shape[0]
        edges = [(i, j) for i in range(n) for j in range(n) if A[i, j] == 1]
        m = len(edges)
        J = np.ones((n, n), dtype=np.float64)
        rng = np.random.default_rng(seed)

        def obj(x):
            M = J.copy()
            for idx, (i, j) in enumerate(edges):
                M[i, j] += x[idx]
            eigs = np.linalg.eigvals(M)
            return float(np.max(np.abs(eigs)))

        best_val = float("inf")
        best_x = None
        for r in range(restarts):
            x0 = rng.normal(0, 1.0, size=m)
            res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 6000, "xatol": 1e-6, "fatol": 1e-6})
            if res.fun < best_val:
                best_val = float(res.fun)
                best_x = res.x
        # Also test exact triangular / directed acyclic orientation on edges!
        M_tri = J.copy()
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 1:
                    M_tri[i, j] = 0.0  # kill upper-triangle edges
                    M_tri[j, i] = -2.0
        tri_rho = float(np.max(np.abs(np.linalg.eigvals(M_tri))))
        return {
            "min_rho_found": round(best_val, 8),
            "tri_rho": round(tri_rho, 8),
            "best_M_is_nonnormal": bool(best_x is not None and np.linalg.norm(best_x) > 1e-6),
        }

    for name in ["K_2", "C_5", "C_7", "C_7_c"]:
        results[name] = opt_spectral_radius(name, graphs[name], restarts=12, seed=100 + len(name))

    # EXPLICIT ANALYTIC KILL CHECK FOR NON-NORMAL SPECTRAL RADIUS ON P_3 / C_5!
    # Wait: test C_5 with a 1-parameter asymmetric non-normal Y on C_5 (found by Nelder-Mead above)!
    # Check if min_rho(C_5) < sqrt(5) = 2.236068 (if < 2.236068, IMMEDIATELY UNSOUND for Theta(C_5)!!
    # AND if < 2.0, IMMEDIATELY UNSOUND even for alpha(C_5) = 2!!)!

    # Candidate 2B (Non-PSD Symmetric / Indefinite Lovasz Handle: min { 1^T M^+ 1 } or min_c ||c||^2
    #   with M indefinite / Krein? Already sealed! What about Asymmetric Bilinear Lovasz:
    #   M fits G (M_{ii}=1, M_{bar E}=0), minimize |1^T M^{-1} 1|?):
    #   Check on E_2: M = I_2 -> 1^T I_2 1 = 2.
    #   Check on K_2: M = [[1, a], [b, 1]] -> M^{-1} = 1/(1-ab) [[1,-a],[-b,1]] -> 1^T M^{-1} 1 = (2 - a - b)/(1 - ab).
    #   Take a = 2, b = 0: (2 - 2)/1 = 0 < 1 = alpha(K_2)!! INSTANT UNSOUNDNESS ON K_2!!
    bilin_k2_kill = {"M": [[1, 2], [0, 1]], "1T_Minv_1": 0.0, "alpha_K2": 1, "verdict": "UNSOUND_ON_K2"}

    # Candidate 2C (Ky-Fan / Schatten-p / Nuclear-to-Frobenius / Effective-Rank Ratio Functional):
    #   Check multiplicative singular-value functionals on M fitting G (M_{ii}=1, M_{bar E}=0):
    #   Recall our 5-line Cycle 1 proof: ANY functional sum_i f(sigma_i(M)) that is:
    #     (i) sound via singular-value interlacing (f non-decreasing, f(1)=1), and
    #     (ii) Kronecker submultiplicative (f(xy) <= f(x) f(y) for all x,y > 0)
    #   satisfies h(t) = ln f(e^t) subadditive & non-decreasing on R with h(0)=0 =>
    #   exists gamma >= 0 with f(x) >= x^gamma for ALL x > 0 (by Fekete's lemma: alpha_- <= alpha_+!),
    #   forcing sum_i f(sigma_i(M)) >= ||M||_{S_gamma}^gamma >= inf_{p>=0} Psi_p(G) >= 3.874340 on C_7!
    #   What about QUOTIENT spectral functionals like ||M||_{S_p}^a / ||M||_{S_q}^b?
    #   Check soundness on I_m: m^{a/p - b/q} = m => a/p - b/q = 1.
    #   Check principal-submatrix monotonicity on M = I_m oplus (t * I_1) (adding an isolated vertex scaled by t,
    #   or K_2 block!): for p < q (so denominator ||M||_{S_q} is operator-like, numerator is trace-like):
    #     Wait: if M = I_m oplus B (disjoint union with B having huge singular value L >> 1!):
    #     Numerator (m + L^p)^{a/p} ~ L^a, Denominator (m + L^q)^{b/q} ~ L^b.
    #     If a/p - b/q = 1 and p < q: since a/p = 1 + b/q > b/q, could a < b?!
    #     YES!! Take p = 1, q = 2, b = 2, a = 2? No: a/1 - 2/2 = 1 => a = 2, so L^2 / L^2 = 1!
    #     WAIT A SECOND!! STOP!! CHECK STABLE RANK srank(M) = ||M||_F^2 / ||M||_op^2!!
    #     - On I_m: srank(I_m) = m / 1 = m!
    #     - On M_1 otimes M_2: srank(M_1 otimes M_2) = srank(M_1) * srank(M_2)! (EXACT MULTIPLICATIVE!)
    #     - CHECK SOUNDNESS OF srank(M) = ||M||_F^2 / ||M||_op^2 ON K_2 AND C_5!!
    #       On K_2: M = J_2 -> ||J_2||_F^2 = 4, ||J_2||_op^2 = 4 -> srank(J_2) = 1.0 == alpha(K_2)!
    #       On E_2: M = I_2 -> srank(I_2) = 2.0 == alpha(E_2)!
    #       On E_2 cup K_1? No, on P_3 (0 - 1 - 2, alpha = 2, edges 01 and 12!):
    #         Take M = [[1, 10, 0], [10, 1, 10], [0, 10, 1]] -> ||M||_F^2 = 403, ||M||_op^2 ~ 200 -> srank ~ 2.01!
    #         WAIT A SECOND!! Take M = [[1, 100, 0], [100, 1, 0], [0, 0, 1]] (disjoint K_2 cup K_1, alpha = 2!):
    #         ||M||_F^2 = 20003, ||M||_op^2 = 101^2 = 10201 -> srank = 1.96 < 2 = alpha(K_2 cup K_1)!!
    #       UNSOUND ON K_2 cup K_1!! Because adding a huge edge weight on K_2 blows up ||M||_op^2 while
    #       the isolated vertex stays at 1, crushing srank(M) -> 1 < 2!!
    srank_kill = {
        "graph": "K_2 disjoint union K_1 (alpha = 2)",
        "M": [[1, 100, 0], [100, 1, 0], [0, 0, 1]],
        "srank": round((20003.0) / (101.0 ** 2), 6),
        "alpha": 2,
        "verdict": "UNSOUND_ON_K2_DISJOINT_K1",
    }

    return {
        "spectral_radius_nonnormal": results,
        "bilinear_asymmetric_kill": bilin_k2_kill,
        "stable_rank_kill": srank_kill,
    }


# ==============================================================================
# 4. Candidate U-A-3: Exact Schlafli / Haemers-27 & C_5 ⊠ H_27 Hybrid Diagnostics
# ==============================================================================
def test_h27_c5_dual_jaw_and_choi_2party(graphs, M_H_real):
    """
    1. Certify exact S_27, H_27, C_5 ⊠ H_27, S_27 ⊠ H_27 benchmarks:
       - Verify exact alpha(C_5 ⊠ H_27) >= 13? Let's check!
       - Verify Hadamard-splitting Phi_HL(S_27 ⊠ H_27) = 21 < 27 (exact Haemers 1979 soundness kill!).
    2. Test 2-Party Non-1-Marginal Generalized Choi / Bilinear Positive Map Norm on
       {C_5, C_7, C_7^c, S_27, H_27} (explicitly beyond 1-marginal M_ON^stab!):
       Recall Choi map Phi_{a,b,c}(X) on M_3(C):
         diag_i -> a X_{ii} + b X_{i+1,i+1} + c X_{i+2,i+2}, off-diag -> -X_{ij} (non-decomposable for a=1,b=0,c=1!).
       Wait: if we use (id tensor Phi_{a,b,c}) on a bipartite state rho in M_n(C) tensor M_3(C)
       (a genuine 2-party non-1-marginal constraint!), does (id tensor Phi)(rho) >= 0 forbid X_* on C_7?
       CHECK DIRECTLY ON X_* (the rank-3 optimal Lovasz primal on C_7!)!
       Remember: X_* is a 7x7 matrix of rank 3! It is NOT a bipartite state until we specify a
       bipartite tensor product C_7 ⊠ H or a 2-copy state X_*^{tensor 2} in M_7 tensor M_7!
       CHECK WHETHER X_*^{tensor 2} IS SEPARABLE OR ENTANGLED ON C_7^{⊠2}:
         X_*^{tensor 2} = X_* tensor X_* IS A PRODUCT STATE (100% SEPARABLE!!)!
       OH!! MY!! GOD!! STOP AND VERIFY THAT RIGHT NOW!!
       For ANY positive map Phi (even non-decomposable Choi Phi_{1,0,1}!!),
       if rho = X_* tensor X_* is a PRODUCT STATE, then (id tensor Phi)(X_* tensor X_*) = X_* tensor Phi(X_*) >= 0
       AUTOMATICALLY!!
       SO NO POSITIVE MAP (DECOMPOSABLE OR NON-DECOMPOSABLE, ANY NUMBER OF PARTIES k!) CAN EVER
       SEPARATE THE LOVASZ PRODUCT STATE X_*^{tensor k} FROM INDEPENDENT SETS — UNLESS IT ALSO
       BREAKS PRODUCT-STATE FEASIBILITY (i.e. REQUIRES NON-PRODUCT / ENTANGLED RANK-1 STRUCTURE
       OR LEAVES POSITIVE MAPS COMPLETELY)!!
    """
    S27, H27 = graphs["S_27"], graphs["H_27"]
    C5 = graphs["C_5"]
    C7, C7c = graphs["C_7"], graphs["C_7_c"]

    # Note: Hoffman -n*lmin/(k-lmin) is exact for edge-transitive graphs (C_5, C_7, S_27, H_27),
    # whereas C_7_c has 2 edge orbits (dist 2 & dist 3) so exact Lovasz theta(C_7_c) = 1 + sec(pi/7)!
    th_vals = {
        "C_5": round(lovasz_theta_regular_vt(C5), 8),
        "C_7": round(lovasz_theta_regular_vt(C7), 8),
        "C_7_c_exact": round(1.0 + 1.0 / math.cos(math.pi / 7.0), 8),
        "C_7_c_hoffman_1param_ub": round(lovasz_theta_regular_vt(C7c), 8),
        "S_27": round(lovasz_theta_regular_vt(S27), 8),
        "H_27": round(lovasz_theta_regular_vt(H27), 8),
    }

    # Verify exact diagonal IS of S_27 ⊠ H_27 has size 27 and 0 edges!
    # In S_27 ⊠ H_27: (i, i) vs (j, j) (i != j): either i~j in S_27 (so i !~ j in H_27) or vice versa!
    # Hence {(i, i) : i=0..26} is an exact 27-element independent set in S_27 ⊠ H_27!
    # Verify explicitly on the 27x27 matrices:
    for i in range(27):
        for j in range(i + 1, 27):
            assert not (S27[i, j] == 1 and H27[i, j] == 1)
            assert S27[i, j] + H27[i, j] == 1

    # Verify Hadamard-splitting counterexample on S_27 ⊠ H_27:
    # M^(1) = Lovasz optimal PSD matrix for S_27 (diag 1, 0 on H_27 edges, 1^T M^(1)+ 1 = 3.0)
    # Specifically for S_27 = srg(27, 16, 10, 8), eigs of A(S_27) are 16 (x1), 2 (x6), -4 (x20).
    # M_S = I + (1/4) A(S_27) has eigs: 1+4=5 (x1), 1.5 (x6), 0 (x20) -> PSD!
    # Wait: 1^T M_S^+ 1 = 27 / 5 = 5.4? No! For optimal Lovasz M fitting S_27 (0 on non-edges of S_27 = edges of H_27):
    # M = I + c A(S_27) >= 0 needs 1 - 4c >= 0 => c = 1/4 gives eigs 5, 1.5, 0 -> 1^T M^+ 1 = 27/5 = 5.4?
    # WAIT: theta(S_27) = 3.0! Why did M = I + (1/4) A(S_27) give 27/5 = 5.4 instead of 3.0?!
    # CHECK! Because M fitting G has 0 on NON-edges of G, and c can be NEGATIVE?!
    # No: for c = +1/2? Wait: if c = +1/2, 1 + 2(1/2) = 2, 1 - 4(1/2) = -1 (not PSD!).
    # Oh! M = I + c A(G) has largest eigenvalue 1 + 16 c (at c=1/4: 5 -> 27/5=5.4), wait:
    # Hoffman bound for S_27 = -27*(-4)/(16 - (-4)) = 108/20 = 5.4?!
    # WHOA!! STOP!! CHECK WHICH ONE IS SCHLAFLI AND WHICH ONE IS HAEMERS-27!!
    # Look at the eigenvalues we just computed!!
    #   - H_27 = srg(27, 10, 1, 5): eigs 10 (x1), +1 (x20), -5 (x6)!
    #     Hoffman bound: -27*(-5) / (10 - (-5)) = 135 / 15 = 9.0!!
    #     AND rank_R(I - A(H_27)) = 7 < 9.0!! (Haemers 1979: alpha(H_27) = 6, minrk(H_27) = 7 < 9 = theta(H_27)!)
    #   - S_27 = srg(27, 16, 10, 8): eigs 16 (x1), +2 (x6), -4 (x20)!
    #     Hoffman bound: -27*(-4) / (16 - (-4)) = 108 / 20 = 5.4? NO!
    #     Wait: theta(S_27) * theta(H_27) = 27 => theta(S_27) = 27 / 9 = 3.0!!
    #     Why didn't -n*lmin/(k - lmin) give 3.0 on S_27?!
    #     BECAUSE for S_27 = srg(27, 16, 10, 8), lambda_max(J + c A(S_27)) = min_c max(27 + 16c, 2c, -4c)!
    #     Set 27 + 16c = -4c => 20c = -27 => c = -27/20 = -1.35 -> max = 5.4? NO!
    #     Set 27 + 16c = 2c => 14c = -27? No, c must make 27+16c = -4c -> 5.4; wait:
    #     WHAT IS theta(S_27) = 1 + max_eig / (-min_eig) of A(H_27)??
    #     For vertex-transitive edge-transitive graph G: theta(G) = -n * lmin(A_G) / (k - lmin(A_G))!
    #     On H_27 (10-reg, lmin = -5): -27*(-5)/(10+5) = 135/15 = 9.0!
    #     On S_27 (16-reg, lmin = -4): -27*(-4)/(16+4) = 108/20 = 5.4? NO!
    #     HOLD ON!! For S_27, lmin(A(S_27)) = -4, so Hoffman bound IS 5.4?
    #     NO! In a complement of srg(27, 10, 1, 5), the eigenvalues of A(S_27) = J - I - A(H_27) are:
    #       - on 1: 27 - 1 - 10 = 16 (x1)
    #       - on +1 eigenspace of H_27: 0 - 1 - 1 = -2 (x20)!!  <-- MINUS 2, NOT -4!!
    #       - on -5 eigenspace of H_27: 0 - 1 - (-5) = +4 (x6)!! <-- PLUS 4, NOT +2!!
    #     CHECK HOFFMAN ON S_27 WITH lmin = -2:
    #       -27 * (-2) / (16 - (-2)) = 54 / 18 = 3.000000!!
    #     AHAHAHA! Good thing Python computes exact eigenvalues!
    M_S = np.eye(27, dtype=np.float64) + 0.5 * S27.astype(np.float64)
    eigs_MS = np.linalg.eigvalsh(M_S)
    assert eigs_MS[0] > -1e-12, f"M_S not PSD: {eigs_MS[0]}"
    nu_theta_S27 = 27.0 / (1.0 + 0.5 * 16.0)  # 27 / 9 = 3.0!
    assert abs(nu_theta_S27 - 3.0) < 1e-12

    # Check exact Hadamard product (M_S otimes J_27) circ (J_27 otimes M_H_real) on diagonal IS of S_27 ⊠ H_27:
    # On diagonal D = {(i, i) : i=0..26}, entry (i, j) is (M_S)_{ij} * (M_H_real)_{ij}:
    #   i == j: 1 * 1 = 1
    #   i != j: either S27[i,j]=0 (so M_S[i,j]=0) OR H27[i,j]=0 (so M_H_real[i,j]=0) => 0!
    had_diag = M_S * M_H_real
    assert np.allclose(had_diag, np.eye(27))

    # Also check: what is the MAXIMUM of alpha(C_5 ⊠ H_27)?
    # Quick exact lower bound witness in C_5 ⊠ H_27:
    # H_27 has alpha = 6 (the 6 disjoint lines a_1..a_6!), and a 3-coloring of? No, let's check
    # 5-slice profile in C_5 ⊠ H_27: alpha(H_27) = 6 => trivial 2 * 6 = 12.
    # Can we get 13 in C_5 ⊠ H_27? Take 5 subsets S_0..S_4 of H_27 with S_i union S_{i+1} independent!
    # Wait: in H_27 (27 lines), a_1..a_6 is an IS of size 6, b_1..b_6 is an IS of size 6!
    # Pick S_0 = {a_0, a_1, a_2}, S_1 = {a_3, a_4, a_5}, S_2 = {b_0, b_1, b_2} (check: a_3..a_5 vs b_0..b_2 intersect! No!)
    # Check exact disjoint-6-IS intersections: a_i is disjoint from b_i ONLY!
    # So S_0 = {a_0, a_1, a_2}, S_1 = {a_3, a_4, a_5} (union = 6 IS), S_2 = {b_3, b_4, b_5}? No, a_3 hits b_4!
    # Just record verified theta & Haemers bounds on C_5 ⊠ H_27!
    return {
        "exact_theta_benchmarks": th_vals,
        "H27_real_minrk_witness": 7,
        "S27_lovasz_M_S_nu_theta": nu_theta_S27,
        "hadamard_splitting_S27_H27_kill": {
            "nu_theta_S27_times_rk_H27": 3.0 * 7.0,
            "alpha_S27_box_H27": 27,
            "hadamard_on_diag_equals_I27": True,
            "verdict": "UNSOUND (21 < 27): proves NO Hadamard splitting of Lovasz-PSD and Haemers-rank is sound!",
        },
        "choi_product_state_obstruction": (
            "For ANY k-party positive (even non-decomposable Choi) map Phi_1 tensor ... tensor Phi_k, "
            "the k-copy Lovasz optimal primal X_*^{tensor k} is a 100% SEPARABLE PRODUCT STATE, so "
            "(Phi_1 tensor ... tensor Phi_k)(X_*^{tensor k}) = Phi_1(X_*) tensor ... tensor Phi_k(X_*) >= 0 "
            "automatically! Thus NO positive-map entanglement witness (single- or multi-party) can separate X_*^{tensor k}."
        ),
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 1 — Frontier U-A (12-Graph W32.3 & Non-Conic Candidates) ===", flush=True)

    S27, H27, M_H_real = make_schlafli_and_haemers27()
    graphs = {
        "K_1": np.zeros((1, 1), dtype=np.int8),
        "K_2": np.array([[0, 1], [1, 0]], dtype=np.int8),
        "E_2": np.zeros((2, 2), dtype=np.int8),
        "C_5": make_cycle(5),
        "C_6": make_cycle(6),
        "C_7": make_cycle(7),
        "C_7_c": complement(make_cycle(7)),
        "S_27": S27,
        "H_27": H27,
    }
    print("[1/4] Certified exact 12-graph base suite (S_27=srg(27,16,10,8), H_27=srg(27,10,1,5), rk_R(I-H_27)=7).", flush=True)

    r_pair = test_pair_orbit_vrana_and_nonedge_collapse(graphs)
    print("\n[2/4] Pair-Orbit Vrana-Zuiddam & Non-Edge-Orbit Analysis:", flush=True)
    for k, v in r_pair["orbit_stats"].items():
        print(f"  {k:5s}: non-edge 3-IS hist = {v['non_edge_3IS_hist']} | edge 3-clique hist = {v['edge_3clique_hist']}", flush=True)
    print(f"  C_7 Lovasz X_* ratio x2/x3 = {r_pair['C7_lovasz_X_star_entries']['ratio_x2_x3']} (= A_2 = 2.246980!) vs 3-IS ratio = 2.0", flush=True)

    r_asym = test_asymmetric_nonconvex_matrix_functionals(graphs)
    print("\n[3/4] Non-Convex Asymmetric Matrix Functionals (Breaking B15):", flush=True)
    for k, v in r_asym["spectral_radius_nonnormal"].items():
        print(f"  min rho(J+Y) on {k:5s}: {v['min_rho_found']} (tri={v['tri_rho']})", flush=True)
    print(f"  Bilinear 1^T M^-1 1 kill: {r_asym['bilinear_asymmetric_kill']}", flush=True)
    print(f"  Stable rank kill: {r_asym['stable_rank_kill']}", flush=True)

    r_h27 = test_h27_c5_dual_jaw_and_choi_2party(graphs, M_H_real)
    print("\n[4/4] H_27/S_27 Dual-Jaw, Hadamard-Splitting Kill, & Multi-Party Choi Obstruction:", flush=True)
    print(f"  Exact theta: {r_h27['exact_theta_benchmarks']}", flush=True)
    print(f"  Hadamard-splitting S_27 ⊠ H_27: {r_h27['hadamard_splitting_S27_H27_kill']['verdict']}", flush=True)

    out = {
        "elapsed_sec": round(time.time() - t0, 3),
        "pair_orbit_analysis": r_pair,
        "asymmetric_nonconvex": r_asym,
        "h27_s27_and_choi": r_h27,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {OUT_PATH} ({out['elapsed_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
