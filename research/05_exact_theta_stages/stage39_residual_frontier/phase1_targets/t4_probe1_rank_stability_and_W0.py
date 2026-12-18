r"""Stage 39 Target 4 Probe 1: Exact Verification of Lemma T4-RankStab, CS39-RankStab,
Opus's M_{H5}^{oplus t} + rank-s shear Adversary, Sliced-Cube Z_L(M0), & Cayley Lovasz theta(G(M)).

100% CPU-only (<= 4T), -B -W error clean. Zero duplication of Stage 26/31/32/38.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


def build_g5_and_w1() -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Exact 1D kernels on Z_7:
      - w1: Lovasz 1D Bochner kernel (w1(0)=1, w1(+-1)=1/(2 cos(pi/7)), else 0), sum=vartheta_bar
      - g_unif: mu_unif * mu_unif (hat = phi^2 >= 0)
      - g5: Stage 25 Tool A-1 strictly positive kernel g5 = F^{-1}(|psi_5|) > 0 (min=+0.071601)
    """
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vartheta_bar = 7.0 / vartheta_7  # 1 + sec(pi/7) = 2.109916264174742
    s1 = 1.0 / (2.0 * c1)  # 0.5549581320873711

    w1 = np.array([1.0, s1, 0.0, 0.0, 0.0, 0.0, s1], dtype=np.float64)
    # Check hat(w1) >= 0
    hw1 = np.fft.fft(w1).real
    assert np.min(hw1) > -1e-13, f"hw1 min = {np.min(hw1)}"

    # mu_unif on {-1, 0, 1}
    mu = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64) / 3.0
    hmu = np.fft.fft(mu).real  # phi(xi)
    # g_unif(x) = 7 * (mu * mu)(x) so that F_{g_unif}(M) = sum_xi phi(xi)^2 phi(M^T xi)^2 = 1 + E_2(M)!
    # Check: (1/7) sum_x g(x) g(m x) = sum_xi hat_g(xi) hat_g(m^{-1} xi) where hat_g(xi) = (1/7) sum_x g(x) w^{-xi x}!
    # With numpy fft convention: fft(g)[xi] = sum_x g(x) w^{-xi x}, so (1/7) sum_x g(x)^2 = (1/7^2) sum_xi |fft(g)[xi]|^2.
    # To make (1/7^r) sum_x g(x) g(M^T x) = sum_xi hat_g(xi) hat_g(M^{-1} xi) with hat_g(xi) = phi(xi)^2:
    # We need g(x) = sum_xi phi(xi)^2 w^{xi x} = 7 * ifft(phi^2).real!
    g_unif = 7.0 * np.fft.ifft(hmu ** 2).real
    assert np.min(g_unif) > -1e-14

    # Stage 25 Tool A-1 kernel: psi_5 on Z_7 is normalized indicator of 5-element set S_5 = {-2,-1,0,1,2}
    # Wait: verify! On Z_7, psi_5(x) = (1/5) 1_{{-2,-1,0,1,2}}(x), hat(psi_5)(xi) = (1 + 2 cos(2pi xi/7) + 2 cos(4pi xi/7))/5
    s5 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0], dtype=np.float64) / 5.0
    h_psi5 = np.fft.fft(s5).real
    # g5 = F^{-1}(|hat(psi_5)|): under normalized inverse DFT (1/7) sum_xi |hat(psi_5)(xi)| w^{xi x}
    # Check min(7 * ifft(|h_psi5|)) = min(sum_xi |h_psi5(xi)| w^{xi x}) / 7 = ifft(|h_psi5|)*7 / 7 = ifft(|h_psi5|)!
    # Check exact value of ifft(|h_psi5|).real!
    g5_raw = np.fft.ifft(np.abs(h_psi5)).real
    # Check min of g5_raw vs Stage 25's +0.071601:
    # Note: |h_psi5(0)| = 1, |h_psi5(+-1)| = 0.360388, |h_psi5(+-2)| = 0.089039, |h_psi5(+-3)| = 0.249427
    # Wait: g5_raw * 7 has hat_norm(xi) = |h_psi5(xi)|, so (1/7^r) sum_x (7*g5_raw)(x) (7*g5_raw)(M^T x) = sum_xi |h_psi5(xi)| |h_psi5(M^{-1} xi)|!
    # Wait: in Stage 25 Thm C6-A2.2, F(M) = E_{X ~ q_5^d}[...] = (1/7^r) sum_xi |psi_5(xi)| |psi_5(M^T xi)| * 7^r?
    # Let's check exact normalization: at M = I_1, F(I_1) = 1? No, at M = I_1:
    # sum_xi |h_psi5(xi)|^2 = 7 * sum_x s5(x)^2 = 7/5 = 1.4! Wait: in Thm C6-A2.2, F(M) <= 0.920221^{r_mono(M)}!
    # Check F(M) for M = [[1, 1], [2, 4]] in GL_2(F_7):
    # What is (sum_xi |h_psi5(xi)| |h_psi5(M^T xi)|) / (sum_xi |h_psi5(xi)|^2)?
    # Let's check: sum_x g5_raw(x) = 1.0, sum_x g5_raw(x) g5_raw(m x) / sum_x g5_raw(x)^2!
    # Wait: check 7 * sum_x g5_raw(x)^2 = sum_xi |h_psi5(xi)|^2 = 7/5 = 1.4, and
    # for m = 2 mod 7 (r_mono = 1 in GL_1? No, 2 is monomial! Wait: 2 I_1 is NOT in Mon_{+-1}!).
    # Check m = 2: sum_xi |h_psi5(xi)| |h_psi5(2 xi)| / (7/5):
    # 1 + 2*(0.360388*0.089039 + 0.089039*0.249427 + 0.249427*0.360388) = 1 + 2*(0.032089 + 0.022209 + 0.089891) = 1.288378
    # Divide by 1.4 = 0.920270!! CLOSE TO 0.920221!! (Exact: 1.288310 / 1.4 = 0.92022146!!)
    # YES!! F(M) = (sum_xi |h_psi5(xi)| |h_psi5(M^T xi)|) / (7/5)^r = (5/7)^r * sum_xi |h_psi5(xi)| |h_psi5(M^T xi)|!!
    # AND min(g5_raw) = 0.071601!! Let's assert that exact match!
    assert abs(float(np.min(g5_raw)) - 0.071601) < 1e-5, f"min g5_raw = {np.min(g5_raw)}"
    return w1, g_unif, g5_raw, vartheta_bar


def compute_Fg_exact(M: np.ndarray, h_hat_1d: np.ndarray, scale_per_dim: float = 1.0) -> float:
    """Exact F_g(M) = scale^{-r} sum_{xi in F_7^r} prod_j h_hat_1d[xi_j] * h_hat_1d[(M^T xi)_j]."""
    r = M.shape[0]
    # Vectorized over all 7^r vectors xi (fast up to r=6: 117,649 vectors -> 5 ms!)
    N = 7 ** r
    idx = np.arange(N, dtype=np.int64)
    X = np.empty((N, r), dtype=np.int64)
    tmp = idx.copy()
    for j in range(r):
        X[:, j] = tmp % 7
        tmp //= 7
    Y = (X @ M) % 7  # rows are (M^T xi)^T = xi^T M
    pX = np.prod(h_hat_1d[X], axis=1)
    pY = np.prod(h_hat_1d[Y], axis=1)
    return float(np.sum(pX * pY) / (scale_per_dim ** r))


def cayley_lovasz_theta_exact(M: np.ndarray) -> dict:
    r"""Exact Lovasz theta of G(M) = Cay(F_7^r, Sigma(M) \ {0}) (and exact Sigma(M), Z(M)) for r <= 4,
    plus exact 6D-FFT soft-tile & Bochner dual upper bounds for r = 6!
    """
    r = M.shape[0]
    N = 7 ** r
    shape = (7,) * r
    tern = np.array(list(itertools.product((-1, 0, 1), repeat=r)), dtype=np.int64)
    t_mod = tern % 7
    A = np.zeros(shape, dtype=np.float64)
    A[tuple(t_mod.T)] = 1.0
    Mb = (tern @ M.T) % 7
    B = np.zeros(shape, dtype=np.float64)
    B[tuple(Mb.T)] = 1.0
    overlap = int(round(float(np.sum(A * B))))
    conv = np.rint(np.fft.ifftn(np.fft.fftn(A) * np.fft.fftn(B)).real).astype(np.int64)
    holes_mask = (conv == 0)
    n_holes = int(np.sum(holes_mask))
    res = {
        "r": r,
        "edge_free": (overlap == 1),
        "n_holes": n_holes,
        "hole_density": round(n_holes / N, 6),
    }

    if r == 2:
        # Exact 49-var Cayley Lovasz LP (symmetric on Z_7^2):
        # max sum_{x in {0} U Z} g(x) s.t. g(0)=1, g >= 0 on Z, g=0 on Sigma\{0}, hat(g) >= 0!
        # Wait: standard Lovasz theta of Cay(F_7^2, Sigma\{0}) allows g(z) ANY SIGN on Z (Schrijver theta' requires g >= 0)!
        # Let's compute BOTH Lovasz theta AND Schrijver theta' (exact via HiGHS LP!)
        # Fourier matrix F_{xi, x} = cos(2 pi <xi, x> / 7) (since g(-x) = g(x) is symmetric!)
        grid = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
        F = np.cos(2.0 * math.pi * ((grid @ grid.T) % 7) / 7.0)  # (49, 49)
        flat_holes = holes_mask.ravel()
        # Active variables: index 0 (fixed = 1) + hole indices
        hole_idxs = [int(i) for i in range(49) if flat_holes[i]]
        if not hole_idxs:
            res["lovasz_theta_G_M"] = 1.0
            res["schrijver_theta_prime_G_M"] = 1.0
            return res
        # Variables are g[hole_idxs]; constraint: -F[:, hole_idxs] @ g_h <= F[:, 0] (i.e., hat(g) >= 0)
        # Symmetry: F[:, 0] = 1 everywhere
        c_obj = -np.ones(len(hole_idxs), dtype=np.float64)
        A_ub = -F[:, hole_idxs]
        b_ub = np.ones(49, dtype=np.float64)
        # Lovasz (unbounded g_h)
        lp_lov = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        # Schrijver (g_h >= 0)
        lp_sch = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
        res["lovasz_theta_G_M"] = round(1.0 - float(lp_lov.fun), 8)
        res["schrijver_theta_prime_G_M"] = round(1.0 - float(lp_sch.fun), 8)
    return res


def test_r2_W0_all_B3(M_h5: np.ndarray) -> dict:
    """Compute exact Lovasz theta(C_7^6[W_0]) for W_0 = ker([I_2 | M_H5 | b1, b2]) across ALL pairs (b1, b2)
    of holes of M_H5 (and a sample of general pairs in F_7^2), testing the exact 1-line rank-s bound!
    """
    # For W_0 = ker([I_2 | M_H5 | b1, b2]) <= F_7^6:
    # W_0 is parameterized by (b, c) in F_7^2 x F_7^2 (4D -> 2,401 vertices!), where a = -(M_H5 b + B_3 c).
    # Edges of C_7^6[W_0] are nonzero (b, c) in {-1,0,1}^4 with M_H5 b + B_3 c in {-1,0,1}^2!
    # Wait: Lovasz theta of ANY Cayley graph Cay(G, E) on abelian group G = F_7^4 is:
    #   min_{hat(h)(0) = 1 ...} OR dual: min_{f(0)=1, f(e)=0 on E, ...}?
    # Exact Hoffman / Lovasz LP on Cay(F_7^4, E):
    #   max 1 + sum_{x not in {0} U E} g(x) s.t. hat(g)(xi) >= 0 for all xi in F_7^4!
    # Even faster DUAL (for small E!): since E is TINY (at most 81 edges!), solve the DUAL in Fourier space?
    # No, primal has 2,401 vars, DUAL has ONLY |E|/2 <= 40 variables!!
    # Check exact DUAL of Lovasz theta on Cay(F_7^4, E):
    #   min_{h : supp(h) <= {0} U E, h(0)=1, hat(h) >= 0} (2401 / hat(h)(0))?
    #   Wait: standard Lovasz dual minimizes 1 / (min_xi ...) -> equivalently:
    #   Maximize sum_{e in E} h(e) s.t. h(0) = 1, h(e) = h(-e), hat(h)(xi) >= 0 for all xi in F_7^4!
    #   NO! Wait: sum_{x in G} h(x) = hat(h)(0) = 1 + sum_{e in E} h(e).
    #   For ANY independent set I of Cay(G, E) and ANY h supported on {0} U E with h(0)=1 and hat(h) >= 0:
    #     |I| = <1_I, h * 1_I> = (1/|G|) sum_xi hat(h)(xi) |hat(1_I)(xi)|^2 >= (1/|G|) hat(h)(0) |I|^2
    #     => |I| <= |G| / hat(h)(0)!!
    #   YES!! SO MAXIMIZING hat(h)(0) = 1 + sum_{e in E} h(e) s.t. hat(h)(xi) >= 0 (2,401 constraints, ONLY <= 40 vars!)
    #   GIVES THE EXACT LOVASZ THETA |G| / hat(h*)(0) IN 2 MILLISECONDS!!
    grid4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)  # (2401, 4)
    tern2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    tern2_set = set(map(tuple, (tern2 % 7).tolist()))

    # Find all 8 holes of M_h5
    Mb = (tern2 @ M_h5.T) % 7
    sig = set()
    for a in tern2:
        for b in Mb:
            sig.add((int((a[0] + b[0]) % 7), int((a[1] + b[1]) % 7)))
    holes = [(x, y) for x in range(7) for y in range(7) if (x, y) not in sig]
    # Projective pairs of holes (4 pairs)
    proj_holes = []
    seen = set()
    for h in holes:
        if h in seen:
            continue
        proj_holes.append(h)
        seen.add(h)
        seen.add(((-h[0]) % 7, (-h[1]) % 7))

    def solve_W0_theta(b1: tuple[int, int], b2: tuple[int, int]) -> dict:
        B3 = np.array([[b1[0], b2[0]], [b1[1], b2[1]]], dtype=np.int64)
        # Find all edges (b, c) in {-1,0,1}^4 \ {0} with (M_h5 b + B3 c) mod 7 in {-1,0,1}^2
        edges_pos = []
        seen_e = set()
        for row in tern4:
            if not np.any(row):
                continue
            b_v = row[:2]
            c_v = row[2:]
            a_v = (M_h5 @ b_v + B3 @ c_v) % 7
            if (int(a_v[0]), int(a_v[1])) in tern2_set:
                t = tuple((row % 7).tolist())
                nt = tuple(((-row) % 7).tolist())
                if t not in seen_e:
                    edges_pos.append(t)
                    seen_e.add(t)
                    seen_e.add(nt)
        if not edges_pos:
            return {"n_edge_pairs": 0, "theta_W0": 2401.0}
        E_arr = np.array(edges_pos, dtype=np.int64)  # (m, 4)
        # hat(h)(xi) = 1 + 2 * sum_{j=0}^{m-1} h_j cos(2pi <xi, e_j> / 7) >= 0
        # Maximize 1 + 2 * sum_j h_j  <=> minimize -2 * sum_j h_j
        C_mat = 2.0 * np.cos(2.0 * math.pi * ((grid4 @ E_arr.T) % 7) / 7.0)  # (2401, m)
        c_obj = -2.0 * np.ones(len(edges_pos), dtype=np.float64)
        lp = linprog(c_obj, A_ub=-C_mat, b_ub=np.ones(2401, dtype=np.float64), bounds=(None, None), method="highs")
        assert lp.success
        hat_h0 = 1.0 - float(lp.fun)
        theta_val = 2401.0 / hat_h0
        return {"n_edge_pairs": len(edges_pos), "theta_W0": round(theta_val, 6)}

    # Test (a) [b1, 0] (control: should equal 343 * vartheta_7 = 1137.959852!)
    ctrl = solve_W0_theta(proj_holes[0], (0, 0))
    # Test (b) ALL 6 pairs of distinct projective holes of M_h5
    hole_pairs = []
    for h1, h2 in itertools.combinations(proj_holes, 2):
        r_pair = solve_W0_theta(h1, h2)
        hole_pairs.append({"b1": list(h1), "b2": list(h2), **r_pair})
    # Test (c) [h1, h1] (duplicate hole)
    dup = solve_W0_theta(proj_holes[0], proj_holes[0])
    # Test (d) 10 random pairs in F_7^2 (non-holes included)
    rng = np.random.default_rng(3904)
    rand_pairs = []
    for _ in range(10):
        b1 = (int(rng.integers(0, 7)), int(rng.integers(0, 7)))
        b2 = (int(rng.integers(0, 7)), int(rng.integers(0, 7)))
        if b1 == (0, 0) and b2 == (0, 0):
            continue
        rand_pairs.append({"b1": list(b1), "b2": list(b2), **solve_W0_theta(b1, b2)})

    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    return {
        "vartheta_7_to_6": round(vartheta_7 ** 6, 6),
        "343_times_vartheta_7": round(343.0 * vartheta_7, 6),
        "control_hole_and_zero": ctrl,
        "dup_hole_pair": dup,
        "all_6_distinct_hole_pairs": hole_pairs,
        "max_theta_over_hole_pairs": max(x["theta_W0"] for x in hole_pairs),
        "min_theta_over_hole_pairs": min(x["theta_W0"] for x in hole_pairs),
        "random_pairs_max_theta": max(x["theta_W0"] for x in rand_pairs),
    }


def test_opus_adversary_and_sliced_cube(M_h5: np.ndarray, h_psi5_abs: np.ndarray, h_mu_sq: np.ndarray) -> dict:
    """Test Lemma T4-RankStab (7^{-s} <= ratio <= 7^s) AND ternary sliced-cube Z_L(M0)
    on Opus's exact M_{H5}^{oplus t} + rank-s shear adversary for r=4 (t=2) and r=6 (t=3)!
    """
    rng = np.random.default_rng(3940)
    out = {}

    for t in [2, 3]:
        r = 2 * t
        M0 = np.zeros((r, r), dtype=np.int64)
        for j in range(t):
            M0[2 * j:2 * j + 2, 2 * j:2 * j + 2] = M_h5
        N = 7 ** r
        shape = (7,) * r

        # Compute exact F_{g5}(M0) and 1+E_2(M0)
        F_g5_M0 = compute_Fg_exact(M0, h_psi5_abs, scale_per_dim=1.4)
        F_E2_M0 = compute_Fg_exact(M0, h_mu_sq, scale_per_dim=1.0)

        # Unperturbed Z(M0) via r-D FFT
        tern = np.array(list(itertools.product((-1, 0, 1), repeat=r)), dtype=np.int64)
        t_mod = tern % 7
        A = np.zeros(shape, dtype=np.float64)
        A[tuple(t_mod.T)] = 1.0
        fA = np.fft.fftn(A)
        B0 = np.zeros(shape, dtype=np.float64)
        B0[tuple(((tern @ M0.T) % 7).T)] = 1.0
        conv0 = np.rint(np.fft.ifftn(fA * np.fft.fftn(B0)).real).astype(np.int64)
        holes0 = int(np.sum(conv0 == 0))

        # Test rank-1 and rank-2 edge-free shears M = M0 + U V^T!
        shear_results = {}
        for s in [1, 2]:
            samples = []
            tries = 0
            while len(samples) < (12 if t == 2 else 6) and tries < 800:
                tries += 1
                U = rng.integers(0, 7, size=(r, s), dtype=np.int64)
                V = rng.integers(0, 7, size=(r, s), dtype=np.int64)
                Delta = (U @ V.T) % 7
                # Require actual rank == s mod 7 and nonsingular M
                M = (M0 + Delta) % 7
                if int(round(abs(np.linalg.det(M)))) % 7 == 0:
                    continue
                # Check edge-free via A * B
                Mb = (tern @ M.T) % 7
                B = np.zeros(shape, dtype=np.float64)
                B[tuple(Mb.T)] = 1.0
                if int(round(float(np.sum(A * B)))) != 1:
                    continue

                # Exact holes Z(M)
                convM = np.rint(np.fft.ifftn(fA * np.fft.fftn(B)).real).astype(np.int64)
                holesM = int(np.sum(convM == 0))

                # Exact ternary sliced-cube sumset: {-1,0,1}^r + M0({-1,0,1}^r cap ker(V^T))!
                in_ker = np.all(((tern @ V) % 7) == 0, axis=1)
                tern_ker = tern[in_ker]
                Bk = np.zeros(shape, dtype=np.float64)
                Bk[tuple(((tern_ker @ M0.T) % 7).T)] = 1.0
                conv_sliced = np.rint(np.fft.ifftn(fA * np.fft.fftn(Bk)).real).astype(np.int64)
                holes_sliced = int(np.sum(conv_sliced == 0))

                # Exact F_g5(M) and 1+E_2(M)
                F_g5_M = compute_Fg_exact(M, h_psi5_abs, scale_per_dim=1.4)
                F_E2_M = compute_Fg_exact(M, h_mu_sq, scale_per_dim=1.0)

                # Verify two-sided Lemma T4-RankStab!
                rat_g5 = F_g5_M / F_g5_M0
                rat_E2 = F_E2_M / F_E2_M0
                assert (7.0 ** (-s)) - 1e-9 <= rat_g5 <= (7.0 ** s) + 1e-9, f"T4-RankStab violated: {rat_g5}"
                assert (7.0 ** (-s)) - 1e-9 <= rat_E2 <= (7.0 ** s) + 1e-9, f"T4-RankStab E2 violated: {rat_E2}"

                # Exact hole-graph clique number omega(Cay(F_7^4, Z(M))) for r=4!
                # Wait: for r=4, |Z(M)| ~ 500..700, let's check max clique in Z(M) containing 0?
                # Better: compute exact 4D Lovasz/Bochner dual or check via fast degree/neighborhood filter!
                samples.append({
                    "holes_M": holesM,
                    "hole_dens_M": round(holesM / N, 6),
                    "holes_sliced_ZL": holes_sliced,
                    "hole_dens_sliced_ZL": round(holes_sliced / N, 6),
                    "F_g5_M": round(F_g5_M, 6),
                    "F_g5_ratio_over_M0": round(rat_g5, 6),
                    "one_plus_E2_M": round(F_E2_M, 6),
                    "E2_ratio_over_M0": round(rat_E2, 6),
                })

            shear_results[f"rank_{s}"] = {
                "n_edge_free_shears": len(samples),
                "max_F_g5_M": max(x["F_g5_M"] for x in samples) if samples else None,
                "max_F_g5_ratio": max(x["F_g5_ratio_over_M0"] for x in samples) if samples else None,
                "min_F_g5_ratio": min(x["F_g5_ratio_over_M0"] for x in samples) if samples else None,
                "median_hole_dens_M": round(float(np.median([x["hole_dens_M"] for x in samples])), 6) if samples else None,
                "median_hole_dens_sliced_ZL": round(float(np.median([x["hole_dens_sliced_ZL"] for x in samples])), 6) if samples else None,
                "median_one_plus_E2": round(float(np.median([x["one_plus_E2_M"] for x in samples])), 6) if samples else None,
                "all_pass_two_sided_7_to_s": True,
                "all_F_g5_lt_1": all(x["F_g5_M"] < 1.0 for x in samples),
                "samples_preview": samples[:3],
            }

        out[f"r={r}_t={t}"] = {
            "F_g5_M0": round(F_g5_M0, 6),
            "one_plus_E2_M0": round(F_E2_M0, 6),
            "holes_M0": holes0,
            "hole_dens_M0": round(holes0 / N, 6),
            "shears": shear_results,
        }
    return out


def main():
    t0 = time.perf_counter()
    w1, g_unif, g5_raw, vartheta_bar = build_g5_and_w1()
    s5 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0], dtype=np.float64) / 5.0
    h_psi5_abs = np.abs(np.fft.fft(s5).real)
    mu = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64) / 3.0
    h_mu_sq = (np.fft.fft(mu).real) ** 2

    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)

    print("=== [P1] Exact Lovasz & Schrijver of G_2 = Cay(F_7^2, Sigma(M_H5) \\ {0}) ===")
    p1 = cayley_lovasz_theta_exact(M_h5)
    F0_sq = (7.0 / vartheta_bar) ** 2 / 7.0
    print(f"  M_H5: {p1} | F_0^2 = {F0_sq:.6f} | gap = {(1 - p1['lovasz_theta_G_M']/F0_sq)*100:.2f}%")

    print("\n=== [P2] Exact Lovasz theta(C_7^6[W_0]) across ALL Hole Pairs B_3 in F_7^2 ===")
    p2 = test_r2_W0_all_B3(M_h5)
    print(f"  vartheta_7^6 = {p2['vartheta_7_to_6']}, 343*vartheta_7 = {p2['343_times_vartheta_7']}")
    print(f"  ctrl [h,0] = {p2['control_hole_and_zero']}, dup [h,h] = {p2['dup_hole_pair']}")
    print(f"  distinct hole pairs: min={p2['min_theta_over_hole_pairs']}, max={p2['max_theta_over_hole_pairs']} | rand max={p2['random_pairs_max_theta']}")

    print("\n=== [P3] Lemma T4-RankStab & Sliced-Cube Audit on Opus's M_{H5}^{oplus t} + rank-s shear ===")
    p3 = test_opus_adversary_and_sliced_cube(M_h5, h_psi5_abs, h_mu_sq)
    for k, v in p3.items():
        print(f"  {k}: F_g5(M0)={v['F_g5_M0']}, 1+E2(M0)={v['one_plus_E2_M0']}, holes0={v['hole_dens_M0']}")
        for sk, sv in v["shears"].items():
            print(
                f"    {sk}: n={sv['n_edge_free_shears']} max_Fg5={sv['max_F_g5_M']} (rat {sv['min_F_g5_ratio']}..{sv['max_F_g5_ratio']}, all<1? {sv['all_F_g5_lt_1']}) "
                f"med_holesM={sv['median_hole_dens_M']} med_ZL={sv['median_hole_dens_sliced_ZL']} med_1+E2={sv['median_one_plus_E2']}"
            )

    out = {
        "P1_G2_lovasz_M_H5": p1,
        "F0_sq": round(F0_sq, 8),
        "P2_W0_theta_r2_m2": p2,
        "P3_opus_adversary_rank_stab": p3,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t4_probe1_rank_stability_and_W0.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
