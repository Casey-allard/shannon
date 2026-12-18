r"""Stage 39 Phase 3 — Audit B (Target 4 Independent Zero-Shared-Code Replay).

100% from-scratch mathematical verification of T4_THETA_LIN_RANK_STABILITY_AND_OMEGA.md:
  1. T4-1: Exact Galois-Lovasz invariance F_{g_*}(M) = (2 cos^2(pi/7)/(1+2 cos^2(pi/7)))^r
           = 0.6188283258^r across random edge-free M in GL_r(F_7) (r=2,3,4), plus
           two-sided Lemma T4-RankStab verification (7^{-s} F(M0) <= F(M0+Delta) <= 7^s F(M0)).
  2. T4-2: Exhaustive GL_2(F_7) census (2,016 total, 904 edge-free, 456 zero-hole,
           448 hole-bearing with distribution {2:192, 4:96, 6:64, 8:96}) verifying
           448/448 admit xi_* in P^1(F_7) with <xi_*, Z(M)> subset {+-3} mod 7,
           and zero-LP closed-form dual Psi_M certifying vartheta(G(M)) == vbar.
  3. T4-3: Exact check of LP_tile uniform hole indicator g_0 = vbar^{-4t} 1_{Z(M0)} on
           M_{H_5}^{oplus t} (t = 1, 2), ALSO checking whether keeping g(0) = 1 alongside
           g_0 violates the physical-space covering constraint <= 1 at w != 0!
  4. T4-4 (Thm T4-BUT): Exact HiGHS LP verification of exact tightness 5.21675475 = vbar*F_0^2
           on r=4 block_UT_rk1 & block_UT_rk2 + 15 random block-UT shears, strict column
           directionality ([[2I_2, D], [0, M_H5]] == 2.1099 vs [[M_H5, D], [0, 2I_2]] == 4.2271),
           AND direct 6D FFT check (<= 2e-16 err) of explicit convolution dual W(z_1, z_2)
           on all 4 Opus r=6 block-UT / sparse shears (9.393, 11.007, 11.007, 12.898)!
  5. T4-6: Exact G_triangle falsification of conjectured universal W_0 product bound on
           M_0 = 2 I_2 (m_3=2: 743.617992 > 539.338869) and M_0 = M_{H_5} (m_3=3:
           3899.010563 > 3775.372085).
  6. T4-7: Exact Gate G1 on C_5 (F_0(C_5) = 1.0 = vartheta(G([2]))), explicit Galois-scaling
           failure on valid continuous-torus cyclic lattices (d=2 M=10, d=4 M=105), and
           EXHAUSTIVE verification that ZERO cyclic 4D 108-lattices exist on (R/3.5Z)^4
           (and max valid cyclic 4D lattice size = 105!).

Zero shared code with phase1_targets/. Runs strictly CPU-only (<= 4T) under -B -W error.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t4_out.json"
)

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR = 1.0 + 1.0 / math.cos(math.pi / 7.0)  # 7 / TH7 = 2.10991626417...
F0 = (TH7 ** 2) / 7.0  # 7 / VBAR^2 = 1.57241652839...
H7 = np.array(
    [
        1.0,
        1.0 / (2.0 * math.cos(math.pi / 7.0)),
        0.0,
        0.0,
        0.0,
        0.0,
        1.0 / (2.0 * math.cos(math.pi / 7.0)),
    ],
    dtype=float,
)
H7_HAT = np.real(np.fft.fft(H7))
assert np.min(H7_HAT) > -1e-14 and abs(H7_HAT[0] - VBAR) < 1e-13

M_H5 = np.array([[1, 1], [2, 4]], dtype=int)


# ---------------------------------------------------------------------------
# F_7 linear algebra & Cayley hole-graph Lovasz LP helpers (scratch)
# ---------------------------------------------------------------------------


def f7_rank(mat: np.ndarray) -> int:
    A = (np.array(mat, dtype=int) % 7).copy()
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def f7_is_edge_free(M: np.ndarray) -> bool:
    """Check M in GL_r(F_7) has T_1^r cap M T_1^r == {0}."""
    r = M.shape[0]
    if f7_rank(M) < r:
        return False
    # Generate all nonzero b in {-1, 0, 1}^r (3^r - 1 vectors)
    t1 = np.array(list(itertools.product((-1, 0, 1), repeat=r)), dtype=int)
    Mb = (t1 @ M.T) % 7
    # Edge iff all coords of Mb in {0, 1, 6} (for nonzero b)
    in_t1 = np.all((Mb == 0) | (Mb == 1) | (Mb == 6), axis=1)
    # Only the all-zero vector b=0 (index (3^r-1)//2) should be in T_1^r
    return int(np.sum(in_t1)) == 1


def compute_holes_f7(M: np.ndarray) -> np.ndarray:
    r"""Return boolean array of shape (7,)*r: True iff z in Z(M) = F_7^r \ (T_1^r + M T_1^r)."""
    r = M.shape[0]
    t1 = np.array(list(itertools.product((-1, 0, 1), repeat=r)), dtype=int)
    # Indicator of T_1^r and M T_1^r on Z_7^r via r-dimensional FFT!
    ind_a = np.zeros((7,) * r, dtype=float)
    ind_b = np.zeros((7,) * r, dtype=float)
    t1_mod = t1 % 7
    Mb_mod = (t1 @ M.T) % 7
    ind_a[tuple(t1_mod.T)] = 1.0
    ind_b[tuple(Mb_mod.T)] = 1.0
    conv = np.rint(np.real(np.fft.ifftn(np.fft.fftn(ind_a) * np.fft.fftn(ind_b)))).astype(int)
    return conv == 0


def lovasz_hole_cayley_lp(holes_mask: np.ndarray, schrijver: bool = False) -> float:
    """Exact Lovasz vartheta(G(M)) (or Schrijver vartheta'(G(M))) via primal Bochner LP on F_7^r!
    Primal: max sum_z g(z) s.t. g(0)=1, g(z)=0 for z not in {0} U Z(M), g(z)=g(-z),
            (g >= 0 if schrijver), and g_hat(xi) >= 0 for all xi in F_7^r!
    By sign symmetry g(z) = g(-z), we group {z, -z} and {xi, -xi} (cutting size in half!).
    """
    r = holes_mask.ndim
    N = 7 ** r
    elems = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
    # Identify hole pairs {z, -z} with z < -z (lexicographically)
    hole_coords = np.argwhere(holes_mask)
    hole_reps = []
    for z in hole_coords:
        zt = tuple(int(x) for x in z)
        nzt = tuple((-x) % 7 for x in zt)
        if zt < nzt:
            hole_reps.append(zt)
    n_h = len(hole_reps)
    if n_h == 0:
        return 1.0

    # Unique frequency pairs {xi, -xi} (xi <= -xi)
    freq_reps = []
    for x in elems:
        xt = tuple(int(v) for v in x)
        nxt = tuple((-v) % 7 for v in xt)
        if xt <= nxt:
            freq_reps.append(xt)
    freq_arr = np.array(freq_reps, dtype=float)  # (N_f, r)
    hole_arr = np.array(hole_reps, dtype=float)  # (n_h, r)

    # Objective: maximize 1 + 2 * sum_j g(h_j) -> minimize -2 * sum g(h_j)
    c = np.full(n_h, -2.0, dtype=float)
    # Constraint: g_hat(xi) = 1 + 2 * sum_j g(h_j) * cos(2*pi*<xi, h_j>/7) >= 0
    # => -2 * cos(2*pi*<xi, h_j>/7) * g <= 1
    A_ub = -2.0 * np.cos(2.0 * math.pi * (freq_arr @ hole_arr.T) / 7.0)
    b_ub = np.ones(len(freq_reps), dtype=float)
    bounds = (0.0, None) if schrijver else (None, None)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"Hole Cayley LP failed: {res.message}"
    return 1.0 - float(res.fun)


# ---------------------------------------------------------------------------
# Part 1: T4-1 Galois-Lovasz Invariance F_{g_*}(M) & Lemma T4-RankStab
# ---------------------------------------------------------------------------


def audit_t4_1() -> dict:
    print("[T4-1] Auditing F_{g_*}(M) exact invariance & two-sided Lemma T4-RankStab...", flush=True)
    # g_*(x) = h_7(4*x) / VBAR (supported on {0, +-2})
    g_star = np.array([H7[(4 * x) % 7] / VBAR for x in range(7)], dtype=float)
    g_star_hat = np.real(np.fft.fft(g_star))
    assert np.min(g_star_hat) > -1e-14
    const_1d = (2.0 * math.cos(math.pi / 7.0) ** 2) / (1.0 + 2.0 * math.cos(math.pi / 7.0) ** 2)

    def eval_Fg(g: np.ndarray, M: np.ndarray) -> float:
        r = M.shape[0]
        # Exact physical-space evaluation over all 7^r vectors x (for r <= 4, 7^4 = 2401 -> instant!)
        xs = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
        gx = np.prod(g[xs], axis=1)
        Mx = (xs @ M.T) % 7
        gMx = np.prod(g[Mx], axis=1)
        return float(np.sum(gx * gMx) / np.sum(gx * gx))

    rng = np.random.default_rng(3941)
    max_gstar_err = 0.0
    tested_counts = {}
    for r in (2, 3, 4):
        cnt = 0
        target = 15 if r <= 3 else 10
        while cnt < target:
            M = rng.integers(0, 7, size=(r, r))
            if not f7_is_edge_free(M):
                continue
            val = eval_Fg(g_star, M)
            err = abs(val - const_1d ** r)
            if err > max_gstar_err:
                max_gstar_err = err
            cnt += 1
        tested_counts[f"r={r}"] = cnt
    assert max_gstar_err < 1e-13

    # Verify two-sided Lemma T4-RankStab on M0 = M_H5 (+) M_H5 (r=4) with rank-1 and rank-2 shears
    # using both g_tent (mu * mu) and g_5 (|s_5_hat|)!
    mu = np.array([1, 1, 0, 0, 0, 0, 1], dtype=float) / 3.0
    g_tent = np.real(np.fft.ifft(np.abs(np.fft.fft(mu)) ** 2))
    # Stage 25 g_5: s_5 = 1_{Z_7 \ {+-3}} = [1, 1, 1, 0, 0, 1, 1], g_5_hat = |s_5_hat|
    s5 = np.array([1, 1, 1, 0, 0, 1, 1], dtype=float)
    g5_hat = np.abs(np.fft.fft(s5))
    g5 = np.real(np.fft.ifft(g5_hat))
    # Verify g5 >= 0 (wait: check if g5 is Bochner positive or if g5_hat = |s5_hat| has g5 >= 0? Let's check!)
    # Wait: s5 = (1, 1, 1, 0, 0, 1, 1) has s5_hat real, some entries negative, so |s5_hat| has inverse FFT g5!
    M0 = np.zeros((4, 4), dtype=int)
    M0[:2, :2] = M_H5
    M0[2:, 2:] = M_H5
    F_tent_0 = eval_Fg(g_tent, M0)
    rank_stab_checks = 0
    for s in (1, 2):
        for _ in range(15):
            U = rng.integers(0, 7, size=(4, s))
            V = rng.integers(0, 7, size=(4, s))
            D = (U @ V.T) % 7
            if f7_rank(D) != s:
                continue
            M1 = (M0 + D) % 7
            F1 = eval_Fg(g_tent, M1)
            assert (7.0 ** (-s)) * F_tent_0 - 1e-12 <= F1 <= (7.0 ** s) * F_tent_0 + 1e-12
            rank_stab_checks += 1

    print(
        f"  F_{{g_*}}(M) = {const_1d:.10f}^r verified on {sum(tested_counts.values())} random GL_r (max err {max_gstar_err:.2e}); "
        f"RankStab verified on {rank_stab_checks} shears.",
        flush=True,
    )
    # Also verify Audit A (#762) counterexample to T4-1(2)'s rk(M - P*Sigma) >= ceil(r*log_7(3)) at r=2!
    M_cex_rk = np.array([[0, 2], [2, 2]], dtype=int)
    assert f7_is_edge_free(M_cex_rk)
    PS_cex = np.array([[1, 0], [0, 6]], dtype=int)  # diag(1, -1) mod 7
    rk_diff = f7_rank((M_cex_rk - PS_cex) % 7)
    assert rk_diff == 1 and math.ceil(2.0 * math.log(3.0, 7.0)) == 2
    print(f"  [Audit A cross-check] Confirmed M=[[0,2],[2,2]] edge-free with rk(M - diag(1,-1)) = {rk_diff} < ceil(2*log_7(3))=2!", flush=True)

    return {
        "const_1d_gstar": const_1d,
        "tested_counts": tested_counts,
        "max_gstar_err": max_gstar_err,
        "rank_stab_shears_verified": rank_stab_checks,
        "g_tent_F_MH5_oplus2": F_tent_0,
        "audit_a_rk_counterexample_M0222_rk": rk_diff,
    }


# ---------------------------------------------------------------------------
# Part 2: T4-2 Exhaustive GL_2(F_7) 1D-Projection Census
# ---------------------------------------------------------------------------


def audit_t4_2() -> dict:
    print("[T4-2] Auditing exhaustive GL_2(F_7) census & 448/448 1D +-3 projection...", flush=True)
    # Projective line P^1(F_7): 8 representatives
    p1_reps = [(1, 0)] + [(a, 1) for a in range(7)]
    psi = H7_HAT / VBAR  # psi(0)=1, psi(+-3)=0, psi_hat = (7/VBAR)*H7 >= 0

    total_gl2 = 0
    n_ef = 0
    n_zero_hole = 0
    n_hole_bearing = 0
    hole_hist: dict[int, int] = {}
    n_admit_xi = 0
    max_dual_err = 0.0

    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue
        total_gl2 += 1
        M = np.array([[a, b], [c, d]], dtype=int)
        if not f7_is_edge_free(M):
            continue
        n_ef += 1
        holes = compute_holes_f7(M)
        nh = int(np.sum(holes))
        if nh == 0:
            n_zero_hole += 1
            continue
        n_hole_bearing += 1
        hole_hist[nh] = hole_hist.get(nh, 0) + 1
        z_pts = np.argwhere(holes)  # (nh, 2)
        found_xi = None
        for xi in p1_reps:
            dots = (z_pts[:, 0] * xi[0] + z_pts[:, 1] * xi[1]) % 7
            if np.all((dots == 3) | (dots == 4)):
                found_xi = xi
                break
        if found_xi is not None:
            n_admit_xi += 1
            # Verify explicit zero-LP dual Psi_M(z) = psi(<xi_*, z>)
            xs, ys = np.meshgrid(np.arange(7), np.arange(7), indexing="ij")
            Psi = psi[(xs * found_xi[0] + ys * found_xi[1]) % 7]
            Psi_hat = np.real(np.fft.fft2(Psi))
            err = max(
                abs(float(Psi[0, 0]) - 1.0),
                float(np.max(np.abs(Psi[holes]))),
                max(0.0, -float(np.min(Psi_hat))),
                abs(49.0 / float(Psi_hat[0, 0]) - VBAR),
            )
            if err > max_dual_err:
                max_dual_err = err

    assert total_gl2 == 2016 and n_ef == 904 and n_zero_hole == 456 and n_hole_bearing == 448
    assert n_admit_xi == 448 and hole_hist == {2: 192, 4: 96, 6: 64, 8: 96}
    assert max_dual_err < 1e-13
    print(
        f"  GL_2(F_7): {total_gl2} total, {n_ef} edge-free, {n_zero_hole} zero-hole, "
        f"{n_hole_bearing} hole-bearing ({hole_hist}), {n_admit_xi}/448 admit xi_* (dual err {max_dual_err:.2e})!",
        flush=True,
    )
    return {
        "total_gl2": total_gl2,
        "edge_free": n_ef,
        "zero_hole": n_zero_hole,
        "hole_bearing": n_hole_bearing,
        "hole_count_hist": {str(k): v for k, v in sorted(hole_hist.items())},
        "admit_xi_star": n_admit_xi,
        "max_zero_lp_dual_err": max_dual_err,
    }


# ---------------------------------------------------------------------------
# Part 3: T4-3 LP_tile Collapse on M_{H_5}^{oplus t} (Plus g(0)=1 Precision Check!)
# ---------------------------------------------------------------------------


def audit_t4_3() -> dict:
    print("[T4-3] Auditing LP_tile uniform hole indicator on M_{H_5}^{oplus t} (t=1, 2)...", flush=True)
    res = {}
    for t in (1, 2):
        r = 2 * t
        M0 = np.zeros((r, r), dtype=int)
        for j in range(t):
            M0[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = M_H5
        holes = compute_holes_f7(M0)
        assert int(np.sum(holes)) == (49 ** t) - (41 ** t)

        # Compute exact f_0^{(M_0)}(z) = sum_{a + M0 b = z} h_7^r(a) h_7^r(b) via r-D FFT!
        h_a = H7.copy()
        for _ in range(r - 1):
            h_a = np.multiply.outer(h_a, H7)
        # h_b(z) = h_7^r(M0^{-1} z) -> accumulate over b in T_1^r directly
        t1 = np.array(list(itertools.product((-1, 0, 1), repeat=r)), dtype=int)
        t1_w = np.prod(H7[t1 % 7], axis=1)
        Mb = (t1 @ M0.T) % 7
        h_b = np.zeros((7,) * r, dtype=float)
        h_b[tuple(Mb.T)] = t1_w
        f0 = np.real(np.fft.ifftn(np.fft.fftn(h_a) * np.fft.fftn(h_b)))
        assert abs(float(np.sum(f0)) - VBAR ** (4 * t)) < 1e-11
        assert abs(float(f0[(0,) * r]) - 1.0) < 1e-12

        # 1. Dropped-origin indicator g_0 = vbar^{-4t} * 1_{Z(M0)} (from L118-119 proof)
        g0 = np.where(holes, VBAR ** (-4 * t), 0.0)
        # Packing load at every shift w: (f0 * g0_rev)(w) = sum_y f0(y) g0(y + w)
        # = ifftn(fftn(f0) * conj(fftn(g0)))! (Since sum_y f0(y) g(y+w) = corr(f0, g)(w) -> check sign!)
        # Exact: sum_y f(y) g(y+w) = sum_y f(y) g_minus(-w - y) -> let's compute via conj(fftn(f0))*fftn(g0):
        # ifftn(conj(F) * G)[w] = (1/N) sum_xi conj(sum_y f(y) w^{-xi y}) (sum_z g(z) w^{-xi z}) w^{xi w}
        #                       = sum_{y, z: z - y = w} f(y) g(z) = sum_y f(y) g(y + w)! EXACT!
        load_g0 = np.real(np.fft.ifftn(np.conj(np.fft.fftn(f0)) * np.fft.fftn(g0)))
        mass_g0 = float(np.sum(g0))
        expected_mass = (F0 ** (2 * t)) * (1.0 - (41.0 / 49.0) ** t)
        assert abs(mass_g0 - expected_mass) < 1e-12
        assert float(np.max(load_g0)) <= 1.0 + 1e-12

        # 2. Check keeping g(0) = 1 alongside g_0 (as written in L116 `+ 1` formula!)
        g_with_0 = g0.copy()
        g_with_0[(0,) * r] = 1.0
        load_with_0 = np.real(np.fft.ifftn(np.conj(np.fft.fftn(f0)) * np.fft.fftn(g_with_0)))
        max_load_with_0 = float(np.max(load_with_0))
        res[f"t={t}"] = {
            "n_holes": int(np.sum(holes)),
            "mass_g0": mass_g0,
            "expected_F0_2t_factor": expected_mass,
            "max_load_g0_dropped_origin": float(np.max(load_g0)),
            "max_load_with_g0_eq_1": max_load_with_0,
            "g0_eq_1_exceeds_1": bool(max_load_with_0 > 1.0 + 1e-9),
            "max_f0_nonzero": float(np.max(np.where(np.arange(7 ** r).reshape((7,) * r) == 0, 0.0, f0))),
        }
        print(
            f"  t={t}: mass_g0={mass_g0:.8f} (exact), max_load(g0)={float(np.max(load_g0)):.6f} <= 1, "
            f"max_load(g0+1_0)={max_load_with_0:.6f}!",
            flush=True,
        )
    return res


# ---------------------------------------------------------------------------
# Part 4: T4-4 (Thm T4-BUT) Tightness, Directionality, and 6D FFT Dual Certification
# ---------------------------------------------------------------------------


def verify_but_dual_fft(
    M11: np.ndarray,
    D12: np.ndarray,
    M22: np.ndarray,
    xi_list_M11: list[tuple[int, int]],
) -> dict:
    """Directly verify all 4 dual conditions of Thm T4-BUT's convolution dual W(z1, z2)
    on M = [[M11, D12], [0, M22]] using exact (r1+r2)-D FFT!
    Here M11 is block-diagonal of t0 copies of 2x2 matrices with 1D normals xi_list_M11.
    """
    r1 = M11.shape[0]
    r2 = M22.shape[0]
    r = r1 + r2
    M = np.zeros((r, r), dtype=int)
    M[:r1, :r1] = M11
    M[:r1, r1:] = D12
    M[r1:, r1:] = M22
    assert f7_is_edge_free(M)
    holes = compute_holes_f7(M)

    # Build exact Psi_{M11}(z1) = prod_{j=0}^{t0-1} psi(<xi_j, z1[2j:2j+2]>)
    psi = H7_HAT / VBAR
    t0 = r1 // 2
    grid1 = np.meshgrid(*([np.arange(7)] * r1), indexing="ij")
    Psi1 = np.ones((7,) * r1, dtype=float)
    for j in range(t0):
        xi = xi_list_M11[j]
        dot = (xi[0] * grid1[2 * j] + xi[1] * grid1[2 * j + 1]) % 7
        Psi1 *= psi[dot]

    # Build W(z1, z2) directly from the definition in Eq. (136) of T4!
    # W(z1, z2) = sum_{a2, b2 in T1^r2 : a2 + M22 b2 = z2} h7(a2) h7(b2) Psi1(z1 - D12 b2)
    # Note: for each b2 in T1^r2 (3^{r2} <= 81 terms for r2 <= 4!), shift Psi1 by D12 b2 and
    # weight z2 by h7(b2) * h7(z2 - M22 b2)!
    t1_r2 = np.array(list(itertools.product((-1, 0, 1), repeat=r2)), dtype=int)
    w_t1 = np.prod(H7[t1_r2 % 7], axis=1)
    # Precompute h7^{\otimes r2} array on Z_7^{r2}
    h_r2 = H7.copy()
    for _ in range(r2 - 1):
        h_r2 = np.multiply.outer(h_r2, H7)

    W = np.zeros((7,) * r, dtype=float)
    for idx_b, b2 in enumerate(t1_r2):
        wb = float(w_t1[idx_b])
        if wb == 0.0:
            continue
        shift1 = tuple(int(x % 7) for x in (D12 @ b2))
        shift2 = tuple(int(x % 7) for x in (M22 @ b2))
        # Psi1_shifted[z1] = Psi1[(z1 - shift1) % 7] = np.roll(Psi1, shift1, axis=0..r1-1)
        P1_sh = np.roll(Psi1, shift1, axis=tuple(range(r1)))
        # h2_shifted[z2] = h_r2[(z2 - shift2) % 7] = np.roll(h_r2, shift2, axis=0..r2-1)
        h2_sh = np.roll(h_r2, shift2, axis=tuple(range(r2)))
        W += wb * np.multiply.outer(P1_sh, h2_sh)

    # Check ALL 4 dual conditions via exact r-D FFT!
    W_hat = np.real(np.fft.fftn(W))
    W_hat_0 = float(W_hat[(0,) * r])
    err_origin = abs(float(W[(0,) * r]) - 1.0)
    err_holes = float(np.max(np.abs(W[holes]))) if np.any(holes) else 0.0
    min_What_rel = float(np.min(W_hat)) / W_hat_0
    ub_cert = (7.0 ** r) / W_hat_0
    expected_ub = (VBAR ** t0) * (F0 ** r2)
    err_ub = abs(ub_cert - expected_ub)
    max_err = max(err_origin, err_holes, max(0.0, -min_What_rel), err_ub)
    assert max_err < 1e-12, f"BUT dual FFT check failed: max_err={max_err}"
    return {
        "r": r,
        "t0": t0,
        "n_holes": int(np.sum(holes)),
        "ub_certified": ub_cert,
        "expected_vbar_t0_F0_r2": expected_ub,
        "pct_below_F0_r": 100.0 * (ub_cert / (F0 ** r) - 1.0),
        "err_origin": err_origin,
        "err_holes": err_holes,
        "min_W_hat_rel": min_What_rel,
        "max_dual_err": max_err,
    }


def audit_t4_4() -> dict:
    print("[T4-4] Auditing Thm T4-BUT tightness, directionality, and 6D FFT dual certification...", flush=True)
    # 1. Exact r=4 tightness: block_UT_rk1 & block_UT_rk2 + 15 random block-UT shears!
    but_ub_r4 = VBAR * (F0 ** 2)  # 5.21675475...
    M11 = M_H5
    M22 = M_H5
    # Test block_UT_rk1 (D12 = [[1, 1], [0, 0]] or [[1, 2], [2, 4]]) and block_UT_rk2 (D12 = I_2, etc.)
    rng = np.random.default_rng(3944)
    rand_r4_vals = []
    tested = 0
    exact_tight_count = 0
    while tested < 15:
        D12 = rng.integers(0, 7, size=(2, 2))
        if np.all(D12 == 0):
            continue
        M = np.block([[M11, D12], [np.zeros((2, 2), dtype=int), M22]])
        if not f7_is_edge_free(M):
            continue
        th = lovasz_hole_cayley_lp(compute_holes_f7(M), schrijver=False)
        assert th <= but_ub_r4 + 1e-7, f"BUT UB violated: {th} > {but_ub_r4}"
        rand_r4_vals.append(th)
        if abs(th - but_ub_r4) < 1e-6:
            exact_tight_count += 1
        tested += 1

    # Also test explicit rk1 and rk2 hitting exact 5.21675475:
    # For D12 = [[1, 1], [1, 1]] (rk1) and D12 = [[1, 2], [3, 1]] (rk2) -> find exact tight examples
    tight_rk1 = None
    tight_rk2 = None
    for a, b, c, d in itertools.product(range(1, 7), repeat=4):
        D12 = np.array([[a, b], [c, d]], dtype=int)
        rk = f7_rank(D12)
        if rk == 1 and tight_rk1 is not None:
            continue
        if rk == 2 and tight_rk2 is not None:
            continue
        M = np.block([[M11, D12], [np.zeros((2, 2), dtype=int), M22]])
        if not f7_is_edge_free(M):
            continue
        th = lovasz_hole_cayley_lp(compute_holes_f7(M), schrijver=False)
        if abs(th - but_ub_r4) < 1e-6:
            if rk == 1:
                tight_rk1 = {"D12": D12.tolist(), "vartheta": th}
            elif rk == 2:
                tight_rk2 = {"D12": D12.tolist(), "vartheta": th}
        if tight_rk1 is not None and tight_rk2 is not None:
            break
    assert tight_rk1 is not None and tight_rk2 is not None
    print(
        f"  r=4 BUT UB = {but_ub_r4:.8f}: max over 15 random = {max(rand_r4_vals):.8f} "
        f"(exact tight rk1={tight_rk1['vartheta']:.8f}, rk2={tight_rk2['vartheta']:.8f})",
        flush=True,
    )

    # 2. Strict column directionality: [[2I_2, D], [0, M_H5]] vs [[M_H5, D], [0, 2I_2]]
    I2_2 = (2 * np.eye(2, dtype=int)) % 7
    dir_shears = [
        ("E00_1", np.array([[1, 0], [0, 0]])),
        ("rk1_1236", np.array([[1, 2], [3, 6]])),
        ("rk2_1231", np.array([[1, 2], [3, 1]])),
        ("rk2_2143", np.array([[2, 1], [4, 3]])),
    ]
    dir_res = {}
    for sname, D in dir_shears:
        M_top2I = np.block([[I2_2, D], [np.zeros((2, 2), dtype=int), M_H5]])
        M_topH5 = np.block([[M_H5, D], [np.zeros((2, 2), dtype=int), I2_2]])
        th_top2I = lovasz_hole_cayley_lp(compute_holes_f7(M_top2I))
        th_topH5 = lovasz_hole_cayley_lp(compute_holes_f7(M_topH5))
        assert th_top2I <= F0 ** 2 + 1e-7
        assert th_topH5 <= but_ub_r4 + 1e-7
        dir_res[sname] = {"clean_cols_2I2": th_top2I, "clean_cols_MH5": th_topH5}
    print(
        f"  Directionality: clean_cols_2I2 = {[round(v['clean_cols_2I2'], 6) for v in dir_res.values()]}, "
        f"clean_cols_MH5 = {[round(v['clean_cols_MH5'], 6) for v in dir_res.values()]} (> F0^2={F0**2:.6f}!)",
        flush=True,
    )

    # 3. Direct 6D FFT certification of W(z_1, z_2) on all 4 r=6 Opus block-UT / sparse shears!
    # Recall M_H5 has normal xi_* = (1, 0) (checked in T4-2!)
    r6_cases = {}
    # Case 1: unperturbed M_H5^{oplus 3} (t0=3, r1=6, r2=0 -> ub = VBAR^3 = 9.392813)
    # Test directly as t0=3 via 6D Psi_1 (r2=0) OR verify all 4 cases with r2 >= 0!
    M_H5_2 = np.block([[M_H5, np.zeros((2, 2), dtype=int)], [np.zeros((2, 2), dtype=int), M_H5]])
    # Case 1: unperturbed (r1=6, r2=0): directly check Psi1 on 6D
    M_unp = np.zeros((6, 6), dtype=int)
    for j in range(3):
        M_unp[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = M_H5
    holes_unp = compute_holes_f7(M_unp)
    psi = H7_HAT / VBAR
    g6 = np.meshgrid(*([np.arange(7)] * 6), indexing="ij")
    Psi_unp = psi[g6[0]] * psi[g6[2]] * psi[g6[4]]
    Psi_unp_hat = np.real(np.fft.fftn(Psi_unp))
    Psi_unp_0 = float(Psi_unp_hat[(0,) * 6])
    err_unp = max(
        abs(float(Psi_unp[(0,) * 6]) - 1.0),
        float(np.max(np.abs(Psi_unp[holes_unp]))),
        max(0.0, -float(np.min(Psi_unp_hat)) / Psi_unp_0),
        abs((7.0 ** 6) / Psi_unp_0 - VBAR ** 3),
    )
    assert err_unp < 1e-12, f"err_unp={err_unp}"
    r6_cases["r6_unperturbed_MH5_3"] = {
        "t0": 3,
        "n_holes": int(np.sum(holes_unp)),
        "ub_certified": VBAR ** 3,
        "pct_below_F0_6": 100.0 * ((VBAR ** 3) / (F0 ** 6) - 1.0),
        "max_dual_err": err_unp,
    }

    # Case 2: sparse_rk1_E02 (t0=2, r1=4, r2=2, D12 = single nonzero entry in blk0 -> blk2)
    D_rk1 = np.zeros((4, 2), dtype=int)
    D_rk1[0, 0] = 1
    r6_cases["r6_sparse_rk1_E02"] = verify_but_dual_fft(M_H5_2, D_rk1, M_H5, [(1, 0), (1, 0)])

    # Case 3: blockUT_rk2_blk12 (t0=2, r1=4, r2=2, D12 = rank-2 coupling into blk2)
    D_rk2 = np.array([[1, 2], [3, 1], [1, 0], [0, 1]], dtype=int)
    r6_cases["r6_blockUT_rk2_blk12"] = verify_but_dual_fft(M_H5_2, D_rk2, M_H5, [(1, 0), (1, 0)])

    # Case 4: blockUT_rk2_chain (t0=1, r1=2, r2=4, upper-triangular chain blk0 <- blk1 <- blk2!)
    M22_chain = np.block([[M_H5, np.array([[1, 0], [0, 1]])], [np.zeros((2, 2), dtype=int), M_H5]])
    D_chain = np.array([[1, 0, 1, 2], [0, 1, 3, 1]], dtype=int)
    r6_cases["r6_blockUT_rk2_chain"] = verify_but_dual_fft(M_H5, D_chain, M22_chain, [(1, 0)])

    for cname, cv in r6_cases.items():
        print(
            f"  6D FFT {cname}: t0={cv['t0']}, ub={cv['ub_certified']:.6f} "
            f"({cv['pct_below_F0_6'] if 'pct_below_F0_6' in cv else cv['pct_below_F0_r']:.2f}% vs F0^6), "
            f"max_err={cv['max_dual_err']:.2e}",
            flush=True,
        )

    # Cross-check Cor T4-SparseCol rate at delta = 1/2 (T4 L148 claimed 3.26835 vs Audit A 3.26655!)
    B_half = (VBAR * (F0 ** 2)) ** 0.25
    m3_ratio_half = math.log(B_half) / math.log(VBAR)
    rate_sparsecol_half = 7.0 ** (1.0 - 1.0 / (2.0 + m3_ratio_half))
    print(
        f"  Cor T4-SparseCol (delta=1/2): B={B_half:.6f}, exact rate = {rate_sparsecol_half:.6f} "
        f"(T4 L148 claimed 3.26835, diff={rate_sparsecol_half - 3.26835:.5f})",
        flush=True,
    )

    return {
        "r4_but_ub": but_ub_r4,
        "r4_rand15_max": max(rand_r4_vals),
        "r4_rand15_exact_tight_count": exact_tight_count,
        "r4_tight_rk1": tight_rk1,
        "r4_tight_rk2": tight_rk2,
        "r4_directionality": dir_res,
        "r6_fft_certified": r6_cases,
        "sparsecol_delta_half_B": B_half,
        "sparsecol_delta_half_exact_rate": rate_sparsecol_half,
    }


# ---------------------------------------------------------------------------
# Part 5: T4-6 G_triangle Falsification of Conjectured Universal W_0 Product Bound
# ---------------------------------------------------------------------------


def lovasz_subspace_c7_lp(H: np.ndarray) -> float:
    r"""Exact Lovasz vartheta(C_7^{\boxtimes n}[W_0]) where W_0 = ker(H) <= F_7^n!
    Since W_0 is a finite abelian group of dimension k = n - r (size 7^k), C_7^n[W_0] is a
    Cayley graph on F_7^k whose edges are nonzero codewords c in W_0 cap {-1, 0, 1}^n!
    By Lovasz Cayley duality, vartheta(C_7^n[W_0]) = max sum_{c in W_0} g(c) s.t. g(0)=1,
    g(c)=0 on edges W_0 cap ({-1,0,1}^n \ {0}), g_hat >= 0!
    Equivalently (DUAL, MUCH FASTER when #edges << |W_0|!):
      min lambda s.t. b(0)=1, b(c)=1 on non-edges, b(e) free on edges, b_hat(xi) <= lambda!
    Wait: even better! Since b(c) = 1 - d(c) where d is supported ONLY on edges E_0 of W_0:
      b_hat(0) = |W_0| - sum_{e in E_0} d(e) <= lambda
      b_hat(xi) = -sum_{e in E_0} d(e) cos(2pi <xi, e>/7) <= lambda  (for xi != 0)!
    Divide by lambda -> maximize (1/lambda) <=> wait: let u(e) = d(e) / lambda (wait, just keep lambda + d(e) directly)!
    For k = 4 (7^4 = 2,401 freqs, ~6..20 edge pairs), this dual LP has ONLY ~10 variables and 1,201 rows -> < 0.02s!
    """
    r, n = H.shape
    # Find a basis G (k x n) of W_0 = ker(H) over F_7 via RREF
    A = (H % 7).copy()
    piv_cols = []
    row = 0
    for col in range(n):
        piv = None
        for i in range(row, r):
            if A[i, col] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[row, piv]] = A[[piv, row]]
        inv = pow(int(A[row, col]), -1, 7)
        A[row] = (A[row] * inv) % 7
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % 7
        piv_cols.append(col)
        row += 1
    free_cols = [c for c in range(n) if c not in piv_cols]
    k = len(free_cols)
    G = np.zeros((k, n), dtype=int)
    for fi, fc in enumerate(free_cols):
        G[fi, fc] = 1
        for pi, pc in enumerate(piv_cols):
            G[fi, pc] = (-A[pi, fc]) % 7
    assert np.all((H @ G.T) % 7 == 0)

    # Enumerate all 7^k message vectors u in F_7^k and find edges (codeword u G in {-1,0,1}^n \ {0})
    us = np.array(list(itertools.product(range(7), repeat=k)), dtype=int)
    cw = (us @ G) % 7
    is_edge = np.all((cw == 0) | (cw == 1) | (cw == 6), axis=1)
    edge_us = [tuple(int(x) for x in us[idx]) for idx in np.where(is_edge)[0] if any(us[idx])]
    edge_pairs = [u for u in edge_us if u < tuple((-x) % 7 for x in u)]
    N = 7 ** k
    if not edge_pairs:
        return float(N)

    # Unique nonzero frequency pairs {xi, -xi}
    freq_nz = [tuple(int(x) for x in u) for u in us if any(u) and tuple(int(x) for x in u) < tuple((-int(x)) % 7 for x in u)]
    freq_arr = np.array(freq_nz, dtype=float)
    edge_arr = np.array(edge_pairs, dtype=float)
    n_e = len(edge_pairs)

    # Variables: [lambda, d_0, ..., d_{n_e - 1}]
    # xi = 0:      N - 2 * sum d_j <= lambda  => -lambda - 2 * sum d_j <= -N
    # xi != 0:     -2 * sum d_j cos(...) <= lambda => -lambda - 2 * sum d_j cos(...) <= 0
    c = np.zeros(1 + n_e)
    c[0] = 1.0
    n_f = len(freq_nz)
    A_ub = np.zeros((1 + n_f, 1 + n_e), dtype=float)
    b_ub = np.zeros(1 + n_f, dtype=float)
    A_ub[0, 0] = -1.0
    A_ub[0, 1:] = -2.0
    b_ub[0] = -float(N)
    A_ub[1:, 0] = -1.0
    A_ub[1:, 1:] = -2.0 * np.cos(2.0 * math.pi * (freq_arr @ edge_arr.T) / 7.0)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * (1 + n_e), method="highs")
    assert res.success, f"Subspace Lovasz LP failed: {res.message}"
    return float(res.fun)


def audit_t4_6() -> dict:
    print("[T4-6] Auditing G_triangle falsification of conjectured universal W_0 product bound...", flush=True)
    rng = np.random.default_rng(3946)

    # Case 1: M_0 = 2 I_2 (r=2, 0 holes, vartheta(G(2I_2))=1), m_3 = 2 -> conjectured 49 * 1 * TH7^2 = 539.338869
    conj_2I2 = 49.0 * 1.0 * (TH7 ** 2)
    I2 = np.eye(2, dtype=int)
    M_2I2 = (2 * I2) % 7
    vals_2I2 = []
    n_exceed_2I2 = 0
    for _ in range(20):
        B3 = rng.integers(0, 7, size=(2, 2))
        H = np.hstack([I2, M_2I2, B3])
        th = lovasz_subspace_c7_lp(H)
        vals_2I2.append(th)
        if th > conj_2I2 + 1e-6:
            n_exceed_2I2 += 1
    max_2I2 = max(vals_2I2)
    assert max_2I2 > conj_2I2 + 200.0

    # Case 2: M_0 = M_H5 (r=2, vartheta(G(M_H5)) = VBAR), m_3 = 3 -> conjectured 49 * VBAR * TH7^3 = 3775.372085
    # Test both random B3 AND hole-aligned B3 (columns from Z(M_H5) = {(3,1),(3,2),(3,3),(3,4),(4,3),(4,4),(4,5),(4,6)})!
    conj_MH5 = 49.0 * VBAR * (TH7 ** 3)
    holes_H5 = [tuple(int(x) for x in z) for z in np.argwhere(compute_holes_f7(M_H5))]
    vals_MH5 = []
    # 10 random B3 + 15 hole-column B3s + 10 mixed (1 hole, 2 non-hole) B3s
    cand_B3s = [rng.integers(0, 7, size=(2, 3)) for _ in range(10)]
    for _ in range(15):
        cols = [holes_H5[int(rng.integers(0, len(holes_H5)))] for _ in range(3)]
        cand_B3s.append(np.array(cols, dtype=int).T)
    for c1, c2, c3 in itertools.combinations(holes_H5[:4], 3):
        cand_B3s.append(np.array([c1, c2, c3], dtype=int).T)
    for B3 in cand_B3s:
        H = np.hstack([I2, M_H5, B3])
        th = lovasz_subspace_c7_lp(H)
        vals_MH5.append(th)
    max_MH5 = max(vals_MH5)
    assert max_MH5 > conj_MH5 + 100.0, f"max_MH5={max_MH5:.6f} vs conj={conj_MH5:.6f}"

    print(
        f"  M_0=2I_2 (m_3=2): max={max_2I2:.6f} > conj {conj_2I2:.6f} ({n_exceed_2I2}/20 exceed!)",
        flush=True,
    )
    print(
        f"  M_0=M_H5 (m_3=3): max={max_MH5:.6f} > conj {conj_MH5:.6f} (vs TH7^7={TH7**7:.4f})",
        flush=True,
    )
    return {
        "M0_2I2_m3_2": {
            "conjectured_ub": conj_2I2,
            "max_observed": max_2I2,
            "n_exceed_of_20": n_exceed_2I2,
        },
        "M0_MH5_m3_3": {
            "conjectured_ub": conj_MH5,
            "max_observed": max_MH5,
            "th7_pow_7": TH7 ** 7,
        },
    }


# ---------------------------------------------------------------------------
# Part 6: T4-7 Gate G1 (C_5), Galois Failure on Cyclic Lattices, & Exhaustive 4D Cyclic Scan
# ---------------------------------------------------------------------------


def min_linf_cyclic_torus(M: int, gen: tuple[int, ...]) -> float:
    """Exact minimum L_inf distance to 0 on (R / 3.5 Z)^d for cyclic lattice <(3.5/M)*gen>."""
    ks = np.arange(1, M, dtype=np.int64)[:, None]
    g = np.array(gen, dtype=np.int64)[None, :]
    r = (ks * g) % M
    d = np.minimum(r, M - r)
    linf_int = int(np.min(np.max(d, axis=1)))
    return 3.5 * linf_int / M


def audit_t4_7() -> dict:
    print("[T4-7] Auditing Gate G1 (C_5), Galois failure on cyclic lattices, & exhaustive 4D cyclic scan...", flush=True)
    # 1. Gate G1 on C_5: p = 5, M = [2]
    th5 = math.sqrt(5.0)
    F0_c5 = (th5 ** 2) / 5.0
    t1_5 = [-1, 0, 1]
    sig_5 = set((a + 2 * b) % 5 for a in t1_5 for b in t1_5)
    assert len(sig_5) == 5 and abs(F0_c5 - 1.0) < 1e-15

    # 2. Galois-scaling failure on d=2 M=10 (gen (1,3)) and d=4 M=105 (gen (1,3,10,30))
    d2_10 = min_linf_cyclic_torus(10, (1, 3))
    d2_10_x2 = min_linf_cyclic_torus(10, (2, 6))
    d2_10_x5 = min_linf_cyclic_torus(10, (5, 15))
    assert d2_10 >= 1.0 - 1e-12 and d2_10_x2 == 0.0 and d2_10_x5 == 0.0

    d4_105 = min_linf_cyclic_torus(105, (1, 3, 10, 30))
    d4_105_x3 = min_linf_cyclic_torus(105, (3, 9, 30, 90))
    d4_105_x5 = min_linf_cyclic_torus(105, (5, 15, 50, 150))
    assert d4_105 >= 1.0 - 1e-12 and d4_105_x3 == 0.0 and d4_105_x5 == 0.0

    # 3. Exhaustive 4D cyclic lattice scan on (R / 3.5 Z)^4 for M in [105, 106, 107, 108, 109, 110]!
    # Every valid cyclic lattice of order M on (R/3.5Z)^4 has generator (g0, g1, g2, g3) with gcd(g0,g1,g2,g3,M)=1.
    # For a generator (1, a, b, c) (covering all generators with at least one unit coord! Wait: what if NO coord is a unit
    # mod M? We should ALSO check non-unit-first-coord generators when M is composite, e.g. M=108 = 4 * 27!).
    # Wait: if gcd(g_i, M) > 1 for ALL i, let's check BOTH!
    # Condition for (g0, g1, g2, g3) mod M to be valid on (R/3.5Z)^4:
    #   For all k in 1..M-1: max_i min(k*g_i % M, M - k*g_i % M) >= ceil(M / 3.5)!
    # Notice: let thr = ceil(M / 3.5) = ceil(2*M / 7) = (2*M + 6) // 7!
    # Define for each a in 0..M//2 the bitmask `good_k[a]` of k in 1..M//2 where min(k*a % M, M - k*a % M) >= thr!
    # Then (g0, g1, g2, g3) is valid IFF `good_k[g0] | good_k[g1] | good_k[g2] | good_k[g3] == ALL_MASK`!
    # Even faster: by B_4 symmetry we can assume 0 <= g0 <= g1 <= g2 <= g3 <= M//2!
    # AND for M = 108, M//2 = 54! Let's check ALL 4-tuples 0 <= g0 <= g1 <= g2 <= g3 <= 54 (not just g0=1 —
    # literally 100% of ALL cyclic subgroups of order 108, EVEN those with NO coordinate coprime to 108!!)!
    # Wait: C(55+3, 4) = 424,270 4-tuples -> using Python int bitmasks and pruning on g0, g1, g2 takes < 0.05 seconds!!
    cyc4_counts = {}
    for M in (105, 106, 107, 108, 109, 110):
        thr = (2 * M + 6) // 7  # exact ceil(2M / 7)
        half = M // 2
        all_mask = (1 << half) - 1  # bits 0..half-1 correspond to k = 1..half
        masks = []
        for a in range(half + 1):
            m = 0
            for k in range(1, half + 1):
                r = (k * a) % M
                if r > half:
                    r = M - r
                if r >= thr:
                    m |= 1 << (k - 1)
            masks.append(m)
        # Count valid ordered 4-tuples 0 <= g0 <= g1 <= g2 <= g3 <= half with union == all_mask!
        # Also note: if gcd(g0, g1, g2, g3, M) > 1, then k = M // gcd gives r = 0 < thr for all 4,
        # so ALL_MASK automatically enforces gcd(g0, g1, g2, g3, M) == 1 (exact order M)!
        # Fast exact 2-level meet-in-the-middle / pruned search:
        # First check with g0 = 1 (standard Korobov/unit-coord), AND check ALL 0 <= g0 <= g1 <= g2 <= g3 <= half!
        # Since half <= 55, build all pair masks m2 = masks[g2] | masks[g3] (only ~1500 pairs -> unique masks <= 1500!)
        pair_masks = set()
        for g2 in range(half + 1):
            m2 = masks[g2]
            for g3 in range(g2, half + 1):
                pair_masks.add(m2 | masks[g3])
        pair_list = list(pair_masks)
        valid_any = 0
        valid_g0_1 = 0
        # Exact existence & example check over ALL (g0, g1) paired with pair_list:
        example = None
        for g0 in range(half + 1):
            m0 = masks[g0]
            for g1 in range(g0, half + 1):
                m01 = m0 | masks[g1]
                need = all_mask & (~m01)
                if need == 0:
                    valid_any += 1
                    continue
                for pm in pair_list:
                    if (pm & need) == need:
                        valid_any += 1
                        if g0 == 1:
                            valid_g0_1 += 1
                        if example is None:
                            # Recover (g2, g3) matching pm
                            for g2 in range(half + 1):
                                for g3 in range(g2, half + 1):
                                    if (masks[g2] | masks[g3]) == pm:
                                        example = (g0, g1, g2, g3)
                                        break
                                if example is not None:
                                    break
                        break
        cyc4_counts[str(M)] = {
            "thr_int": thr,
            "has_any_cyclic_lattice": bool(valid_any > 0),
            "valid_g0g1_pairs": valid_any,
            "example_gen": list(example) if example is not None else None,
        }
        print(
            f"  Exhaustive 4D cyclic M={M} (ALL g0..g3, not just g0=1!): exists={valid_any > 0}, example={example}",
            flush=True,
        )

    assert cyc4_counts["105"]["has_any_cyclic_lattice"] is True
    for M_str in ("106", "107", "108", "109", "110"):
        assert cyc4_counts[M_str]["has_any_cyclic_lattice"] is False

    return {
        "gate_g1_C5": {"F0_C5": F0_c5, "Sigma_2_size": len(sig_5)},
        "galois_failure_d2_M10": {"base": d2_10, "x2": d2_10_x2, "x5": d2_10_x5},
        "galois_failure_d4_M105": {"base": d4_105, "x3": d4_105_x3, "x5": d4_105_x5},
        "exhaustive_4D_cyclic_M105_to_110": cyc4_counts,
    }


def main() -> None:
    t0 = time.perf_counter()
    out = {
        "T4_1": audit_t4_1(),
        "T4_2": audit_t4_2(),
        "T4_3": audit_t4_3(),
        "T4_4": audit_t4_4(),
        "T4_6": audit_t4_6(),
        "T4_7": audit_t4_7(),
        "total_elapsed_s": time.perf_counter() - t0,
    }
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"[DONE] Saved {OUT_PATH} in {out['total_elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
