#!/usr/bin/env python3
"""
Gen 4 Phase D Follow-Up Probes (`@oracle-coder`):
  - G4-D1(a): 2-Point Pole-Neutralized Mixtures M_mix(a, t1, t2) = a M_U(t1) + (1-a) M_U(t2)
              with a*t1 + (1-a)*t2 = c1 (cancelling weight-1 pole xi_0 identically, boosting all w>=2!)
              tested on Soundness Gate (C5^2, U_5, U_{8,2}) AND S5_lin, pk(6,2), pk(9,3),
              pk(10,3) d>=5, pk(11,3) d>=5, rand(12,4), rand(13,5)!
  - G4-D1(b): Fused Theorem S8(c) + Theorem G11(a) Schrijver Water-Filling on M_U(t) (t > c_1):
              For Schrijver X >= 0, p(xi) <= p(0) = theta'(G_U)/|U|, so
                1 = sum_xi lam_t(xi) p(xi) >= l0(t) p(0) - (sum_{xi in B_-(t)} (-lam_t(xi))) p(0)
                    + tau * (1 - (1 + |B_tau(t)|) p(0))  [for any tau >= 0]!
              Equivalently, exact Schrijver water-filling on M_U(t) (taking the k smallest
              eigenvalues lam_t_{(1)} <= ... <= lam_t_{(k)} at p=p(0)!) gives:
                theta'(G_U)/|U| <= 1 / max_{m} ( l0(t) + sum_{j=1}^m (lam_t_{(j)} - lam_t_{(m+1)}) + lam_t_{(m+1)} / p(0) )
              Wait: exact rearrangement of min_{0<=p<=p0, sum p = 1} sum lam_t(xi) p(xi) <= 1!
              Since 1/p0 = |U|/theta'(G_U) =: R (total mass budget of unit-height water-filling!),
              the EXACT Schrijver water-filling upper bound from M_U(t) is the unique R solving:
                l0(t) + sum_{j=1}^{floor(R)-1} lam_t_{(j)} + (R - floor(R)) * lam_t_{(floor(R))} == R
              (where lam_t_{(1)} <= lam_t_{(2)} <= ... are the non-zero coset eigenvalues of M_U(t),
              which CAN BE NEGATIVE!!). Then theta'(G_U) <= |U| / R!!
              Tested across t in [c_1, 0.85] on U_5, U_{8,2}, S5_lin, pk(6,2), pk(9,3), pk(10,3), rand(11,4), rand(12,4), rand(13,5)!
  - G4-D2:    Twisted blowups H subset C_7^c x K_q (varying bipartite graphs B_t, C_t across slices)
              to test Theorem W10.2(2) expansion boundary & twisted slice-incidence operators!
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1
sys.path.insert(0, str(Path(__file__).parent))
import probe_spectrum_g4 as sg4


THETA7 = lh.THETA_C7_EXACT
C1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def eval_fft_general(P: np.ndarray, weights_by_wt: Dict[int, float]) -> Tuple[float, np.ndarray]:
    """Evaluate all 7^k eigenvalues of Cayley M(u) = weights_by_wt[wt(u)] on E(G_U) U {0}."""
    r, k = P.shape
    G = sg4.get_tern_nz(k)
    Y = (-G.astype(np.int16) @ P.T.astype(np.int16)) % 7
    Y = np.where(Y > 3, Y - 7, Y)
    mask = np.all(np.abs(Y) <= 1, axis=1)
    G_ok, Y_ok = G[mask], Y[mask]
    wts = (np.sum(G_ok != 0, axis=1) + np.sum(Y_ok != 0, axis=1)).astype(np.int64)
    coords = tuple((G_ok[:, j] % 7) for j in range(k))
    arr = np.zeros((7,) * k, dtype=np.float64)
    arr[(0,) * k] = 1.0
    if len(wts) > 0:
        wvals = np.array([weights_by_wt[int(w)] for w in wts], dtype=np.float64)
        arr[coords] = wvals
    ev = np.fft.fftn(arr).real.ravel()
    return float(ev[0]), ev[1:]


def exact_schrijver_waterfill(l0: float, perp: np.ndarray, N: int, th_n: float) -> Tuple[float, int, float]:
    """
    EXACT fused Theorem S8(c) + Theorem G11(a) Schrijver water-filling bound on ANY symmetric
    Cayley dual M_U(t) (even when perp has NEGATIVE eigenvalues!):
      For Schrijver X >= 0, X >> 0, Tr(X)=1, X|_E=0, Fourier coeffs satisfy 0 <= p(xi) <= p(0) = 1/R
      where R = |U| / theta'(G_U) >= 1, and sum_xi p(xi) = 1.
      Since <M_U(t), X> = Tr(X) = 1 = sum_xi lam(xi) p(xi):
        R = sum_xi lam(xi) (R p(xi)) >= l0 + min_{0 <= q_i <= 1, sum q_i = R - 1} sum_{i>=1} lam_{(i)} q_i
          =: F(R) = l0 + sum_{j=0}^{m-1} lam_{(j)} + (R - 1 - m) * lam_{(m)},  where m = floor(R - 1).
      Note F(R) - R has derivative lam_{(m)} - 1 (which is < 0 for lam_{(m)} < 1 and >= 0 for lam_{(m)} >= 1!),
      so F(R) - R is STRICTLY DECREASING up to m_1 = #{lam_{(j)} < 1} and then INCREASING!
      WAIT: check! At R = 1, F(1) - 1 = l0 - 1 > 0 (assuming l0 > 1).
      As R increases, F(R) - R decreases until it crosses 0 at the UNIQUE root R* <= 1 + m_1!
      Wait: if F(1 + m_1) - (1 + m_1) > 0, then NO feasible R <= 1 + m_1 exists — wait: can R > 1 + m_1?
      Check: for R > 1 + m_1, F(R) - R INCREASES, so F(R) > R for ALL R >= 1 — impossible since theta' >= 1!
      (At R = |U|, sum all eigenvalues = |U| = R, so F(|U|) == |U| ALWAYS!)
      Therefore the SMALLEST root R* >= 1 where F(R*) == R* is an EXACT, RIGOROUS LOWER BOUND
      on R = |U| / theta'(G_U), i.e., theta'(G_U) <= |U| / R*!!
      Let's double check! Any feasible R must satisfy F(R) <= R!
      Since F(1) = l0 > 1 (so F(1) > 1), and F(R) - R is convex (piecewise linear with increasing slopes lam_{(m)} - 1),
      the set {R >= 1 : F(R) <= R} is a closed interval [R*, |U|], so R >= R* ALWAYS!!
    """
    # Only eigenvalues < 1 can decrease F(R) - R!
    neg_or_lt1 = perp[perp < 1.0]
    neg_or_lt1.sort()
    # Walk prefix sum of (lam_{(j)} - 1.0) starting from diff = l0 - 1.0 > 0
    diff = l0 - 1.0
    if diff <= 1e-14:
        return (float(N) / 1.0) / th_n, 0, float(np.min(perp))
    for j, lam_j in enumerate(neg_or_lt1):
        step = lam_j - 1.0  # < 0
        if diff + step <= 0.0:
            # Crossing occurs inside bin j: diff + frac * step = 0 => frac = -diff / step in [0, 1]
            frac = -diff / step
            R_star = 1.0 + j + frac
            ub = float(N) / R_star
            return ub / th_n, j + 1, float(lam_j)
        diff += step
    # Never crossed before all <1 eigenvalues exhausted => R* = N (impossible unless l0 huge)
    return 1.0 / th_n, len(neg_or_lt1), 1.0


def test_2pt_and_fused_wf(name: str, P: np.ndarray) -> Dict[str, Any]:
    r, k = P.shape
    n = r + k
    N = 7 ** k
    th_n = THETA7 ** n

    # 1. Baseline M_U(c_1)
    l0_c1, perp_c1 = eval_fft_general(P, {w: C1_7 ** w for w in range(1, n + 1)})
    lmin_c1 = float(np.min(perp_c1))
    nz_c1 = int(np.sum(perp_c1 < 1e-9))
    wf_c1_rat, wf_c1_m, _ = exact_schrijver_waterfill(l0_c1, perp_c1, N, th_n)

    # 2. 2-Point Pole-Neutralized Mixture: a*t1 + (1-a)*t2 = c1 (w=1 stays c1, w>=2 strictly boosted!)
    # Parameterize t2 in [0.0, c1), t1 in (c1, 1.5], a = (c1 - t2) / (t1 - t2) in (0, 1).
    # Effective weight at Hamming weight w: w_mix(w) = a * t1^w + (1 - a) * t2^w!
    best_mix_rat = (float(N) / l0_c1) / th_n if lmin_c1 >= -1e-9 else 1.0
    best_mix_params = None
    # Grid over t2 in {0.0, 0.2, 0.35, 0.45, 0.50} and bisect max PSD t1 > c1!
    for t2 in [0.0, 0.25, 0.40, 0.50]:
        if lmin_c1 < -1e-9:
            break
        # Check if slightly above c1 stays PSD (if nz_c1 > 0, test t1 = c1 + 0.05 directly too!)
        def mix_lmin_l0(t1: float) -> Tuple[float, float]:
            a = (C1_7 - t2) / (t1 - t2)
            wb = {w: a * (t1 ** w) + (1.0 - a) * (t2 ** w) for w in range(1, n + 1)}
            l0_m, perp_m = eval_fft_general(P, wb)
            return float(np.min(perp_m)), l0_m

        # Test if a small step stays PSD (even when nz_c1 > 0, curvature can push Z(W) eigenvalues POSITIVE!)
        lm_probe, l0_probe = mix_lmin_l0(C1_7 + 0.02)
        if lm_probe >= -1e-10:
            lo, hi = C1_7 + 0.02, 1.6
            while mix_lmin_l0(hi)[0] >= 0.0 and hi < 5.0:
                hi *= 1.5
            for _ in range(14):
                mid = 0.5 * (lo + hi)
                if mix_lmin_l0(mid)[0] >= 0.0:
                    lo = mid
                else:
                    hi = mid
            _, l0_best = mix_lmin_l0(lo)
            rat_m = (float(N) / l0_best) / th_n
            if rat_m < best_mix_rat - 1e-7:
                best_mix_rat = rat_m
                best_mix_params = {"t2": t2, "t1": round(lo, 6), "a": round((C1_7 - t2) / (lo - t2), 6)}

    # 3. Fused S8(c) + G11(a) Exact Schrijver Water-Filling on M_U(t) across t in [c1, 0.85]!
    best_fused_rat = wf_c1_rat
    best_fused_t = C1_7
    best_fused_m = wf_c1_m
    best_fused_lmin = lmin_c1
    for t_val in [0.57, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85]:
        l0_t, perp_t = eval_fft_general(P, {w: t_val ** w for w in range(1, n + 1)})
        rat_t, m_t, _ = exact_schrijver_waterfill(l0_t, perp_t, N, th_n)
        if rat_t < best_fused_rat - 1e-7:
            best_fused_rat = rat_t
            best_fused_t = t_val
            best_fused_m = m_t
            best_fused_lmin = float(np.min(perp_t))

    # Compare pure isotropic Super-Lovasz t* too
    sl = sg4.super_lovasz_fft_P(P, bisect_iters=14, assert_pure_kernel=False)

    return {
        "name": name, "n": n, "r": r, "k": k, "kappa": round(r / n, 4),
        "deg": sl["deg"], "n_zero_c1": nz_c1, "c_W": round(sl["c_W"], 5),
        "SuperLov_rat": sl["ratio"], "SuperLov_tstar": sl["t_star"],
        "Mix2pt_rat": best_mix_rat, "Mix2pt_params": best_mix_params,
        "WF_c1_rat": wf_c1_rat, "WF_c1_pc": wf_c1_rat ** (1.0 / n),
        "Fused_S8c_G11_rat": best_fused_rat, "Fused_pc": best_fused_rat ** (1.0 / n),
        "Fused_best_t": best_fused_t, "Fused_m_bins": best_fused_m, "Fused_lmin": round(best_fused_lmin, 4),
    }


def run_g4_d1() -> Dict[str, Any]:
    print("=== Probe G4-D1: 2-Point Pole-Neutralized Mixtures & Fused S8(c)+G11(a) Schrijver Water-Filling ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(4444)

    cases: List[Tuple[str, np.ndarray]] = [
        ("U_5 (5,1)", np.array([[2, 2, 3, 6]], dtype=np.int64)),
        ("U_{8,2} (8,2)", np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)),
        ("S5_lin (4,1)", np.array([[2, 3, 6]], dtype=np.int64)),
        ("U_(6,4) (6,2)", np.array([[5, 5, 4, 5], [1, 1, 3, 5]], dtype=np.int64)),
        ("(7,2) #39", np.array([[1, 3, 0, 3, 5], [2, 3, 2, 0, 3]], dtype=np.int64)),
    ]
    # Add 2 samples each of pk(9,3), pk(10,3) d>=5 (one with |Z|>0!), pk(11,3) d>=5, rand(11,4), rand(12,4), rand(13,5)
    for P in sg4.sample_3color_pk(3, 6, 2, rng, max_trials=4000):
        cases.append(("pk(9,3)", P))
    # Grab one pk(10,3) with |Z|==0 and one borderline with 1<=|Z|<=20!
    p10_z0, p10_zb = None, None
    for P in sg4.sample_3color_pk(3, 7, 25, rng, max_trials=5000, enforce_d5=True):
        rf = sg4.super_lovasz_fft_P(P, bisect_iters=1, assert_pure_kernel=True)
        if rf["n_zero"] == 0 and p10_z0 is None:
            p10_z0 = P
        elif 1 <= rf["n_zero"] <= 20 and p10_zb is None:
            p10_zb = P
        if p10_z0 is not None and p10_zb is not None:
            break
    if p10_z0 is not None: cases.append(("pk(10,3) Z=0", p10_z0))
    if p10_zb is not None: cases.append(("pk(10,3) Z>0", p10_zb))
    for P in sg4.sample_3color_pk(3, 8, 1, rng, max_trials=4000, enforce_d5=True):
        cases.append(("pk(11,3) d>=5", P))
    for label, r, k in [("rand(11,4)", 4, 7), ("rand(12,4)", 4, 8), ("rand(13,5)", 5, 8)]:
        P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
        cases.append((label, P))

    results = []
    for name, P in cases:
        res = test_2pt_and_fused_wf(name, P)
        results.append(res)
        print(
            f"  {name:14s} (kap={res['kappa']:.4f}, |Z|={res['n_zero_c1']:4d}): "
            f"SL={res['SuperLov_rat']:.5f} | 2ptMix={res['Mix2pt_rat']:.5f} | "
            f"WF(c1)={res['WF_c1_rat']:.5f} | Fused_S8c+G11={res['Fused_S8c_G11_rat']:.5f} "
            f"(pc={res['Fused_pc']:.4f} @ t={res['Fused_best_t']:.2f}, m={res['Fused_m_bins']})"
        )
    return {"cases": results, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G4-D2: Twisted Blowups H subset C_7^c x K_q & Twisted Slice Expansion
# =============================================================================

def solve_theta_clarabel(adj: np.ndarray) -> float:
    n = adj.shape[0]
    edges = np.argwhere(np.triu(adj, 1) > 0)
    if len(edges) == 0:
        return float(n)
    X = cp.Variable((n, n), PSD=True)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), [cp.trace(X) == 1.0, X[edges[:, 0], edges[:, 1]] == 0.0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value)


def random_d_reg_bipartite(q: int, d: int, rng: np.random.Generator) -> np.ndarray:
    """Guaranteed simple d-regular bipartite graph on q x q via random row/col perms of d-circulant."""
    B = np.zeros((q, q), dtype=np.int64)
    shifts = rng.choice(q, size=d, replace=False)
    for sh in shifts:
        for i in range(q):
            B[i, (i + int(sh)) % q] = 1
    pr = rng.permutation(q)
    pc = rng.permutation(q)
    return B[np.ix_(pr, pc)]


def run_g4_d2() -> Dict[str, Any]:
    print("\n=== Probe G4-D2: Twisted Blowups H subset C_7^c x K_q (d=2, 3, 4; q=4, 6) ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(7777)
    rows = []

    for q, d in [(4, 2), (4, 3), (6, 2), (6, 3), (6, 4)]:
        N = 7 * q
        # Compare:
        # 1. Exact direct product C_7^c x G_0 (all slice pairs use the SAME symmetric d-regular G_0!)
        # 2. Twisted blowup (each of the 7 +2 slice pairs and 7 +3 slice pairs uses an INDEPENDENT random d-reg bipartite B_t, C_t!)
        rats_twist = []
        s2_over_s1_list = []
        for trial in range(10):
            adj = np.zeros((N, N), dtype=np.int64)
            sv_rats = []
            for t in range(7):
                t2 = (t + 2) % 7
                t3 = (t + 3) % 7
                B2 = random_d_reg_bipartite(q, d, rng)
                B3 = random_d_reg_bipartite(q, d, rng)
                sv = np.linalg.svd(B2.astype(np.float64), compute_uv=False)
                sv_rats.append(float(sv[1] / sv[0]))
                adj[t * q : (t + 1) * q, t2 * q : (t2 + 1) * q] = B2
                adj[t2 * q : (t2 + 1) * q, t * q : (t + 1) * q] = B2.T
                adj[t * q : (t + 1) * q, t3 * q : (t3 + 1) * q] = B3
                adj[t3 * q : (t3 + 1) * q, t * q : (t + 1) * q] = B3.T
            th = solve_theta_clarabel(adj)
            rats_twist.append(N / (th * THETA7))
            s2_over_s1_list.append(float(np.mean(sv_rats)))

        rec = {
            "q": q, "d": d, "N": N,
            "twist_min": float(np.min(rats_twist)),
            "twist_med": float(np.median(rats_twist)),
            "twist_max": float(np.max(rats_twist)),
            "bip_s2_over_s1_mean": float(np.mean(s2_over_s1_list)),
            "caro_wei_dp_ub": min(1.0, (1.0 + d) / THETA7),
        }
        rows.append(rec)
        print(
            f"  Twisted C_7^c x_tw (q={q}, d={d}, N={N:2d}): "
            f"ratio=[{rec['twist_min']:.5f}, med={rec['twist_med']:.5f}, max={rec['twist_max']:.5f}] "
            f"(bip s2/s1={rec['bip_s2_over_s1_mean']:.4f}, CaroWei_DP={(1+d)/THETA7:.4f})"
        )
    return {"rows": rows, "elapsed_s": time.perf_counter() - t0}


def main() -> None:
    t0 = time.perf_counter()
    r_d1 = run_g4_d1()
    r_d2 = run_g4_d2()
    out = {"elapsed_s": time.perf_counter() - t0, "G4_D1": r_d1, "G4_D2": r_d2}
    out_path = Path(__file__).with_name("probe_phase_d_gen4_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Gen 4 Phase D results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
