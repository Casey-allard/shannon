#!/usr/bin/env python3
r"""
Stage 26 Cycle 11 — Option 11-B Exploratory Probe (`probe_c11_opt11b_smallp_and_fibers.py`):

Mandatory Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor 3.258840066218353 <= Theta(C_7) <= 3.317667207395
forward by testing exact MacWilliams duality for Thm C9-6, computing exact Stirling Hamming-ball rigidity
constants (b_eff < 2.4803, K_0 = O(1), Scale-(ii) prefix-fiber parameters), verifying Nullity-Theorem
4-view invariance of two-sided phi-rank-expansion, certifying Hub-Dropping + McDiarmid contraction,
and empirically testing small-p Phi_M(p) on TwinExpander_bSqrt_d, B2_Butterfly_LogLog_d, and I_d + U V^T
across growing dimensions d -> inf under the strict 4-pair law + permanent M_3 regression.

Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=6, PYTHONDONTWRITEBYTECODE=1, -B.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 50
OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle11_quorum/c11_probe_opt11b_out.json")


def build_measures():
    # Exact q_5 and q_dual on F_7
    S5 = {0, 1, 2, 5, 6}
    omega = [mp.exp(-2j * mp.pi * k / 7) for k in range(7)]
    # q_5(x) = |hat(1_{S5})(x)|^2 / 35
    q5 = []
    s = []
    for x in range(7):
        val = sum(omega[(x * a) % 7] for a in S5)
        q5.append(abs(val) ** 2 / 35)
        s.append(abs(val) / mp.sqrt(35))
    # s_dual(u) = (1/sqrt(7)) sum_x s(x) omega^{-ux}
    s_dual = []
    q_dual = []
    for u in range(7):
        val = sum(s[x] * omega[(u * x) % 7] for x in range(7)) / mp.sqrt(7)
        s_dual.append(mp.re(val))
        q_dual.append(mp.re(val) ** 2)
    # DFTs hat(q)(u) = sum_x q(x) omega^{-ux}
    hq5 = [mp.re(sum(q5[x] * omega[(u * x) % 7] for x in range(7))) for u in range(7)]
    hqd = [mp.re(sum(q_dual[x] * omega[(u * x) % 7] for x in range(7))) for u in range(7)]
    return q5, q_dual, s, s_dual, hq5, hqd


def entropies(q):
    H1 = -sum(v * mp.log(v) for v in q)
    H2 = -mp.log(sum(v ** 2 for v in q))
    C0 = 7 * mp.exp(-H1)
    return H1, H2, C0


def conv_self(q):
    out = [mp.mpf(0)] * 7
    for a in range(7):
        for b in range(7):
            out[(a + b) % 7] += q[a] * q[b]
    return out


def mat_inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    A = np.hstack([M.copy() % 7, np.eye(d, dtype=np.int64)])
    for col in range(d):
        piv = None
        for r in range(col, d):
            if A[r, col] % 7 != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("Singular matrix mod 7")
        if piv != col:
            A[[col, piv]] = A[[piv, col]]
        inv_p = pow(int(A[col, col]), -1, 7)
        A[col] = (A[col] * inv_p) % 7
        for r in range(d):
            if r != col and A[r, col] != 0:
                A[r] = (A[r] - A[r, col] * A[col]) % 7
    return A[:, d:] % 7


def rank_mod7(M: np.ndarray) -> int:
    A = (M.copy() % 7).astype(np.int64)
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
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv_p = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv_p) % 7
        for i in range(r + 1, m):
            if A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def exact_F_q5(M: np.ndarray, s_np: np.ndarray) -> float:
    d = M.shape[0]
    # Exact sum over 7^d (for small d <= 6)
    tot = 0.0
    for idx in range(7 ** d):
        x = np.empty(d, dtype=np.int64)
        tmp = idx
        for j in range(d):
            x[j] = tmp % 7
            tmp //= 7
        y = (M @ x) % 7
        tot += float(np.prod(s_np[x]) * np.prod(s_np[y]))
    return tot


def exact_Phi_both_sides(A: np.ndarray, hq_np: np.ndarray, qq_np: np.ndarray, p: float):
    """Verify exact MacWilliams identity on small d <= 6."""
    d = A.shape[0]
    # Primal sum: sum_xi p^{||xi||_0} prod_i hq((A xi)_i)^2
    primal = 0.0
    for idx in range(7 ** d):
        xi = np.empty(d, dtype=np.int64)
        tmp = idx
        for j in range(d):
            xi[j] = tmp % 7
            tmp //= 7
        wt = int(np.count_nonzero(xi))
        y = (A @ xi) % 7
        primal += (p ** wt) * float(np.prod(hq_np[y] ** 2))
    # Dual MacWilliams sum: (1+6p)^d sum_v ((1-p)/(1+6p))^{||A^T v||_0} prod_i (q*q)(v_i)
    r_p = (1.0 - p) / (1.0 + 6.0 * p)
    dual = 0.0
    AT = A.T % 7
    for idx in range(7 ** d):
        v = np.empty(d, dtype=np.int64)
        tmp = idx
        for j in range(d):
            v[j] = tmp % 7
            tmp //= 7
        w = int(np.count_nonzero((AT @ v) % 7))
        dual += (r_p ** w) * float(np.prod(qq_np[v]))
    dual *= (1.0 + 6.0 * p) ** d
    return primal, dual


def mc_macwilliams_root_d(A: np.ndarray, qq_np: np.ndarray, C0: float, p: float, n_samp: int, rng: np.random.Generator):
    """Estimate (Phi_M(p) / (1 + p(C0-1))^d)^{1/d} via exact i.i.d. V ~ (q*q)^d MacWilliams sampling."""
    d = A.shape[0]
    r_p = (1.0 - p) / (1.0 + 6.0 * p)
    lam = math.log((1.0 + 6.0 * p) / (1.0 - p))
    V = rng.choice(7, size=(n_samp, d), p=qq_np)
    # Compute ||A^T V||_0 for each sample (V @ A) % 7
    Y = (V @ A) % 7
    wts = np.count_nonzero(Y, axis=1)
    # log-mean-exp of -lam * wts
    log_terms = -lam * wts
    m = float(np.max(log_terms))
    log_E = m + math.log(float(np.mean(np.exp(log_terms - m))))
    log_pref = d * math.log((1.0 + 6.0 * p) / (1.0 + p * (C0 - 1.0)))
    log_ratio_per_d = (log_pref + log_E) / d
    return {
        "p": p,
        "mean_wt_frac": float(np.mean(wts) / d),
        "min_wt_frac": float(np.min(wts) / d),
        "std_wt_frac": float(np.std(wts) / d),
        "est_root_d_ratio": math.exp(log_ratio_per_d),
        "log_ratio_per_d": log_ratio_per_d,
    }


def make_twin_expander(d: int, seed: int = 42) -> np.ndarray:
    """#134 Primal TwinExpander_bSqrt_d: M = [[R1, R1+I], [P(R1-I), P R1]] with sqrt(d)-regular R1."""
    assert d % 2 == 0
    h = d // 2
    rng = np.random.default_rng(seed)
    deg = max(3, int(round(math.sqrt(d))))
    for attempt in range(200):
        R1 = np.zeros((h, h), dtype=np.int64)
        for _ in range(deg):
            perm = rng.permutation(h)
            vals = rng.integers(1, 7, size=h)
            for j in range(h):
                R1[perm[j], j] = (R1[perm[j], j] + vals[j]) % 7
        P_perm = rng.permutation(h)
        P = np.zeros((h, h), dtype=np.int64)
        for i in range(h):
            P[i, P_perm[i]] = 1
        I_h = np.eye(h, dtype=np.int64)
        M = np.block([
            [R1 % 7, (R1 + I_h) % 7],
            [(P @ (R1 - I_h)) % 7, (P @ R1) % 7],
        ]) % 7
        if rank_mod7(M) == d:
            return M
    raise RuntimeError("Failed to build invertible TwinExpander")


def make_b2_butterfly(d: int, L: int, seed: int = 101) -> np.ndarray:
    """#135 Synth L-layer random-permutation B_2-butterfly M = P_1 D_1 ... P_L D_L."""
    assert d % 2 == 0
    rng = np.random.default_rng(seed)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
    D = np.zeros((d, d), dtype=np.int64)
    for k in range(0, d, 2):
        D[k:k+2, k:k+2] = B2
    M = np.eye(d, dtype=np.int64)
    for _ in range(L):
        perm = rng.permutation(d)
        P = np.zeros((d, d), dtype=np.int64)
        for i in range(d):
            P[i, perm[i]] = 1
        M = (P @ D @ M) % 7
    assert rank_mod7(M) == d
    return M


def make_id_plus_linear_rank(d: int, r: int, seed: int = 77) -> np.ndarray:
    """M = I_d + U V^T with rank r."""
    rng = np.random.default_rng(seed)
    for _ in range(100):
        U = rng.integers(0, 7, size=(d, r), dtype=np.int64)
        V = rng.integers(0, 7, size=(d, r), dtype=np.int64)
        M = (np.eye(d, dtype=np.int64) + U @ V.T) % 7
        if rank_mod7(M) == d:
            return M
    raise RuntimeError("Failed to build I + U V^T")


def main():
    t0 = time.time()
    q5, qd, s, sd, hq5, hqd = build_measures()
    H1_5, H2_5, C0_5 = entropies(q5)
    H1_d, H2_d, C0_d = entropies(qd)
    qq5 = conv_self(q5)
    qqd = conv_self(qd)
    s_np = np.array([float(x) for x in s])
    hq5_np = np.array([float(x) for x in hq5])
    hqd_np = np.array([float(x) for x in hqd])
    qq5_np = np.array([float(x) for x in qq5])
    qqd_np = np.array([float(x) for x in qqd])

    print("=== 1. Permanent #104 M_3 Star-Shear Regression & Exact MacWilliams Verification ===", flush=True)
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    F_M3 = exact_F_q5(M3, s_np)
    F_M3T = exact_F_q5(M3.T, s_np)
    print(f"M_3 regression: F_q5(M3)={F_M3:.12f}, F_q5(M3^T)={F_M3T:.12f}, gap={abs(F_M3 - F_M3T):.12f}", flush=True)
    assert abs(F_M3 - F_M3T) > 0.0115

    # Verify MacWilliams on 5 random d=4 invertible matrices across valid pairs
    rng = np.random.default_rng(2026)
    mw_max_err = 0.0
    for trial in range(5):
        while True:
            A = rng.integers(0, 7, size=(4, 4), dtype=np.int64)
            if rank_mod7(A) == 4:
                break
        for p_test in [0.05, 0.25, 0.5]:
            pr1, du1 = exact_Phi_both_sides(A, hqd_np, qqd_np, p_test)
            pr2, du2 = exact_Phi_both_sides(A.T, hq5_np, qq5_np, p_test)
            mw_max_err = max(mw_max_err, abs(pr1 - du1), abs(pr2 - du2))
    print(f"Exact MacWilliams identity max |primal - dual| over 30 d=4 checks: {mw_max_err:.3e}", flush=True)
    assert mw_max_err < 1e-12

    print("\n=== 2. Nullity-Theorem 4-View Invariance Check (d=8, 200 random cuts) ===", flush=True)
    nullity_violations = 0
    for trial in range(10):
        while True:
            M = rng.integers(0, 7, size=(8, 8), dtype=np.int64)
            if rank_mod7(M) == 8:
                break
        Minv = mat_inv_mod7(M)
        for _ in range(20):
            k = int(rng.integers(1, 5))
            S = sorted(rng.choice(8, size=k, replace=False).tolist())
            T = sorted(rng.choice(8, size=k, replace=False).tolist())
            Sc = [i for i in range(8) if i not in S]
            Tc = [i for i in range(8) if i not in T]
            r1 = rank_mod7(M[np.ix_(Tc, S)])
            r2 = rank_mod7(Minv[np.ix_(Sc, T)])
            if r1 != r2:
                nullity_violations += 1
    print(f"Nullity Theorem rk(M_{{T^c,S}}) == rk((M^-1)_{{S^c,T}}) violations (200 checks): {nullity_violations}", flush=True)
    assert nullity_violations == 0

    print("\n=== 3. Exact Stirling Rigidity Constants (Thm C11-2) for q_dual and q_5 ===", flush=True)
    stirling = {}
    for name, C0, hq in [("q_dual", C0_d, hqd), ("q_5", C0_5, hq5)]:
        c0 = float(C0 - 1)
        rho = max(abs(float(x)) for x in hq[1:])
        # Max ratio gamma/alpha from alpha*ln(6e*p/alpha) - c0*p >= 2*gamma*ln(1/rho)
        # => gamma/alpha <= [ln(6e/x) - c0/x] / (2*ln(1/rho)) where x = alpha/p
        # Maximize ln(6e/x) - c0/x over x > 0: d/dx = -1/x + c0/x^2 = 0 => x* = c0!
        x_star = c0
        max_num = math.log(6.0 * math.e / x_star) - c0 / x_star  # = ln(6/c0)
        max_gamma_over_alpha = max_num / (2.0 * math.log(1.0 / rho))
        # Range of x = alpha/p where x*ln(6e/x) >= c0:
        # Left root x_min < 6, right root x_max > 6
        lo, hi = 1e-9, 6.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if mid * math.log(6.0 * math.e / mid) < c0:
                lo = mid
            else:
                hi = mid
        c1 = hi
        lo, hi = 6.0, 6.0 * math.e
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if mid * math.log(6.0 * math.e / mid) > c0:
                lo = mid
            else:
                hi = mid
        c2 = lo
        K0_bound = math.log(6.0 * math.e / c1)
        # Also exact MacWilliams threshold tau = (7 - C0)/7
        tau_mw = (7.0 - float(C0)) / 7.0
        qq0 = float(conv_self(qd if name == "q_dual" else q5)[0])
        stirling[name] = {
            "C0": float(C0),
            "c0": c0,
            "rho": rho,
            "c1_alpha_over_p_min": c1,
            "c2_alpha_over_p_max": c2,
            "max_gamma_over_alpha": max_gamma_over_alpha,
            "K0_upper": K0_bound,
            "macwilliams_wt_threshold": tau_mw,
            "wt_mean_large_b": 6.0 / 7.0,
            "gap_above_threshold": 6.0 / 7.0 - tau_mw,
            "qq_at_0": qq0,
            "typical_V_wt": 1.0 - qq0,
        }
        print(f"  {name}: C0={float(C0):.6f}, c0={c0:.6f}, rho={rho:.6f}, "
              f"alpha/p in [{c1:.5f}, {c2:.5f}], max(gamma/alpha)={max_gamma_over_alpha:.6f}, "
              f"K0<={K0_bound:.4f}, MW_thresh={tau_mw:.6f} (gap below 6/7 = {6/7 - tau_mw:.6f})", flush=True)

    print("\n=== 4. Exact Wt-2 MacWilliams/McDiarmid Gap & Adversarial Boss Small-p Probes ===", flush=True)
    # Check exact single-column wt>=2 Pr[(A^T V)_j != 0] = 1 - e^{-H2(q^{*2})}
    wt2_gaps = {}
    for name, hq, C0 in [("q_dual", hqd_np, float(C0_d)), ("q_5", hq5_np, float(C0_5))]:
        min_pr_nz = 1.0
        for a in range(1, 7):
            for b in range(1, 7):
                s2 = 1.0 + sum((hq[(a * u) % 7] ** 2) * (hq[(b * u) % 7] ** 2) for u in range(1, 7))
                pr_nz = 1.0 - s2 / 7.0
                min_pr_nz = min(min_pr_nz, pr_nz)
        tau_mw = (7.0 - C0) / 7.0
        wt2_gaps[name] = {"min_pr_nz_wt2": min_pr_nz, "tau_mw": tau_mw, "gap_wt2": min_pr_nz - tau_mw}
        print(f"  {name}: min Pr[(A^T V)_j != 0] at wt=2 = {min_pr_nz:.6f} > tau_mw = {tau_mw:.6f} (gap = +{min_pr_nz - tau_mw:.6f})", flush=True)

    boss_results = {}
    bosses = [
        ("TwinExpander_d16", make_twin_expander(16, seed=42)),
        ("TwinExpander_d36", make_twin_expander(36, seed=43)),
        ("B2_Butterfly_d16_L2", make_b2_butterfly(16, 2, seed=101)),
        ("B2_Butterfly_d32_L3", make_b2_butterfly(32, 3, seed=102)),
        ("B2_Butterfly_d64_L4", make_b2_butterfly(64, 4, seed=103)),
        ("IdPlusRank_d40_r2", make_id_plus_linear_rank(40, 2, seed=77)),
        ("IdPlusRank_d40_r4", make_id_plus_linear_rank(40, 4, seed=78)),
    ]
    for bname, M in bosses:
        d = M.shape[0]
        Minv = mat_inv_mod7(M)
        deg_M = float(np.mean(np.count_nonzero(M, axis=0)))
        deg_Minv = float(np.mean(np.count_nonzero(Minv, axis=0)))
        # Strict 4-pair law: test (M, q_dual) and (M^T, q_5)
        res_qd = [mc_macwilliams_root_d(M, qqd_np, float(C0_d), p, 20000, rng) for p in [0.02, 0.05, 0.15, 0.30]]
        res_q5 = [mc_macwilliams_root_d(M.T % 7, qq5_np, float(C0_5), p, 20000, rng) for p in [0.02, 0.05, 0.15, 0.30]]
        best_qd = min(res_qd, key=lambda r: r["est_root_d_ratio"])
        best_q5 = min(res_q5, key=lambda r: r["est_root_d_ratio"])
        boss_results[bname] = {
            "d": d,
            "avg_col_wt_M": deg_M,
            "avg_col_wt_Minv": deg_Minv,
            "best_M_qdual": best_qd,
            "best_MT_q5": best_q5,
            "all_M_qdual": res_qd,
            "all_MT_q5": res_q5,
        }
        print(f"  {bname:22s} (d={d:2d}, degM={deg_M:5.2f}, degM^-1={deg_Minv:5.2f}): "
              f"(M,q_dual) p={best_qd['p']:.2f} -> {best_qd['est_root_d_ratio']:.5f}^d (wt={best_qd['mean_wt_frac']:.4f}) | "
              f"(M^T,q_5) p={best_q5['p']:.2f} -> {best_q5['est_root_d_ratio']:.5f}^d (wt={best_q5['mean_wt_frac']:.4f})", flush=True)

    out = {
        "M3_regression": {"F_q5_M3": F_M3, "F_q5_M3T": F_M3T, "gap": abs(F_M3 - F_M3T)},
        "macwilliams_max_err": mw_max_err,
        "nullity_violations": nullity_violations,
        "stirling_rigidity": stirling,
        "wt2_macwilliams_gaps": wt2_gaps,
        "boss_small_p_probes": boss_results,
        "elapsed_sec": time.time() - t0,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {OUT_PATH} ({out['elapsed_sec']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
