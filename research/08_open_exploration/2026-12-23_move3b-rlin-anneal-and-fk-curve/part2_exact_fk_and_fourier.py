#!/usr/bin/env python3
"""Move 3b Part 2: Exact 2^n subset-averaged monotone curve f_p(k), S_n-averaged bounds,
and exact k_3(xi) = 1 Fourier marginal identity on P_n.

Computes on n3_base, n6_K, n6_Kstar, n9_sa_best, n12_A, n12_B, n12_D153, n12_sa_best,
plus exact P_2 and P_3 non-crystal min_R_lin extreme points from Move 3a:
  1. Exact f_p(k) = average_{ |S|=k, i not in S } (1 - E_q[C_{i|S}]) for k=0..n-1,
     verifying exact monotonicity f_p(0) >= f_p(1) >= ... >= f_p(n-1) >= 0.
  2. Exact S_n-averaged R_lin, R_2, R_conv, R_phi, rho_bar, w_eff = mean(f_p)/f_p(0).
  3. Exact k_3(xi)=1 Fourier identity for E_q[alpha_i] on all crystals and P_2/P_3!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[2]

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VARTHETA = 7.0 / (1.0 + 2.0 * U1)
LN_INV_U1 = math.log(1.0 / U1)
LN2 = math.log(2.0)
LN3 = math.log(3.0)
SLOPE_RIGHT = 2.0 * LN2
SLOPE_LEFT = 6.0 * math.log(1.5)
RHO_CRIT = LN_INV_U1 / SLOPE_RIGHT

LAM0 = 7.0 / VARTHETA  # 1 + 2 * u1 = 2.109916264437976
# Exact eigenvalue ratios lambda_xi(W_{u1}) / lambda_0(W_{u1})
LAM_RATIO = {
    0: 1.0,
    1: (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / LAM0,
    6: (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / LAM0,
    2: (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / LAM0,
    5: (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / LAM0,
    3: 0.0,
    4: 0.0,
}


def enum_SK(K: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    K = (K % 7).astype(np.int64)
    r, n = K.shape
    n1 = n // 2
    n2 = n - n1
    left: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for d1 in itertools.product((-1, 0, 1), repeat=n1):
        dv = np.array(d1, dtype=np.int64)
        left[tuple(int(v) % 7 for v in (K[:, :n1] @ dv))].append(d1)
    left_a = {s: np.array(v, dtype=np.int8) for s, v in left.items()}
    right: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for d2 in itertools.product((-1, 0, 1), repeat=n2):
        dv = np.array(d2, dtype=np.int64)
        right[tuple(int(v) % 7 for v in (K[:, n1:] @ dv))].append(d2)
    chunks = []
    for s2, d2l in right.items():
        need = tuple((-x) % 7 for x in s2)
        d1a = left_a.get(need)
        if d1a is not None:
            d2a = np.array(d2l, dtype=np.int8)
            m1, m2 = d1a.shape[0], d2a.shape[0]
            chunks.append(np.hstack([np.repeat(d1a, m2, axis=0), np.tile(d2a, (m1, 1))]))
    pts = np.vstack(chunks)
    wt = np.count_nonzero(pts, axis=1)
    w = np.power(U1, wt.astype(np.float64))
    Z = float(w.sum())
    exp_Z = (7.0 ** (n - r)) / (VARTHETA ** n)
    assert abs(Z - exp_Z) < 1e-9 * max(1.0, exp_Z)
    return pts, w / Z


def exact_fk_crystal(pts: np.ndarray, probs: np.ndarray) -> dict:
    """Exact 2^n subset recursion computing f_p(k) and S_n-averaged R_lin, R_2, R_conv, R_phi."""
    n_pts, n = pts.shape
    ea = float(np.dot(probs, np.count_nonzero(pts, axis=1)))
    t_tot = ea * LN_INV_U1

    # Encode each coordinate symbol in {0, 1, 2} = {-1, 0, +1}
    sym_mat = (pts.astype(np.int64) + 1)  # (n_pts, n)
    # Precompute powers of 3 for fast integer hashing of subset prefixes
    pow3 = (3 ** np.arange(n, dtype=np.int64))

    f_sum = np.zeros(n, dtype=np.float64)
    r2_sum = np.zeros(n, dtype=np.float64)
    cv_sum = np.zeros(n, dtype=np.float64)
    phi_sum = np.zeros(n, dtype=np.float64)
    cnt_k = np.zeros(n, dtype=np.int64)

    # Iterative DFS over subsets S using a compact integer group_id array
    # At depth k, compute for EVERY i not in S the exact conditional stats!
    def dfs(start_idx: int, k: int, g_ids: np.ndarray, n_g: int) -> None:
        # Compute stats for all i in [0..n-1] not in current subset
        if k < n:
            # We only evaluate i in [0..n-1] \ S; track via bitmask passed down
            pass

    def dfs_mask(start_idx: int, k: int, mask: int, g_ids: np.ndarray) -> None:
        # Evaluate every coordinate i not in mask
        # Use compact 1D bincount over (g_id * 3 + sym_i)
        # First compute parent-group mass gm once! (wait: g_ids are contiguous 0..n_g-1)
        n_g = int(g_ids.max()) + 1 if g_ids.size > 0 else 0
        # Actually group sizes can grow up to n_pts; use compact unique on (g_id*3+sym) only when large
        g_base = g_ids * 3
        for i in range(n):
            if (mask >> i) & 1:
                continue
            keys = g_base + sym_mat[:, i]
            # Vectorized bincount on contiguous 3*n_g
            joint = np.bincount(keys, weights=probs, minlength=n_g * 3).reshape(n_g, 3)
            gm = joint.sum(axis=1)
            act = gm > 0.0
            jm = joint[act]
            gma = gm[act]
            p3 = jm / gma[:, None]
            c_i = np.sum(p3 * p3, axis=1)
            e_ci = float(np.dot(gma, c_i))

            f_sum[k] += 1.0 - e_ci
            r2_sum[k] += float(np.dot(gma, -np.log(c_i)))
            cv_sum[k] += float(np.dot(gma, np.maximum(SLOPE_RIGHT * (1.0 - c_i), LN3 - SLOPE_LEFT * (c_i - 1.0 / 3.0))))
            # Exact phi3
            phi_v = np.empty_like(c_i)
            hi = c_i >= 0.5
            if np.any(hi):
                p_hi = 0.5 * (1.0 + np.sqrt(np.maximum(0.0, 2.0 * c_i[hi] - 1.0)))
                hp = np.zeros_like(p_hi)
                m1 = (p_hi > 0.0) & (p_hi < 1.0)
                pm = p_hi[m1]
                hp[m1] = -(pm * np.log(pm) + (1.0 - pm) * np.log(1.0 - pm))
                phi_v[hi] = hp
            lo = ~hi
            if np.any(lo):
                a_lo = (2.0 + np.sqrt(np.maximum(0.0, 6.0 * c_i[lo] - 2.0))) / 6.0
                b_lo = np.maximum(0.0, 1.0 - 2.0 * a_lo)
                hl = np.zeros_like(a_lo)
                ma = a_lo > 0.0
                hl[ma] -= 2.0 * a_lo[ma] * np.log(a_lo[ma])
                mb = b_lo > 0.0
                hl[mb] -= b_lo[mb] * np.log(b_lo[mb])
                phi_v[lo] = hl
            phi_sum[k] += float(np.dot(gma, phi_v))
            cnt_k[k] += 1

        # Recurse adding one new coordinate j >= start_idx (if already at n_g == n_pts,
        # all prefixes are singletons: C_{i|S} = 1, 1-C = 0, -ln C = 0, phi3 = 0 identically!)
        if n_g == n_pts:
            # Remaining descendants of this node contribute exact 0 to all sums!
            # Still add exact binomial counts to cnt_k
            rem = n - start_idx
            for d_add in range(1, rem + 1):
                kk = k + d_add
                if kk < n:
                    # Number of (S', i) with S' extending S by d_add coords from rem and i not in S'
                    cnt_k[kk] += math.comb(rem, d_add) * (n - kk)
            return

        for j in range(start_idx, n):
            keys_j = g_base + sym_mat[:, j]
            _, new_g = np.unique(keys_j, return_inverse=True)
            dfs_mask(j + 1, k + 1, mask | (1 << j), new_g)

    dfs_mask(0, 0, 0, np.zeros(n_pts, dtype=np.int64))

    # Verify exact binomial counts
    for k in range(n):
        assert cnt_k[k] == math.comb(n - 1, k) * n, f"Count mismatch at k={k}: {cnt_k[k]}"

    f_k = f_sum / cnt_k
    r2_k = r2_sum / cnt_k
    cv_k = cv_sum / cnt_k
    phi_k = phi_sum / cnt_k

    # Verify exact monotonicity f_p(0) >= f_p(1) >= ... >= f_p(n-1) >= 0
    max_mono_viol = float(max(0.0, *(f_k[k + 1] - f_k[k] for k in range(n - 1))))
    assert max_mono_viol < 1e-12, f"Non-monotone f_p(k): viol={max_mono_viol:.3e}"

    sum_f = float(np.sum(f_k))
    R_lin_avg = SLOPE_RIGHT * sum_f - t_tot
    R_2_avg = float(np.sum(r2_k)) - t_tot
    R_conv_avg = float(np.sum(cv_k)) - t_tot
    R_phi_avg = float(np.sum(phi_k)) - t_tot
    rho_avg = sum_f / ea
    w_eff = float(np.mean(f_k) / f_k[0]) if f_k[0] > 0 else 0.0

    # Check exact k=0 marginal formula: f_p(0) == (1/n) * sum_i (2*alpha_i - 1.5*alpha_i^2)
    alphas = np.array([float(np.dot(probs, (pts[:, i] != 0).astype(np.float64))) for i in range(n)])
    f0_formula = float(np.mean(2.0 * alphas - 1.5 * alphas * alphas))
    f0_err = abs(float(f_k[0]) - f0_formula)
    assert f0_err < 1e-12, f"f(0) formula err: {f0_err:.3e}"

    return {
        "n": n,
        "S_size": n_pts,
        "E_a": ea,
        "f_k": f_k.tolist(),
        "f_k_norm": (f_k / f_k[0]).tolist() if f_k[0] > 0 else f_k.tolist(),
        "max_mono_viol": max_mono_viol,
        "f0_formula_err": f0_err,
        "w_eff": w_eff,
        "sum_f_avg": sum_f,
        "rho_avg": rho_avg,
        "R_lin_avg": R_lin_avg,
        "R_2_avg": R_2_avg,
        "R_conv_avg": R_conv_avg,
        "R_phi_avg": R_phi_avg,
    }


def verify_k3_eq_1_identity_crystal(K: np.ndarray, pts: np.ndarray, probs: np.ndarray) -> dict:
    """Verify exact k_3(xi) = 1 Fourier marginal identity on crystal p = Unif(K^perp)."""
    K = (K % 7).astype(np.int64)
    r, n = K.shape
    base_alpha = (2.0 * U1) / (1.0 + 2.0 * U1)
    inv_lam0 = 1.0 / (1.0 + 2.0 * U1)

    # All codewords in row(K)
    C = np.array([c for c in itertools.product(range(7), repeat=r)], dtype=np.int64)
    row_space = (C @ K) % 7  # (7^r, n)

    # Empirical E_q[alpha_i]
    emp_alpha = np.array([float(np.dot(probs, (pts[:, i] != 0).astype(np.float64))) for i in range(n)])
    # Theoretical Fourier formula
    theo_alpha = np.full(n, base_alpha, dtype=np.float64)
    k3_counts = np.zeros(n, dtype=np.int64)
    is_3 = (row_space == 3) | (row_space == 4)
    n_3 = is_3.sum(axis=1)
    k3_eq_1_rows = row_space[n_3 == 1]
    for xi in k3_eq_1_rows:
        pos_3 = int(np.nonzero((xi == 3) | (xi == 4))[0][0])
        k3_counts[pos_3] += 1
        prod = 1.0
        for j in range(n):
            if j != pos_3:
                prod *= LAM_RATIO[int(xi[j])]
        theo_alpha[pos_3] -= inv_lam0 * prod

    max_err = float(np.max(np.abs(emp_alpha - theo_alpha)))
    assert max_err < 1e-12, f"k3=1 identity mismatch: {max_err:.3e}"
    return {
        "base_alpha": base_alpha,
        "max_err": max_err,
        "emp_alpha_min": float(emp_alpha.min()),
        "emp_alpha_max": float(emp_alpha.max()),
        "emp_alpha_mean": float(emp_alpha.mean()),
        "k3_eq_1_total": int(len(k3_eq_1_rows)),
        "k3_counts_per_coord": k3_counts.tolist(),
    }


def verify_k3_eq_1_identity_general_pn(p: np.ndarray, n: int) -> dict:
    """Verify exact k_3(xi) = 1 Fourier marginal identity on arbitrary non-crystal p in P_n (n <= 3)."""
    p = np.maximum(0.0, p)
    p /= p.sum()
    base_alpha = (2.0 * U1) / (1.0 + 2.0 * U1)
    inv_lam0 = 1.0 / (1.0 + 2.0 * U1)
    coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
    # Compute exact pair law weights for alpha_i
    W1 = np.eye(7)
    for i in range(7):
        W1[i, (i + 1) % 7] = W1[i, (i - 1) % 7] = U1
    Wn = W1
    for _ in range(n - 1):
        Wn = np.kron(Wn, W1)
    # E_q[alpha_i] = 1 - vt^n * <p, (I_i otimes W_{-i}) p>
    emp_alpha = np.zeros(n, dtype=np.float64)
    for i in range(n):
        M = np.array([[1.0]])
        for j in range(n):
            M = np.kron(M, np.eye(7) if j == i else W1)
        emp_alpha[i] = 1.0 - (VARTHETA ** n) * float(p @ (M @ p))

    # Fourier formula over xi with k_3(xi) = 1
    theo_alpha = np.full(n, base_alpha, dtype=np.float64)
    for xi in itertools.product(range(7), repeat=n):
        cnt3 = sum(1 for x in xi if x in (3, 4))
        if cnt3 != 1:
            continue
        pos3 = next(j for j, x in enumerate(xi) if x in (3, 4))
        angles = 2.0 * math.pi * (coords @ np.array(xi, dtype=np.int64)) / 7.0
        p_hat_sq = float(np.dot(p, np.cos(angles)) ** 2 + np.dot(p, np.sin(angles)) ** 2)
        if p_hat_sq < 1e-24:
            continue
        prod = 1.0
        for j in range(n):
            if j != pos3:
                prod *= LAM_RATIO[xi[j]]
        theo_alpha[pos3] -= inv_lam0 * prod * p_hat_sq

    max_err = float(np.max(np.abs(emp_alpha - theo_alpha)))
    assert max_err < 1e-8, f"General P_{n} k3=1 identity mismatch: {max_err:.3e}"
    return {"n": n, "max_err": max_err, "emp_alpha": emp_alpha.tolist(), "theo_alpha": theo_alpha.tolist()}


def main() -> None:
    t0 = time.perf_counter()

    # Load Part 1 SA winners and Move 3a P_2/P_3 extreme points
    p1 = json.loads((OUT_DIR / "results_part1.json").read_text(encoding="utf-8"))
    m3a_p2 = json.loads((REPO_ROOT / "research/08_open_exploration/2026-12-23_move3a-rconvj-stress-and-dual/results_probe2.json").read_text(encoding="utf-8"))

    K_3 = np.array([[1, 2, 3]], dtype=np.int64)
    K_6K = np.array([[1, 1, 2, 4, 6, 4], [5, 3, 2, 1, 5, 6]], dtype=np.int64)
    K_6Ks = np.array([[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]], dtype=np.int64)
    K_9_sa = np.array(p1["sa_n9_min_R_lin"]["K"], dtype=np.int64)
    K_12A = np.array([
        [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
    ], dtype=np.int64)
    K_12B = K_12A.copy()
    K_12B[3, 7] = 5
    K_D153 = np.array(p1["d153_audit"]["K_D153"], dtype=np.int64)
    K_12_sa = np.array(p1["sa_n12_min_R_lin"]["K"], dtype=np.int64)

    print("=== 1. Exact 2^n Subset-Averaged f_p(k) Curve & S_n-Averaged Bounds ===", flush=True)
    fk_results = {}
    k3_results = {}

    for name, K in [
        ("n3_base", K_3),
        ("n6_K", K_6K),
        ("n6_Kstar", K_6Ks),
        ("n9_sa_best", K_9_sa),
        ("n12_A", K_12A),
        ("n12_B", K_12B),
        ("n12_D153", K_D153),
        ("n12_sa_best", K_12_sa),
    ]:
        ts = time.perf_counter()
        pts, pr = enum_SK(K)
        fk = exact_fk_crystal(pts, pr)
        k3 = verify_k3_eq_1_identity_crystal(K, pts, pr)
        fk["elapsed_sec"] = time.perf_counter() - ts
        fk_results[name] = fk
        k3_results[name] = k3
        print(
            f"  [{name:11s}] n={fk['n']:2d} |S|={fk['S_size']:3d} w_eff={fk['w_eff']:.4f} "
            f"rho_avg={fk['rho_avg']:.5f} R_lin_avg={fk['R_lin_avg']:+.5f} R_2_avg={fk['R_2_avg']:+.5f} "
            f"R_conv_avg={fk['R_conv_avg']:+.5f} R_phi_avg={fk['R_phi_avg']:+.5f} "
            f"k3_err={k3['max_err']:.1e} ({fk['elapsed_sec']:.2f}s)",
            flush=True,
        )

    # Also verify k_3(xi) = 1 Fourier identity on non-crystal P_2 and P_3 extreme points!
    print("\n=== 2. General Non-Crystal P_2 & P_3 k_3(xi)=1 Identity Check ===", flush=True)
    gen_k3 = {}
    for n_str in ("2", "3"):
        n = int(n_str)
        p_vec = np.array(m3a_p2["lp_and_fw_Pn"][n_str]["worst_p_R_lin"], dtype=np.float64)
        res = verify_k3_eq_1_identity_general_pn(p_vec, n)
        gen_k3[n_str] = res
        print(f"  [non-crystal P_{n}] k3_err={res['max_err']:.2e} alpha_range=[{min(res['emp_alpha']):.5f}, {max(res['emp_alpha']):.5f}] <= {2*U1/(1+2*U1):.5f}", flush=True)

    payload = {
        "schema": "move3b_part2_fk_and_fourier/1",
        "constants": {"U1": U1, "VARTHETA": VARTHETA, "LN_INV_U1": LN_INV_U1, "SLOPE_RIGHT": SLOPE_RIGHT, "RHO_CRIT": RHO_CRIT, "BASE_ALPHA": 2.0 * U1 / (1.0 + 2.0 * U1)},
        "fk_curves": fk_results,
        "k3_eq_1_crystals": k3_results,
        "k3_eq_1_noncrystal_Pn": gen_k3,
        "summary": {
            "all_monotone": all(v["max_mono_viol"] < 1e-12 for v in fk_results.values()),
            "all_k3_identities_exact": all(v["max_err"] < 1e-12 for v in k3_results.values()) and all(v["max_err"] < 1e-8 for v in gen_k3.values()),
            "min_R_lin_avg": min(v["R_lin_avg"] for v in fk_results.values()),
            "min_R_2_avg": min(v["R_2_avg"] for v in fk_results.values()),
            "min_rho_avg": min(v["rho_avg"] for v in fk_results.values()),
            "elapsed_sec": time.perf_counter() - t0,
        },
    }
    out_path = OUT_DIR / "results_part2.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\n[Part 2] all_mono={payload['summary']['all_monotone']} all_k3={payload['summary']['all_k3_identities_exact']} min_rho_avg={payload['summary']['min_rho_avg']:.5f} elapsed={payload['summary']['elapsed_sec']:.2f}s", flush=True)
    print(f"[Part 2] wrote {out_path}")


if __name__ == "__main__":
    main()
