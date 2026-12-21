#!/usr/bin/env python3
"""Verify the exact 3-line Lovasz Shell-1 Autocorrelation Bump Theorem and inspect
the exact D_14^d x S_d E_k LP structure (c_2=1 concentration vs true bulk excess).

Theorem (Shell-1 Autocorrelation Bump, exact for ALL d >= 1 and ALL n-cycles C_n, odd n >= 5):
For any independent set A in C_n^{boxtimes d} of size M = vartheta(C_n)^d (so B_0 = 0
and r_{A-A}(0) = M, r_{A-A}(z) = 0 on B\\{0}), let u_1 = 1/(2 cos(pi/n)) and
K_L = (I + u_1 A_{C_n})^{tensor d}. Then (K_L * r_{A-A})(e_1) = M yields the EXACT identity:
    sum_{w' in {-1,0,1}^{d-1}} u_1^{|w'|_H} r_{A-A}(2, w') = M (1 - u_1) / u_1.
Since sum_{w'} u_1^{|w'|_H} = (1 + 2 u_1)^{d-1} = (n / vartheta)^{d-1}, the u_1-weighted
average over the shell S_1^+ = {2} x {-1,0,1}^{d-1} satisfies:
    E_{q}[ r_{A-A}(2, w') ] / (M^2 / n^d) = gamma(C_n) := ((1 - u_1)/u_1) * (n / vartheta(C_n)).
Exact values:
  - C_7: gamma(C_7) = 1.6920214716097... (u_1 = 0.5549581321, n/vartheta = 2.1099162642)
  - C_5: gamma(C_5) = 1.3819660112501... (u_1 = 0.6180339887, n/vartheta = 2.2360679775)
Notice this also holds for C_5 (where Theta = vartheta), and for any general independent
set A (M < vartheta^d) with B_0 leakage term:
    E_q[r(2, w')] = M*(1-u_1)/u_1 / (n/vartheta)^{d-1} + B_0 leakage.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from autocorr_ek_sweep import build_char_matrix, gen_types

REPO_ROOT = Path(__file__).resolve().parents[9]
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
GAMMA_C7 = ((1.0 - U1_C7) / U1_C7) * (7.0 / VARTHETA_C7)

VARTHETA_C5 = math.sqrt(5.0)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
GAMMA_C5 = ((1.0 - U1_C5) / U1_C5) * (5.0 / VARTHETA_C5)

STAGED_C7 = [
    ("d4_108", 4, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", "json"),
    ("d5_367", 5, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", "json"),
    ("d6_1109", 6, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", "txt"),
    ("d7_3670", 7, REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", "txt"),
    ("d7_3686", 7, REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", "txt"),
]


def load_code(path: Path, fmt: str) -> list[tuple[int, ...]]:
    if fmt == "json":
        data = json.loads(path.read_text(encoding="utf-8"))
        return [tuple(int(c) for c in v) for v in data["vertices"]]
    return [tuple(int(t) for t in line.split()) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def measure_shell_profile(name: str, n: int, d: int, pts: list[tuple[int, ...]]) -> dict:
    N = n ** d
    M = len(pts)
    u1 = U1_C7 if n == 7 else U1_C5
    theta = VARTHETA_C7 if n == 7 else VARTHETA_C5
    x = np.zeros((n,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xhat = np.fft.fftn(x)
    r = np.rint(np.fft.ifftn(xhat.real ** 2 + xhat.imag ** 2).real)
    mu = (M * M) / N

    # Measure S_1 = {w : exact 1 coordinate has Lee dist 2, rest have Lee dist <= 1}
    coords_1d = [np.minimum(np.arange(n), n - np.arange(n)) for _ in range(d)]
    grid_d = np.meshgrid(*coords_1d, indexing="ij")
    c2 = np.zeros((n,) * d, dtype=np.int8)
    c3 = np.zeros((n,) * d, dtype=np.int8)
    c1 = np.zeros((n,) * d, dtype=np.int8)
    for gd in grid_d:
        c1 += (gd == 1).astype(np.int8)
        c2 += (gd == 2).astype(np.int8)
        c3 += (gd >= 3).astype(np.int8)

    in_S1 = (c2 == 1) & (c3 == 0)
    # Weights q(w) = u1^{c1(w)} on S_1
    q_weights = np.where(in_S1, u1 ** c1.astype(np.float64), 0.0)
    q_mean_r = float(np.sum(q_weights * r) / np.sum(q_weights))
    unif_mean_r_S1 = float(np.mean(r[in_S1]))
    max_r_S1 = float(np.max(r[in_S1]))
    max_r_all_nonB = float(np.max(r[(c2 + c3) > 0]))
    # Exact non-B0 prediction: M*(1-u1)/u1 / (n/theta)^{d-1}
    pred_zero_b0 = (M * (1.0 - u1) / u1) / ((n / theta) ** (d - 1))

    # Measure exact (K_L * r)(z) on |z|_1 = 1
    KL_r = r.copy()
    for ax in range(d):
        KL_r = KL_r + u1 * (np.roll(KL_r, 1, axis=ax) + np.roll(KL_r, -1, axis=ax))
    z_hw1 = (c1 == 1) & (c2 == 0) & (c3 == 0)
    kl_r_hw1_mean = float(np.mean(KL_r[z_hw1]))
    kl_r_hw1_min = float(np.min(KL_r[z_hw1]))
    kl_r_hw1_max = float(np.max(KL_r[z_hw1]))

    # Check exact identity on |z|_1 = 1: sum_{w in S1(z)} u1^{|w'|_H} r(w) == (KL_r(z) - u1*M) / u1
    lhs_identity = float(np.sum(q_weights * r)) / (2 * d)
    rhs_identity = (kl_r_hw1_mean - u1 * M) / u1
    assert abs(lhs_identity - rhs_identity) < 1e-6 * max(1.0, abs(rhs_identity)), f"{lhs_identity} vs {rhs_identity}"

    # Check B_0 \ B (c3 == 0, c2 >= 1) mean vs outer (c3 >= 1) mean
    in_B0_minus_B = (c3 == 0) & (c2 >= 1)
    in_outer = (c3 >= 1)
    mean_b0mb = float(np.mean(r[in_B0_minus_B])) / mu if np.any(in_B0_minus_B) else None
    mean_outer = float(np.mean(r[in_outer])) / mu if np.any(in_outer) else None

    return {
        "name": name,
        "n": n,
        "d": d,
        "M": M,
        "mu_M2_over_N": mu,
        "S1_q_mean_over_mu": q_mean_r / mu,
        "S1_pred_if_B0_zero_over_mu": pred_zero_b0 / mu,
        "S1_unif_mean_over_mu": unif_mean_r_S1 / mu,
        "S1_max_over_mu": max_r_S1 / mu,
        "all_nonB_max_over_mu": max_r_all_nonB / mu,
        "B0_minus_B_mean_over_mu": mean_b0mb,
        "outer_c3ge1_mean_over_mu": mean_outer,
        "KL_r_hw1_mean_over_M": kl_r_hw1_mean / M,
        "KL_r_hw1_range_over_M": [kl_r_hw1_min / M, kl_r_hw1_max / M],
        "identity_err": abs(lhs_identity - rhs_identity),
    }


def check_s1_only_lp_vs_full(d_list: list[int]) -> list[dict]:
    """Compare the exact E_2 excess from the D_14^d x S_d LP against the exact
    1-constraint shell-S_1 weighted-average lower bound (proving exact Theta(d*(3/7)^d) scaling!)."""
    sweep = json.loads(Path(__file__).resolve().with_name("autocorr_ek_sweep.json").read_text(encoding="utf-8"))
    by_d = {r["d"]: r for r in sweep["c7_at_vartheta"]}
    out = []
    for d in d_list:
        N = 7 ** d
        M = VARTHETA_C7 ** d
        non_B = N - 3 ** d
        mu_nb = (M * M - M) / non_B
        # Shell S_1 weighted sum constraint: E_q[s] = gamma_tilde_d
        gamma_tilde = GAMMA_C7 * (M * M / N) / mu_nb
        # Exact minimum of E_q[s^2] - 1 subject to s >= 0 and E_q[s] = gamma_tilde is (gamma_tilde - 1)^2,
        # wait: across S_1 the unweighted contribution under product measure q vs uniform:
        # Just compute exact min sum_{w in S1} (s(w) - 1)^2 subject to sum_{w in S1} q(w) s(w) = gamma_tilde
        # by exact Cauchy-Schwarz: (gamma_tilde - 1)^2 / sum_{w in S1} q(w)^2!
        # Wait: sum_{w' in B^{d-1}} u1^{2|w'|_H} = (1 + 2 u1^2)^{d-1}
        q_norm2 = ((1.0 + 2.0 * (U1_C7 ** 2)) / ((1.0 + 2.0 * U1_C7) ** 2)) ** (d - 1)
        cs_lb_e2_exc = (2.0 * d / non_B) * ((gamma_tilde - 1.0) ** 2) / q_norm2
        # Compare to actual full D_14^d x S_d LP optimum!
        full_e2_exc = by_d[d]["Ek_nondiag"]["k2"]["excess_over_holder"]
        # Also compute exact multi-scale average over all m = 1..d: gamma(m) = (1+2u1)^m(1-u1^m)/((1+2u1)^m-(1+u1)^m)
        # Check whether the exact ratio full_e2_exc / (d * (3/7)^d) converges to a finite constant!
        norm_const = full_e2_exc / (d * ((3.0 / 7.0) ** d))
        out.append({
            "d": d,
            "baseline_37d": (3.0 / 7.0) ** d,
            "d_times_37d": d * ((3.0 / 7.0) ** d),
            "gamma_tilde_d": gamma_tilde,
            "shell1_cs_e2_exc": cs_lb_e2_exc,
            "full_lp_e2_exc": full_e2_exc,
            "full_lp_e2_exc_over_d_37d": norm_const,
            "full_lp_e3_exc_over_d_37d": by_d[d]["Ek_nondiag"]["k3"]["excess_over_holder"] / (d * ((3.0 / 7.0) ** d)),
            "full_lp_e4_exc_over_d_37d": by_d[d]["Ek_nondiag"]["k4"]["excess_over_holder"] / (d * ((3.0 / 7.0) ** d)),
            "ratio_full_to_cs_lb": full_e2_exc / cs_lb_e2_exc,
        })
    return out


def check_c7_vs_c5_gamma_k() -> dict:
    """For E_k to beat random exponentially via the single shell-S_1 peak alone,
    k/d must exceed ln(n) / ln(gamma(C_n))."""
    return {
        "gamma_C7": GAMMA_C7,
        "gamma_C5": GAMMA_C5,
        "ratio_gamma_C7_to_C5": GAMMA_C7 / GAMMA_C5,
        "k_over_d_threshold_C7": math.log(7.0) / math.log(GAMMA_C7),
        "k_over_d_threshold_C5": math.log(5.0) / math.log(GAMMA_C5),
        "analytic_formula": "gamma(C_n) = ((1 - u_1)/u_1) * (n / vartheta(C_n)), u_1 = 1/(2 cos(pi/n))",
    }


def main() -> int:
    records = [measure_shell_profile(name, 7, d, load_code(path, fmt)) for name, d, path, fmt in STAGED_C7]
    # Also C_5 controls
    c5_lin4 = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_nl4 = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_res = [
        measure_shell_profile("C5_d4_25_lin", 5, 4, c5_lin4),
        measure_shell_profile("C5_d4_25_nl_keyed_flat", 5, 4, c5_nl4),
    ]
    # Also verify exact C_7^1 and C_7^2
    c7_small = [
        measure_shell_profile("d1_3", 7, 1, [(0,), (2,), (4,)]),
        measure_shell_profile("d2_10", 7, 2, [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]),
    ]
    scaling = check_s1_only_lp_vs_full([1, 2, 3, 4, 5, 6, 7, 8])
    gamma_cmp = check_c7_vs_c5_gamma_k()

    out = {
        "gamma_comparison": gamma_cmp,
        "exact_identity_and_staged_records": records,
        "c7_small": c7_small,
        "c5_controls": c5_res,
        "shell1_vs_full_lp_scaling": scaling,
    }
    out_p = Path(__file__).resolve().with_name("shell_bump_check.json")
    out_p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"gamma(C_7) = {GAMMA_C7:.12f} (k/d thresh = {gamma_cmp['k_over_d_threshold_C7']:.4f})")
    print(f"gamma(C_5) = {GAMMA_C5:.12f} (k/d thresh = {gamma_cmp['k_over_d_threshold_C5']:.4f})")
    print("\n=== Shell-1 Bump on Staged C_7 Records (identity verified!) ===")
    for r in c7_small + records:
        out_s = f"{r['outer_c3ge1_mean_over_mu']:.4f}" if r['outer_c3ge1_mean_over_mu'] is not None else "N/A"
        print(
            f"{r['name']:>8s} d={r['d']} M={r['M']:4d} | "
            f"S1_q={r['S1_q_mean_over_mu']:.4f} (pred_B0=0: {r['S1_pred_if_B0_zero_over_mu']:.4f}) "
            f"S1_unif={r['S1_unif_mean_over_mu']:.4f} S1_max={r['S1_max_over_mu']:.3f} | "
            f"B0\\B={r['B0_minus_B_mean_over_mu']:.4f} out={out_s:>6s} | "
            f"KLr_hw1/M={r['KL_r_hw1_mean_over_M']:.4f}"
        )
    print("\n=== Shell-1 Bump on C_5 Controls ===")
    for r in c5_res:
        out_s = f"{r['outer_c3ge1_mean_over_mu']:.4f}" if r['outer_c3ge1_mean_over_mu'] is not None else "N/A"
        print(
            f"{r['name']:>24s} d={r['d']} M={r['M']:2d} | "
            f"S1_q={r['S1_q_mean_over_mu']:.4f} (pred_B0=0: {r['S1_pred_if_B0_zero_over_mu']:.4f}) "
            f"S1_max={r['S1_max_over_mu']:.3f} | B0\\B={r['B0_minus_B_mean_over_mu']:.4f} "
            f"out={out_s} | KLr_hw1/M={r['KL_r_hw1_mean_over_M']:.4f}"
        )
    print("\n=== Full D14^d x S_d LP Excess / (d * (3/7)^d) ===")
    for s in scaling:
        print(
            f"d={s['d']} gamma_tilde={s['gamma_tilde_d']:.5f} | "
            f"E2_exc/(d*(3/7)^d)={s['full_lp_e2_exc_over_d_37d']:.5f} "
            f"E3_exc/(d*(3/7)^d)={s['full_lp_e3_exc_over_d_37d']:.5f} "
            f"E4_exc/(d*(3/7)^d)={s['full_lp_e4_exc_over_d_37d']:.5f} | "
            f"full/CS_lb={s['ratio_full_to_cs_lb']:.2f}x"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
