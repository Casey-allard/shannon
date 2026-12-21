#!/usr/bin/env python3
"""p3_w10 — Global Wasserstein / Talagrand distance to Booleanity.

Tests whether global optimal-transport (W_1 / W_2 / TV / KL / Hamming) or Talagrand
convex-distance / Marton T_1 defects between P_d(rho) and {0,1}^{7^d} independent
sets can break Bucket 20 / Bucket 25 (degree-2 RLT-2 wall at d >= 4) without
circularly assuming Theta(C_7) < vartheta(C_7).

Outputs structured JSON to output.json in the same directory (and prints summary).
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

RECORD_SPECS = [
    ("C7^4_108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", 7, 4),
    ("C7^5_367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", 7, 5),
    ("C7^6_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", 7, 6),
    ("C7^7_3670", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", 7, 7),
    ("C7^7_3686", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", 7, 7),
]

FW_D4_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-20_optimal-face-booleanity/results/booleanity_fw.json"


def lovasz_theta(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def lovasz_kernel_1d(n: int) -> np.ndarray:
    u1 = 1.0 / (2.0 * math.cos(math.pi / n))
    k = np.zeros(n, dtype=np.float64)
    k[0] = 1.0
    k[1] = u1
    k[n - 1] = u1
    return k


def kappa_1d(n: int) -> np.ndarray:
    """Symmetric probability measure on {-1,0,1} subset Z_n with hat{kappa}(+-floor(n/2))=0."""
    th = lovasz_theta(n)
    p0 = th / n
    p1 = 0.5 * (1.0 - p0)
    k = np.zeros(n, dtype=np.float64)
    k[0] = p0
    k[1] = p1
    k[n - 1] = p1
    assert abs(float(k.sum()) - 1.0) < 1e-15
    assert np.all(k >= 0.0)
    return k


def load_code(rel_path: str) -> list[tuple[int, ...]]:
    path = REPO_ROOT / rel_path
    if rel_path.endswith(".json"):
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        return [tuple(int(x) for x in v) for v in data["vertices"]]
    pts: list[tuple[int, ...]] = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                pts.append(tuple(int(x) for x in line.split()))
    return pts


def verify_independent_set(pts: list[tuple[int, ...]], n: int, d: int) -> None:
    arr = np.array(pts, dtype=np.int8)
    assert arr.ndim == 2 and arr.shape[1] == d
    assert len(set(pts)) == len(pts), "duplicate vertices"
    m = len(pts)
    for i in range(0, m, 256):
        a = arr[i : i + 256, None, :]
        b = arr[None, :, :]
        diff = np.abs(a - b)
        cd = np.minimum(diff, n - diff)
        adj = np.all(cd <= 1, axis=2)
        for ii in range(adj.shape[0]):
            adj[ii, i + ii] = False
        assert not np.any(adj), f"edge conflict found near index {i}"


def hamming_ball_vol(n: int, d: int, r: int) -> int:
    return sum(math.comb(d, k) * ((n - 1) ** k) for k in range(r + 1))


def min_w1_hamming_subset_to_unif(n: int, d: int, m: int) -> float:
    """Lower bound on W_1^{d_H}(nu_I, Unif) for ANY subset I of size m in Z_n^d."""
    N = n ** d
    lb = 0.0
    for k in range(d):
        frac = m * hamming_ball_vol(n, d, k) / N
        if frac >= 1.0:
            break
        lb += 1.0 - frac
    return lb


def analyze_code(label: str, pts: list[tuple[int, ...]], n: int, d: int) -> dict:
    verify_independent_set(pts, n, d)
    M = len(pts)
    N = n ** d
    th = lovasz_theta(n)
    sigma_th = th ** d
    rho = M ** (1.0 / d)
    gap = 1.0 - M / sigma_th
    if abs(gap) < 1e-13:
        gap = 0.0

    # Indicator x and unnormalized FFT
    x = np.zeros((n,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xhat = np.fft.fftn(x)
    abs2 = np.abs(xhat) ** 2

    # Separable Lovasz kernel eigenvalues
    k1 = lovasz_kernel_1d(n)
    k1_hat = np.fft.fft(k1).real
    k1_hat[np.abs(k1_hat) < 1e-12] = 0.0
    f_eig = np.ones((n,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = n
        f_eig *= k1_hat.reshape(sh)

    Q_val = float(np.sum(f_eig * abs2) / N)
    assert abs(Q_val - M) < 1e-10 * max(1.0, M), f"Q={Q_val} vs M={M}"

    b0_mask = f_eig > 0.0
    b0_nz = b0_mask.copy()
    b0_nz[(0,) * d] = False
    b0_l2_rel = float(np.sum(abs2[b0_nz]) / (N * M))

    # g = K_d * 1_I
    g = np.fft.ifftn(f_eig * xhat).real
    g_min = float(np.min(g))
    g_max = float(np.max(g))
    g_on_I = np.array([g[p] for p in pts])
    assert float(np.max(np.abs(g_on_I - 1.0))) < 1e-10

    lip_ham = 0.0
    lip_lee1 = 0.0
    for ax in range(d):
        diff1 = float(np.max(np.abs(g - np.roll(g, 1, axis=ax))))
        if diff1 > lip_lee1:
            lip_lee1 = diff1
        for sh_i in range(1, n):
            diff = float(np.max(np.abs(g - np.roll(g, sh_i, axis=ax))))
            if diff > lip_ham:
                lip_ham = diff

    # Exact Kantorovich-Rubinstein lower bounds vs ANY x in P_d(theta) (uses M < th^d)
    if gap == 0.0:
        w1_ham_K_lb = 0.0
        w1_lee_K_lb = 0.0
        tv_K_lb = 0.0
    else:
        w1_ham_K_lb = gap / lip_ham
        w1_lee_K_lb = gap / lip_lee1
        h_inf = max(g_max - M / sigma_th, M / sigma_th - g_min)
        tv_K_lb = gap / (2.0 * h_inf)

    # Exact data-processing lower bounds via tau_I = mu_I * kappa_1^{tensor d}
    kp1 = kappa_1d(n)
    kp1_hat = np.fft.fft(kp1).real
    kp1_hat[np.abs(kp1_hat) < 1e-12] = 0.0
    kp_eig = np.ones((n,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = n
        kp_eig *= kp1_hat.reshape(sh)
    tau = np.fft.ifftn(kp_eig * (xhat / M)).real
    tau = np.maximum(tau, 0.0)
    assert abs(float(tau.sum()) - 1.0) < 1e-11
    tv_tau = 0.5 * float(np.sum(np.abs(tau - 1.0 / N)))
    pos = tau > 0.0
    kl_tau_nats = float(np.sum(tau[pos] * np.log(tau[pos] * N)))
    tv_tau_analytic_lb = ((th / n) ** d) * gap
    p_b = (th / n) ** d
    q_b = M / N
    if gap == 0.0:
        kl_tau_bern_lb = 0.0
    else:
        kl_tau_bern_lb = p_b * math.log(p_b / q_b) + (1.0 - p_b) * math.log((1.0 - p_b) / (1.0 - q_b))

    # Discrete H^{-1} / Benamou-Brenier W_2 lower bound (using max(mu, nu) <= 1/M)
    lam_1d = 2.0 * (1.0 - np.cos(2.0 * np.pi * np.arange(n) / n))
    lam_L = np.zeros((n,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = n
        lam_L += lam_1d.reshape(sh)
    w2_lee_lb = math.sqrt(float(np.sum((abs2[b0_nz]) / lam_L[b0_nz]) / (M * N)))

    # Hamming ball covering vs Marton T_1
    w1_ham_ball_lb = min_w1_hamming_subset_to_unif(n, d, M)
    kl_mu_nats = d * math.log(n) - math.log(M)
    t1_mu_ub = math.sqrt(0.5 * d * kl_mu_nats)

    # 2^d-cube cover y_I = 1_{I + {0,1}^d}
    c1 = np.zeros(n, dtype=np.float64)
    c1[0] = 1.0
    c1[1] = 1.0
    c1_hat = np.fft.fft(c1)
    ch = np.ones((n,) * d, dtype=np.complex128)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = n
        ch *= c1_hat.reshape(sh)
    y_raw = np.fft.ifftn(ch * xhat).real
    assert float(np.max(np.abs(y_raw * (1.0 - y_raw)))) < 1e-10
    y = np.rint(y_raw).astype(np.int8)
    cov = int(y.sum())
    assert cov == (2 ** d) * M
    beta = cov / N
    bdry = 0
    for ax in range(d):
        for sh_i in range(1, n):
            bdry += int(np.sum((y == 1) & (np.roll(y, sh_i, axis=ax) == 0)))
    avg_out = bdry / cov
    rand_out = d * (n - 1) * (1.0 - beta)
    poincare_lb = n * (1.0 - beta)

    return {
        "label": label,
        "n": n,
        "d": d,
        "M": M,
        "rho": round(rho, 10),
        "theta": round(th, 12),
        "M_over_theta_d": round(M / sigma_th, 10),
        "gap_1_minus_M_over_theta_d": round(gap, 10),
        "Q_residual": float(abs(Q_val - M)),
        "rel_B0_L2": round(b0_l2_rel, 10),
        "baseline_3_over_7_pow_d": round((3.0 / 7.0) ** d, 10),
        "g_min": round(g_min, 8),
        "g_max": round(g_max, 8),
        "lip_ham_g": round(lip_ham, 8),
        "lip_lee1_g": round(lip_lee1, 8),
        "vs_Pd_theta_conditional_on_M": {
            "W1_ham_KR_lb": round(w1_ham_K_lb, 10),
            "W1_lee_KR_lb": round(w1_lee_K_lb, 10),
            "TV_KR_lb": round(tv_K_lb, 10),
            "TV_tau_exact": round(tv_tau, 10),
            "TV_tau_analytic_lb": round(tv_tau_analytic_lb, 10),
            "KL_tau_nats": round(kl_tau_nats, 10),
            "KL_tau_bern_lb": round(kl_tau_bern_lb, 10),
            "W2_lee_Hneg1_lb": round(w2_lee_lb, 10),
        },
        "talagrand_marton_T1": {
            "W1_ham_ball_lb": round(w1_ham_ball_lb, 8),
            "Marton_T1_ub": round(t1_mu_ub, 8),
            "ratio_lb_over_ub": round(w1_ham_ball_lb / t1_mu_ub, 6),
        },
        "cube_cover": {
            "beta_cov_frac": round(beta, 8),
            "TV_nu_to_Unif": round(1.0 - beta, 8),
            "avg_hamming_out_deg": round(avg_out, 6),
            "random_hamming_out_deg": round(rand_out, 6),
            "poincare_out_deg_lb": round(poincare_lb, 6),
        },
    }


def build_orbits(n: int, d: int) -> tuple[list[tuple[int, ...]], dict[tuple[int, ...], int]]:
    h = n // 2
    orbits = list(itertools.combinations_with_replacement(range(h + 1), d))
    return orbits, {o: i for i, o in enumerate(orbits)}


def orb_counts(n: int, d: int, o: tuple[int, ...]) -> int:
    sign_mult = 1
    for m in o:
        sign_mult *= 1 if m == 0 else 2
    cnt = Counter(o)
    perm_mult = math.factorial(d)
    for c in cnt.values():
        perm_mult //= math.factorial(c)
    return sign_mult * perm_mult


def build_character_matrix(n: int, d: int, orbits: list[tuple[int, ...]]) -> np.ndarray:
    h = n // 2
    M = len(orbits)
    C = np.zeros((h + 1, h + 1), dtype=np.float64)
    for k in range(h + 1):
        for m in range(h + 1):
            C[k, m] = 1.0 if m == 0 else 2.0 * math.cos(2.0 * math.pi * k * m / n)
    P = np.zeros((M, M), dtype=np.float64)
    for j, dorb in enumerate(orbits):
        perms = list(set(itertools.permutations(dorb)))
        parr = np.array(perms, dtype=np.int8)
        for i, korb in enumerate(orbits):
            vals = np.ones(len(parr), dtype=np.float64)
            for ax in range(d):
                vals *= C[korb[ax], parr[:, ax]]
            P[i, j] = np.sum(vals)
    return P


def solve_rlt2_cc_edge_zero(n: int, d: int, rho: float) -> dict:
    """Symmetry-reduced RLT-2 + C x C + Shor/PSD + edge=0 LP."""
    t0 = time.monotonic()
    h = n // 2
    th = lovasz_theta(n)
    N = n ** d
    sigma = rho ** d
    c = sigma / N
    orbits, orb_idx = build_orbits(n, d)
    M = len(orbits)
    P = build_character_matrix(n, d, orbits)
    mults = np.array([orb_counts(n, d, o) for o in orbits], dtype=np.float64)
    is_theta = abs(rho - th) < 1e-12
    e1 = np.array([1.0 + math.cos(2.0 * math.pi * k / n) / math.cos(math.pi / n) for k in range(h + 1)])
    e1[np.abs(e1) < 1e-12] = 0.0
    f_orb = np.array([float(np.prod([e1[k] for k in o])) for o in orbits], dtype=np.float64)

    A_eq = [P[0].copy()]
    b_eq = [sigma * c]
    A_ub: list[np.ndarray] = []
    b_ub: list[float] = []
    if is_theta:
        for i, korb in enumerate(orbits):
            if i > 0 and max(korb) < h:
                A_eq.append(P[i].copy())
                b_eq.append(0.0)
    else:
        A_ub.append((mults * f_orb) @ P / N)
        b_ub.append(sigma)

    for i in range(1, M):
        A_ub.append(-P[i].copy())
        b_ub.append(0.0)

    lb = max(0.0, 2.0 * c - 1.0)
    bounds = [(lb, c) for _ in range(M)]
    for i, o in enumerate(orbits):
        if i > 0 and max(o) <= 1:
            bounds[i] = (0.0, 0.0)

    q_bits = np.array(list(itertools.product([0, 1], repeat=d)), dtype=np.int8)
    clique_size = 2 ** d
    for u in orbits:
        u_arr = np.array(u, dtype=np.int8)
        diffs = q_bits - u_arr[None, :]
        lee = np.minimum(diffs % n, (-diffs) % n)
        lee_sorted = np.sort(lee, axis=1)
        row = np.zeros(M, dtype=np.float64)
        for v in lee_sorted:
            row[orb_idx[tuple(int(x) for x in v)]] += 1.0
        A_ub.append(row)
        b_ub.append(c)
        if (clique_size + 1) * c - 1.0 > 0:
            A_ub.append(-row)
            b_ub.append(1.0 - (clique_size + 1) * c)

    dz_arr = np.array(list(itertools.product([-1, 0, 1], repeat=d)), dtype=np.int8)
    dz_w = np.prod(np.where(dz_arr == 0, 2.0, 1.0), axis=1)
    rhs_cc = 2.0 * clique_size * c - 1.0
    if rhs_cc > 0:
        for s in orbits:
            s_arr = np.array(s, dtype=np.int8)
            tot = dz_arr + s_arr[None, :]
            lee = np.minimum(tot % n, (-tot) % n)
            lee_sorted = np.sort(lee, axis=1)
            row = np.zeros(M, dtype=np.float64)
            for idx_r, v in enumerate(lee_sorted):
                row[orb_idx[tuple(int(x) for x in v)]] += dz_w[idx_r]
            A_ub.append(-row)
            b_ub.append(-rhs_cc)

    obj = np.zeros(M, dtype=np.float64)
    obj[0] = -1.0 / c
    res = linprog(
        obj,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        bounds=bounds,
        method="highs",
    )
    dt = time.monotonic() - t0
    if not res.success:
        return {
            "n": n,
            "d": d,
            "rho": round(rho, 10),
            "status": "INFEASIBLE",
            "vars": M,
            "rows": len(A_ub) + len(A_eq),
            "runtime_s": round(dt, 4),
        }
    a = res.x
    gamma_o = a / (sigma * c)
    lams = P @ a
    e_add_ratio = float(np.sum(mults * (a ** 2)) / (sigma * c * c))
    pos = gamma_o > 1e-15
    kl_gamma = float(np.sum(mults[pos] * gamma_o[pos] * np.log(gamma_o[pos] * N)))
    ham_w = np.array([sum(1 for x in o if x != 0) for o in orbits], dtype=np.float64)
    lee_w = np.array([sum(o) for o in orbits], dtype=np.float64)
    mean_ham = float(np.sum(mults * gamma_o * ham_w))
    rand_ham = d * (n - 1) / n
    mean_lee = float(np.sum(mults * gamma_o * lee_w))
    rand_lee = d * 2.0 * sum(range(1, h + 1)) / n
    return {
        "n": n,
        "d": d,
        "rho": round(rho, 10),
        "status": "FEASIBLE",
        "phi_ub": round(float(-res.fun), 10),
        "implied_bool_defect_lb": round(max(0.0, 1.0 - float(-res.fun)), 10),
        "vars": M,
        "rows": len(A_ub) + len(A_eq),
        "runtime_s": round(dt, 4),
        "E_add_over_M3": round(e_add_ratio, 8),
        "kl_gamma_nats": round(kl_gamma, 8),
        "marton_T1_gamma": round(math.sqrt(0.5 * d * kl_gamma), 8),
        "mean_ham": round(mean_ham, 8),
        "rand_ham": round(rand_ham, 8),
        "mean_lee": round(mean_lee, 8),
        "rand_lee": round(rand_lee, 8),
        "max_lam_ratio": round(float(np.max(lams[1:]) / lams[0]), 8),
    }


def main() -> int:
    t_start = time.monotonic()
    th7 = lovasz_theta(7)
    th5 = lovasz_theta(5)

    # 1. Analyze C5^4 control + all 5 staged C7 record codes
    code_results = []
    c5_pts = cs.c5_nonlinear_keyed_flat_4d()
    code_results.append(analyze_code("C5^4_kf", c5_pts, 5, 4))
    for label, rel, n, d in RECORD_SPECS:
        code_results.append(analyze_code(label, load_code(rel), n, d))

    # 2. Unconditional bounds at M = floor(theta(C7)^d) (no assumption on Theta(C7) < theta)
    unconditional = []
    for d in (4, 5, 6, 7):
        th_d = th7 ** d
        m_floor = math.floor(th_d)
        tv_uncond = ((th7 / 7.0) ** d) * (1.0 - m_floor / th_d)
        baseline = (3.0 / 7.0) ** d
        w1_ball_lb = min_w1_hamming_subset_to_unif(7, d, m_floor)
        t1_ub = math.sqrt(0.5 * d * (d * math.log(7.0) - math.log(m_floor)))
        unconditional.append(
            {
                "d": d,
                "theta_pow_d": round(th_d, 10),
                "floor_theta_pow_d": m_floor,
                "TV_tau_uncond_lb": float(f"{tv_uncond:.12e}"),
                "baseline_3_over_7_pow_d": round(baseline, 10),
                "beats_baseline": tv_uncond > baseline,
                "ratio_to_baseline": float(f"{tv_uncond / baseline:.10e}"),
                "W1_ham_ball_lb_floor": round(w1_ball_lb, 8),
                "Marton_T1_ub_floor": round(t1_ub, 8),
            }
        )

    # 3. Bucket 20 / 25 verification: RLT-2 + C x C + Shor/PSD + edge=0
    rlt2_results = []
    for d in (2, 3, 4):
        rlt2_results.append(solve_rlt2_cc_edge_zero(5, d, th5))
    for d in (1, 2, 3, 4, 5, 6, 7):
        rlt2_results.append(solve_rlt2_cc_edge_zero(7, d, th7))
    for d in (2, 3, 4, 5):
        rlt2_results.append(solve_rlt2_cc_edge_zero(7, d, 3.30))
    for d in (4, 5, 6):
        rlt2_results.append(solve_rlt2_cc_edge_zero(7, d, 3.26))

    # 4. Direct comparison of staged d=4 FW feasible point (Phi_4 = 0.327797) vs C7^4_108
    fw_comparison = None
    if FW_D4_PATH.is_file():
        with open(FW_D4_PATH, encoding="utf-8") as f:
            fw_data = json.load(f)
        x_cert = np.array(fw_data["d4"]["best"]["x_certified"], dtype=np.float64)
        sigma4 = float(x_cert.sum())
        c4_pts = load_code(RECORD_SPECS[0][1])
        z4 = np.zeros(7 ** 4, dtype=np.float64)
        for v in c4_pts:
            idx = ((v[0] * 7 + v[1]) * 7 + v[2]) * 7 + v[3]
            z4[idx] = 1.0
        mu_fw = x_cert / sigma4
        nu_108 = z4 / float(z4.sum())
        fw_comparison = {
            "phi_certified": round(float(np.sum(x_cert ** 2) / sigma4), 10),
            "d_bool_l1_over_sigma": round(float(np.sum(np.minimum(x_cert, 1.0 - x_cert)) / sigma4), 10),
            "one_minus_phi": round(float(np.sum(x_cert * (1.0 - x_cert)) / sigma4), 10),
            "TV_muFW_nu108": round(0.5 * float(np.sum(np.abs(mu_fw - nu_108))), 10),
            "l1_xFW_minus_1_108_over_sigma": round(float(np.sum(np.abs(x_cert - z4)) / sigma4), 10),
            "xFW_mass_on_108_over_sigma": round(float(np.sum(x_cert * z4) / sigma4), 10),
        }

    out = {
        "agent": "p3_w10",
        "pod": "pod3_globald",
        "status": "killed",
        "is_candidate": False,
        "gate_passed": False,
        "theta_C7": round(th7, 16),
        "theta_C7_over_7": round(th7 / 7.0, 16),
        "three_over_7": round(3.0 / 7.0, 16),
        "theta_C5": round(th5, 16),
        "summary_verdict": (
            "No unconditional W_1/W_2/TV/KL/Talagrand lower bound breaks Bucket 20/25 (RLT-2 wall Phi_d=1 for d>=4) "
            "or beats (3/7)^d at d=5,6,7 without already assuming Theta(C_7) < vartheta(C_7). "
            "Every independent set I of size rho^d lies inside P_d(rho) cap {0,1}^{n^d}, so inf D(x, I_d) > 0 "
            "is equivalent to alpha(C_n^d) != rho^d. The exact Lovasz-kernel data-processing bound "
            "d_TV(mu_x, nu_I) >= (vartheta/7)^d * (1 - |I|/vartheta^d) beats (3/7)^d asymptotically ONLY under "
            "an assumed upper bound on |I|/vartheta^d; unconditionally (|I| <= floor(vartheta^d)) it is O(7^{-d}) << (3/7)^d."
        ),
        "record_code_and_c5_diagnostics": code_results,
        "unconditional_floor_theta_bounds": unconditional,
        "rlt2_cc_psd_edge_zero_tests": rlt2_results,
        "d4_fw_vs_c7_4_108": fw_comparison,
        "runtime_seconds": round(time.monotonic() - t_start, 4),
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {out['runtime_seconds']}s")
    print("Unconditional floor(theta^d) TV bounds vs (3/7)^d:")
    for row in unconditional:
        print(f"  d={row['d']}: TV_uncond={row['TV_tau_uncond_lb']:.6e} vs (3/7)^d={row['baseline_3_over_7_pow_d']:.6f} beats={row['beats_baseline']}")
    print("RLT-2 + C x C + PSD + edge=0 on C7 at theta:")
    for row in rlt2_results:
        if row["n"] == 7 and abs(row["rho"] - th7) < 1e-6:
            print(f"  d={row['d']}: {row['status']} phi_ub={row.get('phi_ub')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
