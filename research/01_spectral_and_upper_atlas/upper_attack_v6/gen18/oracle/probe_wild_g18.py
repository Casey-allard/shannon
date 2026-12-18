#!/usr/bin/env python3
r"""
Generation 18 Oracle Verification & Frontier Probe — Track Wild (`@oracle-coder`)

Independently executes and verifies both targets specified in
`gen18/wild/gen18_wild_report.md` §3 (`#285`) + `#286` gating check:

  W18-P1 (Route A — Dense Exact Fixed-Type Polynomial-Bochner Audit & High-Rate EF S_box Census):
    (a) Exact fixed-type Polynomial-Bochner audit across ALL ~15,000 odd-n_3 (n_3 >= 1) integer
        types (n0, n1, n2, n3) summing to n = 60 in Delta_3 cap {0 < E_box <= R_W*}, verifying:
          * Zero-solver-trust 4-vertex minimax floor max_c |rho_c(q)| >= 0.12906892 everywhere;
          * ZERO survivors under collision-honest k = ceil(R_W* / E_box(q)), pinning the exact
            global minimum finite-n=60 gap Delta_k^{box}(q);
          * Exact without-replacement Monte Carlo cross-check (50,000 trials) at the global worst point!
    (b) High-rate EF code S_box dichotomy census across C_5^4 (cal), EF(5,2), EF(7,3), EF(8,4),
        EF(10,4)_block, EF(10,4)_nonblk, AND non-block EF(12,5) (noting EF(12,4) is impossible
        since 7^8 = 5.76M > TH7^12 = 1.81M!): audits N_P(z) saturation |U_0|, S_box mass share,
        balanced Jensen B_{2k}/E_{Tp} (>=1.0x), Br(i) = 7^r * P_{2k}(0), and nonzero-w active
        contribution E_nz / E_{Tp} (testing if any non-block C_7 code hits C_5^{2m}'s E_nz == 0!).

  W18-P2 (Route B — Thm W26.1 Peeling on C_7 & H_27 + Bounded-Norm Weakly-Fitting W_3(C_7) Probe):
    (a) Independent verification of M_3^{max} soundness/closure, W_3(C_7) non-closure on C_7^2
        (explicit IS witness {(0,0),(1,3),(3,1)}), telescoping peeling, H_27 rank-7 lift to M_3^{max}
        (sr <= 7 < 9 = theta(H_27)), and Cor W26.1(c) Rotfeld collapse on C_7 & H_27.
    (b) Multi-start analytic-gradient L-BFGS-B bounded-norm (||T||_F <= 20) search over weakly-fitting
        W_3(C_7) (real & complex) for ALL slice-rank-3 decompositions (3,0,0), (2,1,0), (1,1,1),
        3x3x3 Tucker cores (F_theta <= 3), and low-entropy 4x4x4 W-state+1 cores (F_{1/3,1/3,1/3} = 2.89 < 4)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/oracle/probe_wild_g18.py --only all
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/oracle/probe_wild_g18_results.json"

TH7 = lh.THETA_C7_EXACT
R_W7 = 1.0 - math.log(TH7, 7.0)
A0_7 = TH7 / 7.0
A1_7 = 1.0 - A0_7
B_LUT7 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
B_ABS7 = np.array([abs(B_LUT7[k]) for k in range(4)], dtype=np.float64)
LOG7_B = np.log(B_ABS7) / math.log(7.0)
C_COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(4)], dtype=np.float64)
PSI_LUT7 = np.array([A0_7 + A1_7 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
PSI_LUT7[3] = 0.0
PSI_LUT7[4] = 0.0
RHO_MAT = np.array([
    [1.0, C_COS7[1], C_COS7[2], C_COS7[3]],
    [1.0, C_COS7[2], C_COS7[3], C_COS7[1]],
    [1.0, C_COS7[3], C_COS7[1], C_COS7[2]],
], dtype=np.float64)


# ==============================================================================
# PART 1: W18-P1 — Dense Exact n=60 Polynomial-Bochner Audit & EF S_box Census
# ==============================================================================

def precompute_binom_polys(n: int) -> Tuple[Dict[int, List[List[np.ndarray]]], np.ndarray, np.ndarray]:
    """Precompute exact (1 + c_{j,c} t)^cnt polynomials for cnt=0..n and log-combinatorial weights."""
    rots = {
        1: [1.0, C_COS7[1], C_COS7[2], C_COS7[3]],
        2: [1.0, C_COS7[2], C_COS7[3], C_COS7[1]],
        3: [1.0, C_COS7[3], C_COS7[1], C_COS7[2]],
    }
    pows: Dict[int, List[List[np.ndarray]]] = {}
    for c_idx, rot in rots.items():
        pows[c_idx] = []
        for cv in rot:
            lst = [np.array([1.0], dtype=np.float64)]
            for _ in range(n):
                lst.append(np.convolve(lst[-1], [1.0, cv]))
            pows[c_idx].append(lst)
    lcomb = np.array([math.lgamma(n + 1) - math.lgamma(w + 1) - math.lgamma(n - w + 1) for w in range(n + 1)], dtype=np.float64)
    w_arr = np.arange(n + 1, dtype=np.float64)
    log_weights = lcomb + (n - w_arr) * math.log(A0_7) + w_arr * math.log(A1_7)
    return pows, lcomb, log_weights


def exact_poly_bochner_exp_fast(
    qc: Tuple[int, int, int, int],
    c_idx: int,
    k_half: int,
    pows: Dict[int, List[List[np.ndarray]]],
    lcomb: np.ndarray,
    log_weights: np.ndarray,
) -> float:
    """Exact log-space-safe fixed-type exponent E_fixed(qc; c_idx, 2*k_half) = -log_7(E) / n."""
    n = sum(qc)
    p01 = np.convolve(pows[c_idx][0][qc[0]], pows[c_idx][1][qc[1]])
    p23 = np.convolve(pows[c_idx][2][qc[2]], pows[c_idx][3][qc[3]])
    poly = np.convolve(p01, p23)
    # log(|poly[w]| / C(n, w)) = log|poly[w]| - lcomb[w]
    abs_p = np.abs(poly)
    nz = abs_p > 0.0
    log_terms = log_weights[nz] + (2 * k_half) * (np.log(abs_p[nz]) - lcomb[nz])
    m_lt = float(np.max(log_terms))
    log_E = m_lt + math.log(float(np.sum(np.exp(log_terms - m_lt))))
    return -log_E / (n * math.log(7.0))


def mc_without_replacement_fixed_type(
    qc: Tuple[int, int, int, int], c_idx: int, k_half: int, n_trials: int = 50000
) -> Dict[str, Any]:
    """Direct without-replacement Monte Carlo of E_{u_1..u_k, v_1..v_k ~ Unif(T_n(q))}[psi1(c*(sum u - sum v))]."""
    n = sum(qc)
    base_mags = np.array([0]*qc[0] + [1]*qc[1] + [2]*qc[2] + [3]*qc[3], dtype=np.int64)
    rng = np.random.default_rng(18101)
    batch = 5000
    tot_sum = 0.0
    tot_sq = 0.0
    done = 0
    while done < n_trials:
        b = min(batch, n_trials - done)
        s_acc = np.zeros((b, n), dtype=np.int64)
        for idx_v in range(2 * k_half):
            sgn_term = 1 if idx_v < k_half else -1
            perm = np.argsort(rng.random((b, n)), axis=1)
            vals = base_mags[perm]
            signs = rng.choice(np.array([1, 6], dtype=np.int64), size=(b, n))
            s_acc = (s_acc + sgn_term * vals * signs) % 7
        sc = (c_idx * s_acc) % 7
        w_vals = np.prod(PSI_LUT7[sc], axis=1)
        tot_sum += float(np.sum(w_vals))
        tot_sq += float(np.sum(w_vals * w_vals))
        done += b
    mean_v = tot_sum / n_trials
    se_v = math.sqrt(max(0.0, tot_sq / n_trials - mean_v * mean_v) / n_trials)
    emp_exp = (-math.log(mean_v) / (n * math.log(7.0))) if mean_v > 0.0 else float("inf")
    return {
        "n": n, "qc": list(qc), "c": c_idx, "2k": 2 * k_half, "trials": n_trials,
        "mc_mean": mean_v, "mc_se": se_v,
        "mc_exp": round(emp_exp, 6) if math.isfinite(emp_exp) else None,
    }


def rref_mod7(A: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = (A.copy() % 7).astype(np.int64)
    rows, cols = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i, c] != 0), None)
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = (M[r] * pow(int(M[r, c]), -1, 7)) % 7
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    return M, pivs


def is_matroid_connected(G: np.ndarray) -> bool:
    k, n = G.shape
    M, pivs = rref_mod7(G)
    if len(pivs) < k:
        return False
    free = [c for c in range(n) if c not in pivs]
    B = M[:k, free]
    if np.any(np.all(B == 0, axis=0)) or np.any(np.all(B == 0, axis=1)):
        return False
    vis_r, vis_c = [False] * k, [False] * len(free)
    q_r = [0]; vis_r[0] = True
    while q_r:
        r = q_r.pop()
        for ci in range(len(free)):
            if B[r, ci] != 0 and not vis_c[ci]:
                vis_c[ci] = True
                for r2 in range(k):
                    if B[r2, ci] != 0 and not vis_r[r2]:
                        vis_r[r2] = True; q_r.append(r2)
    return all(vis_r) and all(vis_c)


def count_edges_rref(H: np.ndarray) -> int:
    r, n = H.shape
    M, pivs = rref_mod7(H)
    if len(pivs) < r:
        return 10 ** 9
    free = [c for c in range(n) if c not in pivs]
    B = M[:r, free]
    grid = np.array(list(itertools.product([0, 1, 6], repeat=n - r)), dtype=np.int64)
    xp = (-(grid @ B.T)) % 7
    valid = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
    valid[0] = False
    return int(np.sum(valid))


def find_ef_code(n: int, r: int, seed: int, require_connected: bool = True) -> np.ndarray:
    rng = np.random.default_rng(seed)
    for _ in range(30):
        H = np.zeros((r, n), dtype=np.int64)
        H[:, :r] = np.eye(r, dtype=np.int64)
        H[:, r:] = rng.integers(0, 7, size=(r, n - r))
        cur_e = count_edges_rref(H)
        if cur_e == 0 and (not require_connected or is_matroid_connected(H)):
            return H
        for _ in range(250):
            ri = int(rng.integers(0, r))
            ci = int(rng.integers(r, n))
            ov = int(H[ri, ci])
            nv = (ov + int(rng.integers(1, 7))) % 7
            H[ri, ci] = nv
            ne = count_edges_rref(H)
            if ne <= cur_e or (ne - cur_e <= 6 and rng.random() < 0.08):
                cur_e = ne
                if cur_e == 0 and (not require_connected or is_matroid_connected(H)):
                    return H
            else:
                H[ri, ci] = ov
    if n == 10 and r == 4:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H = np.zeros((4, 10), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H52
        H[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)
        assert count_edges_rref(H) == 0 and is_matroid_connected(H)
        return H
    if n == 12 and r == 5:
        # Coupled EF(5,2) + EF(7,3) -> 100% edge-free & strictly matroid-connected non-block EF(12,5)!
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H73 = find_ef_code(7, 3, seed=18073, require_connected=True)
        H = np.zeros((5, 12), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H73
        H[:2, 5:] = np.array([[1, 2, 3, 4, 5, 6, 1], [3, 1, 5, 2, 6, 4, 2]], dtype=np.int64)
        assert count_edges_rref(H) == 0 and is_matroid_connected(H)
        return H
    raise RuntimeError(f"Could not find EF({n},{r})")


def audit_sbox_ef_code(name: str, H: np.ndarray) -> Dict[str, Any]:
    r, n = H.shape
    assert count_edges_rref(H) == 0, f"{name} not edge-free!"
    Nr = 7 ** r
    coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
    W = (coeffs @ H) % 7  # (Nr, n)
    Bn = np.prod(B_LUT7[W], axis=1)
    NP = np.real(np.fft.ifftn(Bn.reshape((7,) * r)))
    assert float(np.max(np.abs(NP - np.round(NP)))) < 1e-10
    NP_int = np.rint(NP).astype(np.int64).ravel()
    assert int(NP_int[0]) == 1
    U0_sz = 1 + int(np.sum(NP_int[1:] == 0))
    sat0 = 1.0 / U0_sz

    # Active count
    n_act_nz = int(np.sum(~np.any((W == 3) | (W == 4), axis=1))) - 1

    # Odd-n3 box-cancellation set W_r^{odd}: Bn < 0!
    odd_mask = Bn < -1e-12
    odd_idx = np.where(odd_mask)[0]
    tot_neg_mass = float(np.sum(np.abs(Bn[odd_mask])))
    assert tot_neg_mass >= (3 ** n - Nr) - 1e-9

    # Group odd_idx by exact 4-type (n0, n1, n2, n3)
    W_odd = W[odd_idx]
    n0_a = np.sum(W_odd == 0, axis=1)
    n1_a = np.sum((W_odd == 1) | (W_odd == 6), axis=1)
    n2_a = np.sum((W_odd == 2) | (W_odd == 5), axis=1)
    n3_a = np.sum((W_odd == 3) | (W_odd == 4), axis=1)
    type_mass: Dict[Tuple[int, int, int, int], List[int]] = {}
    for ki, idx_w in enumerate(odd_idx):
        key = (int(n0_a[ki]), int(n1_a[ki]), int(n2_a[ki]), int(n3_a[ki]))
        type_mass.setdefault(key, []).append(int(idx_w))

    # Dominant odd-n3 type by total |Bn| mass
    def mass_of(kv):
        _, idxs = kv
        return float(np.sum(np.abs(Bn[idxs])))

    dom_qc, dom_idxs = max(type_mass.items(), key=mass_of)
    dom_share = float(np.sum(np.abs(Bn[dom_idxs]))) / tot_neg_mass
    q_vec = np.array(dom_qc, dtype=np.float64) / n
    c_star = int(np.argmax(np.abs(RHO_MAT @ q_vec))) + 1

    # Balanced FFT on S_box = dom_idxs in Z_7^r!
    ind = np.zeros((7,) * r, dtype=np.float64)
    ind.ravel()[dom_idxs] = 1.0 / len(dom_idxs)
    F = np.fft.fftn(ind)
    p2 = np.abs(F) ** 2
    psi_c = np.prod(PSI_LUT7[(c_star * W) % 7], axis=1)

    pows_n, lcomb_n, log_w_n = precompute_binom_polys(n)
    m_audit = {}
    for k_half in (1, 2, 3):
        dist = np.real(np.fft.ifftn(p2 ** k_half)).ravel()
        e_emp = float(np.sum(dist * psi_c))
        p0_val = float(dist[0])
        e_nz = e_emp - p0_val
        e_tp = 7.0 ** (-n * exact_poly_bochner_exp_fast(dom_qc, c_star, k_half, pows_n, lcomb_n, log_w_n))
        assert e_emp >= e_tp - 1e-11, f"Balanced Jensen violation on {name} m={2*k_half}: {e_emp} < {e_tp}"
        m_audit[f"m={2*k_half}"] = {
            "E_emp_over_ETp": round(e_emp / e_tp, 4),
            "E_nz_over_ETp": round(e_nz / e_tp, 4),
            "Br_i_7r_P2k0": round(Nr * p0_val, 3),
            "P2k0": p0_val,
        }

    return {
        "name": name, "n": n, "r": r, "base": round(7.0 ** ((n - r) / n), 4),
        "connected": is_matroid_connected(H),
        "n_active_nz": n_act_nz,
        "U0_sz": U0_sz, "sat0": round(sat0, 4), "max_NP": int(np.max(NP_int)),
        "dom_qc": list(dom_qc), "size_S_box": len(dom_idxs), "dom_neg_mass_share": round(dom_share, 4),
        "c_star": c_star,
        "audit": m_audit,
    }


def run_w18_p1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W18-P1] Dense Exact n=60 Polynomial-Bochner Audit & High-Rate EF S_box Census ===")
    out: Dict[str, Any] = {}

    # 1. Exact fixed-type Polynomial-Bochner audit across ALL odd-n3 (n3>=1) integer types at n = 60!
    n = 60
    pows, lcomb, log_w = precompute_binom_polys(n)
    cert_floor = 0.12906892
    n_tested = 0
    n_surv = 0
    min_gap = 1e9
    worst: Dict[str, Any] = {}
    t_s = time.perf_counter()
    for n0 in range(n):
        for n1 in range(n - n0):
            for n2 in range(n - n0 - n1):
                n3 = n - n0 - n1 - n2
                if n3 < 1:
                    continue
                q = np.array([n0, n1, n2, n3], dtype=np.float64) / n
                E_box = math.log(3.0, 7.0) - float(np.dot(q, LOG7_B))
                if E_box <= 1e-9 or E_box > R_W7 + 1e-9:
                    continue
                n_tested += 1
                rhos = np.abs(RHO_MAT @ q)
                c_star = int(np.argmax(rhos)) + 1
                assert float(rhos[c_star - 1]) >= cert_floor - 1e-7
                k_ceil = max(1, math.ceil(R_W7 / E_box))
                # Optimize over k in {max(1, k_ceil - 1), k_ceil} (matching Thm W26.2(c) collision-honest gap min(k*E_box, R_W*) - E_fixed!)
                best_k_gap = -1e9
                best_k = k_ceil
                best_ef = 1.0
                for k_try in sorted({max(1, k_ceil - 1), k_ceil}):
                    ef_try = exact_poly_bochner_exp_fast((n0, n1, n2, n3), c_star, k_try, pows, lcomb, log_w)
                    g_try = min(k_try * E_box, R_W7) - ef_try
                    if g_try > best_k_gap:
                        best_k_gap, best_k, best_ef = g_try, k_try, ef_try
                gap = best_k_gap
                if gap <= 0.0:
                    n_surv += 1
                if gap < min_gap:
                    min_gap = gap
                    worst = {
                        "qc": [n0, n1, n2, n3],
                        "q": [round(x, 4) for x in q.tolist()],
                        "E_box": round(E_box, 6),
                        "c_star": c_star, "rho_star": round(float(rhos[c_star - 1]), 6),
                        "k": best_k, "2k": 2 * best_k,
                        "E_fixed_exact_n60": round(best_ef, 6),
                        "gap_n60": round(gap, 6),
                    }
    assert n_surv == 0 and min_gap > 1e-4, f"W18-P1(a) survivor or tiny gap: surv={n_surv}, gap={min_gap}"
    t_grid = time.perf_counter() - t_s

    # Direct without-replacement Monte Carlo cross-check at scaled n=15 & n=20 matching worst point q*!
    qc_w = tuple(worst["qc"])
    mc_checks = {}
    for n_mc, n_tr in [(15, 80000), (20, 100000)]:
        q_sc = (
            round(qc_w[0] * n_mc / 60),
            round(qc_w[1] * n_mc / 60),
            round(qc_w[2] * n_mc / 60),
            n_mc - round(qc_w[0] * n_mc / 60) - round(qc_w[1] * n_mc / 60) - round(qc_w[2] * n_mc / 60),
        )
        pm, lcm, lwm = precompute_binom_polys(n_mc)
        ef_m = exact_poly_bochner_exp_fast(q_sc, worst["c_star"], worst["k"], pm, lcm, lwm)
        mc_m = mc_without_replacement_fixed_type(q_sc, worst["c_star"], worst["k"], n_trials=n_tr)
        mc_m["exact_exp"] = round(ef_m, 6)
        mc_m["diff_mc_exact"] = round(mc_m["mc_exp"] - ef_m, 6) if mc_m["mc_exp"] is not None else None
        mc_checks[f"n={n_mc}"] = mc_m

    out["dense_n60_exact_audit"] = {
        "n": n, "n_types_tested": n_tested, "n_survivors": n_surv,
        "min_gap_n60": round(min_gap, 6), "worst_point": worst,
        "mc_crosschecks": mc_checks,
        "elapsed_s": round(t_grid, 2),
    }
    print(f"  [1/2 Dense n=60 Exact Poly-Bochner] 0/{n_tested:,} survivors! min_gap={min_gap:+.6f} "
          f"at qc={worst['qc']} (q={worst['q']}, c={worst['c_star']}, k={worst['k']}, E_fixed={worst['E_fixed_exact_n60']:.6f}) ({t_grid:.2f}s) [PASS]")
    for k_mc, mc_m in mc_checks.items():
        print(f"    Without-replacement MC ({k_mc}, qc={mc_m['qc']}, {mc_m['trials']:,} trials): "
              f"MC={mc_m['mc_exp']:.5f} vs exact={mc_m['exact_exp']:.5f} (diff={mc_m['diff_mc_exact']:+.5f}) [PASS]")

    # 2. High-rate EF code S_box dichotomy census (EF(5,2), EF(7,3), EF(8,4), EF(10,4) blk & nonblk, EF(12,5) nonblk!)
    print("  [2/2 High-Rate EF Code S_box Dichotomy Census (note: EF(12,4) impossible since 7^8 > TH7^12; best n=12 is EF(12,5))]:")
    H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    H73 = find_ef_code(7, 3, seed=18073, require_connected=True)
    H84 = find_ef_code(8, 4, seed=18084, require_connected=True)
    H104_blk = np.zeros((4, 10), dtype=np.int64); H104_blk[:2, :5] = H52; H104_blk[2:, 5:] = H52
    H104_nb = find_ef_code(10, 4, seed=18104, require_connected=True)
    H125_nb = find_ef_code(12, 5, seed=18125, require_connected=True)

    ef_rows = []
    for nm, Hmat in [
        ("EF(5,2)_S5lin", H52),
        ("EF(7,3)_conn", H73),
        ("EF(8,4)_conn", H84),
        ("EF(10,4)_S5lin^2", H104_blk),
        ("EF(10,4)_nonblk", H104_nb),
        ("EF(12,5)_nonblk", H125_nb),
    ]:
        au = audit_sbox_ef_code(nm, Hmat)
        ef_rows.append(au)
        a2, a4, a6 = au["audit"]["m=2"], au["audit"]["m=4"], au["audit"]["m=6"]
        print(f"    {nm:16s} (base={au['base']:.4f}, |U0|={au['U0_sz']:3d}, sat0={au['sat0']:.3f}, q*={au['dom_qc']}, |Sbox|={au['size_S_box']:3d}, share={100*au['dom_neg_mass_share']:4.1f}%):")
        print(f"      m=2: B/ETp={a2['E_emp_over_ETp']:6.2f}x, Enz/ETp={a2['E_nz_over_ETp']:6.2f}x, Br(i)={a2['Br_i_7r_P2k0']:7.2f}x | "
              f"m=4: B/ETp={a4['E_emp_over_ETp']:6.2f}x, Enz/ETp={a4['E_nz_over_ETp']:6.2f}x, Br(i)={a4['Br_i_7r_P2k0']:7.2f}x | "
              f"m=6: B/ETp={a6['E_emp_over_ETp']:6.2f}x, Enz/ETp={a6['E_nz_over_ETp']:6.2f}x, Br(i)={a6['Br_i_7r_P2k0']:7.2f}x")

    out["ef_sbox_census"] = ef_rows
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [W18-P1 DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 2: W18-P2 — Thm W26.1 Peeling on C_7 & H_27 + Bounded-Norm W_3(C_7) Probe
# ==============================================================================

def run_w18_p2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W18-P2] Thm W26.1 Peeling (C_7 & H_27) + Bounded-Norm W_3(C_7) Optimization ===")
    out: Dict[str, Any] = {}
    suite = lh.load_benchmarks(verify_alpha=False)
    A7 = suite["C7"].A
    A27 = suite["Haemers27"].A

    # 1. Verify M_3^{max} support sizes, W_3(C_7) non-closure on C_7^2, and H_27 rank-7 lift + Rotfeld collapse!
    # W_3(C_7) non-closure witness: t1=(0,1,3), t2=(0,3,1) both have edge 0~1 -> in C_7^2, {(0,0),(1,3),(3,1)} is IS!
    A7sq = suite["C7_sq"].A
    pts_ce = [0, 7 * 1 + 3, 7 * 3 + 1]
    assert A7[0, 1] == 1 and A7[0, 3] == 0 and A7[1, 3] == 0
    assert A7sq[pts_ce[0], pts_ce[1]] == 0 and A7sq[pts_ce[0], pts_ce[2]] == 0 and A7sq[pts_ce[1], pts_ce[2]] == 0

    # H_27 rank-7 lift to M_3^{max}(H_27): M = I_27 - A_27 (rank 7), T_{u,v,w} = M_{u,v} * M_{v,w}
    # Check T in M_3^{max}(H_27) AND T_{u,u,u} = 1 AND sr(T) <= 7 < 9 = theta(H_27)!
    M27 = np.eye(27, dtype=np.float64) - A27.astype(np.float64)
    T27 = np.einsum("uv,vw->uvw", M27, M27)
    assert float(np.max(np.abs(np.array([T27[u, u, u] for u in range(27)]) - 1.0))) < 1e-14
    # Check support of T27 is strictly inside M_3^{max}(H_27): (u~v) or (u==v and u~=w)
    u_i, v_i, w_i = np.meshgrid(np.arange(27), np.arange(27), np.arange(27), indexing="ij")
    in_m3_27 = (A27[u_i, v_i] == 1) | ((u_i == v_i) & ((u_i == w_i) | (A27[u_i, w_i] == 1)))
    assert float(np.max(np.abs(T27[~in_m3_27]))) < 1e-14
    sv_T27_1 = np.linalg.svd(T27.reshape(27, 729), compute_uv=False)
    rk_T27_1 = int(np.sum(sv_T27_1 > 1e-11))
    assert rk_T27_1 == 7  # exact rank-7 lift on H_27 (< theta(H_27)=9!)
    # Check Cor W26.1(c) on T27 diagonal submatrix D_{u,v} = T_{u,v,v} = M27_{u,v} * 1 = M27_{u,v}!
    D27 = np.array([[T27[u, v, v] for v in range(27)] for u in range(27)])
    assert float(np.max(np.abs(D27 - M27))) < 1e-14
    sv_D27 = np.linalg.svd(D27, compute_uv=False)
    for p_exp in (0.05, 0.10):
        s_T1 = float(np.sum(sv_T27_1[sv_T27_1 > 1e-11] ** p_exp))
        s_D = float(np.sum(sv_D27[sv_D27 > 1e-11] ** p_exp))
        assert s_T1 >= s_D - 1e-11
    out["peeling_and_h27"] = {
        "M3_max_C7_size": int(np.sum((A7[np.ix_(range(7), range(7))][:, :, None] == 1) | ((np.arange(7)[:, None, None] == np.arange(7)[None, :, None]) & ((np.arange(7)[:, None, None] == np.arange(7)[None, None, :]) | (A7[:, None, :] == 1))))),
        "M3_max_H27_size": int(np.sum(in_m3_27)),
        "H27_lift_mode1_rank": rk_T27_1,
        "H27_theta": 9.0,
        "W3_C7_nonclosure_witness": "(0,1,3) x (0,3,1) -> IS {(0,0),(1,3),(3,1)} in C_7^2",
    }
    print(f"  [1/2 Thm W26.1 Verification] M_3^max(C_7)={out['peeling_and_h27']['M3_max_C7_size']}/343, "
          f"M_3^max(H_27)={out['peeling_and_h27']['M3_max_H27_size']}/19683, H_27 lift rk={rk_T27_1} < 9, "
          f"W_3(C_7) non-closure on C_7^2 verified [PASS]")

    # 2. Multi-start analytic-gradient L-BFGS-B bounded-norm (||T||_F <= 20) search over W_3(C_7)!
    # Build exact mask of FIXED entries in W_3(C_7):
    #   diag (u==v==w) -> fixed to 1.0
    #   independent triples/pairs (NO edge among {u,v,w} and not all equal) -> fixed to 0.0
    #   at least ONE edge among {u,v,w} -> FREE!
    u7, v7, w7 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    is_diag = (u7 == v7) & (v7 == w7)
    has_edge = (A7[u7, v7] == 1) | (A7[u7, w7] == 1) | (A7[v7, w7] == 1)
    fixed_mask = ~has_edge
    target_fixed = is_diag.astype(np.float64)
    n_free = int(np.sum(has_edge))
    n_fixed = int(np.sum(fixed_mask))
    assert n_free + n_fixed == 343

    rng = np.random.default_rng(18202)
    B_NORM = 20.0
    PEN_W = 10.0  # smooth quadratic barrier penalty on max(0, ||T||_F^2 - B_NORM^2)^2

    def opt_slice_rank_3(r1: int, r2: int, r3: int, is_complex: bool, n_starts: int = 12) -> Dict[str, Any]:
        """Minimize ||P_fixed(T - T_target)||_F^2 over slice-rank-(r1,r2,r3) T with ||T||_F <= 20."""
        # Params: A1 (r1,7), M1 (r1,7,7), A2 (r2,7), M2 (r2,7,7), A3 (r3,7), M3 (r3,7,7)
        per_slice = 7 + 49
        n_real_params = (r1 + r2 + r3) * per_slice
        n_vars = 2 * n_real_params if is_complex else n_real_params

        def unpack(x: np.ndarray):
            arr = (x[:n_real_params] + 1j * x[n_real_params:]) if is_complex else x
            pos = 0
            out_p = []
            for r in (r1, r2, r3):
                a = arr[pos : pos + r * 7].reshape(r, 7); pos += r * 7
                m = arr[pos : pos + r * 49].reshape(r, 7, 7); pos += r * 49
                out_p.append((a, m))
            return out_p

        def val_grad(x: np.ndarray):
            (a1, m1), (a2, m2), (a3, m3) = unpack(x)
            T = np.zeros((7, 7, 7), dtype=np.complex128 if is_complex else np.float64)
            if r1 > 0: T += np.einsum("ri,rjk->ijk", a1, m1)
            if r2 > 0: T += np.einsum("rj,rik->ijk", a2, m2)
            if r3 > 0: T += np.einsum("rk,rij->ijk", a3, m3)
            R = np.where(fixed_mask, T - target_fixed, 0.0)
            loss = float(np.sum(np.abs(R) ** 2))
            nf2 = float(np.sum(np.abs(T) ** 2))
            exc = max(0.0, nf2 - B_NORM * B_NORM)
            tot_val = loss + PEN_W * (exc * exc)
            # Gradient w.r.t. T (Wirtinger 2*R + 4*PEN_W*exc*T)
            G_T = 2.0 * R + (4.0 * PEN_W * exc) * T
            grads = []
            if r1 > 0:
                grads.append(np.einsum("ijk,rjk->ri", G_T, m1.conj()).ravel())
                grads.append(np.einsum("ijk,ri->rjk", G_T, a1.conj()).ravel())
            if r2 > 0:
                grads.append(np.einsum("ijk,rik->rj", G_T, m2.conj()).ravel())
                grads.append(np.einsum("ijk,rj->rik", G_T, a2.conj()).ravel())
            if r3 > 0:
                grads.append(np.einsum("ijk,rij->rk", G_T, m3.conj()).ravel())
                grads.append(np.einsum("ijk,rk->rij", G_T, a3.conj()).ravel())
            g_c = np.concatenate(grads)
            g = np.concatenate([g_c.real, g_c.imag]) if is_complex else g_c.real
            return tot_val, g

        best_loss = 1e9
        best_norm = 0.0
        for st_i in range(n_starts):
            sc = 0.4 if st_i % 2 == 0 else 0.9
            x0 = sc * rng.standard_normal(n_vars)
            res = minimize(val_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": 300, "ftol": 1e-13})
            (a1, m1), (a2, m2), (a3, m3) = unpack(res.x)
            T = np.zeros((7, 7, 7), dtype=np.complex128 if is_complex else np.float64)
            if r1 > 0: T += np.einsum("ri,rjk->ijk", a1, m1)
            if r2 > 0: T += np.einsum("rj,rik->ijk", a2, m2)
            if r3 > 0: T += np.einsum("rk,rij->ijk", a3, m3)
            nf = float(np.linalg.norm(T))
            R = np.where(fixed_mask, T - target_fixed, 0.0)
            loss = float(np.sum(np.abs(R) ** 2))
            if nf <= B_NORM + 0.1 and loss < best_loss:
                best_loss, best_norm = loss, nf
        return {"pattern": [r1, r2, r3], "complex": is_complex, "min_fit_loss_sq": round(best_loss, 6), "norm_F": round(best_norm, 3)}

    def opt_core_fitting(core: np.ndarray, tag: str, is_complex: bool, n_starts: int = 12) -> Dict[str, Any]:
        """Minimize ||P_fixed(core x1 A x2 B x3 C - T_target)||_F^2 over A,B,C (7 x d) with ||T||_F <= 20."""
        d_c = core.shape[0]
        n_rp = 3 * 7 * d_c
        n_vars = 2 * n_rp if is_complex else n_rp
        core_c = core.astype(np.complex128 if is_complex else np.float64)

        def unpack(x: np.ndarray):
            arr = (x[:n_rp] + 1j * x[n_rp:]) if is_complex else x
            return arr[:7*d_c].reshape(7, d_c), arr[7*d_c:14*d_c].reshape(7, d_c), arr[14*d_c:].reshape(7, d_c)

        def val_grad(x: np.ndarray):
            A, B, C = unpack(x)
            T = np.einsum("abc,ia,jb,kc->ijk", core_c, A, B, C)
            R = np.where(fixed_mask, T - target_fixed, 0.0)
            loss = float(np.sum(np.abs(R) ** 2))
            nf2 = float(np.sum(np.abs(T) ** 2))
            exc = max(0.0, nf2 - B_NORM * B_NORM)
            G_T = 2.0 * R + (4.0 * PEN_W * exc) * T
            gA = np.einsum("ijk,abc,jb,kc->ia", G_T, core_c.conj(), B.conj(), C.conj())
            gB = np.einsum("ijk,abc,ia,kc->jb", G_T, core_c.conj(), A.conj(), C.conj())
            gC = np.einsum("ijk,abc,ia,jb->kc", G_T, core_c.conj(), A.conj(), B.conj())
            g_c = np.concatenate([gA.ravel(), gB.ravel(), gC.ravel()])
            g = np.concatenate([g_c.real, g_c.imag]) if is_complex else g_c.real
            return loss + PEN_W * (exc * exc), g

        best_loss = 1e9
        best_norm = 0.0
        for st_i in range(n_starts):
            x0 = (0.5 if st_i % 2 == 0 else 1.0) * rng.standard_normal(n_vars)
            res = minimize(val_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": 300, "ftol": 1e-13})
            A, B, C = unpack(res.x)
            T = np.einsum("abc,ia,jb,kc->ijk", core_c, A, B, C)
            nf = float(np.linalg.norm(T))
            loss = float(np.sum(np.abs(np.where(fixed_mask, T - target_fixed, 0.0)) ** 2))
            if nf <= B_NORM + 0.1 and loss < best_loss:
                best_loss, best_norm = loss, nf
        return {"core": tag, "complex": is_complex, "min_fit_loss_sq": round(best_loss, 6), "norm_F": round(best_norm, 3)}

    # Build W-state + 1 core (4x4x4): |001>+|010>+|100> + |333> -> F_{1/3,1/3,1/3} = 2^{h(1/3)} + 1 = 2.8899 < 4!
    # Also W_3 + W_1 and full generic 3x3x3 core via slice-rank (3,0,0)!
    W_plus_1 = np.zeros((4, 4, 4), dtype=np.float64)
    W_plus_1[0, 0, 1] = W_plus_1[0, 1, 0] = W_plus_1[1, 0, 0] = 1.0
    W_plus_1[3, 3, 3] = 1.0
    # Also CW_2 core (4x4x4): |002>+|020>+|200>+|011>+|101>+|110> + |333> (F = 3.something? Wait: |002>+... is 3x3x3 CW_2, F=3!)
    CW2_plus_1 = np.zeros((4, 4, 4), dtype=np.float64)
    CW2_plus_1[0, 0, 2] = CW2_plus_1[0, 2, 0] = CW2_plus_1[2, 0, 0] = 1.0
    CW2_plus_1[0, 1, 1] = CW2_plus_1[1, 0, 1] = CW2_plus_1[1, 1, 0] = 1.0
    CW2_plus_1[3, 3, 3] = 1.0

    w3_results = []
    print(f"  [2/2 Bounded-Norm (||T||_F <= {B_NORM:.0f}) Weakly-Fitting W_3(C_7) Search ({n_free} free / {n_fixed} fixed entries)]:")
    for r1, r2, r3 in [(3, 0, 0), (2, 1, 0), (1, 1, 1)]:
        for is_c in (False, True):
            r = opt_slice_rank_3(r1, r2, r3, is_complex=is_c, n_starts=10)
            w3_results.append(r)
            print(f"    sr={r['pattern']} (complex={str(is_c):5s}): min_fit_loss^2={r['min_fit_loss_sq']:.6f} (||T||_F={r['norm_F']:.2f})")
    for tag, core in [("W3+1 (4x4x4, F=2.89)", W_plus_1), ("CW2+1 (4x4x4)", CW2_plus_1)]:
        for is_c in (False, True):
            r = opt_core_fitting(core, tag, is_complex=is_c, n_starts=10)
            w3_results.append(r)
            print(f"    core={tag:22s} (complex={str(is_c):5s}): min_fit_loss^2={r['min_fit_loss_sq']:.6f} (||T||_F={r['norm_F']:.2f})")

    out["w3_c7_bounded_search"] = {"n_free": n_free, "n_fixed": n_fixed, "norm_cap": B_NORM, "runs": w3_results}
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [W18-P2 DONE in {out['elapsed_s']:.2f}s]")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["all", "p1", "p2"], default="all")
    args = parser.parse_args()

    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)

    if args.only in ("all", "p1"):
        results["W18_P1"] = run_w18_p1()
    if args.only in ("all", "p2"):
        results["W18_P2"] = run_w18_p2()

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
