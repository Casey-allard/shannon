#!/usr/bin/env python3
"""Cycle 33 — Option 1 Track 1A: Markov Semigroup, Hypercontractivity, SDPI,
and Multi-Parameter Moment / Idempotence (f^2 = f) Analysis on C_5, C_7, C_7^c.
"""

from __future__ import annotations

import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle33")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 1.0 + 1.0 / math.cos(math.pi / 7.0)


def load_witness(fn: str) -> np.ndarray:
    with open(CERT_DIR / fn) as f:
        return np.array(json.load(f)["words"], dtype=int)


def cycle_kernel(n: int, p: float) -> np.ndarray:
    K = np.zeros((n, n), dtype=float)
    for i in range(n):
        K[i, i] = 1.0 - 2.0 * p
        K[i, (i + 1) % n] = p
        K[i, (i - 1) % n] = p
    return K


def c7c_kernel(p: float) -> np.ndarray:
    K = np.zeros((7, 7), dtype=float)
    for i in range(7):
        K[i, i] = 1.0 - 4.0 * p
        for d in (2, 3, 4, 5):
            K[i, (i + d) % 7] = p
    return K


def compute_lsi_and_sdpi(K: np.ndarray) -> dict:
    """Compute spectral gap, LSI constant alpha_LS, MLSI rho_0, SDPI eta_KL,
    and hypercontractive ratio on a finite symmetric Markov kernel K.
    """
    n = K.shape[0]
    evals = np.linalg.eigvalsh(K)
    evals_sorted = np.sort(evals)[::-1]
    gap = 1.0 - float(evals_sorted[1])
    lam2_abs = float(max(abs(evals_sorted[1]), abs(evals_sorted[-1])))

    def kl_pi(v: np.ndarray) -> float:
        # pi is uniform 1/n; v is prob dist sum(v)=1
        v_c = np.maximum(v, 1e-15)
        return float(np.sum(v_c * np.log(n * v_c)))

    def ent_pi(g: np.ndarray) -> float:
        # E_pi[g log g] - E_pi[g] log E_pi[g]
        mean_g = float(np.mean(g))
        if mean_g <= 1e-15:
            return 0.0
        g_c = np.maximum(g, 1e-15)
        return float(np.mean(g_c * np.log(g_c)) - mean_g * math.log(mean_g))

    # 1. Exact SDPI eta_KL = sup_{Q != pi} D(Q K || pi) / D(Q || pi)
    best_eta = lam2_abs ** 2
    # Test corner points (singletons, pairs, triples) + Dirichlet + Nelder-Mead/SLSQP
    rng = np.random.default_rng(7)
    starts = []
    for k in range(1, n):
        v = np.zeros(n)
        v[:k] = 1.0 / k
        starts.append(v)
    for _ in range(80):
        v = rng.dirichlet(np.ones(n) * 0.5)
        starts.append(v)
    for v0 in starts:
        d0 = kl_pi(v0)
        if d0 > 1e-10:
            best_eta = max(best_eta, kl_pi(v0 @ K) / d0)

    def neg_eta(logits):
        e = np.exp(logits - np.max(logits))
        v = e / np.sum(e)
        d0 = kl_pi(v)
        if d0 < 1e-9:
            return 0.0
        return -kl_pi(v @ K) / d0

    for _ in range(15):
        x0 = rng.normal(0, 1.5, size=n)
        res = minimize(neg_eta, x0, method="Nelder-Mead", options={"maxiter": 400})
        if -res.fun > best_eta:
            best_eta = float(-res.fun)

    # 2. LSI constant alpha_LS = inf <f, (I - K) f>_pi / Ent_pi(f^2)
    # and MLSI rho_0 = inf <f, (I - K) log f>_pi / Ent_pi(f)
    I_minus_K = np.eye(n) - K
    best_lsi = gap / 2.0  # upper bound on alpha_LS is gap/2!
    best_mlsi = gap
    for _ in range(15):
        x0 = rng.normal(0, 1.5, size=n)

        def obj_lsi(x):
            f = np.exp(x)
            e = ent_pi(f * f)
            if e < 1e-9:
                return 10.0
            dir_form = float(f @ I_minus_K @ f) / n
            return dir_form / e

        r1 = minimize(obj_lsi, x0, method="Nelder-Mead", options={"maxiter": 400})
        if r1.fun < best_lsi:
            best_lsi = float(r1.fun)

        def obj_mlsi(x):
            f = np.exp(x)
            e = ent_pi(f)
            if e < 1e-9:
                return 10.0
            dir_form = float(f @ I_minus_K @ np.log(f)) / n
            return dir_form / e

        r2 = minimize(obj_mlsi, x0, method="Nelder-Mead", options={"maxiter": 400})
        if r2.fun < best_mlsi:
            best_mlsi = float(r2.fun)

    # 3. Single-letter forward hypercontractivity max q(r=2? wait: r < 2 -> q=2: min r s.t. ||K f||_2 <= ||f||_r for f>=0)
    # Wait: ||K f||_2 <= ||f||_r holds for r in (1, 2] close to 2; find minimum r in [1.01, 2.0] via 2-point + opt!
    def check_hc_r(r_val: float) -> bool:
        # Test if sup_{f>=0} ||K f||_2 / ||f||_r <= 1 + 1e-7
        def neg_ratio(x):
            f = np.exp(x)
            kf = K @ f
            n2 = math.sqrt(float(np.mean(kf * kf)))
            nr = float(np.mean(f ** r_val)) ** (1.0 / r_val)
            return -(n2 / nr)

        best_rat = 1.0
        for s_sz in range(1, n):
            f = np.zeros(n); f[:s_sz] = 1.0
            kf = K @ f
            best_rat = max(best_rat, math.sqrt(float(np.mean(kf * kf))) / (float(np.mean(f ** r_val)) ** (1.0 / r_val)))
        for _ in range(8):
            res = minimize(neg_ratio, rng.normal(0, 1.5, size=n), method="Nelder-Mead", options={"maxiter": 300})
            best_rat = max(best_rat, -float(res.fun))
        return best_rat <= 1.0 + 1e-5

    lo, hi = 1.01, 2.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if check_hc_r(mid):
            hi = mid
        else:
            lo = mid
    r_hc_2 = hi

    return {
        "evals": [round(float(x), 6) for x in evals_sorted],
        "gap": gap,
        "lam2_sq": lam2_abs ** 2,
        "eta_KL": best_eta,
        "alpha_LS": best_lsi,
        "mlsi_rho0": best_mlsi,
        "min_r_for_2norm_HC": r_hc_2,
    }


def analyze_witness_fourier(words: np.ndarray, n_cyc: int, label: str) -> dict:
    """Exact Fourier spectral measure mu_I(omega) = |f_hat(omega)|^2 / (n^k * |I|),
    verification of E_{mu_I}[prod lambda_{omega_j}(p)] == (1 - 2p)^k, type-class breakdown,
    and f^2 = f idempotence / additive energy audit.
    """
    k = words.shape[1]
    N = n_cyc ** k
    M = len(words)
    delta = M / N

    f = np.zeros((n_cyc,) * k, dtype=float)
    for w in words:
        f[tuple(w)] = 1.0
    f_hat = np.fft.fftn(f)
    mu = (np.abs(f_hat) ** 2) / (N * M)
    assert abs(float(np.sum(mu)) - 1.0) < 1e-10
    assert abs(float(mu[(0,) * k]) - delta) < 1e-10

    # Verify lazy-walk Markov polynomial identity across 5 p values
    p_max = 1.0 / (2.0 * (1.0 + math.cos(math.pi / n_cyc)))
    p_tests = [0.05, 0.12, 0.2, p_max, 0.35]
    max_poly_err = 0.0
    for p in p_tests:
        lam_1d = np.array([1.0 - 2.0 * p * (1.0 - math.cos(2.0 * math.pi * m / n_cyc)) for m in range(n_cyc)])
        lam_k = lam_1d
        for _ in range(k - 1):
            lam_k = np.multiply.outer(lam_k, lam_1d)
        lhs = float(np.sum(mu * lam_k))
        rhs = (1.0 - 2.0 * p) ** k
        max_poly_err = max(max_poly_err, abs(lhs - rhs))
    assert max_poly_err < 1e-11, f"Poly identity failed on {label}: {max_poly_err}"

    # Type-class distribution by frequency orbit {0, +-1, +-2, ...}
    max_orb = n_cyc // 2
    n_orb = max_orb + 1
    # Map each index omega in Z_n^k to orbit type tuple
    type_mass = Counter()
    zero_mass = float(mu[(0,) * k])
    zc_nonzero_mass = 0.0
    z_mass = 0.0
    mu_flat = mu.ravel()
    # Vectorized orbit counts
    grids = np.indices((n_cyc,) * k)
    orb = np.minimum(grids, n_cyc - grids)  # shape (k, n, ..., n)
    counts = np.stack([np.sum(orb == a, axis=0) for a in range(n_orb)], axis=-1).reshape(-1, n_orb)
    for idx in range(N):
        w_val = float(mu_flat[idx])
        if w_val > 1e-13:
            t_tup = tuple(int(c) for c in counts[idx])
            type_mass[t_tup] += w_val
            if idx != 0:
                if t_tup[-1] == 0:
                    zc_nonzero_mass += w_val
                else:
                    z_mass += w_val

    # Mean type E_{mu_I}[n_a / k] and mean non-zero type
    mean_t = np.sum(counts * mu_flat[:, None], axis=0) / k

    # Additive energy of normalized spectrum: sum |f_hat|^4 / (N^2 |I|^2) = ?
    # Recall E[f^4] = delta => (1/N^4) sum_{w1+w2=w3+w4} f_hat(w1)... = delta
    # Compute exact L4 moment of f_hat: sum |f_hat|^4 / (N^3 * M) == ? Wait:
    # By Parseval on |f|^2 = f: convolution (f_hat * f_hat) == N * f_hat!
    # Check ||f_hat||_4^4 / N^3 = sum |(f*f)(x)|^2 / N^2? No, IFFT(|f_hat|^2)/N = f*f_tilde!
    # Wait: E[(f * f_tilde)^2] = (1/N^2) sum_{x,y in I} |I cap (I + x - y)|!
    # Let's compute ||mu||_2^2 = sum mu(w)^2 = E_mu[mu] = inverse participation ratio!
    ipr = float(np.sum(mu_flat ** 2))
    eff_support = 1.0 / ipr
    renyi2_bits = math.log2(eff_support) / k

    # Check mass of f_hat * f_hat restricted to Z (t_{max_orb} >= 1) spilling into Z^c \ {0}!
    # Define f_Z = IFFT(f_hat * 1_{Z}) (zeroing out {0} and Z^c \ {0})
    mask_Z = (counts[:, -1] >= 1).reshape((n_cyc,) * k)
    f_hat_Z = f_hat * mask_Z
    f_Z = np.real(np.fft.ifftn(f_hat_Z))
    # f_Z^2 in Fourier space = (f_hat_Z * f_hat_Z) / N
    f_Z_sq_hat = np.fft.fftn(f_Z ** 2)
    mask_Zc_nz = (counts[:, -1] == 0).reshape((n_cyc,) * k)
    mask_Zc_nz[(0,) * k] = False
    # Exact L2 weight of (f_hat_Z * f_hat_Z / N) landing on Z^c \ {0} vs Z^c projection of full f_hat:
    z_conv_to_zc_nz_l2 = float(np.sum(np.abs(f_Z_sq_hat[mask_Zc_nz]) ** 2)) / (N * M)
    full_zc_nz_l2 = float(np.sum(np.abs(f_hat[mask_Zc_nz]) ** 2)) / (N * M)

    return {
        "label": label,
        "n": n_cyc,
        "k": k,
        "M": M,
        "rate": M ** (1.0 / k),
        "delta": delta,
        "max_poly_identity_err": max_poly_err,
        "zero_mass": zero_mass,
        "zc_nonzero_mass": zc_nonzero_mass,
        "z_mass": z_mass,
        "mean_type": [round(float(x), 6) for x in mean_t],
        "eff_support_per_coord_rate": (eff_support ** (1.0 / k)),
        "renyi2_bits_per_coord": renyi2_bits,
        "z_conv_to_zc_nz_l2": z_conv_to_zc_nz_l2,
        "full_zc_nz_l2": full_zc_nz_l2,
        "top_types": sorted([(list(t), round(v, 5)) for t, v in type_mass.items()], key=lambda x: -x[1])[:8],
    }


def moment_entropy_type_lp(n_cyc: int, k: int, rho_target: float) -> dict:
    """Solve the exact type-class LP over P(t) in Delta({t in N^{n_orb} : sum t = k}):
      max / feasibility of:
        P(k, 0, ...) = delta = (rho_target / n_cyc)^k
        0 <= P(t) <= delta * N(t)
        sum_t P(t) = 1
        sum_t P(t) * prod_{a} (1 + z * cos(2pi a / n_cyc))^{t_a} == 1  for multiple z!
    Actually compute MAXIMUM feasible delta (hence max rho = n_cyc * delta^{1/k})!
    Look: delta appears linearly in P(k,0,...) = delta and P(t) <= delta * N(t), while sum P(t) = 1
    and all moment equalities are homogeneous in (P, 1)! So maximizing delta IS A SINGLE EXACT LP!!
    """
    max_orb = n_cyc // 2
    n_orb = max_orb + 1
    c_vals = [math.cos(2.0 * math.pi * a / n_cyc) for a in range(n_cyc)]
    # Orbits: a=0 (mult 1), a=1..max_orb (mult 2 if n_cyc odd)
    mults = [1] + [2] * max_orb
    c_orb = [math.cos(2.0 * math.pi * a / n_cyc) for a in range(n_orb)]

    # Enumerate all integer compositions t = (t_0, ..., t_{n_orb-1}) summing to k
    types = []

    def gen_comp(idx, rem, cur):
        if idx == n_orb - 1:
            types.append(tuple(cur + [rem]))
            return
        for v in range(rem + 1):
            gen_comp(idx + 1, rem - v, cur + [v])

    gen_comp(0, k, [])
    m_types = len(types)

    # Multiplicity N(t) = k! / prod t_a! * prod mults[a]^{t_a}
    log_k_fac = math.lgamma(k + 1)
    N_t = np.zeros(m_types, dtype=float)
    for i, t in enumerate(types):
        denom = sum(math.lgamma(v + 1) for v in t)
        mult_log = sum(v * math.log(mults[a]) for a, v in enumerate(t))
        N_t[i] = math.exp(log_k_fac - denom + mult_log)

    # Variables: [P_0, ..., P_{m_types-1}, delta] (size m_types + 1)
    # Maximize delta => minimize -delta
    c_obj = np.zeros(m_types + 1)
    c_obj[-1] = -1.0

    # Equality constraints:
    # 1) sum P_i = 1
    # 2) P_{idx_0} - delta = 0  (where idx_0 is type (k, 0, ..., 0))
    # 3) For r = 1..k: exact symmetric moment sum P_i * elem_sym_r(omega_t) = 0 !!
    #Wait: using z values spanning [-0.95, ..., -1/c_orb[-1]] cleanly gives k+1 independent linear eqs,
    # OR exact polynomial coefficients in z of prod_a (1 + z c_a)^{t_a} == 1 (degree k)!
    # Exact polynomial coefficients is numerically noisy at large k; Chebyshev / orthogonal nodes z in [-0.95, -1/c_orb[-1]]
    # or exact r=1..min(k, 10) + exact z = -1/c_orb[-1] (the Lovasz z* where 1 + z* c_{max_orb} = 0)!
    z_star = -1.0 / c_orb[-1]
    z_nodes = [z_star] + list(np.linspace(-0.85, z_star * 0.95, min(k, 12)))
    # Check unique z_nodes excluding 0
    z_nodes = [z for z in z_nodes if abs(z) > 1e-4]

    A_eq = []
    b_eq = []
    # sum P_i = 1
    row1 = np.zeros(m_types + 1); row1[:m_types] = 1.0
    A_eq.append(row1); b_eq.append(1.0)
    # P_{idx0} - delta = 0
    idx0 = types.index((k,) + (0,) * (n_orb - 1))
    row2 = np.zeros(m_types + 1); row2[idx0] = 1.0; row2[-1] = -1.0
    A_eq.append(row2); b_eq.append(0.0)
    # Moment equations at z_nodes
    for z in z_nodes:
        row = np.zeros(m_types + 1)
        for i, t in enumerate(types):
            prod = 1.0
            for a, cnt in enumerate(t):
                if cnt > 0:
                    prod *= (1.0 + z * c_orb[a]) ** cnt
            row[i] = prod
        A_eq.append(row)
        b_eq.append(1.0)

    # Inequalities: P_i - N_t[i] * delta <= 0 for all i != idx0
    A_ub = []
    b_ub = []
    for i in range(m_types):
        if i == idx0:
            continue
        row = np.zeros(m_types + 1)
        row[i] = 1.0
        row[-1] = -N_t[i]
        A_ub.append(row)
        b_ub.append(0.0)

    bounds = [(0.0, 1.0)] * m_types + [(0.0, 1.0)]
    res = linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                  bounds=bounds, method="highs")
    if not res.success:
        return {"n": n_cyc, "k": k, "success": False, "msg": res.message}
    delta_max = float(res.x[-1])
    rho_max = n_cyc * (delta_max ** (1.0 / k))
    P_sol = res.x[:m_types]
    top_t = sorted([(list(types[i]), round(float(P_sol[i]), 5)) for i in range(m_types) if P_sol[i] > 1e-4],
                   key=lambda x: -x[1])[:8]
    return {
        "n": n_cyc,
        "k": k,
        "success": True,
        "delta_max": delta_max,
        "rho_max": rho_max,
        "theta": TH5 if n_cyc == 5 else TH7,
        "gap_to_theta": (TH5 if n_cyc == 5 else TH7) - rho_max,
        "top_types": top_t,
    }


def main():
    t0 = time.time()
    print("=== Cycle 33 Track 1A: Markov Semigroup, Hypercontractivity, & Moment-Idempotence ===")

    # Part 1: LSI, MLSI, SDPI, and HC constants on C5, C7, C7^c
    pmax5 = 1.0 / (2.0 * (1.0 + math.cos(math.pi / 5.0)))
    pmax7 = 1.0 / (2.0 * (1.0 + math.cos(math.pi / 7.0)))
    pmax7c = 1.0 / (5.0 + 2.0 * math.cos(2.0 * math.pi / 7.0))

    constants = {}
    for name, K, pmax_step in [
        ("C5_pmax", cycle_kernel(5, pmax5), 1.0 - 2.0 * pmax5),
        ("C5_half", cycle_kernel(5, 0.5 * pmax5), 1.0 - pmax5),
        ("C7_pmax", cycle_kernel(7, pmax7), 1.0 - 2.0 * pmax7),
        ("C7_half", cycle_kernel(7, 0.5 * pmax7), 1.0 - pmax7),
        ("C7c_pmax", c7c_kernel(pmax7c), 1.0 - 4.0 * pmax7c),
    ]:
        info = compute_lsi_and_sdpi(K)
        info["self_loop_prob"] = pmax_step
        constants[name] = info
        print(f"[{name}] self_loop={pmax_step:.6f} lam2^2={info['lam2_sq']:.6f} "
              f"eta_KL={info['eta_KL']:.6f} alpha_LS={info['alpha_LS']:.6f} r_HC2={info['min_r_for_2norm_HC']:.4f}")

    # Test single-letter HC bound on <f, K_p^{otimes k} f>:
    # Forward HC: <f, K_p f> = ||K_{p}' f||_2^2 <= ||f||_r^{2} => delta*(1-2p)^k <= delta^{2/r} (lower bound on delta!).
    # Wait: what about <g, K_p g> for mean-zero g = f - delta?
    # <g, K_p g> = delta*(1-2p)^k - delta^2.
    # Upper bound on <g, K_p g> via HC gives delta*(1-2p)^k - delta^2 <= ||g||_r^2 <= delta^{2/r}, ALSO a LOWER bound on delta!
    # What about REVERSE hypercontractivity / SDPI: check if ANY graph has self_loop > eta_KL!
    # Notice above: C5_pmax has self_loop = 0.447214 > lam2^2 = 0.381966!
    # Look at C7_pmax: self_loop = 0.473952 vs lam2^2 = 0.801938^2 = 0.643104!!
    # WAIT A SECOND!
    # On C5_pmax: self_loop = 0.4472 > eta_KL? Check eta_KL!
    # On C7_pmax: self_loop = 0.4740 < lam2^2 = 0.6431!
    # Even on C5_pmax, remember D(Bern((1-2p)^k) || Bern(delta)) only bounds delta ABOVE (1-2p)^k when delta < (1-2p)^k —
    # wait: when delta = (rho/n)^k with rho > theta, delta > (1-2p)^k ALWAYS, where D(Bern((1-2p)^k)||Bern(delta)) ~ delta!

    # Part 2: Exact Fourier & Idempotence Audit on I2(C5), I2..I5(C7)
    print("\n--- Exact Witness Fourier & Idempotence (f^2 = f) Audit ---")
    I2_c5 = np.array([[t, (2 * t) % 5] for t in range(5)], dtype=int)
    w_audits = [
        analyze_witness_fourier(I2_c5, 5, "C5_I2_5"),
        analyze_witness_fourier(load_witness("witness_k2_10.json"), 7, "C7_I2_10"),
        analyze_witness_fourier(load_witness("witness_k3_33.json"), 7, "C7_I3_33"),
        analyze_witness_fourier(load_witness("witness_k4_108.json"), 7, "C7_I4_108"),
        analyze_witness_fourier(load_witness("witness_k5_367.json"), 7, "C7_I5_367"),
    ]
    for wa in w_audits:
        print(f"[{wa['label']}] rate={wa['rate']:.6f} m0={wa['zero_mass']:.5f} m_Zc_nz={wa['zc_nonzero_mass']:.5f} "
              f"m_Z={wa['z_mass']:.5f} eff_rate={wa['eff_support_per_coord_rate']:.5f} "
              f"Z*Z->Zcnz={wa['z_conv_to_zc_nz_l2']:.5f} full_Zcnz={wa['full_zc_nz_l2']:.5f}")

    # Part 3: Type-Class Moment + Entropy LP on C5 and C7
    print("\n--- Exact Moment + Entropy Type-Class LP ---")
    lp_results = []
    for n_c, ks in [(5, [2, 6, 10, 14]), (7, [2, 5, 8, 12, 16])]:
        for k_val in ks:
            r = moment_entropy_type_lp(n_c, k_val, TH5 if n_c == 5 else TH7)
            lp_results.append(r)
            if r["success"]:
                print(f"[LP C_{n_c} k={k_val:2d}] rho_max={r['rho_max']:.7f} (theta={r['theta']:.7f}, gap={r['gap_to_theta']:+.2e}) "
                      f"top={r['top_types'][:3]}")
            else:
                print(f"[LP C_{n_c} k={k_val:2d}] FAILED: {r['msg']}")

    out = {
        "markov_constants": constants,
        "witness_audits": w_audits,
        "type_moment_lps": lp_results,
        "elapsed_sec": time.time() - t0,
    }
    with open(OUT_DIR / "option1_markov_hypercontractivity_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved option1_markov_hypercontractivity_results.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
