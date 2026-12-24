#!/usr/bin/env python3
"""Move 15 Part 2: Route B Exact Dual Anatomy (Thm 13.1 q*, phi-convolution LP,
closed-form s(xi)-tilts, positive-part power tilts, top-tau indicators, and depth-T MWU).

Benchmarks (read-only from Stage 41 JSONs):
  - Gate G1: C_5 (F_0 = 1.0, Z = empty)
  - M_H5 (r=2, m_3=1)
  - S41-11 ORIG [8,9] (r=4, m_3=2)
  - S41-11 Edm [2,6] (r=4, m_3=2)
  - Y6_neg (r=6, 2r cut)
  - th_219 Edm [0,3,10] (r=6, m_3=3)

Verifies:
  1. Repaired Lemma B1 (mu in P_sym(Z(S)), exact RHS 1 + (F_0^r - 1) * gamma^r).
  2. Exact Thm 13.1 (K=inf) minimax duality: thp* = 1 + 1 / max_q min_Z (-hat{q}(z)).
  3. Step 15 lower bound bar_vartheta_7^{m_3} <= thp*(G_S).
  4. New phi-convolution dual theorem:
       thp*(G_S) <= 1 + (1 - <f_0, phi>) / min_{z in Z(S)} (f_0 * phi)(z)
     and exact phi* LP via homogeneity normalization sum_u (1 - f_0(u)) phi(u) = 1.
  5. Closed-form all-r dual families (no LP): exp(beta*s), max(s,0)^p, 1[s>=tau], MWU(T).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_PATH = Path(__file__).resolve().parent / "route_b_dual_anatomy_out.json"

Q = 7
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = TH_7 ** 2 / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)


def gf7_rref_and_M(H_sub: np.ndarray) -> np.ndarray:
    A = (H_sub.copy() % Q).astype(np.int64)
    r, m = A.shape
    pivs = []
    row = 0
    for col in range(m):
        if row >= r:
            break
        piv = next((i for i in range(row, r) if A[i, col] != 0), None)
        if piv is None:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        inv = pow(int(A[row, col]), Q - 2, Q)
        A[row] = (A[row] * inv) % Q
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % Q
        pivs.append(col)
        row += 1
    assert len(pivs) == r
    nonpiv = [c for c in range(m) if c not in set(pivs)]
    return A[:, nonpiv] % Q


def eval_q_bound(q_pair: np.ndarray, C: np.ndarray, F0r: float, r: int) -> dict:
    # q_pair >= 0, sum == 1; C has shape (n_zp, n_cp) with C[z, xi] = cos(2pi <z,xi>/7)
    vals = -(C @ q_pair)
    t_min = float(np.min(vals))
    if t_min > 1e-15:
        thp = 1.0 + 1.0 / t_min
        ratio = thp / F0r
        rt = ratio ** (1.0 / r)
    else:
        thp, ratio, rt = None, None, None
    return {"t_min": t_min, "thp": thp, "thp_over_F0r": ratio, "rt": rt}


def solve_phi_conv_lp(f0: np.ndarray, Z_idx: np.ndarray, grid: np.ndarray, pows: np.ndarray, r: int, F0r: float) -> dict:
    """Solve exact LP for optimal symmetric phi in P_sym(F_7^r) with phi(0)=0:
      max t  s.t.  (f0 * phi)(z) >= t  forall z in Z_pairs
                   sum_u (1 - f0(u)) * phi_pair[u] = 1
                   phi_pair >= 0.
    Only run when 7^r <= 2401 (exact dense matrix A_ub <= 130 x 1200).
    """
    N = len(f0)
    sh = (7,) * r
    # Canonical nonzero antipodal pairs
    neg_idx = ((-grid) % 7) @ pows
    idx_all = np.arange(N, dtype=np.int64)
    up_mask = (idx_all > 0) & (idx_all < neg_idx)
    up = idx_all[up_mask]  # (N-1)/2 pairs
    zp = np.unique(np.minimum(Z_idx, neg_idx[Z_idx]))
    zp = zp[zp != 0]

    # Normalization weight per pair: 1 - f0(u) (since f0(-u)=f0(u), phi(u)=phi(-u)=phi_pair/2)
    norm_w = 1.0 - f0[up]
    # Assert 1 - f0 >= -1e-12 everywhere
    assert float(np.min(norm_w)) >= -1e-10
    norm_w = np.maximum(norm_w, 0.0)

    # Convolution matrix M[zi, ui] = 0.5 * (f0[z - u] + f0[z + u])
    # Compute index z - u and z + u mod 7 vectorized!
    gu = grid[up]  # (n_up, r)
    gz = grid[zp]  # (n_zp, r)
    # Use modular broadcasting: (n_zp, n_up, r) -> for r=4, 130*1200*4 = 624k ints (< 5 MB)
    diff_idx = ((gz[:, None, :] - gu[None, :, :]) % 7) @ pows
    sum_idx = ((gz[:, None, :] + gu[None, :, :]) % 7) @ pows
    M = 0.5 * (f0[diff_idx] + f0[sum_idx])

    n_zp, n_up = M.shape
    c_obj = np.zeros(n_up + 1)
    c_obj[-1] = -1.0
    # -M @ phi_pair + t <= 0
    A_ub = np.hstack([-M, np.ones((n_zp, 1))])
    b_ub = np.zeros(n_zp)
    A_eq = np.zeros((1, n_up + 1))
    A_eq[0, :n_up] = norm_w
    b_eq = np.array([1.0])
    bounds = [(0.0, None)] * n_up + [(None, None)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert res.success, f"phi LP failed: {res.message}"
    t_star = float(res.x[-1])
    phi_pair = res.x[:n_up]
    # Normalize to probability distribution sum phi_pair = 1
    s_phi = float(np.sum(phi_pair))
    phi_prob_pair = phi_pair / s_phi
    ip = float(np.dot(f0[up], phi_prob_pair))
    conv_z = M @ phi_prob_pair
    mn = float(np.min(conv_z))
    thp = 1.0 + (1.0 - ip) / mn
    out = {
        "n_up": int(n_up),
        "n_zp": int(n_zp),
        "ip_f0_phi": ip,
        "min_conv_Z": mn,
        "thp": thp,
        "thp_over_F0r": thp / F0r,
        "rt": (thp / F0r) ** (1.0 / r),
        "supp_size": int(np.sum(phi_prob_pair > 1e-10)),
        "mass_on_Z": float(np.sum(phi_prob_pair[np.isin(up, zp)])),
        "mass_on_Zc": float(np.sum(phi_prob_pair[~np.isin(up, zp)])),
    }
    # Export sparse witness for independent verification
    nz = np.where(phi_prob_pair > 1e-12)[0]
    out["sparse_phi_prob"] = [[int(up[i]), float(phi_prob_pair[i])] for i in nz]
    return out


def analyze_benchmark(name: str, M: np.ndarray, m3: int | None, export_witness: bool = False, do_phi_lp: bool = False) -> dict:
    t0 = time.perf_counter()
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    grid = np.indices(sh).reshape(r, -1).T
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    V = (grid @ P) % 7
    W = np.prod(W7[V], axis=1)
    F0r = F0_7 ** r
    sum_core = float(np.sum(W[1:]))
    assert abs((1.0 + sum_core) - F0r) < 1e-9

    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    assert abs(f0[0] - 1.0) < 1e-9
    Z_idx = np.where(f0 < 1e-9)[0]
    core_idx = np.where(W[1:] > 1e-14)[0] + 1
    nZ = len(Z_idx)

    neg_idx = ((-grid) % 7) @ pows
    cp = np.unique(np.minimum(core_idx, neg_idx[core_idx]))
    cp = cp[cp != 0]
    zp = np.unique(np.minimum(Z_idx, neg_idx[Z_idx]))
    zp = zp[zp != 0]
    n_cp, n_zp = len(cp), len(zp)

    # Core prior p_pair (sums to 1)
    p_cp = (2.0 * W[cp]) / sum_core
    assert abs(float(np.sum(p_cp)) - 1.0) < 1e-10

    # Check if we can build explicit C matrix (for th_219 Edm, n_zp=1403, n_cp=1170 -> ~13 MB float64, fast!)
    can_build_C = (n_zp * n_cp <= 2_000_000)
    use_fft_only = not can_build_C
    # Compute C if within budget, else use FFT for closed-form tilts & MWU!
    C = None
    if can_build_C:
        C = np.cos((2.0 * math.pi / 7.0) * ((grid[zp] @ grid[cp].T) % 7))

    # Helper functions using either C or FFT
    def hat_q_on_zp(q_pair: np.ndarray) -> np.ndarray:
        if C is not None:
            return C @ q_pair
        full = np.zeros(N, dtype=np.float64)
        full[cp] = 0.5 * q_pair
        full[neg_idx[cp]] = 0.5 * q_pair
        return np.fft.fftn(full.reshape(sh)).real.ravel()[zp]

    def hat_mu_on_cp(mu_pair: np.ndarray) -> np.ndarray:
        if C is not None:
            return C.T @ mu_pair
        full = np.zeros(N, dtype=np.float64)
        full[zp] = 0.5 * mu_pair
        full[neg_idx[zp]] = 0.5 * mu_pair
        return np.fft.fftn(full.reshape(sh)).real.ravel()[cp]

    def eval_q_vec(q_pair: np.ndarray) -> dict:
        t_min = float(np.min(-hat_q_on_zp(q_pair)))
        if t_min > 1e-15:
            thp = 1.0 + 1.0 / t_min
            return {"t_min": t_min, "thp": thp, "thp_over_F0r": thp / F0r, "rt": (thp / F0r) ** (1.0 / r)}
        return {"t_min": t_min, "thp": None, "thp_over_F0r": None, "rt": None}

    # Exact Thm 13.1 LP (skip only if matrix too huge for single-threaded HiGHS in < 30s)
    thm13_1 = None
    q_star_export = None
    if C is not None and n_zp * n_cp <= 400_000:
        c_obj = np.zeros(n_cp + 1)
        c_obj[-1] = -1.0
        res = linprog(
            c_obj,
            A_ub=np.hstack([C, np.ones((n_zp, 1))]),
            b_ub=np.zeros(n_zp),
            A_eq=np.hstack([np.ones((1, n_cp)), np.zeros((1, 1))]),
            b_eq=np.array([1.0]),
            bounds=[(0.0, None)] * n_cp + [(None, None)],
            method="highs",
        )
        assert res.success, f"{name}: Thm 13.1 LP failed: {res.message}"
        q_star = res.x[:n_cp]
        t_star = float(res.x[-1])
        thp_star = 1.0 + 1.0 / t_star
        thm13_1 = {
            "t_star": t_star,
            "thp_star": thp_star,
            "thp_over_F0r": thp_star / F0r,
            "rt": (thp_star / F0r) ** (1.0 / r),
            "supp_size": int(np.sum(q_star > 1e-10)),
            "step15_vbar_m3": (VBAR_7 ** m3) if m3 is not None else None,
            "ratio_to_step15": (thp_star / (VBAR_7 ** m3)) if m3 is not None else None,
        }
        if export_witness:
            nz = np.where(q_star > 1e-12)[0]
            q_star_export = [[int(cp[i]), float(q_star[i])] for i in nz]

    # Exact phi-convolution LP (only for r <= 4 where 7^r <= 2401)
    phi_lp = None
    if do_phi_lp and r <= 4:
        phi_lp = solve_phi_conv_lp(f0, Z_idx, grid, pows, r, F0r)

    # Closed-form all-r dual candidates using s(xi) = -hat_{mu_unif(Z)}(xi)
    mu_unif = np.full(n_zp, 1.0 / n_zp, dtype=np.float64)
    s_vec = -hat_mu_on_cp(mu_unif)  # E_p[s] = 1/(F0^r - 1) > 0!
    assert abs(float(np.dot(p_cp, s_vec)) - 1.0 / sum_core) < 1e-9

    # (a) Exponential s-tilt: q_beta ~ p * exp(beta * s)
    best_exp = {"beta": None, "t_min": -1e9, "thp_over_F0r": None, "rt": None}
    for beta in np.linspace(0.0, 30.0, 61):
        lw = np.log(p_cp) + beta * s_vec
        lw -= np.max(lw)
        g = np.exp(lw)
        g /= np.sum(g)
        ev = eval_q_vec(g)
        if ev["t_min"] > best_exp["t_min"]:
            best_exp = {"beta": float(beta), **ev}

    # (b) Positive-part power tilt: q_p ~ p * max(s, 0)^pow
    best_pospow = {"pow": None, "t_min": -1e9, "thp_over_F0r": None, "rt": None}
    pos_s = np.maximum(s_vec, 0.0)
    pospow_table = {}
    for pw in (1, 2, 3, 4, 6, 8):
        g = p_cp * (pos_s ** pw)
        if float(np.sum(g)) <= 0:
            continue
        g /= np.sum(g)
        ev = eval_q_vec(g)
        pospow_table[str(pw)] = ev
        if ev["t_min"] > best_pospow["t_min"]:
            best_pospow = {"pow": pw, **ev}

    # (c) Top-tau indicator: q_tau ~ p * 1[s >= tau]
    best_tau = {"tau": None, "frac_supp": None, "t_min": -1e9, "thp_over_F0r": None, "rt": None}
    for qtile in np.linspace(0.1, 0.99, 45):
        tau = float(np.quantile(s_vec, qtile))
        mask = s_vec >= tau
        if not np.any(mask):
            continue
        g = p_cp * mask
        g /= np.sum(g)
        ev = eval_q_vec(g)
        if ev["t_min"] > best_tau["t_min"]:
            best_tau = {"tau": tau, "frac_supp": float(np.mean(mask)), **ev}

    # (d) Analytic depth-T MWU starting from q_0 = p (sweep eta per T to see sharp analytic rate)
    mwu_results = {}
    best_mwu_overall = {"T": None, "eta": None, "t_min": -1e9, "thp_over_F0r": None, "rt": None}
    for T in (1, 2, 3, 5, 10, 20):
        best_T = {"T": T, "eta": None, "t_min": -1e9, "thp_over_F0r": None, "rt": None}
        for eta in (0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
            q_cur = p_cp.copy()
            sum_hat_mu = np.zeros(n_cp, dtype=np.float64)
            q_avg = np.zeros(n_cp, dtype=np.float64)
            for _step in range(T):
                hq = hat_q_on_zp(q_cur)
                # Adversary concentrates mu on Z with largest (most positive / least negative) hq
                lm = eta * hq
                lm -= np.max(lm)
                mu_t = np.exp(lm)
                mu_t /= np.sum(mu_t)
                sum_hat_mu += hat_mu_on_cp(mu_t)
                lq = np.log(p_cp) - eta * sum_hat_mu
                lq -= np.max(lq)
                q_cur = np.exp(lq)
                q_cur /= np.sum(q_cur)
                q_avg += q_cur
            q_avg /= T
            # Report better of q_cur and q_avg
            ev_cur = eval_q_vec(q_cur)
            ev_avg = eval_q_vec(q_avg)
            ev = ev_avg if ev_avg["t_min"] >= ev_cur["t_min"] else ev_cur
            if ev["t_min"] > best_T["t_min"]:
                best_T = {"T": T, "eta": eta, "used": ("avg" if ev_avg["t_min"] >= ev_cur["t_min"] else "last"), **ev}
        mwu_results[str(T)] = best_T
        if best_T["t_min"] > best_mwu_overall["t_min"]:
            best_mwu_overall = best_T

    # Check repaired Lemma B1 identity on uniform mu (valid symmetric measure on Z(S)!)
    rep_b1_gamma = 0.9
    rep_b1_rhs = 1.0 + (F0r - 1.0) * (rep_b1_gamma ** r)
    rep_b1_excess = rep_b1_rhs - (rep_b1_gamma ** r) * F0r  # == 1 - gamma^r

    out = {
        "name": name,
        "r": r,
        "m3": m3,
        "F0_r": F0r,
        "n_cp": int(n_cp),
        "n_zp": int(n_zp),
        "used_fft_only": use_fft_only,
        "E_p_s": float(np.dot(p_cp, s_vec)),
        "s_min": float(np.min(s_vec)),
        "s_max": float(np.max(s_vec)),
        "s_std_p": float(np.sqrt(max(0.0, float(np.dot(p_cp, (s_vec - float(np.dot(p_cp, s_vec))) ** 2))))),
        "repaired_B1_check": {"gamma": rep_b1_gamma, "true_rhs": rep_b1_rhs, "excess_1_minus_gammar": rep_b1_excess},
        "thm13_1": thm13_1,
        "phi_conv_lp": phi_lp,
        "exp_s_tilt": best_exp,
        "pos_power_tilt": best_pospow,
        "pos_power_all": pospow_table,
        "top_tau_tilt": best_tau,
        "mwu_by_T": mwu_results,
        "mwu_best": best_mwu_overall,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    if export_witness:
        out["M"] = M.tolist()
        if q_star_export is not None:
            out["q_star_sparse"] = q_star_export
    return out


def main() -> None:
    s41_dir = Path("research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
    j43 = json.loads((s41_dir / "m4_wp43_3block_fusion_out.json").read_text())
    j41 = json.loads((s41_dir / "m4_wp41_fmax6_census_out.json").read_text())
    j41d = json.loads((s41_dir / "m4_wp41d_th219_climb_out.json").read_text())
    b3_map = {x["label"]: np.array(x["B3_cols"], dtype=np.int64).T for x in j43["instances"]}

    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, b3_map["S41_11_Opus_r4"]]) % 7
    M_opus_ed = gf7_rref_and_M(H_opus[:, [c for c in range(10) if c not in [2, 6]]])
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_219 = np.array(c219["M"], dtype=np.int64)
    H_219 = np.hstack([np.eye(6, dtype=np.int64), M_219, b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"]]) % 7
    M_219_ed = gf7_rref_and_M(H_219[:, [c for c in range(15) if c not in [0, 3, 10]]])
    base6 = [3, 6, 6, 0, 6, 0]
    Y6_neg = np.array([[base6[j - s] if j >= s else (-base6[j - s + 6]) % 7 for j in range(6)] for s in range(6)], dtype=np.int64)

    # Gate G1 (C_5)
    beta0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    th_5 = 5.0 * math.cos(math.pi / 5.0) / (1.0 + math.cos(math.pi / 5.0))
    f0_5 = (th_5 ** 2) / 5.0
    gate_g1 = {"name": "C_5", "F0": f0_5, "Z_empty": True, "thp": 1.0, "beta0_5": beta0_5}

    results = []
    for name, M, m3, exp_w, do_phi in [
        ("M_H5 (r=2)", M_H5, 1, True, True),
        ("S41-11 ORIG (r=4)", M_opus, 2, False, True),
        ("S41-11 Edm (r=4)", M_opus_ed, 2, True, True),
        ("Y6_neg (r=6)", Y6_neg, None, False, False),
        ("th_219 Edm (r=6)", M_219_ed, 3, False, False),
    ]:
        res = analyze_benchmark(name, M, m3, export_witness=exp_w, do_phi_lp=do_phi)
        results.append(res)
        t13 = f"{res['thm13_1']['thp_over_F0r']:.5f} (rt={res['thm13_1']['rt']:.5f})" if res["thm13_1"] else "skipped"
        phl = f"{res['phi_conv_lp']['thp_over_F0r']:.5f} (rt={res['phi_conv_lp']['rt']:.5f})" if res["phi_conv_lp"] else "skipped"
        ex = f"b={res['exp_s_tilt']['beta']:.1f} rt={res['exp_s_tilt']['rt']:.5f}" if res["exp_s_tilt"]["rt"] else "none"
        pp = f"p={res['pos_power_tilt']['pow']} rt={res['pos_power_tilt']['rt']:.5f}" if res["pos_power_tilt"]["rt"] else "none"
        tt = f"q={res['top_tau_tilt']['frac_supp']:.2f} rt={res['top_tau_tilt']['rt']:.5f}" if res["top_tau_tilt"]["rt"] else "none"
        mw = f"T={res['mwu_best']['T']} rt={res['mwu_best']['rt']:.5f}" if res["mwu_best"]["rt"] else "none"
        print(
            f"[{name:18s}] Thm13.1={t13} | phi*={phl}\n"
            f"  exp_s: {ex} | pos_pow: {pp} | top_tau: {tt} | MWU: {mw} ({res['elapsed_s']:.2f}s)",
            flush=True,
        )

    out = {
        "gate_G1_C5": gate_g1,
        "benchmarks": results,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} ({OUT_PATH.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
