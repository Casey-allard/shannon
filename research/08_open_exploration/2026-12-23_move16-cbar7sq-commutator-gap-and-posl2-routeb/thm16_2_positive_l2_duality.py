#!/usr/bin/env python3
"""Move 16 Track 2: Theorem 16-2 — Exact One-Sided Positive-L^2 Duality for Route B.

Proves and verifies numerically across r = 2..6 (M_H5, S41-11 ORIG, S41-11 Edm [2,6],
Y6_neg, th_219 Edm [0,3,10]) + Gate G1 (C_5):

  E_+*(S) := min_{mu in P_sym(Z(S))} E_p[(Y_mu)_+^2]
  V_{L^2}^+(S) = (F_0^r - 1) / E_+*(S)
  vartheta'(G_S) <= alpha_tr(G_S) <= 1 + (F_0^r - 1) / sqrt(E_+*(S))

plus exact Cauchy-Schwarz floor:
  E_p[(Y_mu)_+^2] >= (1 + E_p[(Y_mu)_-])^2 / Pr_p(Y_mu > 0) >= (1 + E_p[(Y_mu)_-])^2,

convolution moments <f_0, (mu*)^{*k}> (k=1..6), dual certificate h* = (Y_mu*)_+ / sqrt(E_+*),
and scale-invariant MWU (eta = c * F_0^r, T = 50, 200) on Thm 13.1.
"""

from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

OUT_PATH = Path(__file__).resolve().parent / "thm16_2_positive_l2_duality_out.json"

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


def fista_pos_l2_simplex(hat_mu_fn, hat_q_fn, n_zp: int, p_cp: np.ndarray, sum_core: float,
                         max_iters: int = 800, lip_init: float = 1.0) -> tuple[np.ndarray, float]:
    """Minimize f(mu) = E_p[(Y_mu)_+^2] over simplex mu >= 0, sum mu = 1 via projected gradient / FISTA."""
    def proj_simplex(v: np.ndarray) -> np.ndarray:
        u = np.sort(v)[::-1]
        cssv = np.cumsum(u) - 1.0
        ind = np.arange(1, len(v) + 1)
        cond = u - cssv / ind > 0
        rho = ind[cond][-1]
        theta = cssv[cond][-1] / float(rho)
        return np.maximum(v - theta, 0.0)

    def obj_grad(mu: np.ndarray) -> tuple[float, np.ndarray]:
        Y = -sum_core * hat_mu_fn(mu)
        Yp = np.maximum(Y, 0.0)
        f = float(np.dot(p_cp, Yp * Yp))
        # grad_mu f = -2 * sum_core * C @ (p_cp * Yp) = -2 * sum_core * hat_q(p_cp * Yp)
        g = -2.0 * sum_core * hat_q_fn(p_cp * Yp)
        return f, g

    mu = np.full(n_zp, 1.0 / n_zp, dtype=np.float64)
    z = mu.copy()
    t = 1.0
    L = lip_init * (sum_core ** 2)
    f_best = 1e30
    mu_best = mu.copy()
    for it in range(max_iters):
        fz, gz = obj_grad(z)
        # Backtracking line search for Armijo-like descent on L
        while True:
            mu_next = proj_simplex(z - gz / L)
            fn, _ = obj_grad(mu_next)
            diff = mu_next - z
            quad = fz + float(np.dot(gz, diff)) + 0.5 * L * float(np.dot(diff, diff))
            if fn <= quad + 1e-12:
                break
            L *= 2.0
            if L > 1e14:
                break
        if fn < f_best:
            f_best = fn
            mu_best = mu_next.copy()
        # Adaptive restart if momentum overshoots
        if float(np.dot(gz, mu_next - mu)) > 0.0:
            t_next = 1.0
            z = mu_next.copy()
        else:
            t_next = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t * t))
            z = mu_next + ((t - 1.0) / t_next) * (mu_next - mu)
        mu = mu_next
        t = t_next
        # Gently shrink L to stay aggressive
        L = max(1e-6, L * 0.9)
        if it >= 100 and (it % 50 == 0):
            # Check exact duality gap using h = Yp / sqrt(f)
            Y = -sum_core * hat_mu_fn(mu_best)
            Yp = np.maximum(Y, 0.0)
            E_p = float(np.dot(p_cp, Yp * Yp))
            t_h = float(np.min(-hat_q_fn(p_cp * Yp / math.sqrt(E_p))))
            lb = ((sum_core * t_h) ** 2) if t_h > 0 else 0.0
            if E_p - lb < 1e-6 * max(1.0, E_p):
                break
    return mu_best, f_best


def analyze_benchmark(name: str, M: np.ndarray, m3: int | None, export_witness: bool = False) -> dict:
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
    neg_idx = ((-grid) % 7) @ pows
    cp_idx = np.unique(np.minimum(core_idx, neg_idx[core_idx]))
    cp_idx = cp_idx[cp_idx != 0]
    zp_idx = np.unique(np.minimum(Z_idx, neg_idx[Z_idx]))
    zp_idx = zp_idx[zp_idx != 0]
    n_cp, n_zp = len(cp_idx), len(zp_idx)
    p_cp = (2.0 * W[cp_idx]) / sum_core
    assert abs(float(np.sum(p_cp)) - 1.0) < 1e-10

    use_C = (n_zp * n_cp <= 500_000)
    C = np.cos((2.0 * math.pi / 7.0) * ((grid[zp_idx] @ grid[cp_idx].T) % 7)) if use_C else None

    def hat_mu_fn(mu_pair: np.ndarray) -> np.ndarray:
        if C is not None:
            return C.T @ mu_pair
        full = np.zeros(N, dtype=np.float64)
        full[zp_idx] = 0.5 * mu_pair
        full[neg_idx[zp_idx]] = 0.5 * mu_pair
        return np.fft.fftn(full.reshape(sh)).real.ravel()[cp_idx]

    def hat_q_fn(q_pair: np.ndarray) -> np.ndarray:
        if C is not None:
            return C @ q_pair
        full = np.zeros(N, dtype=np.float64)
        full[cp_idx] = 0.5 * q_pair
        full[neg_idx[cp_idx]] = 0.5 * q_pair
        return np.fft.fftn(full.reshape(sh)).real.ravel()[zp_idx]

    # 1. Solve primal min_{mu in P_sym(Z)} E_p[(Y_mu)_+^2]
    dual_V_check = None
    if C is not None and n_zp <= 350:
        mu_var = cp.Variable(n_zp)
        Y_expr = -sum_core * (C.T @ mu_var)
        prob_p = cp.Problem(
            cp.Minimize(cp.sum_squares(cp.multiply(np.sqrt(p_cp), cp.pos(Y_expr)))),
            [mu_var >= 0, cp.sum(mu_var) == 1],
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob_p.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob_p.status in ("optimal", "optimal_inaccurate")
        mu_star = np.maximum(np.array(mu_var.value, dtype=np.float64), 0.0)
        mu_star /= np.sum(mu_star)
        solver_used = f"CLARABEL({prob_p.status})"

        # Independent dual cross-check: V_{L^2}^+ = min_{y>=0, 1 + C @ y <= 0} sum y^2 / (2 W[cp])
        # (because each antipodal pair has 2 elements with weight W[cp] and y_pair = 2*y(xi),
        #  so sum_{xi, -xi} y(xi)^2 / w(xi) = sum_pair y_pair^2 / (2 W[cp])!)
        if r <= 4:
            y_var = cp.Variable(n_cp)
            prob_d = cp.Problem(
                cp.Minimize(cp.sum_squares(cp.multiply(1.0 / np.sqrt(2.0 * W[cp_idx]), y_var))),
                [y_var >= 0, 1.0 + C @ y_var <= 0],
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                prob_d.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            assert prob_d.status in ("optimal", "optimal_inaccurate")
            dual_V_check = float(prob_d.value)
    else:
        mu_star, _ = fista_pos_l2_simplex(hat_mu_fn, hat_q_fn, n_zp, p_cp, sum_core, max_iters=1200)
        solver_used = "FISTA_FFT"

    # 2. Exact anatomy at mu*
    Y_star = -sum_core * hat_mu_fn(mu_star)
    EY = float(np.dot(p_cp, Y_star))
    Yp = np.maximum(Y_star, 0.0)
    Ym = np.maximum(-Y_star, 0.0)
    E_pos2 = float(np.dot(p_cp, Yp * Yp))
    E_Y2 = float(np.dot(p_cp, Y_star * Y_star))
    E_neg = float(np.dot(p_cp, Ym))
    E_pos = float(np.dot(p_cp, Yp))
    pr_pos = float(np.sum(p_cp[Y_star > 1e-12]))
    cs_floor = ((1.0 + E_neg) ** 2) / pr_pos
    neg_floor = (1.0 + E_neg) ** 2

    # Dual certificate h* = Yp / sqrt(E_pos2) -> unconditional upper bound on V_{L^2}^+ & vartheta'
    h_star = Yp / math.sqrt(E_pos2)
    t_h = float(np.min(-hat_q_fn(p_cp * h_star)))
    V_primal = sum_core / E_pos2
    V_cert_ub = 1.0 / (sum_core * t_h * t_h) if t_h > 0 else float("inf")
    thp_CS_primal = 1.0 + math.sqrt(sum_core * V_primal)
    thp_CS_cert = 1.0 + 1.0 / t_h if t_h > 0 else float("inf")
    # Also plug normalized q_h = p*h / E_p[h] directly into Thm 13.1!
    q_h = (p_cp * h_star) / float(np.dot(p_cp, h_star))
    t_dir = float(np.min(-hat_q_fn(q_h)))
    thp_Dir_cert = 1.0 + 1.0 / t_dir if t_dir > 0 else float("inf")

    if dual_V_check is not None:
        assert abs(dual_V_check - V_primal) < 1e-5, f"{name}: dual V={dual_V_check} vs primal V={V_primal}"

    # 3. Convolution moment sequence <f_0, (mu*)^{*k}> for k=1..6 (using exact FFT!)
    mu_full = np.zeros(N, dtype=np.float64)
    mu_full[zp_idx] = 0.5 * mu_star
    mu_full[neg_idx[zp_idx]] = 0.5 * mu_star
    mu_hat_full = np.fft.fftn(mu_full.reshape(sh)).real.ravel()
    # By Parseval: <f_0, mu^{*k}> = (1 / F_0^r) * sum_{xi in {0} cup Core} w(xi) * (mu_hat(xi))^k
    # (check k=1: <f_0, mu> = 0! k=2: sum w * mu_hat^2 / F_0^r = mu^T f_0 mu!)
    w_all_norm = W / F0r
    conv_moments = {}
    for k in range(1, 7):
        conv_moments[str(k)] = float(np.dot(w_all_norm, mu_hat_full ** k))

    # 4. Scale-invariant MWU (eta_scaled = c * F_0^r, T = 50, 200) on Thm 13.1
    mwu_scaled = {}
    best_mwu = {"c": None, "T": None, "rt": None, "thp_over_F0r": None}
    for T in (50, 200):
        best_T = {"T": T, "c": None, "t_min": -1e9, "thp_over_F0r": None, "rt": None}
        for c_eta in (0.1, 0.3, 1.0, 3.0):
            eta_z = c_eta * F0r
            eta_q = c_eta
            q_cur = p_cp.copy()
            sum_hm = np.zeros(n_cp, dtype=np.float64)
            q_avg = np.zeros(n_cp, dtype=np.float64)
            for _ in range(T):
                hq = hat_q_fn(q_cur)
                lm = eta_z * hq
                lm -= np.max(lm)
                mt = np.exp(lm)
                mt /= np.sum(mt)
                sum_hm += hat_mu_fn(mt)
                lq = np.log(p_cp) - eta_q * sum_hm
                lq -= np.max(lq)
                q_cur = np.exp(lq)
                q_cur /= np.sum(q_cur)
                q_avg += q_cur
            q_avg /= T
            tm = float(np.min(-hat_q_fn(q_avg)))
            if tm > best_T["t_min"]:
                thp_m = (1.0 + 1.0 / tm) if tm > 1e-15 else None
                best_T = {
                    "T": T, "c": c_eta, "t_min": tm,
                    "thp_over_F0r": (thp_m / F0r) if thp_m else None,
                    "rt": ((thp_m / F0r) ** (1.0 / r)) if thp_m else None,
                }
        mwu_scaled[str(T)] = best_T
        if best_T["rt"] is not None and (best_mwu["rt"] is None or best_T["rt"] < best_mwu["rt"]):
            best_mwu = best_T

    out = {
        "name": name,
        "r": r,
        "m3": m3,
        "F0_r": F0r,
        "n_cp": int(n_cp),
        "n_zp": int(n_zp),
        "solver": solver_used,
        "EY": EY,
        "E_pos2": E_pos2,
        "E_pos2_root": E_pos2 ** (1.0 / r),
        "E_Y2": E_Y2,
        "pos_share_of_EY2": E_pos2 / E_Y2,
        "E_neg": E_neg,
        "E_pos": E_pos,
        "pr_Y_pos": pr_pos,
        "cs_floor": cs_floor,
        "neg_floor": neg_floor,
        "Y_min": float(np.min(Y_star)),
        "Y_max": float(np.max(Y_star)),
        "V_primal": V_primal,
        "V_dual_check": dual_V_check,
        "V_cert_ub": V_cert_ub,
        "duality_gap_V": abs(V_cert_ub - V_primal),
        "thp_CS_primal_over_F0r": thp_CS_primal / F0r,
        "rt_CS_primal": (thp_CS_primal / F0r) ** (1.0 / r),
        "thp_CS_cert_over_F0r": thp_CS_cert / F0r,
        "rt_CS_cert": (thp_CS_cert / F0r) ** (1.0 / r),
        "thp_Dir_cert_over_F0r": thp_Dir_cert / F0r,
        "rt_Dir_cert": (thp_Dir_cert / F0r) ** (1.0 / r),
        "conv_moments": conv_moments,
        "mwu_scaled": mwu_scaled,
        "mwu_best": best_mwu,
        "step15_vbar_m3_over_F0r": ((VBAR_7 ** m3) / F0r) if m3 is not None else None,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    if export_witness:
        out["M"] = M.tolist()
        nz_m = np.where(mu_star > 1e-12)[0]
        nz_h = np.where(h_star > 1e-12)[0]
        out["mu_star_sparse"] = [[int(zp_idx[i]), float(mu_star[i])] for i in nz_m]
        out["h_star_sparse"] = [[int(cp_idx[i]), float(h_star[i])] for i in nz_h]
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
    th_5 = 5.0 * math.cos(math.pi / 5.0) / (1.0 + math.cos(math.pi / 5.0))
    gate_g1 = {"name": "C_5", "F0": (th_5 ** 2) / 5.0, "Z_empty": True, "V_L2_plus": 0.0}

    results = []
    for name, M, m3, exp_w in [
        ("M_H5 (r=2)", M_H5, 1, True),
        ("S41-11 ORIG (r=4)", M_opus, 2, False),
        ("S41-11 Edm (r=4)", M_opus_ed, 2, True),
        ("Y6_neg (r=6)", Y6_neg, None, False),
        ("th_219 Edm (r=6)", M_219_ed, 3, False),
    ]:
        res = analyze_benchmark(name, M, m3, export_witness=exp_w)
        results.append(res)
        mwu_s = (
            f"MWU(T={res['mwu_best']['T']} c={res['mwu_best']['c']})={res['mwu_best']['rt']:.5f}"
            if res["mwu_best"]["rt"] is not None
            else "MWU=none"
        )
        print(
            f"[{name:18s}] {res['solver']:20s} | E+*={res['E_pos2']:.5f} (rt={res['E_pos2_root']:.5f}) "
            f"EY2={res['E_Y2']:.5f} share={res['pos_share_of_EY2']:.3f} Pr+={res['pr_Y_pos']:.3f} "
            f"E-={res['E_neg']:.3f} cs_fl={res['cs_floor']:.4f}\n"
            f"  1+V={1+res['V_primal']:.6f} gapV={res['duality_gap_V']:.2e} | "
            f"rt_CS={res['rt_CS_cert']:.5f} rt_Dir={res['rt_Dir_cert']:.5f} | "
            f"{mwu_s} ({res['elapsed_s']:.2f}s)",
            flush=True,
        )

    out = {"gate_G1_C5": gate_g1, "benchmarks": results}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} ({OUT_PATH.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
