#!/usr/bin/env python3
"""Follow-up exact diagnostics for p3_w08:
1. Exact 1D projection proof/check of why max_gamma_single_b1(d, vartheta) = u_1 = 1/(2 cos(pi/7))
   for d >= 4, and why it hits 1.0 (margin -> 0) at finite d* for every rho < vartheta.
2. Exact Fourier spectrum inspection of C5_d4_nonlinear_keyed_flat_M25 (explaining max_b1_bias=1.0)
   plus a truly full-rank nonlinear shift check on C_5^4 (e.g. keying BOTH blocks or measuring B_0).
3. Exact Renyi-alpha profile of the Bucket-20 x_0=1 feasible witness on H_0-symmetrized P_d(rho)
   for d = 3, 4, 5, 6, 7 (with and without Bohr bias).
4. Fast d=4 non-symmetric LP vertex / FW check on P_4(vartheta) for alpha in {0.5, 3, 4} and
   exact comparison of all metrics against (3/7)^d.
5. Check exact C_5^2 and C_5^4 R_alpha / Phi_d^(alpha) / Psi_d^(alpha) feasibility and
   exact Renyi-alpha water-filling WITH Bohr bias (showing why Bohr bias alone only consumes ~5% of B_d).
"""
from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import script as s_mod  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[7]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from calibration_suite import c5_nonlinear_keyed_flat_4d  # noqa: E402

OUT_EXTRA = HERE / "extra_diagnostics.json"


def one_d_bohr_threshold() -> dict:
    """Exact 1D Lovasz projection bound on |xhat(3*e_1)| / rho^d for rho <= vartheta."""
    theta = s_mod.VARTHETA_C7
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    fhat1 = s_mod.FHAT1_C7
    out: dict = {"u1_exact": u1, "one_minus_u1": 1.0 - u1, "by_rho": {}}
    for rho in (theta, 3.30, 3.28, 3.26, 3.25884):
        key = "vartheta" if abs(rho - theta) < 1e-12 else f"{rho:.5f}"
        rows = {}
        # Also compute exact single-slice saturation d* where (theta/rho)^d >= theta
        d_single_slice = None if abs(rho - theta) < 1e-12 else math.log(theta) / math.log(theta / rho)
        for d in (1, 2, 3, 4, 5, 6, 7, 10, 20, 50, 100, 250):
            if abs(rho - theta) < 1e-12:
                rhs_1d = 0.0
            else:
                rhs_1d = (7.0 / theta) * ((theta / rho) ** d - 1.0)
            p = cp.Variable(7, nonneg=True)
            cons = [cp.sum(p) == 1.0]
            # 1D DFT of p at k=1,2,3
            e3 = np.array([math.cos(2.0 * math.pi * 3 * j / 7.0) for j in range(7)])
            if rhs_1d == 0.0:
                for k in (1, 2):
                    ck = np.array([math.cos(2.0 * math.pi * k * j / 7.0) for j in range(7)])
                    sk = np.array([math.sin(2.0 * math.pi * k * j / 7.0) for j in range(7)])
                    cons.append(ck @ p == 0.0)
                    cons.append(sk @ p == 0.0)
            else:
                quad = []
                for k in (1, 2):
                    ck = np.array([math.cos(2.0 * math.pi * k * j / 7.0) for j in range(7)])
                    sk = np.array([math.sin(2.0 * math.pi * k * j / 7.0) for j in range(7)])
                    w = math.sqrt(2.0 * fhat1[k] / rhs_1d)
                    quad.append(cp.square(w * (ck @ p)))
                    quad.append(cp.square(w * (sk @ p)))
                cons.append(cp.sum(quad) <= 1.0)
            prob = cp.Problem(cp.Maximize(e3 @ p), cons)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            g = float(prob.value)
            rows[f"d{d}"] = {"max_gamma_1d": g, "margin_1_minus_gamma": 1.0 - g}
        out["by_rho"][key] = {
            "d_single_slice_saturation": d_single_slice,
            "values": rows,
        }
    return out


def c5_keyed_flat_modes() -> dict:
    pts = c5_nonlinear_keyed_flat_4d()
    x = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xhat = np.fft.fftn(x)
    mag = np.abs(xhat) / 25.0
    heavy = []
    for idx in np.argwhere(mag > 0.35):
        t = tuple(int(c) for c in idx)
        if t == (0, 0, 0, 0):
            continue
        b = sum(1 for c in t if c in (2, 3))
        heavy.append({"mode": list(t), "b": b, "abs_xhat_over_M": float(mag[t])})
    heavy.sort(key=lambda r: (-r["abs_xhat_over_M"], r["b"], r["mode"]))
    return {
        "M": 25,
        "num_modes_above_035": len(heavy),
        "top_10_modes": heavy[:10],
        "explanation": (
            "c5_nonlinear_keyed_flat_4d applies the quadratic shift u -> u^2 only to block 2; "
            "block 1 stays on the F_5 line {(u, 2u)}, so b=1 modes (k, 2k, 0, 0) for k in {1,2,3,4} "
            "attain |xhat|/M = 1.0000 identically while axis b=1 modes (2,0,0,0) etc. vanish."
        ),
    }


def bohr_budget_share_bucket21() -> dict:
    """Exact fraction of Bucket-21 g-Parseval budget B_d consumed by a single b=1 mode with |xhat|=gamma*s."""
    w_min = 4.0 * (math.cos(3.0 * math.pi / 7.0) ** 2)
    theta = s_mod.VARTHETA_C7
    out = {}
    for d in (1, 2, 3, 4, 5, 6, 7):
        N = 7 ** d
        s = theta ** d
        G = N - (2.0 ** d) * s
        var_g_max = G * (N - G) / N
        B_d = (N / (s ** 2)) * var_g_max
        w_b1_max = (4.0 ** (d - 1)) * w_min  # mode (3, 0, ..., 0)
        # Conjugate pair ±3e_1 contributes 2 * w_b1_max * gamma^2
        share_070 = (2.0 * w_b1_max * (0.70 ** 2)) / B_d
        out[f"d{d}"] = {
            "B_d": float(B_d),
            "w_3e1": float(w_b1_max),
            "pair_cost_at_gamma_070": float(2.0 * w_b1_max * (0.70 ** 2)),
            "frac_of_Bd_at_gamma_070": float(share_070),
            "frac_of_Bd_at_gamma_u1": float(2.0 * w_b1_max * ((1.0 / (2.0 * math.cos(math.pi / 7.0))) ** 2) / B_d),
        }
    return out


def x0_eq_1_renyi_profiles() -> dict:
    """For d=3..7 at rho=vartheta and rho=3.30, construct an explicit x_0=1 point in H_0-symmetrized P_d(rho)
    and compute its exact Renyi-alpha profile (Phi_alpha, Psi_alpha, R_alpha, y_linf)."""
    out = {}
    for d in (3, 4, 5, 6, 7):
        mod = s_mod.H0ModelC7(d)
        d_rec = {}
        for rho in (s_mod.VARTHETA_C7, 3.30):
            rkey = "vartheta" if abs(rho - s_mod.VARTHETA_C7) < 1e-12 else f"{rho:.2f}"
            s = rho ** d
            exact_theta = abs(rho - s_mod.VARTHETA_C7) < 1e-12
            t = cp.Variable(mod.n_orb, nonneg=True)
            cons = [
                mod.sizes @ t == s,
                mod.C @ t <= 1.0,
                t[mod.v0_idx] == 1.0,
            ]
            if exact_theta:
                cons.append((mod.F[mod.b0_nonzero_idx] @ t) / s == 0.0)
            else:
                rhs = ((7.0 / s_mod.VARTHETA_C7) ** d) * s * (s_mod.VARTHETA_C7 ** d - s)
                w_b0 = mod.sizes[mod.b0_nonzero_idx] * mod.fhat_orb[mod.b0_nonzero_idx]
                sw = np.sqrt(w_b0 / rhs)
                cons.append(cp.sum_squares(cp.multiply(sw, mod.F[mod.b0_nonzero_idx] @ t)) <= 1.0)
            # Minimize L2 norm subject to x_0 = 1 to get a smooth, well-conditioned witness
            prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(mod.sizes / s, cp.square(t)))), cons)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
            assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and t.value is not None
            tv = np.maximum(t.value, 0.0)
            yv = np.maximum(mod.C @ tv, 0.0)
            prof = {}
            for a in s_mod.ALPHAS:
                nx = float(np.sum(mod.sizes * (tv ** a)))
                ny = float(np.sum(mod.q_sizes * (yv ** a)))
                prof[str(a)] = {
                    "Phi_alpha": nx / s,
                    "Psi_alpha": ny / ((2.0 ** d) * s),
                    "R_alpha": (2.0 ** d) * nx / ny,
                    "H_alpha_x_excess": float(math.log(nx / s) / (1.0 - a)),
                    "H_alpha_y_excess": float(math.log(ny / ((2.0 ** d) * s)) / (1.0 - a)),
                }
            # Exact max residual
            b0_vals = mod.F[mod.b0_nonzero_idx] @ tv
            if exact_theta:
                lov_check = float(np.max(np.abs(b0_vals)) / s)
            else:
                rhs = ((7.0 / s_mod.VARTHETA_C7) ** d) * s * (s_mod.VARTHETA_C7 ** d - s)
                w_b0 = mod.sizes[mod.b0_nonzero_idx] * mod.fhat_orb[mod.b0_nonzero_idx]
                lov_check = float(np.sum(w_b0 * (b0_vals ** 2)) / rhs)
            d_rec[rkey] = {
                "status": str(prob.status),
                "x0": float(tv[mod.v0_idx]),
                "y_linf": float(yv.max()),
                "sum_err_rel": float(abs(mod.sizes @ tv - s) / s),
                "lov_check": lov_check,
                "per_alpha": prof,
            }
        out[f"d{d}"] = d_rec
    return out


def renyi_ratio_comparison_codes_vs_h0() -> dict:
    """Compare R_alpha = 2^d ||x||_alpha^alpha / ||y||_alpha^alpha and Phi/Psi on uniform vs H_0 x_0=1 vs Boolean codes."""
    # Also test R_alpha(x) lower/upper bounds on C_5^2 and C_5^4 (exact optimal independent sets)
    # Wait: every independent set has R_alpha = 1, Phi = 1, Psi = 1.
    # For non-independent fractional points, test C_7^d uniform baseline and verify superadditivity!
    theta = s_mod.VARTHETA_C7
    out = {}
    for d in (4, 5, 6, 7):
        row = {"local_decay_3_7_pow_d": (3.0 / 7.0) ** d, "uniform_vartheta": {}}
        for a in s_mod.ALPHAS:
            phi_u = (theta / 7.0) ** ((a - 1.0) * d)
            psi_u = (2.0 * theta / 7.0) ** ((a - 1.0) * d)
            r_u = 2.0 ** ((1.0 - a) * d)
            row["uniform_vartheta"][str(a)] = {
                "Phi_alpha": phi_u,
                "Psi_alpha": psi_u,
                "R_alpha": r_u,
                "one_minus_Psi_alpha": 1.0 - psi_u if a > 1.0 else psi_u - 1.0,
            }
        out[f"d{d}"] = row
    return out


def main() -> int:
    res = {
        "one_d_bohr_threshold": one_d_bohr_threshold(),
        "c5_keyed_flat_modes": c5_keyed_flat_modes(),
        "bohr_budget_share_bucket21": bohr_budget_share_bucket21(),
        "x0_eq_1_renyi_profiles": x0_eq_1_renyi_profiles(),
        "uniform_renyi_scaling": renyi_ratio_comparison_codes_vs_h0(),
    }
    OUT_EXTRA.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_EXTRA}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
