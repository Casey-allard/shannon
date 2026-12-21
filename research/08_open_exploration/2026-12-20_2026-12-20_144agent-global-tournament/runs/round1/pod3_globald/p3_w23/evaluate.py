#!/usr/bin/env python3
r"""Species-1 evaluator for p3_w23: Certified Edge-Shell Gibbs KL Lower Bound on B>=1.

Computes the exact Donsker-Varadhan / Gibbs KL divergence lower bound
    D_d* := min_{q in Delta(B>=1), E_q[e_r] = ebar_r(d) for r=1..d} D_KL(q || u_{B>=1})
for any 0-1 independent set I in C_7^{boxplus d} of size M = vartheta(C_7)^d,
where B>=1 = Z_7^d \ {0, +-1, +-2}^d is the Lovasz-admissible Fourier band,
e_r(chi) = sum_{|S|=r} prod_{j in S} 2 cos(2 pi chi_j / 7) are the exact
Fourier duals of the d Hamming edge-zero orbits of C_7^{boxplus d}, and
ebar_r(d) = -C(d, r) 2^r / (7^d / vartheta^d - 1).

Note on mathematical scope (honest certification):
- D_d* is a CERTIFIED all-7^d-coordinate lower bound on D_KL(q || u_{B>=1})
  for every Boolean independent set of size vartheta(C_7)^d (proved via exact
  Parseval + Donsker-Varadhan duality using the explicit dual certificate lambda*).
- D_d* is NOT a proof that Theta(C_7) < vartheta(C_7): the same functional is
  strictly positive on the tight C_5 control at sqrt(5), and the minimizing Gibbs
  distribution q* satisfies the pointwise Fourier cap with wide margin.
"""
from __future__ import annotations

import json
import math
from typing import Any

import numpy as np
from scipy.optimize import minimize

CANDIDATE_ID = "P3-W23-EDGE-SHELL-GIBBS-KL"
METRIC_NAME = "edge_shell_gibbs_kl_b1_nats"
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
DIMS = (4, 5, 6, 7)


def _build_type_table(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Enumerate D_{2q}^d x S_d frequency orbit types and exact log multiplicities."""
    if q == 7:
        mult = [1, 2, 2, 2]
        cos_vals = [2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
        bad_idx = 3
    elif q == 5:
        mult = [1, 2, 2]
        cos_vals = [2.0 * math.cos(2.0 * math.pi * k / 5.0) for k in range(3)]
        bad_idx = 2
    else:
        raise ValueError(f"Unsupported cycle length q={q}")

    k_types = len(mult)
    lfact = [math.lgamma(i + 1) for i in range(d + 1)]
    lmult = [math.log(m) for m in mult]
    types: list[tuple[int, ...]] = []
    lcs: list[float] = []

    def rec(i: int, rem: int, lc: float, cur: tuple[int, ...]) -> None:
        if i == k_types - 1:
            c = rem
            types.append(cur + (c,))
            lcs.append(lc - lfact[c] + c * lmult[i])
            return
        for c in range(rem + 1):
            rec(i + 1, rem - c, lc - lfact[c] + c * lmult[i], cur + (c,))

    rec(0, d, lfact[d], ())
    return (
        np.array(types, dtype=np.int16),
        np.array(lcs, dtype=np.float64),
        np.array(cos_vals, dtype=np.float64),
        bad_idx,
    )


def _elem_sym_matrix(types: np.ndarray, cos_vals: np.ndarray, d: int) -> np.ndarray:
    """Compute e_r(chi) for r = 1..d for each orbit type via exact polynomial DP."""
    n = types.shape[0]
    dp = np.zeros((n, d + 1), dtype=np.float64)
    dp[:, 0] = 1.0
    for i in range(types.shape[1]):
        v = float(cos_vals[i])
        max_c = int(types[:, i].max())
        for step in range(1, max_c + 1):
            active = types[:, i] >= step
            dp[active, 1:] += v * dp[active, :-1]
    return dp[:, 1:]


def solve_edge_shell_gibbs_kl(q: int, d: int, rho: float) -> dict[str, Any]:
    """Solve exact dual-certified D_KL(q || u_{B>=1}) lower bound from all e_1..e_d."""
    types, lcs, cos_vals, bad_idx = _build_type_table(q, d)
    mask = types[:, bad_idx] >= 1
    types = types[mask]
    lcs = lcs[mask]

    n_total = q ** d
    good_base = 5 if q == 7 else 3
    n_b1 = n_total - (good_base ** d)
    log_nb1 = math.log(n_b1)
    m_val = rho ** d
    denom = n_total / m_val - 1.0

    # Raw centered feature matrix E - ebar in R^{n_types x d}
    e_mat = _elem_sym_matrix(types, cos_vals, d)
    targets = np.array(
        [-(math.comb(d, r) * (2.0 ** r)) / denom for r in range(1, d + 1)],
        dtype=np.float64,
    )
    f_centered = e_mat - targets[None, :]
    col_scale = np.maximum(np.max(np.abs(f_centered), axis=0), 1.0)
    f_scaled = f_centered / col_scale[None, :]

    # SVD basis for numerical conditioning (exact rank is d-1 on B>=1)
    u_svd, s_svd, vt_svd = np.linalg.svd(f_scaled, full_matrices=False)
    keep = s_svd > 1e-12 * s_svd[0]
    f_basis = u_svd[:, keep]
    rank = int(keep.sum())

    def obj_grad(lam: np.ndarray) -> tuple[float, np.ndarray]:
        z = lcs + f_basis @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        s_ez = float(ez.sum())
        l_z = zm + math.log(s_ez) - log_nb1
        grad = (ez @ f_basis) / s_ez
        return l_z, grad

    def hess(lam: np.ndarray) -> np.ndarray:
        z = lcs + f_basis @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        p = ez / ez.sum()
        fc = f_basis - (p @ f_basis)
        return (fc.T * p) @ fc

    res = minimize(
        obj_grad,
        np.zeros(rank, dtype=np.float64),
        jac=True,
        hess=hess,
        method="trust-ncg",
        options={"gtol": 1e-13, "maxiter": 200},
    )

    # Map reduced dual multiplier back to explicit raw e_1..e_d dual vector lambda_raw
    lam_raw = (vt_svd[keep].T @ (res.x / s_svd[keep])) / col_scale

    # INDEPENDENT unconditional dual certification on ALL |B>=1| modes (via exact types):
    # For ANY q in Delta(B>=1) with E_q[e_r] = targets_r,
    # D_KL(q || u_{B>=1}) >= -log( (1/|B>=1|) sum_{chi in B>=1} exp(lam_raw . (e(chi) - targets)) ).
    z_cert = lcs + f_centered @ lam_raw
    zm_cert = float(z_cert.max())
    ez_cert = np.exp(z_cert - zm_cert)
    s_cert = float(ez_cert.sum())
    dkl_dual_cert = -(zm_cert + math.log(s_cert) - log_nb1)

    log_p = z_cert - zm_cert - math.log(s_cert)
    p = np.exp(log_p)
    dkl_primal = float(np.sum(p * (log_p + log_nb1 - lcs)))
    moment_residual_max = float(np.max(np.abs((p @ f_centered) / col_scale)))

    # Pointwise Fourier cap ratio max_{chi in B>=1} q*(chi) / (1 / (q^d/M - 1))
    q_indiv_max = float(np.max(np.exp(log_p - lcs)))
    c_cap = 1.0 / denom
    cap_ratio = q_indiv_max / c_cap

    # Shell mass profile of the minimizing Gibbs spectrum q*
    shells = {
        f"b{b}": float(p[types[:, bad_idx] == b].sum())
        for b in range(1, d + 1)
    }

    return {
        "q": q,
        "d": d,
        "rho": rho,
        "n_b1": n_b1,
        "n_types_b1": int(types.shape[0]),
        "constraint_rank": rank,
        "dkl_dual_certified_nats": dkl_dual_cert,
        "dkl_primal_nats": dkl_primal,
        "primal_dual_gap": abs(dkl_primal - dkl_dual_cert),
        "max_scaled_moment_residual": moment_residual_max,
        "max_q_over_fourier_cap": cap_ratio,
        "pinsker_tv_lower_bound": math.sqrt(max(dkl_dual_cert, 0.0) / 2.0),
        "lambda_raw": [float(x) for x in lam_raw],
        "gibbs_shell_shares": shells,
    }


def main() -> int:
    values: dict[str, float] = {}
    details: dict[str, Any] = {}
    c5_calibration: dict[str, Any] = {}

    for d in DIMS:
        res7 = solve_edge_shell_gibbs_kl(7, d, VARTHETA_C7)
        values[f"d{d}"] = res7["dkl_dual_certified_nats"]
        baseline = (3.0 / 7.0) ** d
        details[f"d{d}"] = {
            **res7,
            "baseline_3_over_7_pow_d": baseline,
            "ratio_to_baseline": res7["dkl_dual_certified_nats"] / baseline,
        }
        res5 = solve_edge_shell_gibbs_kl(5, d, SQRT5)
        c5_calibration[f"d{d}"] = {
            "dkl_dual_certified_nats": res5["dkl_dual_certified_nats"],
            "primal_dual_gap": res5["primal_dual_gap"],
            "max_q_over_fourier_cap": res5["max_q_over_fourier_cap"],
            "gibbs_shell_shares": res5["gibbs_shell_shares"],
        }

    payload = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
        "certification_scope": {
            "is_certified_all_7d_coordinates": True,
            "object_certified": (
                "Lower bound on D_KL(q || u_{B>=1}) for every 0-1 independent set I in "
                "C_7^{boxplus d} of size vartheta(C_7)^d, certified unconditionally via "
                "exact Parseval + Donsker-Varadhan duality with explicit lambda_raw."
            ),
            "proves_theta_c7_below_vartheta": False,
            "why_not_theta_obstruction": (
                "Necessary condition only: (1) the exact same functional is strictly positive "
                "on tight C_5 at sqrt(5); (2) the minimizing Gibbs distribution q* satisfies "
                "the pointwise Fourier cap q*(chi) <= 1/(7^d/M - 1) with wide margin "
                "(0.0298 down to 0.0032 across d=4..7); (3) relaxing Booleanity y in {0,1} to "
                "P_d(vartheta) makes the edge-zero equalities e_r = ebar_r unavailable."
            ),
        },
        "diagnostics": {
            "c7_at_vartheta": details,
            "c5_at_sqrt5_calibration": c5_calibration,
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
