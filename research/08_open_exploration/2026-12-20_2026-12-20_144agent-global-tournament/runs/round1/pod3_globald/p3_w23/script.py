#!/usr/bin/env python3
r"""Full verification, empirical record-code audit, and false-positive trap kills for p3_w23.

Produces JSON on stdout covering:
1. Exact certified edge-shell Gibbs KL lower bound D_d* on B>=1 for C_7 at vartheta (d=2..12)
   and C_5 at sqrt(5) (d=2..7), with primal-dual gap, cap ratio, and Pinsker TV bound.
2. Exact w-only Gibbs KL scaling through d=30 showing the upper-tail crossover effect.
3. Exact full-lattice DFT audits of all 5 staged C_7 record codes (d=4 M=108, d=5 M=367,
   d=6 M=1109, d=7 M=3670, d=7 M=3686) plus C_5^2 (M=5) and C_5^4 nonlinear keyed-flat (M=25):
   - exact zero-conflict independence check via 1_{0,1}^d * 1_I <= 1
   - exact verification of all d elementary symmetric edge-zero identities e_1..e_d
   - exact multi-scale shell shares S_0..S_d and b=1 -> b=2,3 spectral migration
   - exact chain-rule KL decomposition D_KL(q||u) = D_KL_shell + D_KL_within
   - exact comparison of empirical D_KL_obs against the certified Z_q^d\{0} Gibbs floor
4. Explicit documentation of two killed/rejected Species 1 traps (Lovasz B_0 support trap
   and empirical-only record separation).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import brentq, minimize

from evaluate import (
    SQRT5,
    VARTHETA_C7,
    _build_type_table,
    _elem_sym_matrix,
    solve_edge_shell_gibbs_kl,
)

REPO_ROOT = Path(__file__).resolve().parents[7]


def load_json_code(rel_path: str) -> list[tuple[int, ...]]:
    data = json.loads((REPO_ROOT / rel_path).read_text(encoding="utf-8"))
    return [tuple(int(c) for c in v) for v in data["vertices"]]


def load_txt_code(rel_path: str) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for line in (REPO_ROOT / rel_path).read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s:
            pts.append(tuple(int(c) for c in s.split()))
    return pts


def solve_full_band_gibbs_kl(q: int, d: int, m_size: int) -> dict[str, Any]:
    r"""Exact certified D_KL(q || u_{Z_q^d \ {0}}) lower bound from e_1..e_d at exact M."""
    types, lcs, cos_vals, _ = _build_type_table(q, d)
    keep0 = types[:, 0] < d
    types = types[keep0]
    lcs = lcs[keep0]

    n_total = q ** d
    log_n1 = math.log(n_total - 1)
    denom = n_total / float(m_size) - 1.0

    e_mat = _elem_sym_matrix(types, cos_vals, d)
    targets = np.array(
        [-(math.comb(d, r) * (2.0 ** r)) / denom for r in range(1, d + 1)],
        dtype=np.float64,
    )
    f_centered = e_mat - targets[None, :]
    col_scale = np.maximum(np.max(np.abs(f_centered), axis=0), 1.0)
    f_scaled = f_centered / col_scale[None, :]

    u_svd, s_svd, vt_svd = np.linalg.svd(f_scaled, full_matrices=False)
    keep = s_svd > 1e-12 * s_svd[0]
    f_basis = u_svd[:, keep]

    def obj_grad(lam: np.ndarray) -> tuple[float, np.ndarray]:
        z = lcs + f_basis @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        s_ez = float(ez.sum())
        return zm + math.log(s_ez) - log_n1, (ez @ f_basis) / s_ez

    def hess(lam: np.ndarray) -> np.ndarray:
        z = lcs + f_basis @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        p = ez / ez.sum()
        fc = f_basis - (p @ f_basis)
        return (fc.T * p) @ fc

    res = minimize(
        obj_grad,
        np.zeros(f_basis.shape[1], dtype=np.float64),
        jac=True,
        hess=hess,
        method="trust-ncg",
        options={"gtol": 1e-13, "maxiter": 200},
    )
    lam_raw = (vt_svd[keep].T @ (res.x / s_svd[keep])) / col_scale
    z_cert = lcs + f_centered @ lam_raw
    zm_cert = float(z_cert.max())
    ez_cert = np.exp(z_cert - zm_cert)
    s_cert = float(ez_cert.sum())
    dkl_dual = -(zm_cert + math.log(s_cert) - log_n1)
    log_p = z_cert - zm_cert - math.log(s_cert)
    p = np.exp(log_p)
    dkl_primal = float(np.sum(p * (log_p + log_n1 - lcs)))
    return {
        "dkl_full_band_gibbs_lb_nats": dkl_dual,
        "primal_dual_gap": abs(dkl_primal - dkl_dual),
        "rank": int(keep.sum()),
    }


def solve_w_only_b1(d: int) -> dict[str, Any]:
    """Exact certified D_KL(q || u_{B>=1}) lower bound from w(chi) alone for high-d scaling."""
    w1 = [4.0 * math.cos(math.pi * k / 7.0) ** 2 for k in range(4)]
    mult = [1, 2, 2, 2]
    lfact = [math.lgamma(i + 1) for i in range(d + 1)]
    lmult = [math.log(m) for m in mult]
    lvals = [math.log(v) for v in w1]
    ws: list[float] = []
    lcs: list[float] = []

    def rec(i: int, rem: int, lc: float, lv: float) -> None:
        if i == 3:
            c = rem
            if c == 0:
                return
            ws.append(math.exp(lv + c * lvals[3]))
            lcs.append(lc - lfact[c] + c * lmult[3])
            return
        for c in range(rem + 1):
            rec(i + 1, rem - c, lc - lfact[c] + c * lmult[i], lv + c * lvals[i])

    rec(0, d, lfact[d], 0.0)
    ws_arr = np.array(ws, dtype=np.float64)
    lcs_arr = np.array(lcs, dtype=np.float64)
    log_nb1 = d * math.log(7.0) + math.log1p(-(5.0 / 7.0) ** d)
    wt = (2.0 ** d) * (1.0 - (2.0 * VARTHETA_C7 / 7.0) ** d) / (1.0 - (VARTHETA_C7 / 7.0) ** d)
    u = (ws_arr - wt) / wt

    def f(b: float) -> float:
        z = lcs_arr + b * u
        z -= z.max()
        ez = np.exp(z)
        return float(np.sum(ez * u) / ez.sum())

    hi = 1e-3
    while f(hi) < 0.0:
        hi *= 2.0
    bs = brentq(f, 0.0, hi, xtol=1e-15, rtol=1e-13)
    z = lcs_arr + bs * u
    zm = float(z.max())
    ez = np.exp(z - zm)
    log_s = math.log(float(ez.sum()))
    log_p = z - zm - log_s
    p = np.exp(log_p)
    dkl_dual = -(zm + log_s - log_nb1)
    dkl_primal = float(np.sum(p * (log_p + log_nb1 - lcs_arr)))
    base = (3.0 / 7.0) ** d
    return {
        "d": d,
        "dkl_w_only_b1_nats": dkl_dual,
        "primal_dual_gap": abs(dkl_primal - dkl_dual),
        "baseline_3_over_7_pow_d": base,
        "ratio_to_baseline": dkl_dual / base,
        "beta_scaled": bs,
    }


def analyze_empirical_code(name: str, q: int, pts: list[tuple[int, ...]]) -> dict[str, Any]:
    d = len(pts[0])
    m_size = len(pts)
    assert len(set(pts)) == m_size, f"{name}: duplicate vertices"
    n_total = q ** d

    arr = np.zeros((q,) * d, dtype=np.float64)
    idx = tuple(np.array([p[k] for p in pts], dtype=np.int64) for k in range(d))
    arr[idx] = 1.0

    # Exact zero-conflict verification via disjoint 2^d-cube convolution y = 1_{0,1}^d * 1_I <= 1
    box = np.zeros((q,) * d, dtype=np.float64)
    for bits in range(1 << d):
        box[tuple((bits >> k) & 1 for k in range(d))] = 1.0
    f_arr = np.fft.fftn(arr)
    y = np.real(np.fft.ifftn(f_arr * np.fft.fftn(box)))
    y_int = np.rint(y)
    assert float(np.max(np.abs(y - y_int))) < 1e-8, f"{name}: non-integer convolution"
    assert int(y_int.max()) == 1, f"{name}: conflict detected (max y = {y_int.max()})"

    # Full-lattice DFT of probability distribution p = 1_I / M
    ps_flat = (np.abs(f_arr / m_size) ** 2).ravel()
    non_dc = ps_flat[1:]
    tot_non_dc = float(non_dc.sum())
    expected_non_dc = n_total / float(m_size) - 1.0
    parseval_err = abs(tot_non_dc - expected_non_dc)
    q_dist = non_dc / tot_non_dc

    # Exact e_1..e_d verification over all q^d - 1 nonzero characters
    mu1 = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    dp = np.zeros((n_total, d + 1), dtype=np.float64)
    dp[:, 0] = 1.0
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        mu_ax = np.broadcast_to(mu1.reshape(shp), (q,) * d).ravel()
        dp[:, 1:] += mu_ax[:, None] * dp[:, :-1]
    max_er_err = 0.0
    for r in range(1, d + 1):
        obs = float(np.sum(dp[1:, r] * q_dist))
        exact = -(math.comb(d, r) * (2.0 ** r)) / expected_non_dc
        max_er_err = max(max_er_err, abs(obs - exact))

    # Multi-scale bad-letter shells
    bad_vals = {3, 4} if q == 7 else {2, 3}
    good_base = q - 2
    b_grid = np.zeros((q,) * d, dtype=np.int8)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        w = np.array([1 if v in bad_vals else 0 for v in range(q)], dtype=np.int8).reshape(shp)
        b_grid += w
    b_flat = b_grid.ravel()[1:]

    shells: dict[str, float] = {}
    dkl_shell = 0.0
    for b in range(d + 1):
        s_b = float(q_dist[b_flat == b].sum())
        shells[f"b{b}"] = s_b
        cnt = math.comb(d, b) * (2 ** b) * (good_base ** (d - b))
        if b == 0:
            cnt -= 1
        frac_v = cnt / float(n_total - 1)
        if s_b > 0.0:
            dkl_shell += s_b * math.log(s_b / frac_v)

    nz = q_dist > 0.0
    h_spec = -float(np.sum(q_dist[nz] * np.log(q_dist[nz])))
    dkl_all = math.log(n_total - 1) - h_spec
    dkl_within = dkl_all - dkl_shell
    h2 = -math.log(float(np.sum(q_dist ** 2)))

    # Conditional entropy inside B>=1
    m_b1 = b_flat >= 1
    s_b1 = float(q_dist[m_b1].sum())
    q_b1 = q_dist[m_b1] / s_b1
    nz1 = q_b1 > 0.0
    h_b1 = -float(np.sum(q_b1[nz1] * np.log(q_b1[nz1])))
    dkl_b1 = math.log(n_total - good_base ** d) - h_b1

    # Exact additive energy ratio vs uniform random M-subset
    sum_p4 = float(np.sum(non_dc ** 2))
    e_add = ((m_size ** 4) / float(n_total)) * (1.0 + sum_p4)
    e_add_rand = (2 * m_size * m_size - m_size) + (
        m_size * (m_size - 1) * (m_size - 2) * (m_size - 3)
    ) / float(n_total)

    # Certified Z_q^d \ {0} Gibbs KL lower bound at exact M
    lb_full = solve_full_band_gibbs_kl(q, d, m_size)
    assert dkl_all >= lb_full["dkl_full_band_gibbs_lb_nats"] - 1e-10

    # Lovasz K_Lov exact residual check (C_7 only)
    lov_err = None
    if q == 7:
        e_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
        k1 = np.array([1.0 + 2.0 * e_lov * math.cos(2.0 * math.pi * v / 7.0) for v in range(7)])
        k1 = np.where(np.abs(k1) < 1e-12, 0.0, k1)
        kg = np.ones((7,) * d, dtype=np.float64)
        for ax in range(d):
            shp = [1] * d
            shp[ax] = 7
            kg *= k1.reshape(shp)
        lov_obs = float(np.sum(kg.ravel()[1:] * non_dc))
        lov_rhs = n_total / float(m_size) - (7.0 / VARTHETA_C7) ** d
        lov_err = abs(lov_obs - lov_rhs)

    return {
        "name": name,
        "q": q,
        "d": d,
        "M": m_size,
        "rho": m_size ** (1.0 / d),
        "indep_verified_via_box_conv": True,
        "parseval_err": parseval_err,
        "max_er_identity_err": max_er_err,
        "lovasz_identity_err": lov_err,
        "max_abs_phat_non_dc": float(math.sqrt(float(non_dc.max()))),
        "H_spec_nats": h_spec,
        "D_KL_all_nats": dkl_all,
        "D_KL_shell_nats": dkl_shell,
        "D_KL_within_nats": dkl_within,
        "D_KL_b1_conditional_nats": dkl_b1,
        "D_KL_full_band_gibbs_lb_nats": lb_full["dkl_full_band_gibbs_lb_nats"],
        "obs_over_gibbs_lb": dkl_all / lb_full["dkl_full_band_gibbs_lb_nats"],
        "H2_renyi_nats": h2,
        "E_add_over_random": e_add / e_add_rand,
        "shell_shares": shells,
        "S_b1_total": s_b1,
        "evidence_status": "numerical (empirical record measurement; NOT an all-code bound)",
    }


def main() -> int:
    t0 = time.monotonic()

    sys.path.insert(0, str(REPO_ROOT / "scripts"))
    import calibration_suite as cs  # type: ignore[import-not-found]

    c7_scaling = {}
    for d in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12):
        r = solve_edge_shell_gibbs_kl(7, d, VARTHETA_C7)
        base = (3.0 / 7.0) ** d
        c7_scaling[f"d{d}"] = {
            "dkl_dual_certified_nats": r["dkl_dual_certified_nats"],
            "primal_dual_gap": r["primal_dual_gap"],
            "max_q_over_fourier_cap": r["max_q_over_fourier_cap"],
            "pinsker_tv_lower_bound": r["pinsker_tv_lower_bound"],
            "baseline_3_over_7_pow_d": base,
            "ratio_to_baseline": r["dkl_dual_certified_nats"] / base,
            "b1_share_gibbs": r["gibbs_shell_shares"]["b1"],
            "b2_share_gibbs": r["gibbs_shell_shares"]["b2"],
        }

    c5_scaling = {}
    for d in (2, 3, 4, 5, 6, 7):
        r = solve_edge_shell_gibbs_kl(5, d, SQRT5)
        c5_scaling[f"d{d}"] = {
            "dkl_dual_certified_nats": r["dkl_dual_certified_nats"],
            "primal_dual_gap": r["primal_dual_gap"],
            "max_q_over_fourier_cap": r["max_q_over_fourier_cap"],
            "b1_share_gibbs": r["gibbs_shell_shares"]["b1"],
            "b2_share_gibbs": r["gibbs_shell_shares"]["b2"],
        }

    w_high_d = [solve_w_only_b1(d) for d in (4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30)]

    records = [
        ("C5_sq_M5", 5, [(t, (2 * t) % 5) for t in range(5)]),
        ("C5_4d_keyed_flat_M25", 5, [tuple(int(c) for c in p) for p in cs.c5_nonlinear_keyed_flat_4d()]),
        ("C7_d4_M108", 7, load_json_code("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json")),
        ("C7_d5_M367", 7, load_json_code("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json")),
        ("C7_d6_M1109", 7, load_txt_code("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")),
        ("C7_d7_M3670", 7, load_txt_code("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")),
        ("C7_d7_M3686", 7, load_txt_code("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")),
    ]
    empirical = [analyze_empirical_code(name, q, pts) for name, q, pts in records]

    # Documented killed false-positive traps for Species 1
    traps = {
        "trap_1_lovasz_b0_support_kl": {
            "formula": "ln((7^d - 1) / (7^d - 5^d))",
            "values_d4_to_d7": {f"d{d}": math.log((7 ** d - 1) / (7 ** d - 5 ** d)) for d in (4, 5, 6, 7)},
            "verdict": "killed as Bucket 3 restatement",
            "reason": "Depends solely on |B_0| = 5^d (Lovasz vartheta vanishing condition); measures zero structure inside B>=1 and fails to distinguish C_7 from C_5.",
        },
        "trap_2_empirical_record_dkl": {
            "values_d4_to_d7": {
                "d4_108": next(x["D_KL_all_nats"] for x in empirical if x["name"] == "C7_d4_M108"),
                "d5_367": next(x["D_KL_all_nats"] for x in empirical if x["name"] == "C7_d5_M367"),
                "d6_1109": next(x["D_KL_all_nats"] for x in empirical if x["name"] == "C7_d6_M1109"),
                "d7_3670": next(x["D_KL_all_nats"] for x in empirical if x["name"] == "C7_d7_M3670"),
                "d7_3686": next(x["D_KL_all_nats"] for x in empirical if x["name"] == "C7_d7_M3686"),
            },
            "verdict": "rejected as certified Species 1 bound",
            "reason": "Empirical measurement on 5 staged record codes only (10.4x to 75.4x above the certified Z_7^d\\{0} Gibbs floor); NOT a theorem over all independent sets or P_d(vartheta).",
        },
    }

    out = {
        "agent": "p3_w23",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "certified_c7_at_vartheta_b1": c7_scaling,
        "certified_c5_at_sqrt5_b1": c5_scaling,
        "certified_c7_w_only_high_d": w_high_d,
        "empirical_record_and_control_audits": empirical,
        "rejected_species1_traps": traps,
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
