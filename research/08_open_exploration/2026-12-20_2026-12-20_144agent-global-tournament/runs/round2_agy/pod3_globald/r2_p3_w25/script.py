#!/usr/bin/env python3
r"""Exact integer-M 2-point and 3-point Gibbs residual audit for r2_p3_w25.

Evaluates staged C_7^{boxplus d} record codes (d=4 M=108, d=5 M=367, d=6 M=1109,
plus true d=6 record M=1118, d=7 M=3670, d=7 M=3686) and tight C_5 controls
(C_5^2 M=5, nonlinear keyed-flat C_5^4 M=25) against the exact integer-M
Donsker-Varadhan / Gibbs dual floor q_2*(M) on Omega = Z_q^d \ {0}.

Also evaluates exact integer-floor M = floor(vartheta(C_7)^d) = [121, 401, 1333, 4424]
and irrational reference M = vartheta(C_7)^d for d=4..7, plus tight C_5 @ sqrt(5)^d
calibration controls, so the gap between the dual floor, integer floors, and
real extremal codes is quantified without any hidden assumptions.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py > output.json
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

SCRIPT_DIR = Path(__file__).resolve().parent
# Assigned directory:
# research/08_open_exploration/2026-12-20_.../runs/round2_agy/pod3_globald/r2_p3_w25
REPO_ROOT = SCRIPT_DIR.parents[6]

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
E_LOV_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
E_LOV_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))

STAGED_CODES = [
    ("C7_d4_M108", 7, 4, "json", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("C7_d5_M367", 7, 5, "json", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("C7_d6_M1109", 7, 6, "txt", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("C7_d6_M1118", 7, 6, "txt", "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt"),
    ("C7_d7_M3670", 7, 7, "txt", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("C7_d7_M3686", 7, 7, "txt", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]


def load_code(fmt: str, rel_path: str) -> list[tuple[int, ...]]:
    full = REPO_ROOT / rel_path
    if fmt == "json":
        data = json.loads(full.read_text(encoding="utf-8"))
        return [tuple(int(c) for c in v) for v in data["vertices"]]
    pts: list[tuple[int, ...]] = []
    for line in full.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s and not s.startswith("#"):
            pts.append(tuple(int(c) for c in s.split()))
    return pts


def build_c5_sq_m5() -> list[tuple[int, ...]]:
    return [(t, (2 * t) % 5) for t in range(5)]


def build_c5_4d_keyed_flat_m25() -> list[tuple[int, ...]]:
    """Nonlinear keyed-flat independent set of size 25 in C_5^{boxplus 4}."""
    base = [(t, (2 * t) % 5) for t in range(5)]
    pts: list[tuple[int, ...]] = []
    for i, (a, b) in enumerate(base):
        shift = (i * i) % 5
        for c, d in base:
            pts.append((a, b, (c + shift) % 5, (d + 2 * shift) % 5))
    return pts


def build_type_table(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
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
        raise ValueError(f"Unsupported q={q}")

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


def elem_sym_matrix(types: np.ndarray, cos_vals: np.ndarray, d: int) -> np.ndarray:
    """Compute elementary symmetric polynomials e_1..e_d of 2cos(2pi chi_j/q)."""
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


def solve_gibbs_e_dual(q: int, d: int, m_val: float, band: str = "omega") -> dict[str, Any]:
    r"""Solve exact dual-certified 2-point Gibbs KL floor from e_1..e_d.

    band='omega': Omega = Z_q^d \ {0} (valid for every integer M < q^d).
    band='b1':    B>=1 = Z_q^d \ B_0 (valid only at M = vartheta^d).
    """
    types, lcs, cos_vals, bad_idx = build_type_table(q, d)
    if band == "omega":
        mask = types[:, 0] < d
        n_domain = q ** d - 1
    elif band == "b1":
        mask = types[:, bad_idx] >= 1
        good_base = 5 if q == 7 else 3
        n_domain = q ** d - good_base ** d
    else:
        raise ValueError(f"Unsupported band={band}")

    types = types[mask]
    lcs = lcs[mask]
    n_total = q ** d
    log_dom = math.log(n_domain)
    denom = n_total / float(m_val) - 1.0
    c_cap = 1.0 / denom

    e_mat = elem_sym_matrix(types, cos_vals, d)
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
    rank = int(keep.sum())

    def obj_grad(lam: np.ndarray) -> tuple[float, np.ndarray]:
        z = lcs + f_basis @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        s_ez = float(ez.sum())
        return zm + math.log(s_ez) - log_dom, (ez @ f_basis) / s_ez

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
        options={"gtol": 1e-13, "maxiter": 250},
    )

    lam_raw = (vt_svd[keep].T @ (res.x / s_svd[keep])) / col_scale
    z_cert = lcs + f_centered @ lam_raw
    zm_cert = float(z_cert.max())
    ez_cert = np.exp(z_cert - zm_cert)
    s_cert = float(ez_cert.sum())
    dkl_dual = -(zm_cert + math.log(s_cert) - log_dom)

    log_p = z_cert - zm_cert - math.log(s_cert)
    p_type = np.exp(log_p)
    dkl_primal = float(np.sum(p_type * (log_p + log_dom - lcs)))
    moment_res = float(np.max(np.abs((p_type @ f_centered) / col_scale)))

    # Individual mode probability q*(chi) per orbit type
    q_indiv = np.exp(log_p - lcs)
    max_q_over_cap = float(np.max(q_indiv) / c_cap)
    shells = {f"b{b}": float(p_type[types[:, bad_idx] == b].sum()) for b in range(0, d + 1)}

    # Check exact B_0 vs B>=1 chain-rule decomposition of q_2*
    s0 = float(p_type[types[:, bad_idx] == 0].sum())
    s1 = 1.0 - s0
    dkl_band = 0.0
    dkl_within_b0 = 0.0
    dkl_within_b1 = 0.0
    if band == "omega":
        good_base = 5 if q == 7 else 3
        n_b0_ndc = good_base ** d - 1
        n_b1 = n_total - good_base ** d
        u0 = n_b0_ndc / n_domain
        u1 = n_b1 / n_domain
        if s0 > 0.0:
            dkl_band += s0 * math.log(s0 / u0)
            m0 = types[:, bad_idx] == 0
            dkl_within_b0 = float(
                np.sum((p_type[m0] / s0) * (log_p[m0] - math.log(s0) + math.log(n_b0_ndc) - lcs[m0]))
            )
        if s1 > 0.0:
            dkl_band += s1 * math.log(s1 / u1)
            m1 = types[:, bad_idx] >= 1
            dkl_within_b1 = float(
                np.sum((p_type[m1] / s1) * (log_p[m1] - math.log(s1) + math.log(n_b1) - lcs[m1]))
            )

    # Second moment & Renyi-3/4 of q_2*
    l2_q = float(np.sum(p_type * q_indiv))
    l4_non_dc_norm = ((n_total / float(m_val) - 1.0) ** 2) * l2_q
    renyi_r34 = float(np.sum(np.exp(lcs + 0.75 * (log_p - lcs))))

    return {
        "q": q,
        "d": d,
        "m_val": float(m_val),
        "band": band,
        "n_domain": n_domain,
        "constraint_rank": rank,
        "dkl_dual_nats": float(dkl_dual),
        "dkl_primal_nats": float(dkl_primal),
        "primal_dual_gap": float(abs(dkl_primal - dkl_dual)),
        "max_scaled_moment_residual": moment_res,
        "max_q_over_fourier_cap": max_q_over_cap,
        "cap_is_slack": bool(max_q_over_cap < 1.0 - 1e-9),
        "s0_b0_ndc": s0,
        "s1_bge1": s1,
        "dkl_band": float(dkl_band),
        "dkl_within_b0": float(dkl_within_b0),
        "dkl_within_b1": float(dkl_within_b1),
        "shell_shares": shells,
        "l2_q_sum": l2_q,
        "l4_non_dc_over_m4": float(l4_non_dc_norm),
        "renyi_r34_sum": renyi_r34,
        "lambda_raw": [float(x) for x in lam_raw],
        "targets_e": [float(x) for x in targets],
        "types": types,
        "log_p_type": log_p,
        "lcs": lcs,
        "q_indiv": q_indiv,
    }


def make_grid_axes(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return 1D frequency descriptors and broadcast masks on Z_q^d."""
    shape = (q,) * d
    cos_1d = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    bad_1d = np.array([1 if (k == 3 or k == 4) else 0 for k in range(q)], dtype=np.int16) if q == 7 else np.array(
        [1 if (k == 2 or k == 3) else 0 for k in range(q)], dtype=np.int16
    )
    m_1d = np.array([1.0 + np.exp(-2j * math.pi * k / q) for k in range(q)], dtype=np.complex128)
    e_lov = E_LOV_C7 if q == 7 else E_LOV_C5
    klov_1d = 1.0 + e_lov * cos_1d

    # Build b(chi) = number of bad coordinates, m_hat(chi), and k_lov_hat(chi)
    b_grid = np.zeros(shape, dtype=np.int16)
    m_hat = np.ones(shape, dtype=np.complex128)
    klov_hat = np.ones(shape, dtype=np.float64)
    for ax in range(d):
        s = [1] * d
        s[ax] = q
        b_grid += bad_1d.reshape(s)
        m_hat *= m_1d.reshape(s)
        klov_hat *= klov_1d.reshape(s)
    return cos_1d, bad_1d, b_grid, m_hat, klov_hat


def compute_elem_sym_grid(q: int, d: int, cos_1d: np.ndarray) -> np.ndarray:
    """Compute e_r(chi) for r=1..d on the full Z_q^d lattice via DP."""
    shape = (q,) * d
    dp = np.zeros((d + 1,) + shape, dtype=np.float64)
    dp[0] = 1.0
    for ax in range(d):
        s = [1] * d
        s[ax] = q
        c_ax = cos_1d.reshape(s)
        for r in range(ax + 1, 0, -1):
            dp[r] += c_ax * dp[r - 1]
    return dp[1:]


def eval_q_on_grid(q: int, d: int, gibbs: dict[str, Any], cos_1d: np.ndarray, bad_1d: np.ndarray) -> np.ndarray:
    """Reconstruct exact individual-mode q_2*(chi) over full Z_q^d lattice from lambda_raw."""
    shape = (q,) * d
    lam_raw = np.array(gibbs["lambda_raw"], dtype=np.float64)
    targets = np.array(gibbs["targets_e"], dtype=np.float64)
    e_grid = compute_elem_sym_grid(q, d, cos_1d)
    exponent = np.zeros(shape, dtype=np.float64)
    for r in range(d):
        exponent += lam_raw[r] * (e_grid[r] - targets[r])
    exponent[(0,) * d] = -np.inf
    m = float(np.max(exponent))
    w = np.exp(exponent - m)
    w[(0,) * d] = 0.0
    w /= float(np.sum(w))
    return w


def triple_sum_from_spectrum(arr: np.ndarray) -> float:
    """Compute exact sum_{chi1+chi2+chi3=0} arr(chi1)*arr(chi2)*arr(chi3) via IFFT.

    Identity: N^2 * sum_v (IFFT(arr)(v))^3 = sum_{chi1+chi2+chi3=0} arr(c1)arr(c2)arr(c3).
    """
    n = arr.size
    inv = np.fft.ifftn(arr)
    return float(np.real((n * n) * np.sum(inv ** 3)))


def triple_sum_band_decomp(arr: np.ndarray, is_b0: np.ndarray, is_b1: np.ndarray) -> dict[str, float]:
    """Exact (3-0, 2-1, 1-2, 0-3) decomposition of sum_{c1+c2+c3=0} arr1*arr2*arr3."""
    n = arr.size
    f0 = np.fft.ifftn(np.where(is_b0, arr, 0.0))
    f1 = np.fft.ifftn(np.where(is_b1, arr, 0.0))
    n2 = float(n * n)
    t30 = float(np.real(n2 * np.sum(f0 ** 3)))
    t21 = float(np.real(3.0 * n2 * np.sum((f0 ** 2) * f1)))
    t12 = float(np.real(3.0 * n2 * np.sum(f0 * (f1 ** 2))))
    t03 = float(np.real(n2 * np.sum(f1 ** 3)))
    return {
        "b0_b0_b0": t30,
        "b0_b0_b1": t21,
        "b0_b1_b1": t12,
        "b1_b1_b1": t03,
        "total": t30 + t21 + t12 + t03,
    }


def analyze_triple_profile(
    name: str,
    q_grid: np.ndarray,
    e_grid: np.ndarray,
    m_hat: np.ndarray,
    is_b0: np.ndarray,
    is_b1: np.ndarray,
    m_size: int,
    n_total: int,
    signed_x_nondc: float,
    signed_y_nondc: float,
    targets_e: list[float],
    x_hat_signed: np.ndarray | None = None,
) -> dict[str, Any]:
    """Compute exact 3-point magnitude & weighted-edge residuals for any spectral profile q."""
    amp_scale = math.sqrt(float(m_size) * float(n_total - m_size))
    a_x = amp_scale * np.sqrt(np.maximum(q_grid, 0.0))
    a_x[(0,) * q_grid.ndim] = 0.0

    # Unphased x-triple sum and (B0, B>=1) decomposition
    s3_x_abs_decomp = triple_sum_band_decomp(a_x, is_b0, is_b1)
    s3_x_abs = s3_x_abs_decomp["total"]

    # Unphased y-triple sum (|y_hat(chi)| = |m_hat(chi)| * |x_hat(chi)|)
    a_y = np.abs(m_hat) * a_x
    a_y[(0,) * q_grid.ndim] = 0.0
    s3_y_abs_decomp = triple_sum_band_decomp(a_y, is_b0, is_b1)
    s3_y_abs = s3_y_abs_decomp["total"]

    # 3-point edge-weighted residual:
    # For any true 0-1 independent set, C_{3,r}^{nonDC} / S_{3,x}^{nonDC} = ebar_r(M) EXACTLY.
    # For a magnitude-only profile a(chi), define e_tilde_r^{(3)} = (sum e_r(c1) a1 a2 a3) / S_{3,x}^{abs}.
    # Compute via IFFT: sum_{c1+c2+c3=0} e_r(c1) a(c1) a(c2) a(c3) = N^2 sum_v IFFT(e_r * a)(v) * IFFT(a)(v)^2.
    inv_ax_sq = np.fft.ifftn(a_x) ** 2
    n2 = float(n_total * n_total)
    e_tilde_3 = []
    e_tilde_3_residual = []
    for r in range(e_grid.shape[0]):
        inv_er_ax = np.fft.ifftn(e_grid[r] * a_x)
        c3r_abs = float(np.real(n2 * np.sum(inv_er_ax * inv_ax_sq)))
        et = c3r_abs / s3_x_abs if s3_x_abs > 0 else 0.0
        e_tilde_3.append(et)
        e_tilde_3_residual.append(et - targets_e[r])

    # Exact Renyi-3/4 Young bound comparison: R_{3/4}(q) = sum_{chi!=0} q(chi)^{3/4}
    nz = q_grid > 0
    r34 = float(np.sum(q_grid[nz] ** 0.75))
    young_floor = math.sqrt(abs(n_total - 2 * m_size)) / ((float(m_size) * float(n_total - m_size)) ** 0.25)

    out: dict[str, Any] = {
        "profile": name,
        "s3_x_abs": s3_x_abs,
        "eta3_x": signed_x_nondc / s3_x_abs if s3_x_abs > 0 else None,
        "s3_x_abs_surplus_factor": s3_x_abs / abs(signed_x_nondc) if signed_x_nondc != 0 else None,
        "s3_x_abs_band_shares": {k: s3_x_abs_decomp[k] / s3_x_abs for k in ("b0_b0_b0", "b0_b0_b1", "b0_b1_b1", "b1_b1_b1")},
        "s3_y_abs": s3_y_abs,
        "eta3_y": signed_y_nondc / s3_y_abs if s3_y_abs > 0 else None,
        "s3_y_abs_surplus_factor": s3_y_abs / abs(signed_y_nondc) if signed_y_nondc != 0 else None,
        "s3_y_abs_band_shares": {k: s3_y_abs_decomp[k] / s3_y_abs for k in ("b0_b0_b0", "b0_b0_b1", "b0_b1_b1", "b1_b1_b1")},
        "e_tilde_3": e_tilde_3,
        "e_tilde_3_minus_ebar": e_tilde_3_residual,
        "e1_tilde_3_minus_ebar1": e_tilde_3_residual[0],
        "renyi_r34": r34,
        "young_r34_floor": young_floor,
        "renyi_r34_over_young_floor": r34 / young_floor if young_floor > 0 else None,
    }

    if x_hat_signed is not None:
        xs = x_hat_signed.copy()
        xs[(0,) * q_grid.ndim] = 0.0
        s3_x_sd = triple_sum_band_decomp(xs, is_b0, is_b1)
        out["s3_x_signed_fft"] = s3_x_sd["total"]
        out["s3_x_signed_rel_err"] = abs(s3_x_sd["total"] - signed_x_nondc) / max(abs(signed_x_nondc), 1.0)
        out["s3_x_signed_band_shares"] = {
            k: s3_x_sd[k] / signed_x_nondc for k in ("b0_b0_b0", "b0_b0_b1", "b0_b1_b1", "b1_b1_b1")
        }
        # Exact signed e_r triple identity check
        inv_xs_sq = np.fft.ifftn(xs) ** 2
        signed_e_errs = []
        for r in range(e_grid.shape[0]):
            c3r_s = float(np.real(n2 * np.sum(np.fft.ifftn(e_grid[r] * xs) * inv_xs_sq)))
            ratio_r = c3r_s / signed_x_nondc
            signed_e_errs.append(abs(ratio_r - targets_e[r]))
        out["max_signed_c3r_over_s3_minus_ebar"] = max(signed_e_errs)

        # Signed y-triple identity check
        ys = m_hat * xs
        ys[(0,) * q_grid.ndim] = 0.0
        s3_y_sd = triple_sum_from_spectrum(ys)
        out["s3_y_signed_fft"] = s3_y_sd
        out["s3_y_signed_rel_err"] = abs(s3_y_sd - signed_y_nondc) / max(abs(signed_y_nondc), 1.0)
    return out


def analyze_code(label: str, q: int, d: int, pts: list[tuple[int, ...]], source: str) -> dict[str, Any]:
    t0 = time.monotonic()
    shape = (q,) * d
    n_total = q ** d
    m_size = len(pts)
    assert len(set(pts)) == m_size, f"{label}: duplicate points"
    for p in pts:
        assert len(p) == d and all(0 <= c < q for c in p), f"{label}: bad coord {p}"

    x = np.zeros(shape, dtype=np.float64)
    for p in pts:
        x[p] = 1.0

    # Fourier transform & masks
    x_hat = np.fft.fftn(x)
    cos_1d, bad_1d, b_grid, m_hat, klov_hat = make_grid_axes(q, d)
    e_grid = compute_elem_sym_grid(q, d, cos_1d)
    zero_idx = (0,) * d
    is_dc = np.zeros(shape, dtype=bool)
    is_dc[zero_idx] = True
    is_b0 = (b_grid == 0) & (~is_dc)
    is_b1 = b_grid >= 1

    # Exact conflict-free independence check via y = 1_{0,1}^d * x
    y = np.real(np.fft.ifftn(m_hat * x_hat))
    y_max = float(np.max(y))
    y_min = float(np.min(y))
    y_round_err = float(np.max(np.abs(y - np.round(y))))
    assert y_round_err < 1e-8 and round(y_max) == 1 and round(y_min) == 0, f"{label}: NOT independent!"
    assert round(float(np.sum(y))) == (2 ** d) * m_size

    # Parseval check & normalized non-DC spectrum q_obs
    power = np.abs(x_hat) ** 2
    power_ndc_sum = float(np.sum(power[~is_dc]))
    expected_ndc = float(m_size) * float(n_total - m_size)
    parseval_rel_err = abs(power_ndc_sum - expected_ndc) / expected_ndc
    assert parseval_rel_err < 1e-12

    q_obs = np.where(is_dc, 0.0, power / power_ndc_sum)
    c_cap = 1.0 / (n_total / float(m_size) - 1.0)

    # Exact integer-M edge-zero moments e_1..e_d and Lovasz identity
    targets_e = [-(math.comb(d, r) * (2.0 ** r)) / (n_total / float(m_size) - 1.0) for r in range(1, d + 1)]
    e_obs = [float(np.sum(q_obs * e_grid[r])) for r in range(d)]
    max_e_err = max(abs(e_obs[r] - targets_e[r]) for r in range(d))

    theta_1 = VARTHETA_C7 if q == 7 else SQRT5
    klov_obs = float(np.sum(q_obs * klov_hat))
    klov_expected = (1.0 - m_size / (theta_1 ** d)) / (1.0 - m_size / float(n_total))
    klov_err = abs(klov_obs - klov_expected)

    # Solve exact integer-M 2-point Gibbs dual q_2*(M) on Omega = Z_q^d \ {0}
    gibbs = solve_gibbs_e_dual(q, d, float(m_size), band="omega")
    q_gibbs_grid = eval_q_on_grid(q, d, gibbs, cos_1d, bad_1d)
    # Cross-check orbit-compressed dual against full-lattice reconstruction
    log_dom = math.log(n_total - 1)
    nz_g = q_gibbs_grid > 0
    dkl_gibbs_full = float(np.sum(q_gibbs_grid[nz_g] * (np.log(q_gibbs_grid[nz_g]) + log_dom)))
    gibbs_full_diff = abs(dkl_gibbs_full - gibbs["dkl_dual_nats"])
    max_e_gibbs_full_err = max(abs(float(np.sum(q_gibbs_grid * e_grid[r])) - targets_e[r]) for r in range(d))

    # Exact observed KL & Pythagorean residual D_KL(q_obs || q_2*(M)) = D_KL(q_obs || u) - D_2*(M)
    nz_o = q_obs > 0
    dkl_obs = float(np.sum(q_obs[nz_o] * (np.log(q_obs[nz_o]) + log_dom)))
    dkl_obs_to_gibbs_direct = float(
        np.sum(q_obs[nz_o] * (np.log(q_obs[nz_o]) - np.log(q_gibbs_grid[nz_o])))
    )
    pythagorean_err = abs(dkl_obs_to_gibbs_direct - (dkl_obs - dkl_gibbs_full))

    # Chain-rule (B0 \ {0}, B>=1) decomposition for q_obs
    good_base = 5 if q == 7 else 3
    n_b0_ndc = good_base ** d - 1
    n_b1 = n_total - good_base ** d
    u0 = n_b0_ndc / (n_total - 1)
    u1 = n_b1 / (n_total - 1)
    s0_obs = float(np.sum(q_obs[is_b0]))
    s1_obs = float(np.sum(q_obs[is_b1]))
    dkl_band_obs = (s0_obs * math.log(s0_obs / u0) if s0_obs > 0 else 0.0) + (
        s1_obs * math.log(s1_obs / u1) if s1_obs > 0 else 0.0
    )
    nz0 = is_b0 & nz_o
    nz1 = is_b1 & nz_o
    dkl_within_b0_obs = (
        float(np.sum((q_obs[nz0] / s0_obs) * (np.log(q_obs[nz0] / s0_obs) + math.log(n_b0_ndc))))
        if s0_obs > 0
        else 0.0
    )
    dkl_within_b1_obs = (
        float(np.sum((q_obs[nz1] / s1_obs) * (np.log(q_obs[nz1] / s1_obs) + math.log(n_b1))))
        if s1_obs > 0
        else 0.0
    )

    shells_obs = {f"b{b}": float(np.sum(q_obs[(b_grid == b) & (~is_dc)])) for b in range(0, d + 1)}
    q_obs_max_over_cap = float(np.max(q_obs) / c_cap)
    linf_xhat_over_m = float(np.max(np.abs(x_hat[~is_dc])) / m_size)

    # Exact L4 additive energy (non-DC)
    l2_q_obs = float(np.sum(q_obs ** 2))
    l4_obs_over_m4 = ((n_total / float(m_size) - 1.0) ** 2) * l2_q_obs

    # Uniform profile on Omega
    q_unif = np.where(is_dc, 0.0, 1.0 / (n_total - 1))

    # Signed exact non-DC 3-point sums
    signed_x_nondc = float(m_size) * float(n_total - m_size) * float(n_total - 2 * m_size)
    y_mass = (2 ** d) * m_size
    signed_y_nondc = float(y_mass) * float(n_total - y_mass) * float(n_total - 2 * y_mass)

    # Exact 3-point triple analysis on obs, gibbs2, and uniform
    t_obs = analyze_triple_profile(
        "observed_code", q_obs, e_grid, m_hat, is_b0, is_b1, m_size, n_total,
        signed_x_nondc, signed_y_nondc, targets_e, x_hat_signed=x_hat
    )
    t_gibbs = analyze_triple_profile(
        "gibbs2_integer_M", q_gibbs_grid, e_grid, m_hat, is_b0, is_b1, m_size, n_total,
        signed_x_nondc, signed_y_nondc, targets_e, x_hat_signed=None
    )
    t_unif = analyze_triple_profile(
        "uniform_omega", q_unif, e_grid, m_hat, is_b0, is_b1, m_size, n_total,
        signed_x_nondc, signed_y_nondc, targets_e, x_hat_signed=None
    )

    # Exact physical-space closed-neighborhood degree z = 1_{-1,0,1}^d * x & 2-point autocorrelation r(a)
    z_hat_kernel = np.ones(shape, dtype=np.float64)
    for ax in range(d):
        s = [1] * d
        s[ax] = q
        z_hat_kernel *= (1.0 + cos_1d).reshape(s)
    z_phys = np.round(np.real(np.fft.ifftn(z_hat_kernel * x_hat))).astype(np.int64)
    assert int(np.min(z_phys[x == 1.0])) == 1 and int(np.max(z_phys[x == 1.0])) == 1
    assert int(np.sum(z_phys)) == (3 ** d) * m_size

    z_mean = float(np.mean(z_phys))
    z_var = float(np.var(z_phys))
    z_m3_raw = float(np.mean(z_phys.astype(np.float64) ** 3))
    z_skew = float(np.mean((z_phys.astype(np.float64) - z_mean) ** 3) / (z_var ** 1.5)) if z_var > 0 else 0.0
    hole_frac = float(np.mean(z_phys == 0))
    poisson_hole_frac = (1.0 - m_size / float(n_total)) ** (3 ** d)

    # Exact 2-point autocorrelation r_raw(a) = |I \cap (I-a)| on V \ N[0]
    r_raw_float = np.real(np.fft.ifftn(power))
    r_raw = np.round(r_raw_float).astype(np.int64)
    assert float(np.max(np.abs(r_raw_float - r_raw))) < 1e-8
    assert int(r_raw[zero_idx]) == m_size
    assert int(np.sum(r_raw)) == m_size * m_size
    # Non-neighbor mask: N[0] = {-1, 0, 1}^d
    is_nb_1d = np.array([1 if (k in (0, 1, q - 1)) else 0 for k in range(q)], dtype=np.int16)
    nb_mask = np.ones(shape, dtype=bool)
    for ax in range(d):
        s = [1] * d
        s[ax] = q
        nb_mask &= (is_nb_1d.reshape(s) == 1)
    assert int(np.sum(r_raw[nb_mask & (~is_dc)])) == 0
    non_nb_mask = ~nb_mask
    n_non_nb = int(np.sum(non_nb_mask))
    assert n_non_nb == n_total - (3 ** d)

    r_prob = r_raw[non_nb_mask].astype(np.float64) / float(m_size * (m_size - 1))
    r_nz = r_prob > 0
    dkl_autocorr = float(np.sum(r_prob[r_nz] * (np.log(r_prob[r_nz]) + math.log(n_non_nb))))
    r_support_frac = float(np.mean(r_nz))
    r_l2_excess = float(n_non_nb * np.sum(r_prob ** 2) - 1.0)

    # Exact 2-point Gibbs prediction of E[z^2] and E[z^3] check:
    # Note E[z^2] = (1/N^2) (3^{2d} M^2 + M(N-M) E_q[z_hat_kernel^2])
    z2_obs = float(np.mean(z_phys.astype(np.float64) ** 2))
    z2_gibbs = (float((3 ** d) * m_size) ** 2 + expected_ndc * float(np.sum(q_gibbs_grid * (z_hat_kernel ** 2)))) / (
        float(n_total) ** 2
    )
    z2_unif = (float((3 ** d) * m_size) ** 2 + expected_ndc * float(np.sum(q_unif * (z_hat_kernel ** 2)))) / (
        float(n_total) ** 2
    )

    elapsed = time.monotonic() - t0
    return {
        "label": label,
        "source": source,
        "q": q,
        "d": d,
        "N": n_total,
        "M": m_size,
        "rate": m_size ** (1.0 / d),
        "M_over_theta_d": m_size / (theta_1 ** d),
        "runtime_seconds": round(elapsed, 4),
        "exact_checks": {
            "y_max": round(y_max),
            "y_round_err": y_round_err,
            "parseval_rel_err": parseval_rel_err,
            "max_e_obs_err": max_e_err,
            "klov_obs": klov_obs,
            "klov_expected": klov_expected,
            "klov_err": klov_err,
            "gibbs_primal_dual_gap": gibbs["primal_dual_gap"],
            "gibbs_moment_res": gibbs["max_scaled_moment_residual"],
            "gibbs_orbit_vs_full_diff": gibbs_full_diff,
            "gibbs_full_max_e_err": max_e_gibbs_full_err,
            "pythagorean_kl_err": pythagorean_err,
            "s3_x_signed_rel_err": t_obs["s3_x_signed_rel_err"],
            "s3_y_signed_rel_err": t_obs["s3_y_signed_rel_err"],
            "max_signed_c3r_over_s3_minus_ebar": t_obs["max_signed_c3r_over_s3_minus_ebar"],
        },
        "kl_2point_comparison": {
            "dkl_obs_nats": dkl_obs,
            "dkl_gibbs2_floor_nats": gibbs["dkl_dual_nats"],
            "dkl_residual_obs_to_gibbs2_nats": dkl_obs_to_gibbs_direct,
            "ratio_obs_over_gibbs2": dkl_obs / gibbs["dkl_dual_nats"] if gibbs["dkl_dual_nats"] > 0 else None,
            "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
            "gibbs2_over_baseline_3_7": gibbs["dkl_dual_nats"] / ((3.0 / 7.0) ** d),
            "obs_band_b0_ndc": s0_obs,
            "gibbs2_band_b0_ndc": gibbs["s0_b0_ndc"],
            "unif_band_b0_ndc": u0,
            "obs_kl_decomp": {
                "dkl_band": dkl_band_obs,
                "dkl_within_b0": dkl_within_b0_obs,
                "dkl_within_b1": dkl_within_b1_obs,
                "s0_times_within_b0": s0_obs * dkl_within_b0_obs,
                "s1_times_within_b1": s1_obs * dkl_within_b1_obs,
            },
            "gibbs2_kl_decomp": {
                "dkl_band": gibbs["dkl_band"],
                "dkl_within_b0": gibbs["dkl_within_b0"],
                "dkl_within_b1": gibbs["dkl_within_b1"],
                "s0_times_within_b0": gibbs["s0_b0_ndc"] * gibbs["dkl_within_b0"],
                "s1_times_within_b1": gibbs["s1_bge1"] * gibbs["dkl_within_b1"],
            },
            "shells_obs": shells_obs,
            "shells_gibbs2": gibbs["shell_shares"],
            "max_q_obs_over_cap": q_obs_max_over_cap,
            "max_q_gibbs2_over_cap": gibbs["max_q_over_fourier_cap"],
            "gibbs2_cap_is_slack": gibbs["cap_is_slack"],
            "linf_xhat_over_M": linf_xhat_over_m,
            "l4_non_dc_over_m4_obs": l4_obs_over_m4,
            "l4_non_dc_over_m4_gibbs2": gibbs["l4_non_dc_over_m4"],
            "l4_ratio_obs_over_gibbs2": l4_obs_over_m4 / gibbs["l4_non_dc_over_m4"],
        },
        "triple_3point_comparison": {
            "signed_x_nondc": signed_x_nondc,
            "signed_y_nondc": signed_y_nondc,
            "y_density_2dM_over_N": y_mass / float(n_total),
            "observed": t_obs,
            "gibbs2": t_gibbs,
            "uniform": t_unif,
            "ratios": {
                "s3_x_abs_obs_over_gibbs2": t_obs["s3_x_abs"] / t_gibbs["s3_x_abs"],
                "s3_x_abs_gibbs2_over_unif": t_gibbs["s3_x_abs"] / t_unif["s3_x_abs"],
                "s3_y_abs_obs_over_gibbs2": t_obs["s3_y_abs"] / t_gibbs["s3_y_abs"],
                "s3_y_abs_gibbs2_over_unif": t_gibbs["s3_y_abs"] / t_unif["s3_y_abs"],
                "eta3_x_gibbs2_over_obs": (t_gibbs["eta3_x"] / t_obs["eta3_x"]) if t_obs["eta3_x"] else None,
                "eta3_y_gibbs2_over_obs": (t_gibbs["eta3_y"] / t_obs["eta3_y"]) if t_obs["eta3_y"] else None,
                "renyi_r34_obs_over_gibbs2": t_obs["renyi_r34"] / t_gibbs["renyi_r34"],
            },
        },
        "physical_space_2pt_3pt": {
            "z_mean": z_mean,
            "z_var": z_var,
            "z2_mean_obs": z2_obs,
            "z2_mean_gibbs2": z2_gibbs,
            "z2_mean_unif": z2_unif,
            "z2_residual_obs_minus_gibbs2": z2_obs - z2_gibbs,
            "z3_mean_obs": z_m3_raw,
            "z_skew_obs": z_skew,
            "hole_frac_obs": hole_frac,
            "hole_frac_poisson_baseline": poisson_hole_frac,
            "hole_ratio_obs_over_poisson": hole_frac / poisson_hole_frac if poisson_hole_frac > 0 else None,
            "autocorr_non_nb_count": n_non_nb,
            "autocorr_dkl_nats": dkl_autocorr,
            "autocorr_support_frac": r_support_frac,
            "autocorr_l2_excess": r_l2_excess,
        },
    }


def main() -> int:
    t_start = time.monotonic()
    records = []
    for label, q, d, fmt, rel_path in STAGED_CODES:
        pts = load_code(fmt, rel_path)
        records.append(analyze_code(label, q, d, pts, rel_path))

    controls = [
        analyze_code("C5_d2_M5", 5, 2, build_c5_sq_m5(), "canonical:{(t,2t mod 5)}"),
        analyze_code("C5_d4_keyed_flat_M25", 5, 4, build_c5_4d_keyed_flat_m25(), "canonical:nonlinear_keyed_flat_C5^4"),
    ]

    # Exact integer-floor vs irrational reference (Omega and B>=1) across d=4..7
    ref_floors = {}
    for d in (4, 5, 6, 7):
        m_floor = math.floor(VARTHETA_C7 ** d)
        m_irr = VARTHETA_C7 ** d
        g_fl = solve_gibbs_e_dual(7, d, float(m_floor), band="omega")
        g_irr_om = solve_gibbs_e_dual(7, d, m_irr, band="omega")
        g_irr_b1 = solve_gibbs_e_dual(7, d, m_irr, band="b1")
        g_c5_b1 = solve_gibbs_e_dual(5, d, SQRT5 ** d, band="b1")
        ref_floors[f"d{d}"] = {
            "floor_M": m_floor,
            "c7_floor_omega_dkl_nats": g_fl["dkl_dual_nats"],
            "c7_floor_omega_s0": g_fl["s0_b0_ndc"],
            "c7_floor_omega_max_q_over_cap": g_fl["max_q_over_fourier_cap"],
            "c7_irr_omega_dkl_nats": g_irr_om["dkl_dual_nats"],
            "c7_irr_omega_s0": g_irr_om["s0_b0_ndc"],
            "c7_irr_b1_dkl_nats": g_irr_b1["dkl_dual_nats"],
            "c7_irr_b1_max_q_over_cap": g_irr_b1["max_q_over_fourier_cap"],
            "c5_sqrt5_b1_dkl_nats": g_c5_b1["dkl_dual_nats"],
            "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
        }

    # Exact check of integer-M sensitivity for d=4 (108..121) and d=5 (367..401)
    # Show monotonicity of D_2*(M) on Omega as M climbs toward floor(vartheta^d)
    payload = {
        "agent": "r2_p3_w25",
        "pod": "pod3_globald",
        "task": "d=4..7 staged record-code vs integer-M 2-point & 3-point Gibbs residual check",
        "status": "numerical",
        "is_candidate": False,
        "total_runtime_seconds": round(time.monotonic() - t_start, 4),
        "staged_records": records,
        "c5_controls": controls,
        "floor_and_irrational_references": ref_floors,
    }
    print(json.dumps(payload, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
