#!/usr/bin/env python3
"""Transplant Donoho-Stark / Tao / Meshulam uncertainty principles on Z_7^d
to pairs (x, y = 1_{0,1}^d * x) with supp(x) independent and 0 <= y <= 1.

Tests all 5 staged record codes (d=4,5,6,7), exact low-d controls (d=1,2,3),
and C_5 calibration controls (d=1,2,4 nonlinear keyed-flat).
Evaluates both exact support-size bounds and approximate L2/L1/entropy/1D-line
uncertainty bounds, and tests whether any yields a certified all-7^d-coordinate
margin strictly beating (3/7)^d at d=5,6,7.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_PATH = Path(__file__).resolve().parent / "output.json"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
ALPHA_C7_K = {1: 3, 2: 10, 3: 33, 4: 108}


def load_vertices_json(rel_path: str) -> list[tuple[int, ...]]:
    data = json.loads((REPO_ROOT / rel_path).read_text(encoding="utf-8"))
    verts = [tuple(int(c) for c in v) for v in data["vertices"]]
    return verts


def load_vertices_txt(rel_path: str) -> list[tuple[int, ...]]:
    verts = []
    for line in (REPO_ROOT / rel_path).read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        verts.append(tuple(int(c) for c in line.split()))
    return verts


def make_indicator(verts: list[tuple[int, ...]], q: int, d: int) -> np.ndarray:
    arr = np.zeros((q,) * d, dtype=np.float64)
    for v in verts:
        assert len(v) == d
        arr[tuple(c % q for c in v)] = 1.0
    assert int(round(arr.sum())) == len(verts), "Duplicate vertices detected"
    return arr


def convolve_cube(x: np.ndarray, q: int, d: int, signed: bool = False) -> np.ndarray:
    """Compute (K * x)(v) = sum_{s in {0,1}^d} c_s x(v - s mod q).
    For signed=False: c_s = 1 (the 2^d-clique indicator 1_{0,1}^d).
    For signed=True:  c_s = (-1)^{sum s_j} (the DC-killing parity kernel K_-).
    """
    out = x.copy()
    for axis in range(d):
        shifted = np.roll(out, shift=1, axis=axis)
        out = (out - shifted) if signed else (out + shifted)
    return out


def build_khat_sq(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (|K_hat(chi)|^2, b_count(chi), |K_-hat(chi)|^2) on Z_q^d."""
    # For odd q, high-freq coordinate is |chi_j| == (q - 1) // 2
    hi = (q - 1) // 2
    freqs = np.arange(q, dtype=np.float64)
    cos_sq = 4.0 * np.cos(math.pi * freqs / q) ** 2
    sin_sq = 4.0 * np.sin(math.pi * freqs / q) ** 2
    is_hi = np.array([1 if min(k, q - k) == hi else 0 for k in range(q)], dtype=np.int32)

    khat_sq = np.ones((q,) * d, dtype=np.float64)
    kminus_sq = np.ones((q,) * d, dtype=np.float64)
    bcount = np.zeros((q,) * d, dtype=np.int32)
    for axis in range(d):
        shape = [1] * d
        shape[axis] = q
        khat_sq *= cos_sq.reshape(shape)
        kminus_sq *= sin_sq.reshape(shape)
        bcount += is_hi.reshape(shape)
    return khat_sq, bcount, kminus_sq


def meshulam_bound(a: int, p: int, d: int) -> float:
    """Exact Meshulam (2006) lower bound on |supp(f_hat)| for nonzero f on Z_p^d
    with |supp(f)| = a: piecewise-linear lower convex hull of {(p^k, p^{d-k})}.
    """
    assert 1 <= a <= p**d
    if a == p**d:
        return 1.0
    k = 0
    pk = 1
    while pk * p <= a:
        pk *= p
        k += 1
    # Now p^k <= a < p^{k+1}
    p_d_k = float(p ** (d - k))
    p_d_k1 = float(p ** (d - k - 1))
    return p_d_k + p_d_k1 - (p ** (d - 2 * k - 1)) * float(a)


def entropy_nats(weights: np.ndarray) -> float:
    total = float(weights.sum())
    if total <= 0.0:
        return 0.0
    p = weights[weights > 0.0] / total
    return float(-np.sum(p * np.log(p)))


def donoho_stark_eps_curve(power_flat: np.ndarray, t_size: int, n_total: int, fracs: list[float]) -> dict:
    """For sorted descending Fourier power array, compute observed tail eps vs DS lower bound."""
    total_e = float(power_flat.sum())
    sorted_p = np.sort(power_flat)[::-1]
    csum = np.cumsum(sorted_p)
    rows = []
    for alpha in fracs:
        # Pick |Omega| = floor(alpha * N / |T|) so |T||Omega|/N <= alpha
        omega = max(1, min(n_total, int(math.floor(alpha * n_total / max(1, t_size)))))
        captured = float(csum[omega - 1]) / total_e
        eps_obs = math.sqrt(max(0.0, 1.0 - captured))
        eps_ds = max(0.0, 1.0 - math.sqrt(t_size * omega / float(n_total)))
        rows.append({
            "target_TI_Omega_over_N": alpha,
            "omega_size": omega,
            "captured_energy_frac": round(captured, 8),
            "eps_obs_L2": round(eps_obs, 8),
            "eps_DS_lower_bound": round(eps_ds, 8),
            "ds_slack": round(eps_obs - eps_ds, 8),
        })
    return {"total_energy": total_e, "curve": rows}


def tao_1d_slice_stats(x: np.ndarray, h: np.ndarray, q: int, d: int, max_dirs: int = 16) -> dict:
    """Verify Tao (2005) |supp(g)| + |supp(g_hat)| >= q+1 on 1D lines a + Z_q v.
    Tests all d coordinate axes e_j plus diagonal/clique directions v in {0,1}^d \\ {0}.
    """
    dirs = []
    for j in range(d):
        v = [0] * d
        v[j] = 1
        dirs.append(tuple(v))
    # Add all-ones clique diagonal and a few structured clique directions
    if d >= 2:
        dirs.append(tuple([1] * d))
    if d >= 3:
        for k in range(2, d):
            v = [1 if j < k else 0 for j in range(d)]
            dirs.append(tuple(v))
    dirs = list(dict.fromkeys(dirs))[:max_dirs]

    # Exact coordinate-line analysis (fast, vectorized over all 7^{d-1} cosets)
    coord_results = []
    min_tao_x = q + 10
    min_tao_h = q + 10
    min_spec_x_3pt = float("inf")
    global_hole_line_frac_nonzero = 0.0

    for j in range(d):
        # Move axis j to the last axis
        xm = np.moveaxis(x, j, -1).reshape(-1, q)
        hm = np.moveaxis(h, j, -1).reshape(-1, q)
        occ_x = np.round(xm.sum(axis=1)).astype(np.int32)
        occ_h = np.round(hm.sum(axis=1)).astype(np.int32)
        assert int(occ_x.max()) <= (q - 1) // 2, f"Non-independent along axis {j}"

        # Histograms of line occupancy m_a in {0..alpha(C_q)}
        counts = {int(m): int((occ_x == m).sum()) for m in range((q - 1) // 2 + 1)}

        # Verify Tao on nonzero lines
        nz_x = occ_x > 0
        x_hat_1d = np.fft.fft(xm[nz_x], axis=1)
        supp_xhat = (np.abs(x_hat_1d) > 1e-10).sum(axis=1)
        tao_x = occ_x[nz_x] + supp_xhat
        min_tao_x = min(min_tao_x, int(tao_x.min()))
        assert int(tao_x.min()) >= q + 1, f"Tao violated on x axis {j}"

        # Check min spectral energy on 3-occupied lines (exact saturated lines)
        sat_x = occ_x == (q - 1) // 2
        if int(sat_x.sum()) > 0:
            sat_pow = np.abs(np.fft.fft(xm[sat_x], axis=1)) ** 2
            min_spec_x_3pt = min(min_spec_x_3pt, float(sat_pow.min()))

        nz_h = occ_h > 0
        h_hat_1d = np.fft.fft(hm[nz_h], axis=1)
        supp_hhat = (np.abs(h_hat_1d) > 1e-10).sum(axis=1)
        tao_h = occ_h[nz_h] + supp_hhat
        min_tao_h = min(min_tao_h, int(tao_h.min()))
        assert int(tao_h.min()) >= q + 1, f"Tao violated on h axis {j}"

        # Exact 1D-line Parseval energy of h along axis j (non-DC)
        sum_ma_sq = float(np.sum(occ_x.astype(np.float64) ** 2))
        m_tot = float(occ_x.sum())
        parseval_h_non_dc = (q ** (d - 1)) * (2.0 * q * m_tot - 4.0 * sum_ma_sq)
        bucket19_lb_h_non_dc = (q ** (d - 1)) * (2.0 * m_tot)

        coord_results.append({
            "axis": j,
            "occ_hist": counts,
            "sat_frac": round(float(sat_x.mean()), 6),
            "mean_occ": round(float(occ_x.mean()), 6),
            "mean_supp_xhat_nz": round(float(supp_xhat.mean()), 6),
            "min_tao_x": int(tao_x.min()),
            "min_tao_h": int(tao_h.min()),
            "parseval_h_nondc_over_N_M": round(parseval_h_non_dc / (q**d * m_tot), 8),
            "bucket19_lb_over_N_M": round(bucket19_lb_h_non_dc / (q**d * m_tot), 8),
        })

    # Diagonal clique-line direction v = (1, 1, ..., 1)
    # Sample/enumerate cosets by fixing coordinate 0 to 0
    diag_stats = None
    if d >= 2:
        idx0 = np.array(np.unravel_index(np.arange(q ** (d - 1)), (q,) * (d - 1))).T
        # Prepend 0 for coordinate 0
        zeros = np.zeros((q ** (d - 1), 1), dtype=np.int32)
        bases = np.concatenate([zeros, idx0], axis=1)  # shape (q^(d-1), d)
        lines_x = np.empty((q ** (d - 1), q), dtype=np.float64)
        for t in range(q):
            coords = (bases + t) % q
            lines_x[:, t] = x[tuple(coords.T)]
        occ_diag = np.round(lines_x.sum(axis=1)).astype(np.int32)
        assert int(occ_diag.max()) <= (q - 1) // 2, "Non-independent along all-1s diagonal"
        nz_d = occ_diag > 0
        if int(nz_d.sum()) > 0:
            xhat_d = np.fft.fft(lines_x[nz_d], axis=1)
            supp_d = (np.abs(xhat_d) > 1e-10).sum(axis=1)
            tao_d = occ_diag[nz_d] + supp_d
            assert int(tao_d.min()) >= q + 1
            diag_stats = {
                "direction": [1] * d,
                "occ_hist": {int(m): int((occ_diag == m).sum()) for m in range((q - 1) // 2 + 1)},
                "mean_supp_xhat_nz": round(float(supp_d.mean()), 6),
                "min_tao_x": int(tao_d.min()),
            }

    return {
        "coord_axes": coord_results,
        "all_ones_diagonal": diag_stats,
        "min_tao_x_all_axes": min_tao_x,
        "min_tao_h_all_axes": min_tao_h,
        "min_spec_pow_saturated_line": None if not math.isfinite(min_spec_x_3pt) else round(min_spec_x_3pt, 8),
    }


def analyze_code(name: str, q: int, d: int, verts: list[tuple[int, ...]]) -> dict:
    t0 = time.monotonic()
    n_total = q ** d
    m_size = len(verts)
    x = make_indicator(verts, q, d)
    y = convolve_cube(x, q, d, signed=False)
    # Exact independence verification via y = 1_{0,1}^d * x in {0, 1}
    assert float(y.min()) == 0.0 and float(y.max()) == 1.0, f"{name}: y not in [0,1]!"
    assert np.all((y == 0.0) | (y == 1.0)), f"{name}: y not Boolean!"
    y_supp = int(round(y.sum()))
    assert y_supp == (2 ** d) * m_size, f"{name}: |supp(y)| mismatch"
    h = 1.0 - y
    u_size = n_total - y_supp
    f_minus = convolve_cube(x, q, d, signed=True)
    assert int(np.count_nonzero(f_minus)) == (2 ** d) * m_size

    # Full FFTs on Z_q^d
    xhat = np.fft.fftn(x)
    yhat = np.fft.fftn(y)
    hhat = np.fft.fftn(h)
    fmhat = np.fft.fftn(f_minus)

    khat_sq, bcount, kminus_sq = build_khat_sq(q, d)

    # Verify exact convolution theorem
    conv_err = float(np.max(np.abs(np.abs(yhat) ** 2 - khat_sq * np.abs(xhat) ** 2)))
    assert conv_err < 1e-6 * (n_total * m_size), f"{name}: conv_err={conv_err}"
    fm_err = float(np.max(np.abs(np.abs(fmhat) ** 2 - kminus_sq * np.abs(xhat) ** 2)))
    assert fm_err < 1e-6 * (n_total * m_size), f"{name}: fm_err={fm_err}"

    # Verify exact Parseval on x, y, h, f_minus
    px = np.abs(xhat) ** 2
    py = np.abs(yhat) ** 2
    ph = np.abs(hhat) ** 2
    pfm = np.abs(fmhat) ** 2
    assert abs(float(px.sum()) - n_total * m_size) < 1e-5 * n_total * m_size
    assert abs(float(ph.sum()) - n_total * u_size) < 1e-5 * n_total * max(1, u_size)
    assert abs(float(pfm.sum()) - n_total * (2 ** d) * m_size) < 1e-5 * n_total * (2 ** d) * m_size

    # Exact Fourier supports (tol = 1e-9 relative to sqrt(M))
    tol = 1e-9 * max(1.0, math.sqrt(m_size))
    sx_hat = int((np.abs(xhat) > tol).sum())
    sy_hat = int((np.abs(yhat) > tol).sum())
    sh_hat = int((np.abs(hhat) > tol).sum())
    sfm_hat = int((np.abs(fmhat) > tol).sum())

    # Exact Donoho-Stark products |supp(f)| * |supp(f_hat)| / N >= 1
    ds_x = (m_size * sx_hat) / float(n_total)
    ds_y = (y_supp * sy_hat) / float(n_total)
    ds_h = (u_size * sh_hat) / float(n_total) if u_size > 0 else None
    ds_fm = (y_supp * sfm_hat) / float(n_total)

    # Exact Meshulam bounds on Z_q^d
    mesh_x_lb = meshulam_bound(m_size, q, d)
    mesh_y_lb = meshulam_bound(y_supp, q, d)
    mesh_h_lb = meshulam_bound(u_size, q, d) if u_size > 0 else None

    # Exact L1-Linf Donoho-Stark: ||f_hat||_1 >= N (when |f| in {0,1} and f != 0)
    xhat_l1 = float(np.abs(xhat).sum())
    hhat_l1 = float(np.abs(hhat).sum())
    fmhat_l1 = float(np.abs(fmhat).sum())
    # Note: for x, DC = M, so sum_{chi != 0} |xhat| >= N - M.
    l1_x_ratio = (xhat_l1 - m_size) / float(n_total - m_size)
    l1_h_ratio = (hhat_l1 - u_size) / float(n_total - u_size) if (0 < u_size < n_total) else None

    # Exact Hausdorff-Young / Rényi gap at p = 4/3 (p' = 4) and p = 3/2 (p' = 3)
    hy_stats = {}
    for p in (1.25, 1.5, 1.75):
        pp = p / (p - 1.0)
        # ||f_hat||_{p'} <= N^{1/p'} ||f||_p = N^{1/p'} |supp(f)|^{1/p}
        bound_x = (n_total ** (1.0 / pp)) * (m_size ** (1.0 / p))
        obs_x = float(np.sum(np.abs(xhat) ** pp) ** (1.0 / pp))
        bound_h = (n_total ** (1.0 / pp)) * (u_size ** (1.0 / p))
        obs_h = float(np.sum(np.abs(hhat) ** pp) ** (1.0 / pp))
        bound_fm = (n_total ** (1.0 / pp)) * (y_supp ** (1.0 / p))
        obs_fm = float(np.sum(np.abs(fmhat) ** pp) ** (1.0 / pp))
        hy_stats[f"p={p}"] = {
            "x_obs_over_HY": round(obs_x / bound_x, 8),
            "h_obs_over_HY": round(obs_h / bound_h, 8),
            "fminus_obs_over_HY": round(obs_fm / bound_fm, 8),
        }

    # Exact Shannon entropy uncertainty: H(|f|^2) + H(|f_hat|^2) >= d log q
    log_n = d * math.log(q)
    Hx = math.log(m_size)  # uniform on I
    H_xhat = entropy_nats(px)
    Hh = math.log(u_size) if u_size > 0 else 0.0
    H_hhat = entropy_nats(ph)
    Hfm = math.log(y_supp)
    H_fmhat = entropy_nats(pfm)

    # Non-DC Bohr shell breakdown (b = 0, 1, 2, >=3) for x, y/h, and f_minus
    is_nondc = np.ones((q,) * d, dtype=bool)
    is_nondc[(0,) * d] = False
    px_nd = float(px[is_nondc].sum())
    ph_nd = float(ph[is_nondc].sum())
    pfm_nd = float(pfm.sum())  # f_minus has zero DC identically

    bohr_shells = {}
    for label, mask in [
        ("b0_nondc", (bcount == 0) & is_nondc),
        ("b1", bcount == 1),
        ("b2", bcount == 2),
        ("b_ge_3", bcount >= 3),
        ("B_ge_1", bcount >= 1),
    ]:
        bohr_shells[label] = {
            "count": int(mask.sum()),
            "x_nondc_share": round(float(px[mask].sum()) / px_nd, 8),
            "h_nondc_share": round(float(ph[mask].sum()) / ph_nd, 8),
            "fminus_share": round(float(pfm[mask].sum()) / pfm_nd, 8),
        }

    # Non-DC spectral peak (coherence) vs random baseline
    # For independent set I of size M, E[|xhat(chi)|^2 / M] = 1 - M/N ~ 1
    max_xhat_norm = float(np.sqrt(px[is_nondc].max()) / m_size)
    max_hhat_norm = float(np.sqrt(ph[is_nondc].max()) / max(1, u_size))
    max_fmhat_norm = float(np.sqrt(pfm.max()) / y_supp)

    # Exact Donoho-Stark L2 concentration curves (non-DC? Standard DS includes DC)
    fracs = [0.01, 0.05, 0.1, 0.25, 0.5, 0.8]
    ds_curve_x = donoho_stark_eps_curve(px.ravel(), m_size, n_total, fracs)
    ds_curve_h = donoho_stark_eps_curve(ph.ravel(), u_size, n_total, fracs)

    # Exact Donoho-Stark L2 bound on B_0 (size 5^d on Z_7^d) for x and h
    b0_mask = bcount == 0
    b0_size = int(b0_mask.sum())
    b0_x_frac = float(px[b0_mask].sum()) / float(px.sum())
    b0_h_frac = float(ph[b0_mask].sum()) / float(ph.sum())
    # DS gives: if x is eps-conc on B_0, |I|*|B_0| >= N*(1-eps)^2 => eps >= 1 - sqrt(|I|*|B_0|/N)
    b0_x_eps_obs = math.sqrt(max(0.0, 1.0 - b0_x_frac))
    b0_x_eps_ds = max(0.0, 1.0 - math.sqrt(m_size * b0_size / float(n_total)))
    b0_h_eps_obs = math.sqrt(max(0.0, 1.0 - b0_h_frac))
    b0_h_eps_ds = max(0.0, 1.0 - math.sqrt(u_size * b0_size / float(n_total)))

    # Exact Tao 1D-line uncertainty stats (on coordinate lines + all-1s diagonal)
    tao_stats = tao_1d_slice_stats(x, h, q, d)

    # Exact hole-count / Bucket 19 comparison
    covered_frac = y_supp / float(n_total)
    hole_frac = u_size / float(n_total)
    # Exact random-set variance ratio on B_0 (non-DC)
    # For uniform random support of size M, expected share of non-DC energy in B_0 is (|B_0|-1)/(N-1)
    b0_rand_share = (b0_size - 1.0) / float(n_total - 1)
    x_b0_nondc_share = bohr_shells["b0_nondc"]["x_nondc_share"]
    h_b0_nondc_share = bohr_shells["b0_nondc"]["h_nondc_share"]

    # Check the key Bucket 20 / exp121 identity:
    # (1/N) sum_{chi != 0} (2^d - |K_hat|^2) |x_hat|^2 = 0 for independent set?
    # NO: sum_v y_v^2 = 2^d sum_v x_v^2 => (1/N) sum_chi (|K_hat|^2 - 2^d) |x_hat|^2 = 0
    # So (1/N) sum_{chi != 0} (2^d - |K_hat|^2) |x_hat|^2 = (4^d - 2^d) M^2 / N
    lhs_id = float(np.sum((2.0**d - khat_sq[is_nondc]) * px[is_nondc])) / float(n_total)
    rhs_id = (4.0**d - 2.0**d) * (m_size**2) / float(n_total)
    id_err = abs(lhs_id - rhs_id) / max(1.0, abs(rhs_id))
    assert id_err < 1e-8, f"{name}: Plancherel pair identity error {id_err}"

    # Decompose lhs_id into B_0 (non-DC) vs B_{>=1}!
    b0_nd_mask = (bcount == 0) & is_nondc
    bge1_mask = bcount >= 1
    contrib_b0 = float(np.sum((2.0**d - khat_sq[b0_nd_mask]) * px[b0_nd_mask])) / float(n_total)
    contrib_bge1 = float(np.sum((2.0**d - khat_sq[bge1_mask]) * px[bge1_mask])) / float(n_total)

    # Check sign of min(2^d - |K_hat|^2) on B_{>=1} (exp121 sign flip at d=5!)
    min_weight_bge1 = float(np.min(2.0**d - khat_sq[bge1_mask]))
    max_weight_b0_nd = float(np.max(2.0**d - khat_sq[b0_nd_mask])) if int(b0_nd_mask.sum()) > 0 else 0.0

    # Key theoretical test: certified Donoho-Stark / Meshulam upper bound on |I|
    # Wait: DS gives |I| >= N / |supp(xhat)| (LOWER bound on |I| given |supp(xhat)|),
    # and for ANY subset Omega with eps-concentration, |I| >= N(1-eps)^2 / |Omega|.
    # What about UPPER bound on |I| from 0 <= y <= 1 + B_0 = 0?
    # From (1/N) sum_{B_>=1} (2^d - |K_hat|^2) |xhat|^2 = (4^d - 2^d) M^2 / N,
    # when min_weight_bge1 >= 0 (d<=4) it gives a lower bound on sum_{B_>=1} |xhat|^2;
    # when min_weight_bge1 < 0 (d>=5) it fails to keep positivity!
    elapsed = time.monotonic() - t0
    return {
        "name": name,
        "q": q,
        "d": d,
        "N": n_total,
        "M": m_size,
        "M_pow_1_over_d": round(m_size ** (1.0 / d), 8),
        "y_supp_2dM": y_supp,
        "u_size_holes": u_size,
        "covered_frac_2dM_over_N": round(covered_frac, 8),
        "hole_frac_U_over_N": round(hole_frac, 8),
        "baseline_3_over_7_pow_d": round((3.0 / 7.0) ** d, 10) if q == 7 else None,
        "exact_pair_verified": True,
        "exact_supports": {
            "supp_xhat": sx_hat,
            "supp_yhat": sy_hat,
            "supp_hhat": sh_hat,
            "supp_fminus_hat": sfm_hat,
            "x_eq_y_eq_h_nondc": (sx_hat == sy_hat == sh_hat),
        },
        "donoho_stark_exact": {
            "x_prod_over_N": round(ds_x, 6),
            "y_prod_over_N": round(ds_y, 6),
            "h_prod_over_N": None if ds_h is None else round(ds_h, 6),
            "fminus_prod_over_N": round(ds_fm, 6),
            "L1_x_excess_ratio": round(l1_x_ratio, 6),
            "L1_h_excess_ratio": None if l1_h_ratio is None else round(l1_h_ratio, 6),
        },
        "meshulam_exact": {
            "x_lb": round(mesh_x_lb, 4),
            "x_obs_over_lb": round(sx_hat / mesh_x_lb, 6),
            "y_lb": round(mesh_y_lb, 4),
            "y_obs_over_lb": round(sy_hat / mesh_y_lb, 6),
            "h_lb": None if mesh_h_lb is None else round(mesh_h_lb, 4),
            "h_obs_over_lb": None if mesh_h_lb is None else round(sh_hat / mesh_h_lb, 6),
        },
        "bohr_shells": bohr_shells,
        "b0_concentration_vs_DS": {
            "b0_size": b0_size,
            "b0_rand_nondc_share": round(b0_rand_share, 8),
            "x_b0_nondc_share": x_b0_nondc_share,
            "x_b0_over_rand": round(x_b0_nondc_share / b0_rand_share, 6),
            "h_b0_nondc_share": h_b0_nondc_share,
            "h_b0_over_rand": round(h_b0_nondc_share / b0_rand_share, 6),
            "x_eps_outside_b0_obs": round(b0_x_eps_obs, 8),
            "x_eps_outside_b0_DS_lb": round(b0_x_eps_ds, 8),
            "h_eps_outside_b0_obs": round(b0_h_eps_obs, 8),
            "h_eps_outside_b0_DS_lb": round(b0_h_eps_ds, 8),
        },
        "peak_coherence": {
            "max_abs_xhat_over_M": round(max_xhat_norm, 8),
            "max_abs_hhat_over_U": round(max_hhat_norm, 8),
            "max_abs_fmhat_over_2dM": round(max_fmhat_norm, 8),
        },
        "entropy_uncertainty": {
            "d_log_q": round(log_n, 8),
            "x_sum": round(Hx + H_xhat, 8),
            "x_excess_nats": round(Hx + H_xhat - log_n, 8),
            "h_sum": round(Hh + H_hhat, 8),
            "h_excess_nats": round(Hh + H_hhat - log_n, 8),
            "fminus_sum": round(Hfm + H_fmhat, 8),
            "fminus_excess_nats": round(Hfm + H_fmhat - log_n, 8),
        },
        "hausdorff_young": hy_stats,
        "ds_eps_curve_x": ds_curve_x["curve"],
        "ds_eps_curve_h": ds_curve_h["curve"],
        "tao_1d_lines": tao_stats,
        "pair_plancherel_identity": {
            "rhs_4d_minus_2d_M2_over_N": round(rhs_id, 6),
            "contrib_b0_nondc_frac": round(contrib_b0 / rhs_id, 8),
            "contrib_bge1_frac": round(contrib_bge1 / rhs_id, 8),
            "min_weight_2d_minus_Khat2_on_Bge1": round(min_weight_bge1, 6),
            "max_weight_2d_minus_Khat2_on_B0nd": round(max_weight_b0_nd, 6),
            "bge1_weight_nonneg": (min_weight_bge1 >= -1e-12),
        },
        "runtime_seconds": round(elapsed, 4),
    }


def main() -> int:
    # Calibration controls: C5^1, C5^2, C5^4 (nonlinear keyed-flat)
    c5_1 = [(0,), (2,)]
    c5_2 = [(t, (2 * t) % 5) for t in range(5)]
    c5_4 = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]

    # Exact optimal C7^1 (M=3)
    c7_1 = [(0,), (2,), (4,)]
    def find_c7_2() -> list[tuple[int, int]]:
        # Exact optimal alpha(C_7^2) = 10 using simple exact backtracking on symmetry-broken seed (0,0)
        pts = [(i, j) for i in range(7) for j in range(7)]
        def adj(a: tuple[int, int], b: tuple[int, int]) -> bool:
            if a == b:
                return True
            d0 = min((a[0] - b[0]) % 7, (b[0] - a[0]) % 7)
            d1 = min((a[1] - b[1]) % 7, (b[1] - a[1]) % 7)
            return d0 <= 1 and d1 <= 1
        compat = [sum(1 << j for j in range(49) if not adj(pts[i], pts[j])) for i in range(49)]
        best: list[int] = []
        def dfs(chosen: list[int], mask: int) -> bool:
            if len(chosen) == 10:
                best.extend(chosen)
                return True
            rem = mask.bit_count()
            if len(chosen) + rem < 10:
                return False
            while mask:
                lsb = mask & -mask
                v = lsb.bit_length() - 1
                mask ^= lsb
                if dfs(chosen + [v], mask & compat[v]):
                    return True
            return False
        assert dfs([0], compat[0])
        return [pts[i] for i in best]

    c7_2 = find_c7_2()

    # Load all 5 staged record codes
    d4_108 = load_vertices_json("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json")
    d5_367 = load_vertices_json("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json")
    d6_1109 = load_vertices_txt("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")
    d7_3670 = load_vertices_txt("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")
    d7_3686 = load_vertices_txt("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")

    datasets = [
        ("C5_d1_M2", 5, 1, c5_1),
        ("C5_d2_M5", 5, 2, c5_2),
        ("C5_d4_keyed_flat_M25", 5, 4, c5_4),
        ("C7_d1_M3", 7, 1, c7_1),
        ("C7_d2_M10", 7, 2, c7_2),
        ("C7_d4_M108", 7, 4, d4_108),
        ("C7_d5_M367", 7, 5, d5_367),
        ("C7_d6_M1109", 7, 6, d6_1109),
        ("C7_d7_M3670", 7, 7, d7_3670),
        ("C7_d7_M3686", 7, 7, d7_3686),
    ]

    results = []
    for name, q, d, verts in datasets:
        res = analyze_code(name, q, d, verts)
        results.append(res)

    # Also test the theoretical all-7^d-coordinate bound comparison:
    # For any x in [0,1]^{7^d} with supp(x) independent and y = 1_{0,1}^d * x in [0,1],
    # compare:
    # (a) Bucket 19 (1D line parity hole counting): |U|/7^d >= 1/7 => M <= 3*(7/2)^{d-1}, rate 3.5
    # (b) Bucket 17 (single-mode Bohr): single hyperplane loses at most constant factor >= 1/7
    # (c) Exact Donoho-Stark / Meshulam on (x, y, h, K_- * x): what is the exact scaling of DS slack & hole fraction?
    # (d) Exact 2^d-clique Plancherel identity weight sign flip at d=5
    scaling_summary = []
    for r in results:
        if r["q"] != 7:
            continue
        d = r["d"]
        b37 = (3.0 / 7.0) ** d
        scaling_summary.append({
            "name": r["name"],
            "d": d,
            "M": r["M"],
            "M_1_over_d": r["M_pow_1_over_d"],
            "baseline_3_7_d": round(b37, 10),
            "hole_frac_U_over_N": r["hole_frac_U_over_N"],
            "covered_frac_2dM_over_N": r["covered_frac_2dM_over_N"],
            "x_b0_nondc_share": r["b0_concentration_vs_DS"]["x_b0_nondc_share"],
            "h_b0_nondc_share": r["b0_concentration_vs_DS"]["h_b0_nondc_share"],
            "x_b0_over_rand": r["b0_concentration_vs_DS"]["x_b0_over_rand"],
            "h_b0_over_rand": r["b0_concentration_vs_DS"]["h_b0_over_rand"],
            "x_entropy_excess": r["entropy_uncertainty"]["x_excess_nats"],
            "h_entropy_excess": r["entropy_uncertainty"]["h_excess_nats"],
            "fminus_entropy_excess": r["entropy_uncertainty"]["fminus_excess_nats"],
            "bge1_weight_nonneg": r["pair_plancherel_identity"]["bge1_weight_nonneg"],
            "contrib_b0_nondc_frac": r["pair_plancherel_identity"]["contrib_b0_nondc_frac"],
            "contrib_bge1_frac": r["pair_plancherel_identity"]["contrib_bge1_frac"],
            "min_tao_x": r["tao_1d_lines"]["min_tao_x_all_axes"],
            "min_tao_h": r["tao_1d_lines"]["min_tao_h_all_axes"],
            "x_hy_p15": r["hausdorff_young"]["p=1.5"]["x_obs_over_HY"],
            "fminus_hy_p15": r["hausdorff_young"]["p=1.5"]["fminus_obs_over_HY"],
            "L1_x_excess": r["donoho_stark_exact"]["L1_x_excess_ratio"],
            "L1_h_excess": r["donoho_stark_exact"]["L1_h_excess_ratio"],
        })

    # Verify exact theoretical asymptotic values for random/vartheta sets
    k_flip_table = []
    for d in range(1, 8):
        min_w = (2.0 ** d) * (1.0 - (2.0 ** (d - 1)) * 0.5 * (4.0 * math.cos(3.0 * math.pi / 7.0) ** 2))
        # Exact: 2^d - max_{b>=1} |K_hat|^2 = 2^d - 4^{d-1} * 4*cos^2(3pi/7)
        min_w_exact = (2.0 ** d) - (4.0 ** (d - 1)) * (4.0 * math.cos(3.0 * math.pi / 7.0) ** 2)
        k_flip_table.append({
            "d": d,
            "two_pow_d": 2 ** d,
            "max_Khat_sq_on_Bge1": round((4.0 ** (d - 1)) * (4.0 * math.cos(3.0 * math.pi / 7.0) ** 2), 6),
            "min_2d_minus_Khat_sq_on_Bge1": round(min_w_exact, 6),
            "positive": (min_w_exact > 0),
        })

    # Verify exact Donoho-Stark / Meshulam asymptotic lower bounds at M = theta^d
    ds_vartheta_table = []
    for d in range(1, 8):
        N = 7 ** d
        M_th = THETA_C7 ** d
        cov = (2.0 * THETA_C7 / 7.0) ** d
        u_th = N * (1.0 - cov)
        b0 = 5 ** d
        bge1 = N - b0
        # Exact Donoho-Stark on x with supp(xhat) subset {0} U B_{>=1}:
        # |I| * (1 + |B_{>=1}|) >= N => |I| >= N / (1 + 7^d - 5^d) ~ 1 + (5/7)^d (lower bound, trivial)
        # Exact Donoho-Stark on h = 1 - y with supp(hhat) subset {0} U B_{>=1}:
        # |U| >= N / (1 + 7^d - 5^d) ~ 1 + (5/7)^d
        # Exact L2 DS bound for B_0 concentration of x and h:
        eps_x_b0_lb = max(0.0, 1.0 - math.sqrt(M_th * b0 / N))
        eps_h_b0_lb = max(0.0, 1.0 - math.sqrt(u_th * b0 / N))
        # Note: for x in P_d(theta), ACTUAL eps_x_b0 = sqrt(1 - M_th / N), since ALL non-DC energy is in B_{>=1}!
        eps_x_b0_exact = math.sqrt(1.0 - M_th / N)
        # Exact DS lower bound on |supp(xhat)| and |supp(hhat)| at M = theta^d:
        ds_xhat_lb = N / M_th
        mesh_xhat_lb = meshulam_bound(int(math.ceil(M_th)), 7, d)
        ds_hhat_lb = N / u_th
        mesh_hhat_lb = meshulam_bound(int(math.ceil(u_th)), 7, d)
        ds_vartheta_table.append({
            "d": d,
            "baseline_3_7_d": round((3.0 / 7.0) ** d, 10),
            "theta_d": round(M_th, 4),
            "covered_2theta_7_d": round(cov, 8),
            "hole_frac_1_minus_cov": round(1.0 - cov, 8),
            "b0_frac_5_7_d": round((5.0 / 7.0) ** d, 8),
            "ds_xhat_lb_over_bge1": round(ds_xhat_lb / (bge1 + 1), 8),
            "mesh_xhat_lb_over_bge1": round(mesh_xhat_lb / (bge1 + 1), 8),
            "ds_hhat_lb_over_bge1": round(ds_hhat_lb / (bge1 + 1), 8),
            "mesh_hhat_lb_over_bge1": round(mesh_hhat_lb / (bge1 + 1), 8),
            "ds_eps_x_outside_b0_lb": round(eps_x_b0_lb, 8),
            "actual_eps_x_outside_b0_on_Pd": round(eps_x_b0_exact, 8),
            "ds_eps_h_outside_b0_lb": round(eps_h_b0_lb, 8),
        })

    # Verify the exact upper-bound impossibility of uncoupled DS / Tao / Meshulam on (x, y)
    # Construct a SYNTHETIC non-independent pair? Wait: check the B_0-avoiding H = (1,2,3)^perp
    # subspace x = c * 1_H (exp119): satisfies B_0 = 0 and DS/Meshulam/Tao are TIGHT on H!
    # Check exact DS/Meshulam on H = {(x1,x2,x3) : x1+2x2+3x3 = 0 mod 7} at d=3!
    h_sub_verts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]
    xh = make_indicator(h_sub_verts, 7, 3)
    xh_hat = np.fft.fftn(xh)
    h_supp_hat = int((np.abs(xh_hat) > 1e-9).sum())
    # Verify H is B_0-avoiding!
    _, bcount3, _ = build_khat_sq(7, 3)
    b0_nondc_h_energy = float(np.sum(np.abs(xh_hat[(bcount3 == 0) & (np.abs(xh_hat) > 0)]) ** 2)) - float(abs(xh_hat[0, 0, 0]) ** 2)
    yh = convolve_cube(xh, 7, 3)
    subspace_control = {
        "name": "H=(1,2,3)^perp in Z_7^3 (non-independent, B_0=0)",
        "M_size": len(h_sub_verts),
        "supp_xhat": h_supp_hat,
        "ds_prod_over_N": round(len(h_sub_verts) * h_supp_hat / (7.0 ** 3), 8),
        "meshulam_lb": round(meshulam_bound(len(h_sub_verts), 7, 3), 6),
        "b0_nondc_energy": round(b0_nondc_h_energy, 10),
        "max_y_unscaled": round(float(yh.max()), 6),
        "max_y_at_theta3_sum": round(float(yh.max() * (THETA_C7 ** 3) / len(h_sub_verts)), 6),
        "y_at_theta3_violates_1": (float(yh.max() * (THETA_C7 ** 3) / len(h_sub_verts)) > 1.0),
    }

    payload = {
        "meta": {
            "agent": "p3_w09",
            "pod": "pod3_globald",
            "title": "Global 2^d-clique-packing vs Donoho-Stark / Tao / Meshulam uncertainty on Z_7^d",
            "theta_C7": THETA_C7,
        },
        "datasets": results,
        "scaling_summary_C7": scaling_summary,
        "pair_plancherel_sign_flip_table": k_flip_table,
        "ds_meshulam_at_vartheta_d": ds_vartheta_table,
        "b0_avoiding_subspace_control": subspace_control,
    }

    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH}")
    print("\n=== C7 SCALING SUMMARY ===")
    for s in scaling_summary:
        print(
            f"d={s['d']} {s['name']:14s} M={s['M']:4d} M^(1/d)={s['M_1_over_d']:.5f} "
            f"| U/N={s['hole_frac_U_over_N']:.5f} vs (3/7)^d={s['baseline_3_7_d']:.6f} "
            f"| x_B0/rand={s['x_b0_over_rand']:.3f} h_B0/rand={s['h_b0_over_rand']:.3f} "
            f"| H_exc(x,h,f-)={s['x_entropy_excess']:.3f},{s['h_entropy_excess']:.3f},{s['fminus_entropy_excess']:.3f} "
            f"| Bge1_pos={s['bge1_weight_nonneg']} Tao(x,h)=({s['min_tao_x']},{s['min_tao_h']})"
        )
    print("\n=== SUBSPACE CONTROL ===")
    print(json.dumps(subspace_control, indent=2))
    print("\n=== B>=1 WEIGHT SIGN FLIP ===")
    for row in k_flip_table:
        print(row)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
