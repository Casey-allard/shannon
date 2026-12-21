#!/usr/bin/env python3
"""Exact 4D-7D FFT shell profiles, heavy-mode F_7-rank (Bohr rank),
and coset concentration for all five staged C_7^{box d} record codes:
  - d=4, M=108  (witness_REPAIRED_d4_108_from107_108v.json)
  - d=5, M=367  (witness_W55555_M367v.json)
  - d=6, M=1109 (witness_wa_d6_func_1109.txt)
  - d=7, M=3670 (witness_wa_c2_d7_func_from3670.txt)
  - d=7, M=3686 (witness_wa_c2_d7_from3686.txt)

Also computes identical exact FFT profiles on self-contained calibration
controls (C_5^1, C_5^2, nonlinear keyed-flat C_5^4, C_7^1, C_7^2).

CPU-only, exact integer zero-conflict verification prior to every FFT.
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from typing import Any

import numpy as np

# Locate repository root (6 levels up from .../runs/round1/pod3_globald/p3_w16/script.py)
SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]

# Make calibration_suite importable without generating bytecode
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cal  # noqa: E402

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THREE_CONSEC_UNIFORM_AMP_C7 = (1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0)) / 3.0

RECORD_SPECS: list[dict[str, Any]] = [
    {
        "id": "d4_108",
        "d": 4,
        "expected_M": 108,
        "format": "json",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    },
    {
        "id": "d5_367",
        "d": 5,
        "expected_M": 367,
        "format": "json",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    },
    {
        "id": "d6_1109",
        "d": 6,
        "expected_M": 1109,
        "format": "txt",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    },
    {
        "id": "d7_3670",
        "d": 7,
        "expected_M": 3670,
        "format": "txt",
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
    },
    {
        "id": "d7_3686",
        "d": 7,
        "expected_M": 3686,
        "format": "txt",
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
    },
]

# Precompute F_7 multiplicative inverses for exact mod-7 linear algebra
INV_MOD_7 = [0, 1, 4, 5, 2, 3, 6]


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_witness(spec: dict[str, Any]) -> tuple[np.ndarray, dict[str, Any]]:
    path = REPO_ROOT / spec["rel_path"]
    if not path.is_file():
        raise FileNotFoundError(f"Missing witness file: {path}")
    file_hash = sha256_file(path)
    if spec["format"] == "json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        pts = np.asarray(obj["vertices"], dtype=np.int64)
        extra_meta = {
            k: obj[k]
            for k in ("d", "size", "name", "pure_function_graph")
            if k in obj
        }
    elif spec["format"] == "txt":
        rows: list[list[int]] = []
        with path.open("r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                rows.append([int(tok) for tok in s.split()])
        pts = np.asarray(rows, dtype=np.int64)
        extra_meta = {}
    else:
        raise ValueError(f"Unknown format: {spec['format']}")

    if pts.ndim != 2:
        raise ValueError(f"{spec['id']}: expected 2D array, got shape {pts.shape}")
    if pts.shape != (spec["expected_M"], spec["d"]):
        raise ValueError(
            f"{spec['id']}: expected shape ({spec['expected_M']}, {spec['d']}), got {pts.shape}"
        )
    if np.any(pts < 0) or np.any(pts >= 7):
        raise ValueError(f"{spec['id']}: coordinates out of [0, 6] range")

    meta = {
        "id": spec["id"],
        "rel_path": spec["rel_path"],
        "sha256": file_hash,
        "extra_meta": extra_meta,
    }
    return pts, meta


def box_convolve_exact_int(grid_int: np.ndarray) -> np.ndarray:
    """Exact integer convolution S = 1_{{0,1}^d} * grid_int via cyclic rolls."""
    S = grid_int.copy()
    for ax in range(S.ndim):
        S = S + np.roll(S, 1, axis=ax)
    return S


def verify_zero_conflict_exact(pts: np.ndarray, q: int) -> dict[str, Any]:
    """Dual independent exact integer zero-conflict verification in C_q^{box d}:
    (1) Exact uniqueness check via Python set of tuples.
    (2) Exact integer box-convolution max(1_{{0,1}^d} * 1_I) <= 1 (exact iff independent).
    (3) Direct chunked pairwise cyclic-distance check across all M*(M-1)/2 pairs.
    """
    M, d = pts.shape
    pts_int = np.asarray(pts, dtype=np.int64)
    if np.any(pts_int < 0) or np.any(pts_int >= q):
        raise ValueError(f"Vertices outside 0..{q - 1}")

    uniq = {tuple(int(x) for x in row) for row in pts_int}
    if len(uniq) != M:
        raise AssertionError(f"Duplicate vertices detected: {len(uniq)} unique vs {M} total")

    # Method 1: Exact integer box convolution
    grid_int = np.zeros((q,) * d, dtype=np.int32)
    grid_int[tuple(pts_int[:, j] for j in range(d))] = 1
    S = box_convolve_exact_int(grid_int)
    max_box_sum = int(S.max())
    box_conflicts_sites = int(np.sum(S >= 2))
    total_box_mass = int(S.sum())
    assert total_box_mass == (2**d) * M, f"Box mass mismatch: {total_box_mass} vs {(2**d)*M}"
    assert max_box_sum == 1 and box_conflicts_sites == 0, (
        f"Box-convolution conflict! max_box_sum={max_box_sum}, sites={box_conflicts_sites}"
    )

    # Method 2: Direct exact pairwise check (chunked to keep memory tiny)
    pairwise_conflicts = 0
    chunk = 256
    for i0 in range(0, M, chunk):
        i1 = min(i0 + chunk, M)
        A = pts_int[i0:i1, None, :]  # (c, 1, d)
        B = pts_int[None, i0:M, :]  # (1, m, d)
        diff = (A - B) % q
        cdist = np.minimum(diff, q - diff)
        adj = np.all(cdist <= 1, axis=2)
        # Mask out diagonal and lower triangle inside the i0:i1 block
        for local_i in range(i1 - i0):
            adj[local_i, : local_i + 1] = False
        pairwise_conflicts += int(adj.sum())

    assert pairwise_conflicts == 0, f"Pairwise check found {pairwise_conflicts} conflicts!"

    return {
        "verified_independent": True,
        "q": int(q),
        "d": int(d),
        "M": int(M),
        "unique_count": len(uniq),
        "box_conv_max": max_box_sum,
        "box_conv_conflict_sites": box_conflicts_sites,
        "box_conv_total_mass": total_box_mass,
        "pairwise_pairs_checked": int(M * (M - 1) // 2),
        "pairwise_conflicts": pairwise_conflicts,
    }


def f7_rank_and_basis(rows: list[tuple[int, ...]] | np.ndarray, d: int) -> tuple[int, list[int]]:
    """Exact Gaussian elimination over F_7.
    Returns (rank, pivot_row_indices) keeping the earliest independent rows.
    """
    basis_rows: list[list[int]] = []
    basis_pivots: list[int] = []
    selected_indices: list[int] = []

    for idx, r_in in enumerate(rows):
        vec = [int(x) % 7 for x in r_in]
        for bvec, pcol in zip(basis_rows, basis_pivots):
            factor = vec[pcol]
            if factor != 0:
                for j in range(pcol, d):
                    vec[j] = (vec[j] - factor * bvec[j]) % 7
        # Find first nonzero entry
        pcol = -1
        for j in range(d):
            if vec[j] != 0:
                pcol = j
                break
        if pcol != -1:
            inv = INV_MOD_7[vec[pcol]]
            norm_vec = [(x * inv) % 7 for x in vec]
            basis_rows.append(norm_vec)
            basis_pivots.append(pcol)
            selected_indices.append(idx)
            if len(basis_rows) == d:
                break

    return len(basis_rows), selected_indices


def f7_det(matrix: list[list[int]]) -> int:
    """Exact determinant mod 7 of a d x d matrix."""
    d = len(matrix)
    mat = [[int(x) % 7 for x in row] for row in matrix]
    det = 1
    for col in range(d):
        pivot = -1
        for r in range(col, d):
            if mat[r][col] != 0:
                pivot = r
                break
        if pivot == -1:
            return 0
        if pivot != col:
            mat[col], mat[pivot] = mat[pivot], mat[col]
            det = (-det) % 7
        pval = mat[col][col]
        det = (det * pval) % 7
        inv = INV_MOD_7[pval]
        for r in range(col + 1, d):
            if mat[r][col] != 0:
                factor = (mat[r][col] * inv) % 7
                for c in range(col, d):
                    mat[r][c] = (mat[r][c] - factor * mat[col][c]) % 7
    return det


def canonical_line_rep(chi: tuple[int, ...], q: int) -> tuple[int, ...]:
    """Canonical representative of the conjugate pair {chi, -chi mod q}."""
    neg = tuple((-c) % q for c in chi)
    return chi if chi <= neg else neg


def idx_to_tuple(flat_idx: int, q: int, d: int) -> tuple[int, ...]:
    """Convert row-major flat index in (q,)*d to coordinate tuple."""
    coords = [0] * d
    rem = int(flat_idx)
    for j in range(d - 1, -1, -1):
        coords[j] = rem % q
        rem //= q
    return tuple(coords)


def coset_profile_for_mode(pts: np.ndarray, chi: tuple[int, ...], q: int) -> dict[str, Any]:
    """Exact coset histogram and consecutive-coset concentration for character chi."""
    M = pts.shape[0]
    chi_arr = np.asarray(chi, dtype=np.int64)
    vals = (pts @ chi_arr) % q
    counts = np.bincount(vals, minlength=q)
    assert int(counts.sum()) == M

    max_1 = int(counts.max())
    max_2_consec = max(int(counts[s] + counts[(s + 1) % q]) for s in range(q))
    max_3_consec_c1 = max(
        int(counts[s] + counts[(s + 1) % q] + counts[(s + 2) % q]) for s in range(q)
    )
    max_3_any = int(np.sort(counts)[-3:].sum())

    # Maximize 3 consecutive cosets over all nonzero multipliers c in {1, ..., (q-1)//2}
    best_3_consec = -1
    best_c = 1
    best_start = 0
    best_scaled_counts: list[int] = []
    for c in range(1, (q - 1) // 2 + 1):
        sc = np.zeros(q, dtype=np.int64)
        for a in range(q):
            sc[(c * a) % q] = counts[a]
        for s in range(q):
            mass = int(sc[s] + sc[(s + 1) % q] + sc[(s + 2) % q])
            if mass > best_3_consec:
                best_3_consec = mass
                best_c = c
                best_start = s
                best_scaled_counts = [int(x) for x in sc]

    # Exact Fourier amplitude of 1_I at chi
    angles = (-2.0 * math.pi / q) * vals
    z = complex(float(np.cos(angles).sum()), float(np.sin(angles).sum())) / M

    return {
        "chi": [int(x) for x in chi],
        "abs_xhat": abs(z),
        "phase_rad": math.atan2(z.imag, z.real),
        "counts_mod_q": [int(x) for x in counts],
        "max_1_coset": max_1,
        "max_1_coset_frac": max_1 / M,
        "max_2_consec_c1": max_2_consec,
        "max_2_consec_c1_frac": max_2_consec / M,
        "max_3_consec_c1": max_3_consec_c1,
        "max_3_consec_c1_frac": max_3_consec_c1 / M,
        "max_3_any": max_3_any,
        "max_3_any_frac": max_3_any / M,
        "best_3_consec_over_Fstar": {
            "multiplier_c": int(best_c),
            "scaled_chi": [int((best_c * x) % q) for x in chi],
            "window_start": int(best_start),
            "window_residues": [int((best_start + k) % q) for k in range(3)],
            "scaled_counts": best_scaled_counts,
            "mass": int(best_3_consec),
            "frac": best_3_consec / M,
        },
    }


def analyze_code(
    name: str,
    pts: np.ndarray,
    q: int = 7,
    source_meta: dict[str, Any] | None = None,
    include_heavy_details: bool = True,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    M, d = pts.shape
    N = q**d
    half_q = (q - 1) // 2

    # 1. Exact zero-conflict verification FIRST
    ver = verify_zero_conflict_exact(pts, q)

    # 2. Full d-dimensional FFT
    grid = np.zeros((q,) * d, dtype=np.float64)
    grid[tuple(pts[:, j] for j in range(d))] = 1.0
    F = np.fft.fftn(grid)
    xhat = F / float(M)
    mag2 = xhat.real * xhat.real + xhat.imag * xhat.imag
    mag = np.sqrt(mag2)
    mag4 = mag2 * mag2

    # Exact Parseval & symmetry self-checks
    dc_val = float(xhat.flat[0].real)
    dc_imag = float(xhat.flat[0].imag)
    assert abs(dc_val - 1.0) < 1e-13 and abs(dc_imag) < 1e-13, f"DC={dc_val}+{dc_imag}i"

    total_p_incl_dc = float(mag2.sum())
    expected_total_p = float(N) / float(M)
    rel_err_parseval = abs(total_p_incl_dc - expected_total_p) / expected_total_p
    assert rel_err_parseval < 1e-12, f"Parseval rel err {rel_err_parseval}"

    total_p_non_dc = total_p_incl_dc - float(mag2.flat[0])
    expected_non_dc = expected_total_p - 1.0
    rel_err_non_dc = abs(total_p_non_dc - expected_non_dc) / max(expected_non_dc, 1e-12)
    assert rel_err_non_dc < 1e-12, f"Non-DC Parseval rel err {rel_err_non_dc}"

    # Verify conjugate symmetry xhat(-chi) = conj(xhat(chi))
    neg_idx_axes = [np.array([(-k) % q for k in range(q)], dtype=np.int64) for _ in range(d)]
    # Check via flattened indices on a quick mesh for d <= 7 (at q=7, d=7 -> 823k)
    xhat_neg = xhat
    for ax in range(d):
        xhat_neg = np.take(xhat_neg, neg_idx_axes[ax], axis=ax)
    max_conj_err = float(np.max(np.abs(xhat_neg - np.conj(xhat))))
    assert max_conj_err < 1e-12, f"Conjugate symmetry err {max_conj_err}"

    # Exact additive energy E_add = (M^4 / q^d) * sum |xhat|^4
    sum_mag4_incl_dc = float(mag4.sum())
    sum_mag4_non_dc = sum_mag4_incl_dc - float(mag4.flat[0])
    e_add_float = (float(M) ** 4 / float(N)) * sum_mag4_incl_dc
    e_add_int = int(round(e_add_float))
    e_add_round_err = abs(e_add_float - e_add_int)
    assert e_add_round_err < 1e-3, f"E_add non-integer drift: {e_add_round_err}"

    # Exact expected additive energy of a uniformly random M-subset of Z_q^d:
    # Triples (a,b,c,d) with a+b=c+d:
    #   (i) trivial a=c,b=d or a=d,b=c: 2*M^2 - M (overcount a=b=c=d once)
    #   (ii) distinct 2+2 non-trivial pairs: probability (1/N) of summing equal,
    #        count = M*(M-1)*(M-2)*(M-3) + 2*M*(M-1)*(M-2) [a=b!=c!=d or c=d!=a!=b]
    # Note: for a=b=c!=d or a=c=d!=b: impossible.
    # For a=b, c=d, a!=c: 2a=2c => impossible for odd q.
    # Exact random expectation for odd q:
    e_add_rand_exact = (
        (2 * M * M - M)
        + (M * (M - 1) * (M - 2) * (M - 3) + 2 * M * (M - 1) * (M - 2)) / float(N)
    )
    e_add_rand_naive = (float(M) ** 4) / float(N) + 2.0 * M * M - M

    # Build coordinate-wise Lovasz weight q_1(k), high-band indicator, nonzero indicator
    ks = np.arange(q, dtype=np.int64)
    q1 = 1.0 + np.cos(2.0 * math.pi * ks / q) / math.cos(math.pi / q)
    high_set = (q // 2, (q + 1) // 2)  # (2,3) for q=5; (3,4) for q=7
    for h in high_set:
        q1[h] = 0.0
    is_high1 = np.zeros(q, dtype=np.int8)
    for h in high_set:
        is_high1[h] = 1
    is_nz1 = (ks != 0).astype(np.int8)

    b_grid = np.zeros((q,) * d, dtype=np.int8)
    hw_grid = np.zeros((q,) * d, dtype=np.int8)
    q_grid = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = q
        b_grid += is_high1.reshape(sh)
        hw_grid += is_nz1.reshape(sh)
        q_grid *= q1.reshape(sh)

    # Exact Lovasz identity check: sum_{chi in Z_q^d} q(chi) |xhat(chi)|^2 == q^d / M
    lovasz_sum_all = float(np.sum(q_grid * mag2))
    lovasz_rel_err = abs(lovasz_sum_all - expected_total_p) / expected_total_p
    assert lovasz_rel_err < 1e-12, f"Lovasz identity rel err {lovasz_rel_err}"
    lovasz_dc = float(q_grid.flat[0])
    lovasz_b0_non_dc = lovasz_sum_all - lovasz_dc

    # Also compute exact 1D-weighted g-Parseval weight w(chi) = prod 4 cos^2(pi chi_j / q)
    w1 = 4.0 * (np.cos(math.pi * ks / q) ** 2)
    w_grid = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = q
        w_grid *= w1.reshape(sh)
    w_parseval_non_dc = float(np.sum(w_grid * mag2)) - float(w_grid.flat[0])
    # Exact check: sum w(chi) |xhat|^2 = (1/M^2) sum_v (1_{{0,1}^d}*1_I)(v)^2 * q^d = q^d * 2^d / M (since IS!)
    expected_w_total = float(N * (2**d)) / float(M)
    w_rel_err = abs((w_parseval_non_dc + float(w_grid.flat[0])) - expected_w_total) / expected_w_total
    assert w_rel_err < 1e-12, f"Box-Parseval rel err {w_rel_err}"

    non_dc_mask = hw_grid > 0
    global_mean_non_dc = total_p_non_dc / float(N - 1)
    # Uniform random M-subset expected |xhat(chi)|^2 = (N - M) / (M * (N - 1)) = global_mean_non_dc
    global_max_idx = int(np.argmax(np.where(non_dc_mask, mag, -1.0)))
    global_max_abs = float(mag.flat[global_max_idx])
    global_max_chi = idx_to_tuple(global_max_idx, q, d)
    global_max_b = int(b_grid.flat[global_max_idx])
    global_max_hw = int(hw_grid.flat[global_max_idx])

    # 3. Exact b = 0..d shell decomposition
    b_shells: list[dict[str, Any]] = []
    sum_check_non_dc = 0.0
    sum_check_incl_dc = 0.0
    for b in range(d + 1):
        mask_incl = b_grid == b
        mask_ndc = mask_incl & non_dc_mask
        cnt_incl = int(mask_incl.sum())
        cnt_ndc = int(mask_ndc.sum())
        expected_cnt_incl = math.comb(d, b) * (2**b) * ((q - 2) ** (d - b))
        assert cnt_incl == expected_cnt_incl

        p_incl = float(mag2[mask_incl].sum())
        p_ndc = float(mag2[mask_ndc].sum())
        share_incl = p_incl / total_p_incl_dc
        share_ndc = p_ndc / total_p_non_dc
        sum_check_incl_dc += share_incl
        sum_check_non_dc += share_ndc

        l4_ndc = float(mag4[mask_ndc].sum())
        l4_share_ndc = l4_ndc / sum_mag4_non_dc if sum_mag4_non_dc > 0 else 0.0

        # Max |xhat| in shell b (non-DC)
        shell_vals = np.where(mask_ndc, mag, -1.0)
        s_max_idx = int(np.argmax(shell_vals))
        s_max_abs = float(mag.flat[s_max_idx])
        s_max_chi = idx_to_tuple(s_max_idx, q, d)
        s_max_hw = int(hw_grid.flat[s_max_idx])

        mean_p_ndc = p_ndc / cnt_ndc if cnt_ndc > 0 else 0.0
        mode_frac_ndc = cnt_ndc / float(N - 1)
        enrichment = mean_p_ndc / global_mean_non_dc if global_mean_non_dc > 0 else 0.0

        # Exact fraction of pairs (lines) with |xhat| >= 0.25, 0.35, 0.50 in shell b
        b_mags = mag[mask_ndc]
        entry: dict[str, Any] = {
            "b": b,
            "n_modes_incl_dc": cnt_incl,
            "n_modes_non_dc": cnt_ndc,
            "mode_fraction_non_dc": mode_frac_ndc,
            "parseval_mass_incl_dc": p_incl,
            "parseval_share_incl_dc": share_incl,
            "parseval_mass_non_dc": p_ndc,
            "parseval_share_non_dc": share_ndc,
            "mean_abs_xhat_sq_non_dc": mean_p_ndc,
            "enrichment_vs_flat": enrichment,
            "l4_mass_non_dc": l4_ndc,
            "l4_share_non_dc": l4_share_ndc,
            "max_abs_xhat_non_dc": s_max_abs,
            "max_mode_chi": list(s_max_chi),
            "max_mode_hw": s_max_hw,
            "count_modes_ge_0p25": int(np.sum(b_mags >= 0.25)),
            "count_modes_ge_0p35": int(np.sum(b_mags >= 0.35)),
            "count_modes_ge_0p50": int(np.sum(b_mags >= 0.50)),
            "lovasz_q_mass_non_dc": float(np.sum(q_grid[mask_ndc] * mag2[mask_ndc])),
            "box_w_mass_non_dc": float(np.sum(w_grid[mask_ndc] * mag2[mask_ndc])),
        }
        if b == 0:
            entry["b0_mode_frac_asymptotic_formula"] = ((q - 2) / float(q)) ** d
            entry["b0_suppression_vs_5_7_d"] = (
                (((q - 2) / float(q)) ** d) / share_ndc if share_ndc > 0 else None
            )
            entry["b0_enrichment_ratio"] = share_ndc / (((q - 2) / float(q)) ** d)
        b_shells.append(entry)

    assert abs(sum_check_incl_dc - 1.0) < 1e-12
    assert abs(sum_check_non_dc - 1.0) < 1e-12

    # Also compute exact Hamming-weight shell shares (w = 1..d) for cross-ref
    hw_shells: list[dict[str, Any]] = []
    for w in range(1, d + 1):
        mask_w = hw_grid == w
        cnt_w = int(mask_w.sum())
        p_w = float(mag2[mask_w].sum())
        share_w = p_w / total_p_non_dc
        mw = mag[mask_w]
        max_w_idx = int(np.argmax(np.where(mask_w, mag, -1.0)))
        hw_shells.append(
            {
                "w": w,
                "n_modes": cnt_w,
                "mode_fraction_non_dc": cnt_w / float(N - 1),
                "parseval_share_non_dc": share_w,
                "enrichment_vs_flat": (p_w / cnt_w) / global_mean_non_dc,
                "max_abs_xhat": float(mw.max()),
                "max_mode_chi": list(idx_to_tuple(max_w_idx, q, d)),
                "max_mode_b": int(b_grid.flat[max_w_idx]),
            }
        )

    # 4. Canonical conjugate-pair list (non-DC) sorted descending by |xhat|
    # Only keep modes strictly half-space canonical: first nonzero coord <= (q-1)//2
    # Wait: even simpler, flatten and select where canonical_idx == flat_idx (or chi < -chi mod q).
    flat_mag = mag.ravel()
    flat_b = b_grid.ravel()
    flat_hw = hw_grid.ravel()
    flat_mag2 = mag2.ravel()
    # Select a canonical half of all non-DC modes:
    # chi is canonical iff chi < (-chi mod q) lexicographically, which holds iff flat_idx < neg_flat_idx!
    powers = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    # Instead of building huge index arrays for all modes when doing top-k, extract all modes above threshold
    # or sort all flat indices (823k is tiny in numpy: < 0.05s).
    all_idx = np.arange(N, dtype=np.int64)
    # Compute base-q negated index directly:
    neg_flat = np.zeros(N, dtype=np.int64)
    rem = all_idx.copy()
    for j in range(d - 1, -1, -1):
        dig = rem % q
        rem //= q
        neg_flat += ((-dig) % q) * powers[j]
    canon_mask = all_idx < neg_flat  # strictly excludes DC (0 == 0) and picks exactly 1 per pair!
    assert int(canon_mask.sum()) == (N - 1) // 2

    canon_idx = all_idx[canon_mask]
    canon_mag = flat_mag[canon_idx]
    canon_mag2 = flat_mag2[canon_idx]
    canon_b = flat_b[canon_idx]
    canon_hw = flat_hw[canon_idx]

    order = np.argsort(-canon_mag, kind="mergesort")
    sorted_idx = canon_idx[order]
    sorted_mag = canon_mag[order]
    sorted_mag2 = canon_mag2[order]
    sorted_b = canon_b[order]
    sorted_hw = canon_hw[order]

    # Top-20 conjugate pairs overall
    top20_pairs: list[dict[str, Any]] = []
    for rank_i in range(min(20, len(sorted_idx))):
        fi = int(sorted_idx[rank_i])
        chi = idx_to_tuple(fi, q, d)
        m2 = float(sorted_mag2[rank_i])
        top20_pairs.append(
            {
                "rank": rank_i + 1,
                "chi": list(chi),
                "b": int(sorted_b[rank_i]),
                "hw": int(sorted_hw[rank_i]),
                "abs_xhat": float(sorted_mag[rank_i]),
                "pair_parseval_mass": 2.0 * m2,
                "pair_parseval_share_non_dc": (2.0 * m2) / total_p_non_dc,
                "ratio_to_3consec_uniform": float(sorted_mag[rank_i]) / THREE_CONSEC_UNIFORM_AMP_C7
                if q == 7
                else None,
            }
        )

    # Top-20 conjugate pairs within b=1 only
    b1_sel = sorted_b == 1
    b1_idx = sorted_idx[b1_sel]
    b1_mag = sorted_mag[b1_sel]
    b1_mag2 = sorted_mag2[b1_sel]
    b1_hw = sorted_hw[b1_sel]
    top20_b1: list[dict[str, Any]] = []
    for rank_i in range(min(20, len(b1_idx))):
        fi = int(b1_idx[rank_i])
        chi = idx_to_tuple(fi, q, d)
        m2 = float(b1_mag2[rank_i])
        top20_b1.append(
            {
                "rank": rank_i + 1,
                "chi": list(chi),
                "b": 1,
                "hw": int(b1_hw[rank_i]),
                "abs_xhat": float(b1_mag[rank_i]),
                "pair_parseval_mass": 2.0 * m2,
                "pair_parseval_share_non_dc": (2.0 * m2) / total_p_non_dc,
            }
        )

    # Heavy-mode F_q-rank (exact mod-7 linear algebra, only for q==7)
    bohr_rank_analysis: dict[str, Any] = {}
    if q == 7 and include_heavy_details:
        def rank_curve_for_subset(sub_idx: np.ndarray, sub_mag: np.ndarray, sub_b: np.ndarray, label: str) -> dict[str, Any]:
            # Step-by-step exact rank attainment from 1 to d
            basis_rows: list[list[int]] = []
            basis_pivots: list[int] = []
            steps: list[dict[str, Any]] = []
            basis_chis: list[list[int]] = []
            for pos in range(len(sub_idx)):
                chi = idx_to_tuple(int(sub_idx[pos]), q, d)
                vec = list(chi)
                for bvec, pcol in zip(basis_rows, basis_pivots):
                    factor = vec[pcol]
                    if factor != 0:
                        for j in range(pcol, d):
                            vec[j] = (vec[j] - factor * bvec[j]) % 7
                pcol = -1
                for j in range(d):
                    if vec[j] != 0:
                        pcol = j
                        break
                if pcol != -1:
                    inv = INV_MOD_7[vec[pcol]]
                    basis_rows.append([(x * inv) % 7 for x in vec])
                    basis_pivots.append(pcol)
                    basis_chis.append(list(chi))
                    steps.append(
                        {
                            "rank_reached": len(basis_rows),
                            "pair_position_1based": pos + 1,
                            "chi": list(chi),
                            "b": int(sub_b[pos]),
                            "abs_xhat": float(sub_mag[pos]),
                        }
                    )
                    if len(basis_rows) == d:
                        break
            det_val = f7_det(basis_chis) if len(basis_chis) == d else 0
            return {
                "subset": label,
                "max_rank_achieved": len(basis_rows),
                "full_rank_d_over_d": len(basis_rows) == d,
                "min_abs_xhat_to_reach_full_rank": steps[-1]["abs_xhat"] if len(steps) == d else None,
                "min_pair_count_to_reach_full_rank": steps[-1]["pair_position_1based"] if len(steps) == d else None,
                "basis_det_mod_7": int(det_val),
                "rank_steps": steps,
            }

        def threshold_table(sub_idx: np.ndarray, sub_mag: np.ndarray, sub_mag2: np.ndarray, label: str) -> list[dict[str, Any]]:
            thresholds = [0.65, 0.60, 0.55, 0.50, 0.45, 0.40, 0.35, 0.30, 0.25, 0.20, 0.15, 0.10]
            rows_out: list[dict[str, Any]] = []
            for tau in thresholds:
                k = int(np.searchsorted(-sub_mag, -tau, side="right"))
                if k == 0:
                    rows_out.append(
                        {
                            "tau": tau,
                            "n_pairs": 0,
                            "n_modes": 0,
                            "f7_rank": 0,
                            "parseval_share_non_dc": 0.0,
                        }
                    )
                    continue
                chis = [idx_to_tuple(int(sub_idx[i]), q, d) for i in range(k)]
                rk, _ = f7_rank_and_basis(chis, d)
                pshare = float(2.0 * sub_mag2[:k].sum()) / total_p_non_dc
                rows_out.append(
                    {
                        "tau": tau,
                        "n_pairs": k,
                        "n_modes": 2 * k,
                        "f7_rank": rk,
                        "parseval_share_non_dc": pshare,
                    }
                )
            return rows_out

        # Mass-capture rank profile (how many top pairs & F_7-rank to capture 10, 25, 50, 75, 90% of non-DC Parseval)
        cum_share = np.cumsum(2.0 * sorted_mag2) / total_p_non_dc
        mass_capture: list[dict[str, Any]] = []
        for frac_target in [0.10, 0.25, 0.50, 0.75, 0.90]:
            k = int(np.searchsorted(cum_share, frac_target, side="left")) + 1
            k = min(k, len(sorted_idx))
            # Check rank among first k pairs (stop as soon as rank hits d to stay instant!)
            rk_basis_rows: list[list[int]] = []
            rk_pivots: list[int] = []
            for i in range(k):
                vec = list(idx_to_tuple(int(sorted_idx[i]), q, d))
                for bvec, pcol in zip(rk_basis_rows, rk_pivots):
                    factor = vec[pcol]
                    if factor != 0:
                        for j in range(pcol, d):
                            vec[j] = (vec[j] - factor * bvec[j]) % 7
                pcol = -1
                for j in range(d):
                    if vec[j] != 0:
                        pcol = j
                        break
                if pcol != -1:
                    inv = INV_MOD_7[vec[pcol]]
                    rk_basis_rows.append([(x * inv) % 7 for x in vec])
                    rk_pivots.append(pcol)
                    if len(rk_basis_rows) == d:
                        break
            mass_capture.append(
                {
                    "target_parseval_share": frac_target,
                    "n_pairs": k,
                    "min_abs_xhat_included": float(sorted_mag[k - 1]),
                    "f7_rank": len(rk_basis_rows),
                    "actual_parseval_share": float(cum_share[k - 1]),
                }
            )

        b0_sel = sorted_b == 0
        bge1_sel = sorted_b >= 1
        bohr_rank_analysis = {
            "attainment_all_non_dc": rank_curve_for_subset(sorted_idx, sorted_mag, sorted_b, "all_non_dc"),
            "attainment_b1_only": rank_curve_for_subset(b1_idx, b1_mag, sorted_b[b1_sel], "b1_only"),
            "attainment_b0_only": rank_curve_for_subset(
                sorted_idx[b0_sel], sorted_mag[b0_sel], sorted_b[b0_sel], "b0_only"
            ),
            "attainment_bge1": rank_curve_for_subset(
                sorted_idx[bge1_sel], sorted_mag[bge1_sel], sorted_b[bge1_sel], "bge1"
            ),
            "threshold_table_all_non_dc": threshold_table(sorted_idx, sorted_mag, sorted_mag2, "all_non_dc"),
            "threshold_table_b1_only": threshold_table(b1_idx, b1_mag, b1_mag2, "b1_only"),
            "threshold_table_bge1": threshold_table(
                sorted_idx[bge1_sel], sorted_mag[bge1_sel], sorted_mag2[bge1_sel], "bge1"
            ),
            "parseval_mass_capture_all_non_dc": mass_capture,
            # Heavy b=1 modes: exact definition diagnostic (top modes >= 0.30, >= 0.40, >= 0.50)
            "summary_b1_heavy_rank": {
                "tau_0p50": next(r["f7_rank"] for r in threshold_table(b1_idx, b1_mag, b1_mag2, "b1_only") if r["tau"] == 0.50),
                "tau_0p40": next(r["f7_rank"] for r in threshold_table(b1_idx, b1_mag, b1_mag2, "b1_only") if r["tau"] == 0.40),
                "tau_0p30": next(r["f7_rank"] for r in threshold_table(b1_idx, b1_mag, b1_mag2, "b1_only") if r["tau"] == 0.30),
                "tau_0p20": next(r["f7_rank"] for r in threshold_table(b1_idx, b1_mag, b1_mag2, "b1_only") if r["tau"] == 0.20),
            },
        }

    # 5. Exact Coset Concentration
    coset_analysis: dict[str, Any] = {}
    if include_heavy_details:
        # (a) Top-10 overall modes
        top10_cosets = [
            coset_profile_for_mode(pts, idx_to_tuple(int(sorted_idx[i]), q, d), q)
            for i in range(min(10, len(sorted_idx)))
        ]
        # (b) Scan top-200 overall modes and top-200 b=1 modes for maximum 3-consecutive-coset concentration
        scan_overall_n = min(200, len(sorted_idx))
        best_3c_overall = None
        best_3c_overall_c1 = None
        for i in range(scan_overall_n):
            cp = coset_profile_for_mode(pts, idx_to_tuple(int(sorted_idx[i]), q, d), q)
            if best_3c_overall is None or cp["best_3_consec_over_Fstar"]["frac"] > best_3c_overall["best_3_consec_over_Fstar"]["frac"]:
                best_3c_overall = cp
            if best_3c_overall_c1 is None or cp["max_3_consec_c1_frac"] > best_3c_overall_c1["max_3_consec_c1_frac"]:
                best_3c_overall_c1 = cp

        scan_b1_n = min(200, len(b1_idx))
        best_3c_b1 = None
        for i in range(scan_b1_n):
            cp = coset_profile_for_mode(pts, idx_to_tuple(int(b1_idx[i]), q, d), q)
            if best_3c_b1 is None or cp["best_3_consec_over_Fstar"]["frac"] > best_3c_b1["best_3_consec_over_Fstar"]["frac"]:
                best_3c_b1 = cp

        # (c) Standard coordinate axes e_0, ..., e_{d-1}
        axis_cosets = []
        for j in range(d):
            e_j = tuple(1 if t == j else 0 for t in range(d))
            axis_cosets.append(coset_profile_for_mode(pts, e_j, q))

        # (d) Exact b=1 full-rank Bohr box concentration:
        # Take the exact rank-attainment basis chis from b1_only (oriented by best multiplier c in F_7^*
        # and shifted by window_start so each axis sits maximally in {0, 1, 2} mod 7).
        bohr_box_nested: list[dict[str, Any]] = []
        if q == 7 and bohr_rank_analysis["attainment_b1_only"]["full_rank_d_over_d"]:
            basis_steps = bohr_rank_analysis["attainment_b1_only"]["rank_steps"]
            in_box = np.ones(M, dtype=bool)
            for r_idx, st in enumerate(basis_steps, start=1):
                cp = coset_profile_for_mode(pts, tuple(st["chi"]), q)
                b3 = cp["best_3_consec_over_Fstar"]
                scaled_chi = np.asarray(b3["scaled_chi"], dtype=np.int64)
                ws = b3["window_start"]
                residues = ((pts @ scaled_chi) - ws) % q
                hit = residues <= 2
                in_box = in_box & hit
                box_cnt = int(in_box.sum())
                bohr_box_nested.append(
                    {
                        "r": r_idx,
                        "orig_chi": st["chi"],
                        "abs_xhat": st["abs_xhat"],
                        "scaled_chi": b3["scaled_chi"],
                        "window_residues": b3["window_residues"],
                        "single_mode_3consec_frac": b3["frac"],
                        "joint_box_count": box_cnt,
                        "joint_box_frac": box_cnt / M,
                        "random_baseline_3_7_r": (3.0 / 7.0) ** r_idx,
                        "enrichment_vs_random": (box_cnt / M) / ((3.0 / 7.0) ** r_idx),
                    }
                )

        # (e) Exact distribution of max_3_consec across the basis modes of attainment_b1_only
        b1_basis_3c_fracs = [row["single_mode_3consec_frac"] for row in bohr_box_nested]
        # (f) Exact coset uniformity / chi-square on top-1 mode and coordinate axes
        top1_counts = np.asarray(top10_cosets[0]["counts_mod_q"], dtype=np.float64)
        exp_c = M / float(q)
        top1_chi2 = float(np.sum((top1_counts - exp_c) ** 2 / exp_c))

        # (g) Summary of all heavy b=1 modes with |xhat| >= 0.40 (how many exist & mean 3-consec frac)
        k_b1_040 = int(np.searchsorted(-b1_mag, -0.40, side="right"))
        b1_040_3c_fracs: list[float] = []
        for i in range(k_b1_040):
            cp = coset_profile_for_mode(pts, idx_to_tuple(int(b1_idx[i]), q, d), q)
            b1_040_3c_fracs.append(cp["best_3_consec_over_Fstar"]["frac"])

        coset_analysis = {
            "top1_mode_coset": top10_cosets[0],
            "top1_chi2_vs_uniform": top1_chi2,
            "top10_modes_cosets": top10_cosets,
            "best_3_consec_over_Fstar_top200_overall": best_3c_overall,
            "best_3_consec_c1_top200_overall": best_3c_overall_c1,
            "best_3_consec_over_Fstar_top200_b1": best_3c_b1,
            "b1_heavy_ge_0p40_3consec_stats": {
                "count_pairs": k_b1_040,
                "min_frac": min(b1_040_3c_fracs) if b1_040_3c_fracs else None,
                "mean_frac": float(np.mean(b1_040_3c_fracs)) if b1_040_3c_fracs else None,
                "max_frac": max(b1_040_3c_fracs) if b1_040_3c_fracs else None,
            },
            "b1_basis_3consec_summary": {
                "min_frac": min(b1_basis_3c_fracs) if b1_basis_3c_fracs else None,
                "mean_frac": float(np.mean(b1_basis_3c_fracs)) if b1_basis_3c_fracs else None,
                "max_frac": max(b1_basis_3c_fracs) if b1_basis_3c_fracs else None,
            },
            "nested_b1_basis_bohr_box": bohr_box_nested,
            "coordinate_axes_cosets": axis_cosets,
            "three_consec_uniform_amp_reference_c7": THREE_CONSEC_UNIFORM_AMP_C7 if q == 7 else None,
        }

    # Exact Gowers U^3-style ratio reported in Bucket 12 check:
    # sum_{chi != 0} |xhat|^4 / (sum_{chi != 0} |xhat|^2)^2 vs E_add
    u2_non_dc_l4_over_l2sq = sum_mag4_non_dc / (total_p_non_dc**2) if total_p_non_dc > 0 else 0.0
    # Bucket 12 exact metric: E_add / M^3, and E_add / (M^4/N)
    # Also exact (sum_{chi} |xhat|^4 - 1) / (sum_{chi} |xhat|^2 - 1)^2? We report raw pieces unambiguously.

    elapsed_s = time.perf_counter() - t0

    return {
        "name": name,
        "source": source_meta,
        "q": int(q),
        "d": int(d),
        "M": int(M),
        "N": int(N),
        "density_M_over_N": float(M) / float(N),
        "per_dim_rate_M_pow_1_d": float(M) ** (1.0 / d),
        "ratio_to_vartheta_d": (float(M) / (VARTHETA_C7**d)) if q == 7 else None,
        "verification": ver,
        "fft_sanity_checks": {
            "xhat_dc_real": dc_val,
            "xhat_dc_imag": dc_imag,
            "parseval_total_incl_dc": total_p_incl_dc,
            "parseval_expected_N_over_M": expected_total_p,
            "parseval_rel_err": rel_err_parseval,
            "parseval_total_non_dc": total_p_non_dc,
            "parseval_non_dc_rel_err": rel_err_non_dc,
            "max_conjugate_symmetry_err": max_conj_err,
            "lovasz_q_sum_all": lovasz_sum_all,
            "lovasz_q_identity_rel_err": lovasz_rel_err,
            "lovasz_q_b0_non_dc_sum": lovasz_b0_non_dc,
            "box_w_identity_rel_err": w_rel_err,
            "box_w_non_dc_sum": w_parseval_non_dc,
        },
        "additive_energy": {
            "E_add_exact_int": e_add_int,
            "E_add_round_err": e_add_round_err,
            "E_add_over_M3": float(e_add_int) / (float(M) ** 3),
            "E_add_random_exact_odd_q": e_add_rand_exact,
            "E_add_random_naive_M4N_plus_2M2_minus_M": e_add_rand_naive,
            "E_add_ratio_to_random_exact": float(e_add_int) / e_add_rand_exact,
            "E_add_over_M4_div_N": float(e_add_int) / ((float(M) ** 4) / float(N)),
            "sum_xhat4_incl_dc": sum_mag4_incl_dc,
            "sum_xhat4_non_dc": sum_mag4_non_dc,
            "non_dc_l4_over_l2_sq": u2_non_dc_l4_over_l2sq,
        },
        "global_extrema": {
            "max_abs_xhat_non_dc": global_max_abs,
            "max_mode_chi": list(global_max_chi),
            "max_mode_b": global_max_b,
            "max_mode_hw": global_max_hw,
            "global_mean_xhat_sq_non_dc": global_mean_non_dc,
            "max_to_rms_ratio": global_max_abs / math.sqrt(global_mean_non_dc),
            "max_mode_is_in_b1": global_max_b == 1,
        },
        "b_shells": b_shells,
        "hamming_weight_shells": hw_shells,
        "top20_pairs_all_non_dc": top20_pairs,
        "top20_pairs_b1_only": top20_b1,
        "bohr_rank_analysis": bohr_rank_analysis,
        "coset_concentration": coset_analysis,
        "runtime_seconds": round(elapsed_s, 4),
    }


def build_calibration_controls() -> list[dict[str, Any]]:
    controls: list[dict[str, Any]] = []

    # C_5^1 (M=2)
    c5_1 = np.array([[0], [2]], dtype=np.int64)
    controls.append(analyze_code("C5_d1_M2", c5_1, q=5, source_meta={"kind": "exact_formula"}, include_heavy_details=False))

    # C_5^2 (M=5)
    c5_2 = np.array([[u, (2 * u) % 5] for u in range(5)], dtype=np.int64)
    controls.append(analyze_code("C5_d2_M5", c5_2, q=5, source_meta={"kind": "exact_formula"}, include_heavy_details=False))

    # Nonlinear keyed-flat C_5^4 (M=25) from scripts/calibration_suite.py
    kf_pts = np.array(cal.c5_nonlinear_keyed_flat_4d(), dtype=np.int64)
    controls.append(
        analyze_code(
            "C5_d4_M25_nonlinear_keyed_flat",
            kf_pts,
            q=5,
            source_meta={"kind": "scripts/calibration_suite.py::c5_nonlinear_keyed_flat_4d"},
            include_heavy_details=False,
        )
    )

    # C_7^1 (M=3)
    c7_1 = np.array([[0], [2], [4]], dtype=np.int64)
    controls.append(analyze_code("C7_d1_M3", c7_1, q=7, source_meta={"kind": "exact_formula"}, include_heavy_details=True))

    # C_7^2 (M=10)
    c7_2 = np.array(
        [[0, 0], [0, 2], [1, 4], [2, 1], [2, 6], [3, 3], [4, 0], [4, 5], [5, 2], [6, 4]],
        dtype=np.int64,
    )
    controls.append(analyze_code("C7_d2_M10", c7_2, q=7, source_meta={"kind": "exact_optimal_alpha_C7_sq"}, include_heavy_details=True))

    return controls


def build_summary_table(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for rec in records:
        bs = {e["b"]: e for e in rec["b_shells"]}
        bra = rec["bohr_rank_analysis"]
        cc = rec["coset_concentration"]
        rows.append(
            {
                "id": rec["name"],
                "d": rec["d"],
                "M": rec["M"],
                "per_dim_rate": round(rec["per_dim_rate_M_pow_1_d"], 6),
                "verified_zero_conflict": rec["verification"]["verified_independent"],
                "max_abs_xhat": round(rec["global_extrema"]["max_abs_xhat_non_dc"], 6),
                "max_mode_b": rec["global_extrema"]["max_mode_b"],
                "b_parseval_shares_non_dc": {
                    f"b={b}": round(bs[b]["parseval_share_non_dc"], 6) for b in range(rec["d"] + 1)
                },
                "b_max_abs_xhat_non_dc": {
                    f"b={b}": round(bs[b]["max_abs_xhat_non_dc"], 6) for b in range(rec["d"] + 1)
                },
                "b0_suppression_vs_5_7_d": round(bs[0]["b0_suppression_vs_5_7_d"], 4),
                "E_add_over_M3": round(rec["additive_energy"]["E_add_over_M3"], 6),
                "E_add_ratio_to_random_exact": round(rec["additive_energy"]["E_add_ratio_to_random_exact"], 4),
                "b1_full_rank_d_over_d": bra["attainment_b1_only"]["full_rank_d_over_d"],
                "b1_min_abs_xhat_for_rank_d": round(bra["attainment_b1_only"]["min_abs_xhat_to_reach_full_rank"], 6),
                "b1_rank_tau_0p40": bra["summary_b1_heavy_rank"]["tau_0p40"],
                "b1_rank_tau_0p30": bra["summary_b1_heavy_rank"]["tau_0p30"],
                "b1_basis_det_mod_7": bra["attainment_b1_only"]["basis_det_mod_7"],
                "top1_3consec_frac": round(cc["top1_mode_coset"]["best_3_consec_over_Fstar"]["frac"], 6),
                "best_3consec_top200_overall_frac": round(
                    cc["best_3_consec_over_Fstar_top200_overall"]["best_3_consec_over_Fstar"]["frac"], 6
                ),
                "b1_basis_3consec_min_mean_max": [
                    round(cc["b1_basis_3consec_summary"]["min_frac"], 6),
                    round(cc["b1_basis_3consec_summary"]["mean_frac"], 6),
                    round(cc["b1_basis_3consec_summary"]["max_frac"], 6),
                ],
                "full_d_bohr_box_frac": round(cc["nested_b1_basis_bohr_box"][-1]["joint_box_frac"], 6)
                if cc["nested_b1_basis_bohr_box"]
                else None,
                "full_d_bohr_box_enrichment": round(cc["nested_b1_basis_bohr_box"][-1]["enrichment_vs_random"], 2)
                if cc["nested_b1_basis_bohr_box"]
                else None,
            }
        )
    return rows


def main() -> int:
    t_start = time.perf_counter()

    records: list[dict[str, Any]] = []
    for spec in RECORD_SPECS:
        pts, meta = load_witness(spec)
        rec = analyze_code(spec["id"], pts, q=7, source_meta=meta, include_heavy_details=True)
        records.append(rec)

    controls = build_calibration_controls()
    summary = build_summary_table(records)

    output = {
        "schema_version": "p3_w16_fft_shell_bohr_profiles_v1",
        "agent": "p3_w16",
        "pod": "pod3_globald",
        "role": "4D-7D exact FFT shell profiles & Bohr rank (records)",
        "conventions": {
            "xhat_normalization": "xhat(chi) = (1/|I|) * sum_{v in I} exp(-2*pi*i*(chi . v)/q), so xhat(0)=1 and sum_{chi != 0} |xhat(chi)|^2 = q^d/|I| - 1",
            "b_shell_definition": "b(chi) = #{j in {0,...,d-1} : chi_j in {(q-1)/2, (q+1)/2}} (i.e. {3,4} for q=7, {2,3} for q=5), the Lovasz stop-band coordinate count",
            "hamming_weight_definition": "w(chi) = #{j : chi_j != 0}",
            "bohr_rank_definition": "Exact F_7-rank of canonical conjugate pairs {chi, -chi} (via exact mod-7 Gaussian elimination) both across amplitude thresholds tau and as the canonical rank-attainment curve sorting pairs by descending |xhat(chi)|",
            "coset_concentration_definition": "For mode chi, coset counts c_a = #{v in I : chi . v === a (mod q)}; reports both c=1 consecutive 3-coset mass and max over multipliers c in {1,...,(q-1)/2} of max_s (c'_{s}+c'_{s+1}+c'_{s+2})/|I|",
            "three_consec_uniform_reference_c7": THREE_CONSEC_UNIFORM_AMP_C7,
            "vartheta_c7": VARTHETA_C7,
            "vartheta_c7_comp": VARTHETA_C7_COMP,
        },
        "summary_table": summary,
        "records": records,
        "calibration_controls": controls,
        "total_runtime_seconds": round(time.perf_counter() - t_start, 4),
    }

    out_path = SCRIPT_DIR / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    # Also save a concise human-readable verification stdout summary (JSON-free or clean)
    print(f"Wrote {out_path} in {output['total_runtime_seconds']:.3f}s")
    for row in summary:
        print(
            f"{row['id']:8s} d={row['d']} M={row['M']:4d} rate={row['per_dim_rate']:.6f} "
            f"ok={row['verified_zero_conflict']} max|xhat|={row['max_abs_xhat']:.6f}(b={row['max_mode_b']}) "
            f"b1_rk_0.40={row['b1_rank_tau_0p40']}/{row['d']} top1_3c={row['top1_3consec_frac']:.4f} "
            f"b0_supp={row['b0_suppression_vs_5_7_d']:.2f}x Eadd_rand={row['E_add_ratio_to_random_exact']:.2f}x"
        )
        shares_str = " ".join(f"{k}:{v:.4f}" for k, v in row["b_parseval_shares_non_dc"].items())
        print(f"         shares_non_dc: {shares_str}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
