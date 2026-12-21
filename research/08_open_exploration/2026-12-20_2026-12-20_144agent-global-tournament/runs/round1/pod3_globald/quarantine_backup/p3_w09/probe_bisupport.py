#!/usr/bin/env python3
"""Follow-up probe: exact Donoho-Stark / Slepian-Pollak bi-support operators
P_I Q_{B_0} P_I, P_U Q_{B_0} P_U, and P_U (K * P_{B_>=1}) P_I on the pair
(x = 1_I, y = 1_{0,1}^d * x, h = 1 - y = 1_U) across C_7^d (d=1,2,4,5,6,7)
and C_5 controls, plus explicit Donoho-Stark L1/L2 subspace scaling tests.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from script import (
    REPO_ROOT,
    THETA_C7,
    build_khat_sq,
    convolve_cube,
    load_vertices_json,
    load_vertices_txt,
    make_indicator,
)

OUT_PATH = Path(__file__).resolve().parent / "bisupport_output.json"


def power_iter_sym(apply_fn, mask: np.ndarray, iters: int = 40, seed: int = 42) -> float:
    """Largest eigenvalue of a symmetric PSD operator restricted to boolean mask."""
    rng = np.random.default_rng(seed)
    v = np.zeros_like(mask, dtype=np.float64)
    v[mask] = rng.standard_normal(int(mask.sum()))
    nrm = float(np.linalg.norm(v))
    if nrm == 0.0:
        return 0.0
    v /= nrm
    lam = 0.0
    for _ in range(iters):
        w = apply_fn(v)
        lam = float(np.vdot(v, w))
        wn = float(np.linalg.norm(w))
        if wn < 1e-15:
            return 0.0
        v = w / wn
    return lam


def power_iter_svd_sq(apply_A, apply_At, mask_in: np.ndarray, iters: int = 40, seed: int = 42) -> float:
    """Largest singular value squared of A (domain mask_in)."""
    return power_iter_sym(lambda v: apply_At(apply_A(v)), mask_in, iters=iters, seed=seed)


def analyze_bisupport(name: str, q: int, d: int, verts: list[tuple[int, ...]], do_full_op: bool = True) -> dict:
    t0 = time.monotonic()
    n_total = q ** d
    m_size = len(verts)
    x = make_indicator(verts, q, d)
    y = convolve_cube(x, q, d, signed=False)
    h = 1.0 - y
    mask_I = x > 0.5
    mask_U = h > 0.5
    u_size = int(mask_U.sum())
    assert u_size == n_total - (2 ** d) * m_size

    khat_sq, bcount, _ = build_khat_sq(q, d)
    mask_B0 = (bcount == 0)
    mask_Bge1 = (bcount >= 1)
    b0_size = int(mask_B0.sum())

    # Build exact K_hat(chi) for the convolution operator
    freqs = np.arange(q, dtype=np.float64)
    khat_1d = 1.0 + np.exp(-2j * math.pi * freqs / q)
    khat = np.ones((q,) * d, dtype=np.complex128)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = q
        khat *= khat_1d.reshape(sh)

    # Operator 1: Slepian-Pollak P_I Q_{B_0} P_I (exact Donoho-Stark operator!)
    def op_PI_B0_PI(v: np.ndarray) -> np.ndarray:
        fh = np.fft.fftn(v)
        fh[~mask_B0] = 0.0
        out = np.fft.ifftn(fh).real
        out[~mask_I] = 0.0
        return out

    # Operator 2: Slepian-Pollak P_U Q_{B_0} P_U
    def op_PU_B0_PU(v: np.ndarray) -> np.ndarray:
        fh = np.fft.fftn(v)
        fh[~mask_B0] = 0.0
        out = np.fft.ifftn(fh).real
        out[~mask_U] = 0.0
        return out

    # Operator 3: Cross-support P_U (K * Q_{B_>=1}) P_I
    # Adjoint: P_I (K^* * Q_{B_>=1}) P_U
    def op_A(v: np.ndarray) -> np.ndarray:
        fh = np.fft.fftn(v)
        fh *= khat
        fh[~mask_Bge1] = 0.0
        out = np.fft.ifftn(fh).real
        out[~mask_U] = 0.0
        return out

    def op_At(w: np.ndarray) -> np.ndarray:
        fh = np.fft.fftn(w)
        fh *= np.conj(khat)
        fh[~mask_Bge1] = 0.0
        out = np.fft.ifftn(fh).real
        out[~mask_I] = 0.0
        return out

    # Exact Hilbert-Schmidt norms (closed form!)
    hs_PI_B0 = (m_size * b0_size) / float(n_total)
    hs_PU_B0 = (u_size * b0_size) / float(n_total)
    # ||P_U K Q_{B_>=1} P_I||_F^2 = (|U|*|I|/N^2) * sum_{B_>=1} |K_hat|^2
    sum_khat_sq_bge1 = float(khat_sq[mask_Bge1].sum())
    hs_cross = (u_size * m_size / float(n_total ** 2)) * sum_khat_sq_bge1

    # Actual Rayleigh quotients of the code vectors x = 1_I and h = 1_U:
    rq_x_B0 = float(np.vdot(x, op_PI_B0_PI(x))) / m_size
    rq_h_B0 = float(np.vdot(h, op_PU_B0_PU(h))) / max(1, u_size)
    # For cross operator applied to x: P_U (K * Q_{B_>=1} x)
    ax = op_A(x)
    rq_cross_x = float(np.vdot(ax, ax)) / m_size
    # Compare with DC cancellation value: on U, K * (x - (M/N)*1) = -(2^d M / N),
    # so ||P_U K Q_{!=0} x||^2 / M = |U| * 4^d * M / N^2
    cross_dc_only = u_size * (4.0 ** d) * m_size / float(n_total ** 2)

    # Operator 4: Cross-support P_U (K * Q_{B_0 \ {0}}) P_I (measures B_0 leakage into holes!)
    mask_B0_nd = mask_B0.copy()
    mask_B0_nd[(0,) * d] = False
    def op_leak(v: np.ndarray) -> np.ndarray:
        fh = np.fft.fftn(v)
        fh *= khat
        fh[~mask_B0_nd] = 0.0
        out = np.fft.ifftn(fh).real
        out[~mask_U] = 0.0
        return out
    lx = op_leak(x)
    rq_leak_x = float(np.vdot(lx, lx)) / m_size

    iters = 35 if d <= 6 else 22
    lam_PI_B0 = power_iter_sym(op_PI_B0_PI, mask_I, iters=iters) if do_full_op else None
    lam_PU_B0 = power_iter_sym(op_PU_B0_PU, mask_U, iters=iters) if do_full_op else None
    lam_cross = power_iter_svd_sq(op_A, op_At, mask_I, iters=iters) if do_full_op else None

    # Exact spectral gap / non-randomness of I w.r.t. B_0:
    # For uniform random I of size M, expected lambda_max(P_I Q_{B_0} P_I) ~ (|B_0|/N) + small Marchenko-Pastur fluctuation
    # Compare with actual B_0 eigenvalue of P_I Q_{B_0} P_I!
    # Also compute exact fraction of x's energy in 1D Bohr hyperplanes (Bucket 17 test!)
    xhat = np.fft.fftn(x)
    px = np.abs(xhat) ** 2
    px[(0,) * d] = 0.0
    px_nd = float(px.sum())
    # Top single mode pair {chi, -chi} and top 1D subspace span{chi} (6 non-DC modes)
    flat_idx = int(np.argmax(px))
    chi_star = np.array(np.unravel_index(flat_idx, (q,) * d), dtype=np.int32)
    pair_energy = float(px[tuple(chi_star)] + px[tuple((-chi_star) % q)])
    subspace_energy = sum(float(px[tuple((t * chi_star) % q)]) for t in range(1, q))
    # Top rank-d Bohr energy: find top d linearly independent heavy modes over F_q (if q prime)
    # Build exact F_q rank greedily by descending Fourier power
    top_order = np.argsort(px.ravel())[::-1]
    basis: list[np.ndarray] = []
    span_energy = 0.0
    def in_span(vec: np.ndarray, b_list: list[np.ndarray]) -> bool:
        # Row echelon mod q
        mat = [b.copy() % q for b in b_list]
        v = vec.copy() % q
        pivots = []
        for row in mat:
            nz = np.nonzero(row)[0]
            if len(nz) == 0:
                continue
            piv = int(nz[0])
            inv = pow(int(row[piv]), -1, q)
            row[:] = (row * inv) % q
            pivots.append((piv, row))
        for piv, row in pivots:
            if v[piv] != 0:
                v = (v - v[piv] * row) % q
        return not np.any(v)
    # Actually maintain RREF incrementally for speed
    rref: list[tuple[int, np.ndarray]] = []
    def reduce_vec(v: np.ndarray) -> tuple[int | None, np.ndarray]:
        w = v.copy() % q
        for piv, row in rref:
            if w[piv] != 0:
                w = (w - w[piv] * row) % q
        nz = np.nonzero(w)[0]
        if len(nz) == 0:
            return None, w
        piv = int(nz[0])
        inv = pow(int(w[piv]), -1, q)
        w = (w * inv) % q
        return piv, w

    heavy_modes = []
    for idx in top_order[:2000]:
        chi = np.array(np.unravel_index(int(idx), (q,) * d), dtype=np.int32)
        if not np.any(chi):
            continue
        piv, rw = reduce_vec(chi)
        if piv is not None:
            rref.append((piv, rw))
            rref.sort(key=lambda pair: pair[0])
            basis.append(chi)
            heavy_modes.append({
                "chi": [int(c) for c in chi],
                "b": int(sum(1 for c in chi if min(int(c), q - int(c)) == (q - 1) // 2)),
                "pair_nondc_share": round(float(px[tuple(chi)] + px[tuple((-chi) % q)]) / px_nd, 6),
            })
            if len(basis) == d:
                break

    # Energy in the single-mode pair (Bucket 17) vs full-rank d modes vs B_0!
    b_max_mode_share = pair_energy / px_nd
    single_1d_subspace_share = subspace_energy / px_nd
    top_d_pair_share = sum(m["pair_nondc_share"] for m in heavy_modes)

    # Also test: codim-1 hyperplane B_0-free projection norm:
    # For chi_star, partition Z_q^d into q cosets <chi_star, v> = t mod q
    grid = np.indices((q,) * d)
    dot = np.zeros((q,) * d, dtype=np.int32)
    for ax in range(d):
        dot = (dot + int(chi_star[ax]) * grid[ax]) % q
    coset_x = [int(round(x[dot == t].sum())) for t in range(q)]
    coset_u = [int(round(h[dot == t].sum())) for t in range(q)]
    max_3_coset_x_frac = max(
        (coset_x[t] + coset_x[(t + 1) % q] + coset_x[(t + 2) % q]) / float(m_size)
        for t in range(q)
    )
    # Count how many cosets are completely empty of x (global hole-rich cosets!)
    empty_cosets_x = sum(1 for c in coset_x if c == 0)

    elapsed = time.monotonic() - t0
    return {
        "name": name,
        "q": q,
        "d": d,
        "M": m_size,
        "U": u_size,
        "b0_frac": round(b0_size / float(n_total), 6),
        "baseline_3_7_d": round((3.0 / 7.0) ** d, 8) if q == 7 else None,
        "PI_B0_PI": {
            "hs_trace": round(hs_PI_B0, 6),
            "rayleigh_1_I": round(rq_x_B0, 6),
            "lambda_max": None if lam_PI_B0 is None else round(lam_PI_B0, 6),
            "lambda_max_minus_b0frac": None if lam_PI_B0 is None else round(lam_PI_B0 - b0_size / float(n_total), 6),
            "min_eig_gap_note": "lambda_max >= rayleigh_1_I >= M/N; close to 1 means sparse x can almost vanish on B_0",
        },
        "PU_B0_PU": {
            "hs_trace": round(hs_PU_B0, 6),
            "rayleigh_1_U": round(rq_h_B0, 6),
            "lambda_max": None if lam_PU_B0 is None else round(lam_PU_B0, 6),
        },
        "cross_PU_K_Bge1_PI": {
            "hs_trace_over_M": round(hs_cross / m_size, 6),
            "rayleigh_1_I": round(rq_cross_x, 6),
            "dc_only_term": round(cross_dc_only, 6),
            "b0_leakage_into_U": round(rq_leak_x, 6),
            "lambda_max_over_2d": None if lam_cross is None else round(lam_cross / (2.0 ** d), 6),
            "lambda_max_raw": None if lam_cross is None else round(lam_cross, 6),
        },
        "heavy_modes_vs_bucket17": {
            "chi_star": [int(c) for c in chi_star],
            "top_pair_nondc_share": round(b_max_mode_share, 6),
            "top_1d_subspace_nondc_share": round(single_1d_subspace_share, 6),
            "top_d_indep_pairs_share": round(top_d_pair_share, 6),
            "fq_rank_of_top_d": len(heavy_modes),
            "coset_x_counts": coset_x,
            "coset_u_counts": coset_u,
            "max_3_coset_x_frac": round(max_3_coset_x_frac, 6),
            "empty_cosets_x": empty_cosets_x,
        },
        "runtime_seconds": round(elapsed, 4),
    }


def main() -> int:
    # Build exact C7^2 M=10
    pts = [(i, j) for i in range(7) for j in range(7)]
    def adj(a, b):
        if a == b:
            return True
        return min((a[0] - b[0]) % 7, (b[0] - a[0]) % 7) <= 1 and min((a[1] - b[1]) % 7, (b[1] - a[1]) % 7) <= 1
    compat = [sum(1 << j for j in range(49) if not adj(pts[i], pts[j])) for i in range(49)]
    best = []
    def dfs(chosen, mask):
        if len(chosen) == 10:
            best.extend(chosen)
            return True
        if len(chosen) + mask.bit_count() < 10:
            return False
        while mask:
            lsb = mask & -mask
            v = lsb.bit_length() - 1
            mask ^= lsb
            if dfs(chosen + [v], mask & compat[v]):
                return True
        return False
    assert dfs([0], compat[0])
    c7_2 = [pts[i] for i in best]

    c5_2 = [(t, (2 * t) % 5) for t in range(5)]
    c5_4 = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    d4_108 = load_vertices_json("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json")
    d5_367 = load_vertices_json("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json")
    d6_1109 = load_vertices_txt("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")
    d7_3670 = load_vertices_txt("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")
    d7_3686 = load_vertices_txt("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")

    cases = [
        ("C5_d2_M5", 5, 2, c5_2),
        ("C5_d4_keyed_flat_M25", 5, 4, c5_4),
        ("C7_d1_M3", 7, 1, [(0,), (2,), (4,)]),
        ("C7_d2_M10", 7, 2, c7_2),
        ("C7_d4_M108", 7, 4, d4_108),
        ("C7_d5_M367", 7, 5, d5_367),
        ("C7_d6_M1109", 7, 6, d6_1109),
        ("C7_d7_M3670", 7, 7, d7_3670),
        ("C7_d7_M3686", 7, 7, d7_3686),
    ]

    out = []
    for nm, q, d, verts in cases:
        res = analyze_bisupport(nm, q, d, verts, do_full_op=True)
        out.append(res)
        print(
            f"{nm:22s} | lam_PI_B0={res['PI_B0_PI']['lambda_max']:.4f} (b0={res['b0_frac']:.4f}, rq={res['PI_B0_PI']['rayleigh_1_I']:.4f}) "
            f"| lam_PU_B0={res['PU_B0_PU']['lambda_max']:.4f} (rq={res['PU_B0_PU']['rayleigh_1_U']:.4f}) "
            f"| cross/2^d={res['cross_PU_K_Bge1_PI']['lambda_max_over_2d']:.4f} "
            f"| leak={res['cross_PU_K_Bge1_PI']['b0_leakage_into_U']:.4f} "
            f"| top_pair={res['heavy_modes_vs_bucket17']['top_pair_nondc_share']:.4f} "
            f"top_d={res['heavy_modes_vs_bucket17']['top_d_indep_pairs_share']:.4f} "
            f"3cos={res['heavy_modes_vs_bucket17']['max_3_coset_x_frac']:.4f} empty={res['heavy_modes_vs_bucket17']['empty_cosets_x']} "
            f"({res['runtime_seconds']:.2f}s)"
        )

    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
