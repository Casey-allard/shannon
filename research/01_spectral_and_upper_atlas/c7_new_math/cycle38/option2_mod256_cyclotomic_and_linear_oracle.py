#!/home/callard/shannon/.venv/bin/python
"""Cycle 38 — Cross-Pollination Track 4:
1. Dyadic Multi-Scale Ternary Mod-Z/256Z Encoders (NAF Bitplanes) & Cyclotomic Z/256Z Lattices (k=4..8).
2. Exact 9D/10D Radix-7 FFT All-Character Cutting-Plane Certification Closing Cycle 36's Remaining 5 Codes!
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35")
import option1_linear_capacity_closure as c35_lin  # noqa: E402

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle37")
from option2_mod256_clifford_octonion_codes import (  # noqa: E402
    build_octonion_and_clifford,
    build_ternary_library,
    evaluate_mod256_map,
    greedy_indep_c7,
    verify_quantizer_lemma,
)

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle38")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def int_to_naf_ternary_bitplanes(g: np.ndarray, n_bits: int = 9) -> np.ndarray:
    """Convert integer vector g (mod 256) into Non-Adjacent Form (NAF) ternary bitplanes W[b, j] in {-1, 0, +1}
    such that sum_{b=0}^{n_bits-1} 2^b * W[b, j] === g[j] (mod 256).
    """
    k = len(g)
    W = np.zeros((n_bits, k), dtype=np.int32)
    for j in range(k):
        x = int(g[j]) % 256
        b = 0
        while x > 0 and b < n_bits:
            if x & 1:
                # NAF digit: 2 - (x % 4) in {-1, +1}
                d = 1 if (x & 3) == 1 else -1
                W[b, j] = d
                x -= d
            x >>= 1
            b += 1
        assert x == 0
        rec = sum((1 << b) * int(W[b, j]) for b in range(n_bits)) % 256
        assert rec == int(g[j]) % 256
    return W


def eval_dyadic_ternary_mod256(X: np.ndarray, W_planes: np.ndarray) -> np.ndarray:
    """Evaluate Z(x) = sum_b 2^b * (X @ W_planes[b].T) mod 256 using pure ternary matmuls."""
    Z = np.zeros((len(X), W_planes.shape[1]), dtype=np.int32)
    for b in range(W_planes.shape[0]):
        if np.any(W_planes[b] != 0):
            Z = (Z + (1 << b) * (X @ W_planes[b].T)) % 256
    return Z


def run_dyadic_mod256_track() -> dict:
    """Test dyadic-ternary mod-256 cyclic & 2-generator Clifford/Fano/Hadamard lattices for k=4..8."""
    q_cal = verify_quantizer_lemma()
    octo = build_octonion_and_clifford()
    lib = build_ternary_library(octo)
    H8 = lib["H8"]
    Fano = lib["Fano_inc"]
    gammas = lib["gammas"]

    # Sanity-verify NAF ternary representation on sample vector
    test_g = np.array([1, 37, 73, 149, 219], dtype=np.int32)
    W_naf = int_to_naf_ternary_bitplanes(test_g)
    assert set(np.unique(W_naf)).issubset({-1, 0, 1})

    best_by_k = {}

    # 1. Exact cyclic mod-256 generators g = (1, r, r^2, ..., r^{k-1}) mod 256 (all 128 odd r!)
    t_all = np.arange(256, dtype=np.int32)[:, None]
    for k in (4, 5, 6, 7, 8):
        best_r = None
        for r in range(1, 256, 2):
            g = np.array([pow(r, j, 256) for j in range(k)], dtype=np.int32)
            W_bp = int_to_naf_ternary_bitplanes(g)
            # Note: t * g mod 256 via ternary bitplanes!
            Z = eval_dyadic_ternary_mod256(t_all, W_bp[:, :, None].transpose(0, 1, 2))
            res = evaluate_mod256_map(Z, unique_only=True)
            res.update({"encoder": f"cyc_mod256_r{r}", "kind": "dyadic_1gen", "r": r, "g": g.tolist()})
            if best_r is None or res["c7_rate"] > best_r["c7_rate"]:
                best_r = res
        best_by_k[k] = best_r

    # 2. 2-Generator & (m, d) Dyadic Multi-Scale Ternary Mod-256 Codes (domain <= 1024)
    # Pair cyclic g1 with ternary Clifford/Fano/H8 rows g2!
    domain_2gen = [
        (4, 32, 16, 512),   # 32 x 16 = 512
        (5, 32, 32, 1024),  # 32 x 32 = 1024
        (5, 16, 64, 1024),
        (6, 32, 32, 1024),
        (7, 32, 32, 1024),
        (8, 32, 32, 1024),
    ]
    rng = np.random.default_rng(3804)
    for k, m1, m2, _ in domain_2gen:
        t1 = np.arange(m1, dtype=np.int32) * (256 // m1)
        t2 = np.arange(m2, dtype=np.int32)
        g1_grid, g2_grid = np.meshgrid(t1, t2, indexing="ij")
        X = np.column_stack([g1_grid.ravel(), g2_grid.ravel()])
        # Try algebraic pairings: g1 in cyclic/stride-37, g2 in {37*H8_row, 73*gamma_row, cyclic r}
        cands_W = []
        for r1 in (3, 11, 27, 37, 53, 73, 107, 139):
            g1 = np.array([(37 * pow(r1, j, 256)) % 256 for j in range(k)], dtype=np.int32)
            for row_mat in [H8[:k, 0], gammas[0][:k, 0], Fano[:k, 0] if k <= 7 else H8[:k, 1], np.array([pow(59, j, 256) for j in range(k)], dtype=np.int32)]:
                g2 = (37 * row_mat) % 256 if np.max(np.abs(row_mat)) <= 1 else row_mat
                W_mat = np.zeros((9, k, 2), dtype=np.int32)
                W_mat[:, :, 0] = int_to_naf_ternary_bitplanes(g1)
                W_mat[:, :, 1] = int_to_naf_ternary_bitplanes(g2)
                cands_W.append((f"2gen_r{r1}", W_mat))

        for label_w, W_mat in cands_W:
            Z = eval_dyadic_ternary_mod256(X, W_mat)
            res = evaluate_mod256_map(Z, unique_only=True)
            res.update({"encoder": label_w, "kind": "dyadic_2gen", "m1": m1, "m2": m2})
            if res["c7_rate"] > best_by_k[k]["c7_rate"]:
                best_by_k[k] = res

    # 3. Direct (5,3) Z_7^3 -> Z_256^5 dyadic-ternary linear + bias check (comparing with Cycle 35 2.99748!)
    X5 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    # Use 5x3 integer generators expressed in NAF bitplanes!
    for s_mul in (36, 37, 73):
        W53 = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1], [1, 2, 4]], dtype=np.int32)
        G53 = (s_mul * W53) % 256
        # Decompose every col into NAF bitplanes
        W_bp53 = np.zeros((9, 5, 3), dtype=np.int32)
        for col in range(3):
            W_bp53[:, :, col] = int_to_naf_ternary_bitplanes(G53[:, col])
        Z5 = eval_dyadic_ternary_mod256(X5, W_bp53)
        res5 = evaluate_mod256_map(Z5, unique_only=True)
        res5.update({"encoder": f"dyadic_W53_s{s_mul}", "kind": "dyadic_3to5"})
        if res5["c7_rate"] > best_by_k[5]["c7_rate"]:
            best_by_k[5] = res5

    for k in sorted(best_by_k):
        b = best_by_k[k]
        print(
            f"[Dyadic Mod256 k={k}] indep={b['c7_indep_size']:4d} (rate={b['c7_rate']:.6f}) | "
            f"strict256={b['strict256_indep_size']:3d} ({b['strict256_rate']:.6f}) | {b['kind']}:{b['encoder']}"
        )

    return {"quantizer_calib": q_cal, "best_by_k": {str(k): v for k, v in best_by_k.items()}}


def reconstruct_cycle36_uncovered_codes() -> list[tuple[str, np.ndarray]]:
    """Exactly reconstruct Cycle 36 Track 1A's 5 remaining uncovered active-free linear codes."""
    rng_c = np.random.default_rng(3500)
    uncovered = []
    # Run the exact RNG sequence from Cycle 35/36 so seeds match identically!
    for n_c, m_c, min_dw, style in [(9, 3, 3, "dense"), (10, 3, 4, "dense"), (12, 3, 7, "dense"), (14, 4, 6, "sparse")]:
        found = 0
        tries = 0
        coeffs_m = np.array(list(itertools.product(range(7), repeat=m_c)), dtype=int)[1:]
        while found < 4 and tries < 8000:
            tries += 1
            if style == "dense":
                Hc = rng_c.integers(0, 7, size=(m_c, n_c), dtype=int)
            else:
                Hc = rng_c.choice([0, 0, 0, 1, 2, 3, 4, 5, 6], size=(m_c, n_c))
            if c35_lin.f7_rank(Hc) != m_c:
                continue
            dual_words = (coeffs_m @ Hc) % 7
            dw = int(np.min(np.sum(dual_words != 0, axis=1)))
            if dw < min_dw:
                continue
            has34 = np.all(np.any((dual_words == 3) | (dual_words == 4), axis=1))
            if not has34:
                continue
            if not np.all(np.any(Hc != 0, axis=0)):
                continue
            found += 1
            label = f"RandAF_{style}_n{n_c}_m{m_c}_{found}"
            if label.startswith("RandAF_dense_n12") or label == "RandAF_sparse_n14_m4_1":
                uncovered.append((label, Hc))
    assert len(uncovered) == 5, f"Expected 5 codes, got {len(uncovered)}"
    return uncovered


def exact_fft_min_character(dim: int, edge_pairs: list[tuple[np.ndarray, np.ndarray]], d_vals: np.ndarray) -> tuple[float, np.ndarray | None]:
    """Exact verification of d_hat(chi) = 1 + sum_{r} d_r (e^{2pi i chi.c_r/7} + e^{-2pi i chi.c_r/7})
    over ALL 7^dim characters using multi-dimensional real FFT (rfftn)!
    - For dim == 9: 7^9 = 40,353,607 floats (~323 MB), single np.fft.rfftn takes ~2s!
    - For dim == 10: slice outer coordinate chi_0 in 0..6 and run 9D rfftn for each slice (~12s total, ~400 MB RAM)!
    Returns (exact_min_d_hat, argmin_chi_tuple).
    """
    if dim <= 9:
        grid = np.zeros((7,) * dim, dtype=np.float64)
        grid[(0,) * dim] = 1.0
        for val, (c_pos, _) in zip(d_vals, edge_pairs):
            if abs(val) < 1e-14:
                continue
            tp = tuple(int(x) % 7 for x in c_pos)
            tn = tuple((-int(x)) % 7 for x in c_pos)
            grid[tp] += val
            grid[tn] += val
        spec = np.fft.rfftn(grid)
        assert float(np.max(np.abs(np.imag(spec)))) < 1e-8
        re_spec = np.real(spec)
        min_idx_flat = int(np.argmin(re_spec))
        min_val = float(re_spec.flat[min_idx_flat])
        chi = np.array(np.unravel_index(min_idx_flat, re_spec.shape), dtype=int)
        return min_val, chi

    # dim == 10: slice x_0 in 0..6 cleanly! Keep complex rfftn per slice and take Re ONLY after summing x0!
    assert dim == 10
    slices = [np.zeros((7,) * 9, dtype=np.float64) for _ in range(7)]
    slices[0][(0,) * 9] = 1.0
    for val, (c_pos, _) in zip(d_vals, edge_pairs):
        if abs(val) < 1e-14:
            continue
        tp = tuple(int(x) % 7 for x in c_pos)
        tn = tuple((-int(x)) % 7 for x in c_pos)
        slices[tp[0]][tp[1:]] += val
        slices[tn[0]][tn[1:]] += val
    specs = [np.fft.rfftn(s) for s in slices]  # complex128, 7 x (7,...,4)
    min_val = float("inf")
    best_chi = None
    for k0 in range(7):
        acc = np.zeros_like(specs[0])
        for x0 in range(7):
            acc += np.exp(-2j * math.pi * k0 * x0 / 7.0) * specs[x0]
        assert float(np.max(np.abs(np.imag(acc)))) < 1e-8
        re_acc = np.real(acc)
        idx_f = int(np.argmin(re_acc))
        v = float(re_acc.flat[idx_f])
        if v < min_val:
            min_val = v
            chi = np.array([k0] + list(np.unravel_index(idx_f, re_acc.shape)), dtype=int)
            best_chi = chi
    return min_val, best_chi


def exact_cutting_plane_with_fft(label: str, H: np.ndarray) -> dict:
    """Solve cutting-plane Lovasz dual LP on E_pts \\ {0} of U = ker(H),
    using exact 9D/10D radix-7 FFT as the exact separation oracle over ALL 7^{dim_U} characters!
    """
    info = c35_lin.inspect_linear_code(H, name=label)
    dim = info["dim_U"]
    n = info["n"]
    B = c35_lin.f7_nullspace(H)
    E_pts = c35_lin.enumerate_edges_mitm(H)
    # Map each symmetric edge pair to basis coordinates c in F_7^{dim}!
    # Solve (c @ B) % 7 == e -> since B is full row rank, find pivot columns of B!
    pivots = []
    M_work = B.copy() % 7
    r_cur = 0
    for col in range(n):
        if r_cur >= dim:
            break
        nz = [r for r in range(r_cur, dim) if M_work[r, col] != 0]
        if not nz:
            continue
        pr = nz[0]
        M_work[[r_cur, pr]] = M_work[[pr, r_cur]]
        inv = pow(int(M_work[r_cur, col]), -1, 7)
        M_work[r_cur] = (M_work[r_cur] * inv) % 7
        for r in range(dim):
            if r != r_cur and M_work[r, col] != 0:
                M_work[r] = (M_work[r] - M_work[r, col] * M_work[r_cur]) % 7
        pivots.append(col)
        r_cur += 1
    assert len(pivots) == dim
    B_piv = B[:, pivots] % 7
    # Compute B_piv^{-1} mod 7 via augmented elimination
    aug = np.hstack([B_piv, np.eye(dim, dtype=int)])
    for r in range(dim):
        nz = [rr for rr in range(r, dim) if aug[rr, r] != 0]
        aug[[r, nz[0]]] = aug[[nz[0], r]]
        aug[r] = (aug[r] * pow(int(aug[r, r]), -1, 7)) % 7
        for rr in range(dim):
            if rr != r and aug[rr, r] != 0:
                aug[rr] = (aug[rr] - aug[rr, r] * aug[r]) % 7
    B_piv_inv = aug[:, dim:] % 7
    assert np.array_equal((B_piv @ B_piv_inv) % 7, np.eye(dim, dtype=int))

    # Deduplicate E_pts \ {0} into unordered inverse pairs {c, -c}
    e_to_c = (E_pts[:, pivots] @ B_piv_inv) % 7
    seen = {tuple([0] * dim)}
    edge_pairs = []
    for c_row, e_row in zip(e_to_c, E_pts):
        ct = tuple(c_row.tolist())
        if ct in seen:
            continue
        assert np.array_equal((c_row @ B) % 7, e_row)
        cnt = tuple((-c_row % 7).tolist())
        seen.add(ct); seen.add(cnt)
        edge_pairs.append((c_row, e_row))

    K = len(edge_pairs)
    C_mat = np.array([p[0] for p in edge_pairs], dtype=int)
    cos_tab = np.cos(2.0 * math.pi * np.arange(7) / 7.0)

    # Initial character pool (1500 dual/weight-1..3/random chars)
    rng = np.random.default_rng(3805 + n + dim)
    init_chars = [np.zeros(dim, dtype=int)]
    for j in range(dim):
        v = np.zeros(dim, dtype=int); v[j] = 1
        init_chars.append(v)
    for _ in range(1500):
        init_chars.append(rng.integers(0, 7, size=dim, dtype=int))
    char_mat = np.unique(np.array(init_chars, dtype=int), axis=0)

    # Cutting-plane LP + exact FFT separation loop!
    cuts = char_mat
    best_exact_ub = TH7
    best_min_char = -1.0
    rounds_done = 0
    for rnd in range(12):
        rounds_done = rnd + 1
        A_ub = -2.0 * cos_tab[(cuts @ C_mat.T) % 7]
        b_ub = np.ones(len(cuts), dtype=float)
        res = linprog(-2.0 * np.ones(K), A_ub=A_ub, b_ub=b_ub, bounds=(-1.0, 1.0), method="highs")
        assert res.success, f"CP LP failed on {label}: {res.message}"
        d_raw = res.x
        min_val, argmin_chi = exact_fft_min_character(dim, edge_pairs, d_raw)
        # Rigorous sound rescale: divide d_raw by (1 - min_val + 1e-12) if min_val < 0!
        if min_val < 0.0:
            denom_scale = 1.0 - min_val + 1e-11
            d_sound = d_raw / denom_scale
        else:
            d_sound = d_raw
        d_hat0 = 1.0 + 2.0 * float(np.sum(d_sound))
        rate_sound = ((7.0 ** dim) / d_hat0) ** (1.0 / n)
        if rate_sound < best_exact_ub:
            best_exact_ub = rate_sound
            best_min_char = min_val
        if min_val >= -1e-6 or rate_sound < TH7 - 1e-5:
            # Already certified strictly < TH7, or converged! Wait: do a few extra cuts if still > TH7 to tighten!
            if min_val >= -1e-6:
                break
        # Add worst violating character AND random neighborhood perturbations of it!
        new_c = [argmin_chi]
        for j in range(dim):
            v = argmin_chi.copy()
            v[j] = (v[j] + 1) % 7
            new_c.append(v)
        cuts = np.vstack([cuts, np.array(new_c, dtype=int)])

    return {
        "label": label,
        "n": n,
        "m": info["m"],
        "dim_U": dim,
        "min_dual_wt": info["min_dual_wt"],
        "num_edge_pairs": K,
        "rounds": rounds_done,
        "exact_fft_min_d_hat_raw": best_min_char,
        "exact_certified_rate_ub": best_exact_ub,
        "closed_below_th7": bool(best_exact_ub < TH7 - 1e-7),
    }


def main():
    t0 = time.time()
    print("=== Cycle 38 Track 4: Dyadic Mod-256 Lattices & Exact 9D/10D FFT Linear Closure ===")
    mod256_res = run_dyadic_mod256_track()

    uncovered = reconstruct_cycle36_uncovered_codes()
    fft_results = []
    closed_cnt = 0
    for label, Hc in uncovered:
        r = exact_cutting_plane_with_fft(label, Hc)
        fft_results.append(r)
        closed_cnt += int(r["closed_below_th7"])
        print(
            f"[Exact FFT Oracle {r['label']:23s} dim={r['dim_U']:2d}] "
            f"rounds={r['rounds']:2d} min_char={r['exact_fft_min_d_hat_raw']:+.3e} | "
            f"CERT_UB={r['exact_certified_rate_ub']:.6f} (<TH7={r['closed_below_th7']})"
        )

    out = {
        "cycle": 38,
        "track": "Track 4 — Dyadic Mod-256 Codes & Exact 9D/10D FFT Active-Free Closure",
        "elapsed_s": time.time() - t0,
        "th7": TH7,
        "dyadic_mod256": mod256_res,
        "exact_fft_closure_5_codes": fft_results,
        "closed_count": closed_cnt,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option2_mod256_cyclotomic_and_linear_oracle_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s | Closed {closed_cnt}/5")


if __name__ == "__main__":
    main()
