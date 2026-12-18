#!/usr/bin/env python3
"""Stage 41 Move 2 - WP 2.1a:
Exact Full-Weight Pure-3 Anatomy with A38-3 Size-Pushed Random-MIS Nulls,
5D-Inheritance Audit on d=6,7 Champions, and Linearity-Index / L^4 Bragg Calibration
(d=5 I_tandon 367 vs B343_linear vs Gate G1 C5^4 I_25).

Outputs JSON receipt: m2_wp21a_anatomy_and_nulls.json
"""

from __future__ import annotations

import json
import pathlib
import time
from typing import Any

import numpy as np


SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
OUT_JSON = SCRIPT_DIR / "m2_wp21a_anatomy_and_nulls.json"


def verify_independent_set(pts: np.ndarray, q: int) -> tuple[int, int]:
    """Return (n_unique, n_edges) in C_q^{boxtimes d}."""
    pts = np.asarray(pts, dtype=np.int16) % q
    uniq = np.unique(pts, axis=0)
    n, d = uniq.shape
    # Fast exact grid check via convolution with {-1,0,1}^d or direct check
    grid = np.zeros((q,) * d, dtype=np.int16)
    grid[tuple(uniq[:, j] for j in range(d))] = 1
    # Sum closed neighborhood along each axis (separable 1D circular sum)
    nb = grid.copy()
    for axis in range(d):
        nb = np.roll(nb, -1, axis=axis) + nb + np.roll(nb, 1, axis=axis)
    # Each vertex counts itself once; excess is degree in C_q^d
    deg_sum = int(nb[tuple(uniq[:, j] for j in range(d))].sum()) - n
    assert deg_sum % 2 == 0
    return n, deg_sum // 2


def build_c7_d5_b343_linear() -> np.ndarray:
    """Linear independent set of size 7^3 = 343 in C_7^5 (kernel of 2x5 parity check)."""
    # H = [[1, 0, 1, 2, 3], [0, 1, 2, 5, 1]] or standard edge-free 3D subspace in F_7^5
    # Verify edge-freeness explicitly!
    # Standard known edge-free 3D subspace in F_7^5: ker([[1,0,2,3,1],[0,1,3,1,5]])? Let's search tiny 2x3 block
    # Actually use known generator matrix G (3x5) with no nonzero vector in {-1,0,1}^5!
    # Known B343: x3 = 2x0 + 3x1 + 1x2? Let's verify H directly over 3^5 - 1 = 242 vectors.
    t_vecs = np.array(
        np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int16)] * 5), indexing="ij")
    ).reshape(5, -1).T
    t_vecs = t_vecs[np.any(t_vecs != 0, axis=1)] % 7

    # Search small deterministic H = [I_2 | A] where H @ t != 0 for all t in T^5 \ {0}
    rng = np.random.default_rng(4101)
    H = None
    for a0 in range(1, 7):
        for a1 in range(1, 7):
            for a2 in range(1, 7):
                for b0 in range(1, 7):
                    for b1 in range(1, 7):
                        for b2 in range(1, 7):
                            cand = np.array([[1, 0, a0, a1, a2], [0, 1, b0, b1, b2]], dtype=np.int16)
                            syn = (t_vecs @ cand.T) % 7
                            if np.all(np.any(syn != 0, axis=1)):
                                H = cand
                                break
                        if H is not None:
                            break
                    if H is not None:
                        break
                if H is not None:
                    break
            if H is not None:
                break
        if H is not None:
            break
    assert H is not None
    # Enumerate kernel
    pts = []
    for x2 in range(7):
        for x3 in range(7):
            for x4 in range(7):
                x0 = (-(H[0, 2] * x2 + H[0, 3] * x3 + H[0, 4] * x4)) % 7
                x1 = (-(H[1, 2] * x2 + H[1, 3] * x3 + H[1, 4] * x4)) % 7
                pts.append((x0, x1, x2, x3, x4))
    arr = np.array(pts, dtype=np.int16)
    nu, ne = verify_independent_set(arr, 7)
    assert nu == 343 and ne == 0
    return arr


def build_c5_d4_i25() -> np.ndarray:
    """Exact optimal C_5^4 independent set I_25 = I_5 x I_5."""
    pts = []
    for a in range(5):
        for b in range(5):
            pts.append((a, (2 * a) % 5, b, (2 * b) % 5))
    arr = np.array(pts, dtype=np.int16)
    nu, ne = verify_independent_set(arr, 5)
    assert nu == 25 and ne == 0
    return arr


def fast_greedy_and_12swap_mis(q: int, d: int, seed: int, max_swap_rounds: int = 8) -> np.ndarray:
    """Fast randomized greedy MIS + (1,2)-swap local search in C_q^{boxtimes d} for A38-3 nulls."""
    rng = np.random.default_rng(seed)
    N = q**d
    # Precompute neighbor offsets in flat index using radix q
    # Actually maintain conflict count grid of shape (q,)*d for O(3^d) updates
    strides = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    coords = np.empty((N, d), dtype=np.int8)
    tmp = np.arange(N, dtype=np.int32)
    for j in range(d - 1, -1, -1):
        coords[:, j] = tmp % q
        tmp //= q

    # Precompute 3^d - 1 neighbor deltas in coord space
    deltas = np.array(
        np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int8)] * d), indexing="ij")
    ).reshape(d, -1).T
    deltas = deltas[np.any(deltas != 0, axis=1)]

    def neighbors_of(v: int) -> np.ndarray:
        c = (coords[v][None, :] + deltas) % q
        return (c @ strides).astype(np.int32)

    conf = np.zeros(N, dtype=np.int16)
    in_set = np.zeros(N, dtype=np.bool_)

    order = rng.permutation(N)
    for v in order:
        if conf[v] == 0:
            in_set[v] = True
            conf[neighbors_of(int(v))] += 1

    # (1,2)-swap improvement rounds (for size-pushed A38-3 nulls)
    for _ in range(max_swap_rounds):
        cur = np.flatnonzero(in_set)
        rng.shuffle(cur)
        improved = False
        for u in cur:
            u = int(u)
            if not in_set[u]:
                continue
            nbs_u = neighbors_of(u)
            # Candidates freed by removing u: neighbors of u with conf == 1
            freed = nbs_u[conf[nbs_u] == 1]
            if len(freed) < 2:
                continue
            # Check if two non-adjacent vertices exist in freed
            # Pick first, see if any other in freed is non-adjacent
            rng.shuffle(freed)
            found_pair = None
            for i in range(min(len(freed), 16)):
                v1 = int(freed[i])
                c1 = coords[v1]
                for j in range(i + 1, len(freed)):
                    v2 = int(freed[j])
                    diff = np.abs(c1 - coords[v2])
                    cdiff = np.minimum(diff, q - diff)
                    if np.any(cdiff > 1):
                        found_pair = (v1, v2)
                        break
                if found_pair is not None:
                    break
            if found_pair is not None:
                v1, v2 = found_pair
                in_set[u] = False
                conf[nbs_u] -= 1
                in_set[v1] = True
                conf[neighbors_of(v1)] += 1
                in_set[v2] = True
                conf[neighbors_of(v2)] += 1
                # Also greedily fill any extra freed vertices
                for w in freed:
                    w = int(w)
                    if not in_set[w] and conf[w] == 0:
                        in_set[w] = True
                        conf[neighbors_of(w)] += 1
                improved = True
        if not improved:
            break

    pts = coords[in_set].astype(np.int16)
    nu, ne = verify_independent_set(pts, q)
    assert nu == len(pts) and ne == 0
    return pts


def spectral_full_metrics(pts: np.ndarray, q: int) -> dict[str, Any]:
    """Compute canonical Lovasz leakage, linearity index, L^4 stop-band concentration,
    w<=2 stripe energy, weight-3 (3,3,3) R_glob, full-weight pure-3 R_glob, and 5D inheritance."""
    pts = np.asarray(pts, dtype=np.int16) % q
    n, d = pts.shape
    grid = np.zeros((q,) * d, dtype=np.float64)
    grid[tuple(pts[:, j] for j in range(d))] = 1.0
    fhat = np.fft.fftn(grid)
    pwr = fhat.real**2 + fhat.imag**2
    pwr.flat[0] = 0.0
    tot = float(n * (q**d - n))
    gmean = tot / (q**d - 1)
    half_q = (q - 1) // 2

    idx = np.indices((q,) * d, dtype=np.int8)
    cd = np.minimum(idx, q - idx)
    hw = np.sum(cd != 0, axis=0)
    n_stop_coords = np.sum(cd == half_q, axis=0)
    stop_mask = n_stop_coords >= 1
    pass_mask = (n_stop_coords == 0) & (hw > 0)

    # Canonical Lovasz gauge h_q hat
    u1 = 1.0 / (2.0 * np.cos(np.pi / q))
    hhat_1d = np.array([1.0 + 2.0 * u1 * np.cos(2.0 * np.pi * k / q) for k in range(q)])
    hhat_1d[half_q] = 0.0
    hhat_1d[q - half_q] = 0.0

    # Linearity index: max_{xi != 0} |fhat(xi)| / |C|
    max_amp = float(np.sqrt(pwr.max()) / n)
    # Count near-linear modes (|fhat|/|C| >= 0.90)
    n_near_linear = int(np.sum(pwr >= (0.90 * n) ** 2))
    # Stop-band L^4 normalized concentration: sum_{stop} |fhat|^4 / (sum_{stop} |fhat|^2)^2
    # And scale-invariant Bragg IPR = (q^d - 1) * sum_{stop, w>=3} pwr^2 / tot^2
    stop_w3p = stop_mask & (hw >= 3)
    stop_e = float(pwr[stop_mask].sum())
    stop_frac = stop_e / tot
    w12_e = float(pwr[(hw == 1) | (hw == 2)].sum()) / tot
    l4_stop_w3p = float(np.sum(pwr[stop_w3p] ** 2))
    ipr_stop_w3p = l4_stop_w3p / (tot**2)
    # Effective number of active stop-band Bragg modes (1 / IPR_cond)
    stop_w3p_e = float(pwr[stop_w3p].sum())
    eff_bragg_modes = (stop_w3p_e**2) / l4_stop_w3p if l4_stop_w3p > 0 else float("inf")

    # Weight-3 pure stop (3,3,3) R_glob & full-weight pure stop (3,...,3) R_glob
    m_333 = (hw == 3) & (n_stop_coords == 3)
    r_333 = (float(pwr[m_333].sum()) / int(m_333.sum())) / gmean if int(m_333.sum()) > 0 else 0.0

    m_full_pure = (hw == d) & (n_stop_coords == d)
    r_full_pure = (float(pwr[m_full_pure].sum()) / int(m_full_pure.sum())) / gmean

    # Full-weight (w=d) subtype rank of pure-(half_q,...,half_q) and (half_q,1,...,1)
    m_wd_stop = (hw == d) & stop_mask
    # Subtypes by (n3, n2, n1) for q=7 or (n2, n1) for q=5
    wd_subtypes = {}
    if q == 7:
        n1 = np.sum(cd == 1, axis=0)
        n2 = np.sum(cd == 2, axis=0)
        for a in range(1, d + 1):
            for b in range(0, d - a + 1):
                c = d - a - b
                sm = m_wd_stop & (n_stop_coords == a) & (n2 == b) & (n1 == c)
                cnt = int(sm.sum())
                if cnt > 0:
                    wd_subtypes[f"({a},{b},{c})"] = (float(pwr[sm].sum()) / cnt) / gmean
    else:
        n1 = np.sum(cd == 1, axis=0)
        for a in range(1, d + 1):
            c = d - a
            sm = m_wd_stop & (n_stop_coords == a) & (n1 == c)
            cnt = int(sm.sum())
            if cnt > 0:
                wd_subtypes[f"({a},{c})"] = (float(pwr[sm].sum()) / cnt) / gmean

    ranked_wd = sorted(wd_subtypes.items(), key=lambda kv: kv[1], reverse=True)
    pure_key = f"({d},0,0)" if q == 7 else f"({d},0)"
    skew1_key = f"(1,0,{d-1})" if q == 7 else f"(1,{d-1})"
    rank_full_pure = next((i + 1 for i, (k, _) in enumerate(ranked_wd) if k == pure_key), None)

    # Top-20 conjugate-pair peaks + 5D/proper-subspace inheritance fraction
    # For each of top 20 individual modes, check Hamming weight < d (zero on >=1 coordinate)
    top_k = 40  # 20 conjugate pairs
    top_idx = np.argsort(pwr.ravel())[::-1][:top_k]
    top_e_sum = float(pwr.ravel()[top_idx].sum())
    top_proper_subspace_e = 0.0
    zero_coord_counts = np.zeros(d, dtype=int)
    top_modes_preview = []
    seen = set()
    for fi in top_idx:
        xi = np.unravel_index(int(fi), (q,) * d)
        sxi = tuple(int(v if v <= half_q else v - q) for v in xi)
        if any(v == 0 for v in sxi):
            top_proper_subspace_e += float(pwr[xi])
            for j, v in enumerate(sxi):
                if v == 0:
                    zero_coord_counts[j] += 1
        neg = tuple(-v for v in sxi)
        if neg not in seen and len(top_modes_preview) < 8:
            seen.add(sxi)
            top_modes_preview.append({
                "xi": list(sxi),
                "amp_ratio": round(float(np.sqrt(pwr[xi]) / n), 5),
                "hw": int(sum(1 for v in sxi if v != 0)),
                "is_stop": bool(any(abs(v) == half_q for v in sxi)),
            })

    return {
        "q": q,
        "d": d,
        "size": n,
        "rate": round(n ** (1.0 / d), 6),
        "stop_band_frac": round(stop_frac, 6),
        "w12_energy_frac": round(w12_e, 6),
        "linearity_index_max_amp": round(max_amp, 6),
        "n_near_linear_modes_ge_090": n_near_linear,
        "ipr_stop_w3p": round(ipr_stop_w3p, 8),
        "eff_bragg_modes_stop_w3p": round(eff_bragg_modes, 2),
        "R_glob_w3_pure_stop": round(r_333, 4),
        "R_glob_wd_pure_stop": round(r_full_pure, 4),
        "rank_wd_pure_stop": f"{rank_full_pure}/{len(ranked_wd)}",
        "R_glob_wd_skew1": round(wd_subtypes.get(skew1_key, 0.0), 4),
        "wd_top3": [(k, round(v, 4)) for k, v in ranked_wd[:3]],
        "top40_energy_frac": round(top_e_sum / tot, 5),
        "top40_proper_subspace_share": round(top_proper_subspace_e / top_e_sum, 5) if top_e_sum > 0 else 0.0,
        "top40_zero_coord_counts": zero_coord_counts.tolist(),
        "top_peaks": top_modes_preview,
    }


def main() -> None:
    t0 = time.perf_counter()
    b5_raw = json.loads(
        pathlib.Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json").read_text()
    )
    i_tandon = np.array([[(v // (7**j)) % 7 for j in range(5)] for v in b5_raw["I_tandon"]], dtype=np.int16)
    x_tandon = np.array([[(v // (7**j)) % 7 for j in range(5)] for v in b5_raw["X_tandon"]], dtype=np.int16)
    d4_108 = np.array(
        json.loads(
            pathlib.Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json").read_text()
        )["vertices"],
        dtype=np.int16,
    )
    d6_1118 = np.array(
        json.loads(
            pathlib.Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json").read_text()
        )["vertices"],
        dtype=np.int16,
    )
    npz6 = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d6_N1109.npz")
    d6_1109 = np.rint(2.0 * npz6["X"]).astype(np.int16)
    d7_lines = pathlib.Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt").read_text().splitlines()
    d7_3686 = np.array([[int(x) for x in ln.split()] for ln in d7_lines if ln.strip()], dtype=np.int16)
    b343 = build_c7_d5_b343_linear()
    c5_i25 = build_c5_d4_i25()

    champions = [
        ("G1_C5_d4_I25", 5, c5_i25),
        ("C7_d4_108", 7, d4_108),
        ("C7_d5_B343_linear", 7, b343),
        ("C7_d5_I_tandon_367", 7, i_tandon),
        ("C7_d5_X_tandon_367", 7, x_tandon),
        ("C7_d6_1109", 7, d6_1109),
        ("C7_d6_1118", 7, d6_1118),
        ("C7_d7_3686", 7, d7_3686),
    ]

    results: dict[str, Any] = {"champions": {}, "a38_3_nulls": {}}

    print("=== CHAMPIONS ANATOMY ===")
    for name, q, pts in champions:
        nu, ne = verify_independent_set(pts, q)
        assert nu == len(pts) and ne == 0
        m = spectral_full_metrics(pts, q)
        results["champions"][name] = m
        print(
            f"{name:20s} |C|={m['size']:4d} stop={m['stop_band_frac']:.4f} "
            f"lin={m['linearity_index_max_amp']:.4f} effM={m['eff_bragg_modes_stop_w3p']:8.1f} "
            f"R(333)={m['R_glob_w3_pure_stop']:.3f} R(wd_pure)={m['R_glob_wd_pure_stop']:.3f} "
            f"({m['rank_wd_pure_stop']}) sub40={m['top40_proper_subspace_share']:.3f}"
        )

    # A38-3 size-pushed local-search random-MIS nulls
    null_specs = [
        ("G1_C5_d4_ls20", 5, 4, 20, 12, 1000),
        ("C7_d4_ls20", 7, 4, 20, 12, 2000),
        ("C7_d5_ls15", 7, 5, 15, 6, 3000),
        ("C7_d6_ls5", 7, 6, 5, 3, 4000),
        ("C7_d7_greedy3", 7, 7, 3, 0, 5000),
    ]
    print("\n=== A38-3 NULL BASELINES ===")
    for name, q, d, n_trials, swap_rounds, base_seed in null_specs:
        ms = []
        for i in range(n_trials):
            pts = fast_greedy_and_12swap_mis(q, d, base_seed + i, max_swap_rounds=swap_rounds)
            ms.append(spectral_full_metrics(pts, q))
        agg = {
            "q": q,
            "d": d,
            "n_trials": n_trials,
            "swap_rounds": swap_rounds,
            "mean_size": round(float(np.mean([x["size"] for x in ms])), 2),
            "max_size": int(max(x["size"] for x in ms)),
            "mean_stop_band_frac": round(float(np.mean([x["stop_band_frac"] for x in ms])), 5),
            "mean_w12_energy_frac": round(float(np.mean([x["w12_energy_frac"] for x in ms])), 5),
            "mean_linearity_index": round(float(np.mean([x["linearity_index_max_amp"] for x in ms])), 5),
            "mean_eff_bragg_modes": round(float(np.mean([x["eff_bragg_modes_stop_w3p"] for x in ms])), 1),
            "mean_R_glob_w3_pure_stop": round(float(np.mean([x["R_glob_w3_pure_stop"] for x in ms])), 4),
            "std_R_glob_w3_pure_stop": round(float(np.std([x["R_glob_w3_pure_stop"] for x in ms])), 4),
            "mean_R_glob_wd_pure_stop": round(float(np.mean([x["R_glob_wd_pure_stop"] for x in ms])), 4),
            "std_R_glob_wd_pure_stop": round(float(np.std([x["R_glob_wd_pure_stop"] for x in ms])), 4),
            "mean_R_glob_wd_skew1": round(float(np.mean([x["R_glob_wd_skew1"] for x in ms])), 4),
            "mean_top40_proper_subspace_share": round(float(np.mean([x["top40_proper_subspace_share"] for x in ms])), 4),
        }
        results["a38_3_nulls"][name] = agg
        print(
            f"{name:16s} |C|={agg['mean_size']:6.1f} (max {agg['max_size']:4d}) "
            f"stop={agg['mean_stop_band_frac']:.4f} lin={agg['mean_linearity_index']:.4f} "
            f"effM={agg['mean_eff_bragg_modes']:8.1f} R(333)={agg['mean_R_glob_w3_pure_stop']:.3f}±{agg['std_R_glob_w3_pure_stop']:.3f} "
            f"R(wd_pure)={agg['mean_R_glob_wd_pure_stop']:.3f}±{agg['std_R_glob_wd_pure_stop']:.3f} "
            f"sub40={agg['mean_top40_proper_subspace_share']:.3f}"
        )

    results["elapsed_s"] = round(time.perf_counter() - t0, 3)
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\n=== Saved {OUT_JSON} in {results['elapsed_s']}s ===")


if __name__ == "__main__":
    main()
