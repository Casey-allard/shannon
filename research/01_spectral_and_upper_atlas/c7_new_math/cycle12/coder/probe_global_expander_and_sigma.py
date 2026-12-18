#!/usr/bin/env python3
"""
probe_global_expander_and_sigma.py — Cycle 12 Targets B & D Probe (`@lab-coder`)

Tracks global expansion vs Petz D_2^{sig} slope and spectral/contact invariants across:
  1. Benchmark optimal sets: C5_sq(5), C5_p4(25), C7_sq(10), PROD_C7_sq^2(100), C7_cube(33),
     C7_p4(108), C7_sq*C7_cube(330), C7_p5(367)
  2. ALL 1,016 Aut(C7^3) optimal orbits (size 33) + 20 maximal greedy sets on C7^3
  3. Near-optimal non-product perturbations on C7^3 (sizes 30..32 via deletions & local-swap re-fill)
  4. Near-optimal non-product perturbations on C7^4 (sizes 104..107 via deletions & local-swap re-fill)
     + product controls {0,2,4}xC7_cube(99) and C7_sq^2(100)

Metrics tracked per set:
  - wh0 = |I| / th_m^n
  - deg1_over_n = mean 1-non-edge contact degree / n
  - kappa_over_n = mean weighted contact degree / n
  - lam2_L = algebraic connectivity (lambda_2) of unweighted 1-non-edge contact Laplacian L_contact
  - lam2_Lw = lambda_2 of weighted contact Laplacian L_{Wc}
  - k2_share = kappa_2 / kappa
  - hP2_over_N = ||h_P||^2 / |I|
  - leak_P = ||Pi_P(h_N^2)||^2 / |I|
  - dD2_sig = exact analytical beta -> 1^- derivative of (1/n) D_2(sigma_I || ref)
  - trace_K05_per_n = (1/n) ln Tr(K_{0.5}^2) purity baseline (Thm B12.2 Rule #1 check)
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE8_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


_MSIG_CACHE: Dict[int, np.ndarray] = {}
_MK05_CACHE: Dict[int, np.ndarray] = {}


def _get_msig(m: int) -> np.ndarray:
    if m not in _MSIG_CACHE:
        gname = "C5" if m == 5 else "C7"
        lsd = bk.build_lovasz_spectral_data(gname)
        U = lsd.U
        r = U.shape[1]
        sig1 = (U.T @ U) / float(m)
        _MSIG_CACHE[m] = U @ np.linalg.inv(sig1) @ U.T / float(r)
    return _MSIG_CACHE[m]


def _get_mk_beta(m: int, beta: float = 0.5) -> np.ndarray:
    if m not in _MK05_CACHE:
        c_pi = math.cos(math.pi / float(m))
        th = (float(m) * c_pi) / (1.0 + c_pi)
        A = bk.adj_cycle(m).astype(float)
        M_dual = np.eye(m) + (1.0 / (2.0 * c_pi)) * A
        _MK05_CACHE[m] = beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m))
    return _MK05_CACHE[m]


def verify_edge_free_cycle_pow(pts: np.ndarray, m: int) -> None:
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    # Two distinct points u != v are adjacent in C_m^{ox n} iff max_k diff[k] == 1
    is_same = np.all(diff == 0, axis=2)
    is_adj = (~is_same) & np.all(diff <= 1, axis=2)
    assert not np.any(is_adj), "Independent set contains an edge!"


def analyze_expander_and_sigma(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    check_indep: bool = True,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    if check_indep:
        verify_edge_free_cycle_pow(pts, m)

    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    wh0 = float(N) / (th ** n)

    # 1. Fourier subspace invariants: ||h_P||^2/|I|, leak_P = ||Pi_P(h_N^2)||^2/|I|
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    W = np.abs(f) ** 2

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_N = c_null >= 1
    is_P = (c_null == 0) & (~is_dc)

    hP2_over_N = float(np.sum(W[is_P])) / float((m ** n) * N)
    h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    F_NN = np.fft.fftn(h_N ** 2)
    leak_P = float(np.sum(np.abs(F_NN[is_P]) ** 2)) / float((m ** n) * N)

    # 2. Exact 1-non-edge contact graph G_contact & weighted Wc
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = d_non == 1
    is_dist2 = is_1non & np.any(diff == 2, axis=2)
    is_dist3 = is_1non & np.any(diff == 3, axis=2)

    w_base = (c1 ** d_adj.astype(float)) / th
    Wc2 = np.where(is_dist2, w_base, 0.0)
    Wc3 = np.where(is_dist3, w_base, 0.0)
    Wc = Wc2 + Wc3

    A_cont = is_1non.astype(float)
    deg_vec = np.sum(A_cont, axis=1)
    deg1_over_n = float(np.mean(deg_vec)) / float(n)
    kappa_vec = np.sum(Wc, axis=1)
    kappa_over_n = float(np.mean(kappa_vec)) / float(n)

    L_cont = np.diag(deg_vec) - A_cont
    ev_L = np.linalg.eigvalsh(L_cont)
    lam2_L = float(ev_L[1]) if N >= 2 else 0.0

    L_w = np.diag(kappa_vec) - Wc
    ev_Lw = np.linalg.eigvalsh(L_w)
    lam2_Lw = float(ev_Lw[1]) if N >= 2 else 0.0

    k2_sum = float(np.sum(Wc2))
    k3_sum = float(np.sum(Wc3))
    k_tot = k2_sum + k3_sum
    k2_share = k2_sum / k_tot if k_tot > 0 else 0.0

    # 3. Exact Petz D2^sig slope at beta -> 1^- & K_{0.5} purity baseline
    Msig = _get_msig(m)
    sig_prod = np.ones((N, N), dtype=float)
    M05 = _get_mk_beta(m, 0.5)
    K05 = np.ones((N, N), dtype=float)
    for k in range(n):
        col = pts[:, k]
        sig_prod *= Msig[np.ix_(col, col)]
        K05 *= M05[np.ix_(col, col)]

    dD2_sig = float(-np.sum(Wc * sig_prod)) / float(n * N)
    # Normalization of K_{0.5} on I with uniform weights 1/|I| -> Tr((K05 / N)^2) = ||K05||_F^2 / N^2
    tr_K05_sq = float(np.sum(K05 ** 2)) / float(N * N)
    purity_K05_per_n = math.log(tr_K05_sq) / float(n)

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": wh0,
        "deg1_over_n": deg1_over_n,
        "kappa_over_n": kappa_over_n,
        "lam2_L": lam2_L,
        "lam2_Lw": lam2_Lw,
        "k2_share": k2_share,
        "hP2_over_N": hP2_over_N,
        "leak_P": leak_P,
        "dD2_sig": dD2_sig,
        "purity_K05_per_n": purity_K05_per_n,
    }


def make_local_swap_perturbations(
    base_pts: Sequence[Sequence[int]],
    m: int,
    n: int,
    drop_counts: Sequence[int],
    rng: np.random.Generator,
    trials: int = 8,
) -> List[Tuple[str, np.ndarray]]:
    """
    Generate edge-free subsets AND non-subset local-swap maximal/near-optimal independent sets
    in C_m^{ox n} via dropping `d` vertices from `base_pts` and greedily refilling.
    """
    base = np.asarray(base_pts, dtype=np.int64)
    N_base = len(base)
    M_tot = m ** n
    all_coords = np.array(np.unravel_index(np.arange(M_tot), (m,) * n), dtype=np.int64).T

    out: List[Tuple[str, np.ndarray]] = []
    # A. Direct subsets (1..4 deletions)
    for d in (1, 2, 3, 4):
        keep = np.sort(rng.choice(N_base, size=N_base - d, replace=False))
        out.append((f"sub_m{d}_{N_base-d}", base[keep]))

    # B. Local-swap perturbations (drop `d`, forbid 1 dropped point or shuffle refill order -> non-subset)
    base_set = {tuple(map(int, row)) for row in base}
    seen_sets = {frozenset(base_set)}
    for d in drop_counts:
        for t in range(trials):
            keep_idx = rng.choice(N_base, size=N_base - d, replace=False)
            cur = base[keep_idx].copy()
            # Find all vertices in Z_m^n non-adjacent to `cur`
            diff = np.abs(all_coords[:, None, :] - cur[None, :, :])
            diff = np.minimum(diff, m - diff)
            is_adj = np.any(np.all(diff <= 1, axis=2), axis=1)
            cand_idx = np.where(~is_adj)[0]
            rng.shuffle(cand_idx)
            cur_list = [tuple(map(int, r)) for r in cur]
            cur_set = set(cur_list)
            for idx in cand_idx:
                pt = tuple(map(int, all_coords[idx]))
                if pt in cur_set:
                    continue
                # Check adjacency against newly added points
                ok = True
                for q in cur_list:
                    if all(min(abs(pt[k] - q[k]), m - abs(pt[k] - q[k])) <= 1 for k in range(n)):
                        ok = False
                        break
                if ok:
                    cur_list.append(pt)
                    cur_set.add(pt)
            fz = frozenset(cur_set)
            if fz not in seen_sets and not cur_set.issubset(base_set):
                seen_sets.add(fz)
                out.append((f"swap_d{d}_t{t}_{len(cur_list)}", np.array(sorted(cur_list), dtype=np.int64)))
    return out


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261202)
    print("=" * 102)
    print("probe_global_expander_and_sigma.py — Cycle 12 Targets B & D: Contact Expansion vs Petz D2^sig")
    print("=" * 102)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    # 1. Benchmarks & Product Controls
    skew_99 = [(x0, w[0], w[1], w[2]) for x0 in (0, 2, 4) for w in c7_cube]
    bench_targets = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("SKEW024_C7_cube(99)", skew_99, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("PROD_C7_sqx3(330)", prod_pts(c7_sq, c7_cube), 7),
        ("C7_p5(367)", c7_p5, 7),
    ]
    print("\n--- 1. Benchmark & Product Controls ---")
    bench_rows: List[Dict[str, Any]] = []
    for nm, pts, m in bench_targets:
        r = analyze_expander_and_sigma(nm, pts, m)
        bench_rows.append(r)
        print(
            f"  {nm:20s} | wh0={r['wh0']:.4f} | deg/n={r['deg1_over_n']:.3f} kap/n={r['kappa_over_n']:.4f} | "
            f"lam2={r['lam2_L']:6.3f} lam2w={r['lam2_Lw']:.4f} | k2sh={r['k2_share']:.4f} | "
            f"||hP||2={r['hP2_over_N']:.4f} leakP={r['leak_P']:.4f} | "
            f"dD2={r['dD2_sig']:+.5f} purK05={r['purity_K05_per_n']:.4f}"
        )

    # 2. ALL 1,016 C7^3 Orbits + 20 Greedy Maximal C7^3 Sets
    print("\n--- 2. ALL 1,016 Aut(C7^3) Orbits (33) vs 20 Greedy Maximal Sets ---")
    orb_rows = [analyze_expander_and_sigma(f"orb_{oid}", orb, 7, check_indep=False) for oid, orb in enumerate(orbits)]
    grd_rows = [analyze_expander_and_sigma(f"greedy_{s}", greedy_maximal_c7_cube(100 + s), 7) for s in range(20)]

    # Sort orbits by wh0? All 33! Sort by dD2_sig and lam2_L
    def summarize_group(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
        keys = ("N", "wh0", "deg1_over_n", "kappa_over_n", "lam2_L", "lam2_Lw", "k2_share", "hP2_over_N", "leak_P", "dD2_sig", "purity_K05_per_n")
        return {
            k: [round(float(min(r[k] for r in rows)), 5), round(float(np.mean([r[k] for r in rows])), 5), round(float(max(r[k] for r in rows)), 5)]
            for k in keys
        }

    orb_sum = summarize_group(orb_rows)
    grd_sum = summarize_group(grd_rows)
    # Correlations across 1,016 orbits
    lam2_arr = np.array([r["lam2_L"] for r in orb_rows])
    dD2_arr = np.array([r["dD2_sig"] for r in orb_rows])
    k2sh_arr = np.array([r["k2_share"] for r in orb_rows])
    leak_arr = np.array([r["leak_P"] for r in orb_rows])
    hP2_arr = np.array([r["hP2_over_N"] for r in orb_rows])
    pur_arr = np.array([r["purity_K05_per_n"] for r in orb_rows])

    orb_corrs = {
        "corr(lam2_L, dD2_sig)": float(np.corrcoef(lam2_arr, dD2_arr)[0, 1]),
        "corr(lam2_L, purity_K05)": float(np.corrcoef(lam2_arr, pur_arr)[0, 1]),
        "corr(k2_share, dD2_sig)": float(np.corrcoef(k2sh_arr, dD2_arr)[0, 1]),
        "corr(leak_P, dD2_sig)": float(np.corrcoef(leak_arr, dD2_arr)[0, 1]),
        "corr(hP2_over_N, dD2_sig)": float(np.corrcoef(hP2_arr, dD2_arr)[0, 1]),
    }
    print(f"  1,016 Orbits: {orb_sum}")
    print(f"  1,016 Corrs : { {k: round(v, 4) for k, v in orb_corrs.items()} }")
    print(f"  20 Greedy   : {grd_sum}")

    # 3. Near-Optimal Non-Product Perturbations on C7^3 (30..32) and C7^4 (104..107)
    print("\n--- 3. Near-Optimal Perturbations: C7^3 (30..32) & C7^4 (104..107) ---")
    c7_3_perts = make_local_swap_perturbations(c7_cube, 7, 3, drop_counts=(4, 5, 6, 8), rng=rng, trials=12)
    c7_3_rows = []
    for nm, pset in c7_3_perts:
        if 30 <= len(pset) <= 32:
            c7_3_rows.append(analyze_expander_and_sigma(f"c7_3_{nm}", pset, 7))
    for sz in (30, 31, 32):
        sub = [r for r in c7_3_rows if r["N"] == sz]
        if sub:
            s_sum = summarize_group(sub)
            n_swap = sum(1 for r in sub if "swap_" in r["name"])
            print(
                f"  C7^3 N={sz} (k={len(sub):2d}, swaps={n_swap:2d}): wh0={s_sum['wh0'][1]:.4f}, deg/n={s_sum['deg1_over_n']}, "
                f"lam2_L={s_sum['lam2_L']}, k2sh={s_sum['k2_share'][1]:.4f}, leakP={s_sum['leak_P'][1]:.4f}, "
                f"dD2={s_sum['dD2_sig']}"
            )

    c7_4_perts = make_local_swap_perturbations(c7_p4, 7, 4, drop_counts=(8, 12, 16, 20), rng=rng, trials=12)
    c7_4_rows = []
    for nm, pset in c7_4_perts:
        if 103 <= len(pset) <= 107:
            c7_4_rows.append(analyze_expander_and_sigma(f"c7_4_{nm}", pset, 7))
    for sz in sorted({r["N"] for r in c7_4_rows}):
        sub = [r for r in c7_4_rows if r["N"] == sz]
        s_sum = summarize_group(sub)
        n_swap = sum(1 for r in sub if "swap_" in r["name"])
        print(
            f"  C7^4 N={sz} (k={len(sub):2d}, swaps={n_swap:2d}): wh0={s_sum['wh0'][1]:.4f}, deg/n={s_sum['deg1_over_n']}, "
            f"lam2_L={s_sum['lam2_L']}, k2sh={s_sum['k2_share'][1]:.4f}, leakP={s_sum['leak_P'][1]:.4f}, "
            f"dD2={s_sum['dD2_sig']}"
        )

    out_path = C7_NEW_MATH / "cycle12" / "coder" / "probe_global_expander_and_sigma_results.json"
    out_path.write_text(
        json.dumps(
            {
                "benchmarks": bench_rows,
                "orbits_1016_summary": orb_sum,
                "orbits_1016_corrs": orb_corrs,
                "greedy_20_summary": grd_sum,
                "c7_3_perturbations": c7_3_rows,
                "c7_4_perturbations": c7_4_rows,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
