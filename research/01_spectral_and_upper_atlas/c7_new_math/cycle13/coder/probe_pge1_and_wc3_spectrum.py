#!/usr/bin/env python3
"""
probe_pge1_and_wc3_spectrum.py — Cycle 13 Targets A, C, D Probe (`@lab-coder`)

Computes:
  1. Exact P = P_{>=1} sqcup P_{<1} split (Lambda(xi) >= 1 vs < 1):
       ||h_{P>=1}||^2/|I|, ||h_{P<1}||^2/|I|, e_{lam,P>=1}/|I|, e_{lam,P<1}/|I|,
       leak_{P>=1}, leak_{P<1}.
  2. Dist-3 contact subgraph G_{c,3} (W_{c,3}):
       deg_3/n, deg3_max, kappa_3/n, ||W_{c,3}||_2, Wc3_lmin, Wc3_lmax,
       lam2(L_{c,3}), lam2(L_{W_{c,3}}), n_comp(G_{c,3}), max_comp_frac,
       per-vertex corr(k2_x, k3_x) and var(k3_x).
  3. Exact p_I(w) weight cumulants:
       wh[0], E[w]/n, Var(w)/n, skew(w), kurt_excess(w).

Tested across:
  - Mandatory controls: C5_sq(5), C5_p4(25), C5^4_lin25(25), C5^6_lin125(125)
  - C7 optimal & product controls: C7_sq(10), PROD_C7_sq^2(100), SKEW024_C7_cube(99),
    C7_cube(33) + orbits #0,#91,#419,#928, C7_p4(108), PROD_C7_sqx3(330), C7_p5(367)
  - Ensembles: ALL 1,016 C7^3 orbits, 20 greedy C7^3 sets, C7^4(103..107) perturbations.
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

import itertools
import json
import math
import time
from collections import deque
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE8_PACK, CYCLE12_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import make_local_swap_perturbations, verify_edge_free_cycle_pow  # noqa: E402
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from verify_cycle8_packing import lovasz_M_dual, prod_pts  # noqa: E402


def build_c5_linear_code(gen_mat: Sequence[Sequence[int]]) -> np.ndarray:
    G = np.asarray(gen_mat, dtype=np.int64)
    k = G.shape[0]
    u = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int64)
    return (u @ G) % 5


def connected_components_summary(adj_bool: np.ndarray) -> Tuple[int, float]:
    N = adj_bool.shape[0]
    seen = [False] * N
    comp_sizes: List[int] = []
    for start in range(N):
        if seen[start]:
            continue
        seen[start] = True
        q = deque([start])
        sz = 0
        while q:
            u = q.popleft()
            sz += 1
            for v in np.flatnonzero(adj_bool[u]):
                vi = int(v)
                if not seen[vi]:
                    seen[vi] = True
                    q.append(vi)
        comp_sizes.append(sz)
    return len(comp_sizes), float(max(comp_sizes)) / float(N)


_LAM1_CACHE: Dict[int, np.ndarray] = {}


def _get_lam1(m: int) -> np.ndarray:
    if m not in _LAM1_CACHE:
        M_dual = lovasz_M_dual(m)
        lam1 = np.fft.fft(M_dual[0]).real
        lam1[np.abs(lam1) < 1e-13] = 0.0
        _LAM1_CACHE[m] = lam1
    return _LAM1_CACHE[m]


def analyze_pge1_and_wc3(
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
    lam1 = _get_lam1(m)

    # 1. Exact Fourier & P = P_{>=1} sqcup P_{<1} split
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    W = np.abs(f) ** 2
    norm_fac = float((m ** n) * N)

    Ld = lam1
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1)
    p_dist = (W * Ld) / norm_fac
    assert abs(float(np.sum(p_dist)) - 1.0) < 1e-7

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    wt_arr = np.sum(K_mat != 0, axis=1).reshape((m,) * n).astype(float)

    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_N = c_null >= 1
    is_P = (c_null == 0) & (~is_dc)
    is_P_ge1 = is_P & (Ld >= 1.0 - 1e-12)
    is_P_lt1 = is_P & (Ld < 1.0 - 1e-12)

    hP_ge1_over_N = float(np.sum(W[is_P_ge1])) / norm_fac
    hP_lt1_over_N = float(np.sum(W[is_P_lt1])) / norm_fac
    hP2_over_N = hP_ge1_over_N + hP_lt1_over_N

    elam_P_ge1_over_N = float(np.sum(p_dist[is_P_ge1]))
    elam_P_lt1_over_N = float(np.sum(p_dist[is_P_lt1]))
    elam_P_over_N = elam_P_ge1_over_N + elam_P_lt1_over_N

    h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    F_NN = np.fft.fftn(h_N ** 2)
    W_NN = np.abs(F_NN) ** 2
    leak_P_ge1 = float(np.sum(W_NN[is_P_ge1])) / norm_fac
    leak_P_lt1 = float(np.sum(W_NN[is_P_lt1])) / norm_fac
    leak_P = leak_P_ge1 + leak_P_lt1

    # 2. p_I(w) cumulants
    wh0 = float(p_dist[(0,) * n])
    mu_w = float(np.sum(p_dist * wt_arr))
    dw = wt_arr - mu_w
    var_w = float(np.sum(p_dist * (dw ** 2)))
    if var_w > 1e-12:
        sd = math.sqrt(var_w)
        skew_w = float(np.sum(p_dist * (dw ** 3))) / (sd ** 3)
        kurt_w = float(np.sum(p_dist * (dw ** 4))) / (var_w ** 2) - 3.0
    else:
        skew_w = 0.0
        kurt_w = 0.0

    # 3. Dist-3 contact subgraph G_{c,3} (W_{c,3})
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

    k2_vec = np.sum(Wc2, axis=1)
    k3_vec = np.sum(Wc3, axis=1)
    deg3_vec = np.sum(is_dist3, axis=1)

    deg3_over_n = float(np.mean(deg3_vec)) / float(n)
    deg3_max = int(np.max(deg3_vec))
    k3_over_n = float(np.mean(k3_vec)) / float(n)
    k2_over_n = float(np.mean(k2_vec)) / float(n)
    var_k3 = float(np.var(k3_vec))

    if np.std(k2_vec) > 1e-12 and np.std(k3_vec) > 1e-12:
        corr_k2_k3 = float(np.corrcoef(k2_vec, k3_vec)[0, 1])
    else:
        corr_k2_k3 = 0.0

    A3 = is_dist3.astype(float)
    Lc3 = np.diag(deg3_vec.astype(float)) - A3
    ev_Lc3 = np.linalg.eigvalsh(Lc3)
    lam2_Lc3 = float(ev_Lc3[1]) if N >= 2 else 0.0

    Lw3 = np.diag(k3_vec) - Wc3
    ev_Lw3 = np.linalg.eigvalsh(Lw3)
    lam2_Lw3 = float(ev_Lw3[1]) if N >= 2 else 0.0

    ev_Wc3 = np.linalg.eigvalsh(Wc3)
    wc3_lmin = float(ev_Wc3[0])
    wc3_lmax = float(ev_Wc3[-1])
    wc3_norm2 = max(abs(wc3_lmin), abs(wc3_lmax))
    n_comp_c3, max_comp_frac_c3 = connected_components_summary(is_dist3)

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": wh0,
        "hP2_over_N": hP2_over_N,
        "hP_ge1_over_N": hP_ge1_over_N,
        "hP_lt1_over_N": hP_lt1_over_N,
        "elam_P_over_N": elam_P_over_N,
        "elam_P_ge1_over_N": elam_P_ge1_over_N,
        "elam_P_lt1_over_N": elam_P_lt1_over_N,
        "leak_P": leak_P,
        "leak_P_ge1": leak_P_ge1,
        "leak_P_lt1": leak_P_lt1,
        "deg3_over_n": deg3_over_n,
        "deg3_max": deg3_max,
        "k3_over_n": k3_over_n,
        "k2_over_n": k2_over_n,
        "var_k3": var_k3,
        "corr_k2_k3_vtx": corr_k2_k3,
        "Wc3_lmin": wc3_lmin,
        "Wc3_lmax": wc3_lmax,
        "Wc3_norm2": wc3_norm2,
        "lam2_Lc3": lam2_Lc3,
        "lam2_Lw3": lam2_Lw3,
        "n_comp_c3": n_comp_c3,
        "max_comp_frac_c3": max_comp_frac_c3,
        "E_w_over_n": mu_w / float(n),
        "Var_w_over_n": var_w / float(n),
        "skew_w": skew_w,
        "kurt_excess_w": kurt_w,
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261203)
    print("=" * 108)
    print("probe_pge1_and_wc3_spectrum.py — Cycle 13 Targets A, C, D")
    print("=" * 108)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])

    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    skew_99 = [(x0, w[0], w[1], w[2]) for x0 in (0, 2, 4) for w in c7_cube]

    bench_specs = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("SKEW024_C7_cube(99)", skew_99, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_cube_orb0(33)", orbits[0], 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("C7_p4(108)", c7_p4, 7),
        ("PROD_C7_sqx3(330)", prod_pts(c7_sq, c7_cube), 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    print("\n--- 1. P_{>=1} sqcup P_{<1} Split & p_I(w) Cumulants ---")
    bench_rows: List[Dict[str, Any]] = []
    for nm, pts, m in bench_specs:
        r = analyze_pge1_and_wc3(nm, pts, m)
        bench_rows.append(r)
        print(
            f"  {nm:19s} | wh0={r['wh0']:.4f} | hP>=1={r['hP_ge1_over_N']:.4f} hP<1={r['hP_lt1_over_N']:.4f} | "
            f"e>=1={r['elam_P_ge1_over_N']:.4f} e<1={r['elam_P_lt1_over_N']:.4f} | "
            f"lk>=1={r['leak_P_ge1']:.4f} lk<1={r['leak_P_lt1']:.4f} | "
            f"Ew/n={r['E_w_over_n']:.4f} Vw/n={r['Var_w_over_n']:.4f} sk={r['skew_w']:+.3f} ku={r['kurt_excess_w']:+.3f}"
        )

    print("\n--- 2. Dist-3 Contact Subgraph G_{c,3} (W_{c,3}) ---")
    for r in bench_rows:
        print(
            f"  {r['name']:19s} | deg3/n={r['deg3_over_n']:.4f} (max={r['deg3_max']:2d}) k3/n={r['k3_over_n']:.4f} | "
            f"Wc3=[{r['Wc3_lmin']:+.4f}, {r['Wc3_lmax']:+.4f}] ||Wc3||={r['Wc3_norm2']:.4f} | "
            f"lam2_c3={r['lam2_Lc3']:6.3f} lam2_w3={r['lam2_Lw3']:.4f} | "
            f"comp={r['n_comp_c3']:3d} max%={r['max_comp_frac_c3']:.3f} r(k2,k3)={r['corr_k2_k3_vtx']:+.3f}"
        )

    # 3. Ensembles: 1,016 orbits, 20 greedy, C7^4(103..107) perturbations
    orb_rows = [analyze_pge1_and_wc3(f"orb_{oid}", orb, 7, check_indep=False) for oid, orb in enumerate(orbits)]
    grd_rows = [analyze_pge1_and_wc3(f"greedy_{s}", greedy_maximal_c7_cube(100 + s), 7) for s in range(20)]

    c7_4_perts = make_local_swap_perturbations(c7_p4, 7, 4, drop_counts=(8, 12, 16, 20), rng=rng, trials=12)
    c7_4_rows = [analyze_pge1_and_wc3(f"c7_4_{nm}", pset, 7) for nm, pset in c7_4_perts if 103 <= len(pset) <= 107]

    def summarize(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
        keys = (
            "wh0", "hP_ge1_over_N", "hP_lt1_over_N", "elam_P_ge1_over_N", "elam_P_lt1_over_N",
            "leak_P_ge1", "leak_P_lt1", "deg3_over_n", "k3_over_n", "Wc3_norm2",
            "lam2_Lc3", "lam2_Lw3", "n_comp_c3", "max_comp_frac_c3", "corr_k2_k3_vtx",
            "E_w_over_n", "Var_w_over_n", "skew_w", "kurt_excess_w",
        )
        return {
            k: [round(float(min(r[k] for r in rows)), 5), round(float(np.mean([r[k] for r in rows])), 5), round(float(max(r[k] for r in rows)), 5)]
            for k in keys
        }

    orb_sum = summarize(orb_rows)
    grd_sum = summarize(grd_rows)
    c7_4_sum = summarize(c7_4_rows) if c7_4_rows else {}

    print("\n--- 3. Ensemble Summaries ---")
    print(f"  1,016 Orbits (C7^3): {orb_sum}")
    print(f"  20 Greedy    (C7^3): {grd_sum}")
    print(f"  C7^4 Pert ({len(c7_4_rows):2d},103..107): {c7_4_sum}")

    out_path = C7_NEW_MATH / "cycle13" / "coder" / "probe_pge1_and_wc3_spectrum_results.json"
    out_path.write_text(
        json.dumps(
            {
                "benchmarks": bench_rows,
                "orbits_1016_summary": orb_sum,
                "greedy_20_summary": grd_sum,
                "c7_4_perturbations_summary": c7_4_sum,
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
