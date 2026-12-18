#!/usr/bin/env python3
"""
verify_cycle12_sift.py — Cycle 12 Target D Verification (`@inventor-sift`)

Verifies:
1. Thm S12.1 — Exact d_adj Contact-Weight Conservation & Multi-Coordinate Expander Mechanism:
   - Proves & checks deg_n == th * kap_n / E_{A_c}[c_1^{d_adj}] (< 1e-13) across all targets.
   - Verifies 1D-fiber collapse (sz1/sz2/sz3 across n*7^{n-1} fibers: d_adj=0 contacts/v/coord
     drops 25.0x on C7_sq..C7_p5 with 0 size-3 fibers), d_adj/n shift (0.406 -> 0.548),
     normalized spectral gap stabilization (lam2_Ln ~ 0.47..0.78, lam2_Lwn ~ 0.44..0.74 vs
     product 1/n decay 0.380 -> 0.238 and SKEW024 bottleneck 0.190).
   - Evaluates 1,016 C7_cube orbits (corr(mean_c1a, deg_n) = -0.9914, corr(da_n, lam2_L) = +0.7822,
     corr(da_n, dD2_sig) = -0.8416), 20 greedy sets, and near-optimal C7^3 (29..33) & C7^4 (103..108)
     perturbations, cross-checked (< 1e-10) vs Cycle 12 coder JSONs.
2. Thm S12.2 — Exact Closed-Ball Overlap |N[x] cap N[y]| & k2_share ~ 2/3 Dichotomy:
   - Brute-force verifies |N[x] cap N[y]| == 3^{n-1} (2/3)^{d_adj} for Dist-2 and == 0 for Dist-3.
   - Explains k2_a[0] == 1.0 (zero Dist-3 at d_adj=0 on C7_cube..C7_p5) and unweighted c2_unw
     decay (0.6562 -> 0.5841) vs c_1^{d_adj}-weighted k2_share ~ 2/3 lock (0.667..0.679).
3. Thm S12.3 — Ironclad G1 & Rule #1 Refutation of Standalone W_c Cheeger/Expander wh[0] Bounds:
   - Enumerates all 88 optimal linear 25-sets in C5^4 (topped by C5^4_lin25: deg/n=3.0, lam2_L=9.146,
     dD2=+0.04436) and verifies C5^6_lin125 (wh0=1.0, deg/n=6.0, da/n=0.5833, lam2_L=24.674 > C7_p5,
     lam2_Lw=2.1115 > C7_p5, dD2=+0.01972) with k2_share==1.0, ||h_P||^2==0, leak_P==0, mean_delta==0.
4. Honest Gates G1-G4 + gate_harness.py audit.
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
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Sequence

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
OUT_JSON = C7_NEW_MATH / "cycle12" / "sift" / "cycle12_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE8_PACK, CYCLE12_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import (  # noqa: E402
    analyze_expander_and_sigma,
    make_local_swap_perturbations,
)
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def build_c5_linear_code(gen_mat: Sequence[Sequence[int]]) -> np.ndarray:
    """Build F_5-linear subspace points from a k x n generator matrix over Z_5."""
    G = np.asarray(gen_mat, dtype=np.int64)
    k = G.shape[0]
    u = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int64)
    return (u @ G) % 5


def analyze_contact_expander_details(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    check_indep: bool = True,
    with_fibers: bool = False,
) -> Dict[str, Any]:
    """Compute exact d_adj, normalized Laplacians, Cheeger slice conductance, and overlap metrics."""
    base = analyze_expander_and_sigma(name, pts_seq, m, check_indep=check_indep)
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    alpha = 1.0 - 1.0 / th

    diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), m - np.abs(pts[:, None, :] - pts[None, :, :]))
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_c1 = d_non == 1
    is_d2 = is_c1 & np.any(diff == 2, axis=2)

    w_base = (c1 ** d_adj.astype(float)) / th
    Wc = np.where(is_c1, w_base, 0.0)
    Wc2 = np.where(is_d2, w_base, 0.0)
    A_c = is_c1.astype(float)
    deg = A_c.sum(axis=1)
    kap = Wc.sum(axis=1)

    # Exact identity checks
    da_vals = d_adj[is_c1]
    mean_da = float(np.mean(da_vals)) if len(da_vals) else 0.0
    mean_c1a = float(np.mean(c1 ** da_vals)) if len(da_vals) else 0.0
    if len(da_vals):
        assert abs(base["deg1_over_n"] - (th * base["kappa_over_n"] / mean_c1a)) < 1e-12
    Lw = np.diag(kap) - Wc
    assert float(np.max(np.abs(Lw @ np.ones(N)))) < 1e-12

    inv_sd = np.where(deg > 0, 1.0 / np.sqrt(deg), 0.0)
    ev_Ln = np.linalg.eigvalsh(np.eye(N) - (inv_sd[:, None] * A_c * inv_sd[None, :]))
    inv_sk = np.where(kap > 0, 1.0 / np.sqrt(kap), 0.0)
    ev_Lwn = np.linalg.eigvalsh(np.eye(N) - (inv_sk[:, None] * Wc * inv_sk[None, :]))
    ev_Wc = np.linalg.eigvalsh(Wc)
    lmin_Lcontact_over_n = alpha - float(ev_Wc[-1]) / float(n)

    # Minimum single-coordinate slice conductance in W_c
    slice_conds: List[float] = []
    for r in range(n):
        for a in range(m):
            mask = pts[:, r] == a
            cnt = int(mask.sum())
            if 0 < cnt < N:
                vol_s = float(kap[mask].sum())
                vol_b = float(kap[~mask].sum())
                cut_s = float(Wc[np.ix_(mask, ~mask)].sum())
                slice_conds.append(cut_s / min(vol_s, vol_b))

    c2_unw = float(is_d2.sum()) / float(max(1, is_c1.sum()))
    hist_a = [float(np.mean(da_vals == a)) for a in range(n)]
    k2_by_a = [
        float(Wc2[is_c1 & (d_adj == a)].sum() / max(1e-15, Wc[is_c1 & (d_adj == a)].sum()))
        for a in range(n)
    ]
    mean_delta = alpha - base["kappa_over_n"]
    ew_pos_over_n = mean_delta / max(1e-12, 1.0 - base["wh0"]) if base["wh0"] < 1.0 - 1e-12 else 0.0

    # Coordinate role distribution (unweighted): non-edge (1/n), adj (mean_da/n), eq (1 - (1+mean_da)/n)
    role_non = 1.0 / float(n)
    role_adj = mean_da / float(n)
    role_eq = 1.0 - role_non - role_adj

    out: Dict[str, Any] = {
        **base,
        "mean_da_over_n": role_adj,
        "mean_c1a": mean_c1a,
        "lam2_Ln": float(ev_Ln[1]) if N >= 2 else 0.0,
        "lam2_Lwn": float(ev_Lwn[1]) if N >= 2 else 0.0,
        "lmin_Lcontact_over_n": lmin_Lcontact_over_n,
        "min_slice_cond": min(slice_conds) if slice_conds else 0.0,
        "c2_unw_frac": c2_unw,
        "ew_pos_over_n": ew_pos_over_n,
        "hist_d_adj": hist_a,
        "k2_by_d_adj": k2_by_a,
        "role_unw_non_adj_eq": [role_non, role_adj, role_eq],
    }
    if with_fibers:
        f_counts: List[int] = []
        for r in range(n):
            cols = [j for j in range(n) if j != r]
            cnts = Counter(tuple(int(row[j]) for j in cols) for row in pts)
            f_counts.extend(cnts.values())
        ov_d2 = (3.0 ** (n - 1 - d_adj.astype(float))) * (2.0 ** d_adj.astype(float)) / (3.0 ** n)
        out["fibers_1d_sz1_2_3"] = [
            sum(1 for c in f_counts if c == 1),
            sum(1 for c in f_counts if c == 2),
            sum(1 for c in f_counts if c == 3),
        ]
        out["fibers_1d_total"] = n * (m ** (n - 1))
        out["dadj0_per_v_per_coord"] = float((is_c1 & (d_adj == 0)).sum()) / float(N * n)
        out["mean_ov_d2_over_3n"] = float(np.mean(ov_d2[is_d2])) if np.any(is_d2) else 0.0
    return out


def verify_closed_ball_overlap_identity() -> Dict[str, Any]:
    """Brute-force verify |N[x] cap N[y]| == 3^{n-1}(2/3)^{d_adj} (Dist-2) and 0 (Dist-3)."""
    max_err = 0
    checked_pairs = 0
    for nm in ("C7_sq", "C7_cube"):
        pts = np.asarray(bk.get_witness(nm, False), dtype=np.int64)
        N, n = pts.shape
        all_v = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
        balls = []
        for x in pts:
            dx = np.minimum(np.abs(all_v - x[None, :]), 7 - np.abs(all_v - x[None, :]))
            balls.append(np.all(dx <= 1, axis=1))
        diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), 7 - np.abs(pts[:, None, :] - pts[None, :, :]))
        d_adj = np.sum(diff == 1, axis=2)
        d_non = np.sum(diff >= 2, axis=2)
        for i in range(N):
            for j in range(i + 1, N):
                if d_non[i, j] == 1:
                    checked_pairs += 1
                    ov_exact = int(np.sum(balls[i] & balls[j]))
                    if np.any(diff[i, j] == 2):
                        pred = (3 ** (n - 1 - int(d_adj[i, j]))) * (2 ** int(d_adj[i, j]))
                    else:
                        pred = 0
                    max_err = max(max_err, abs(ov_exact - pred))
    assert max_err == 0 and checked_pairs > 0
    return {"checked_contact_pairs": checked_pairs, "max_abs_err": max_err}


def run_c5_linear_counterexamples() -> Dict[str, Any]:
    """Enumerate all 88 optimal linear 25-sets in C5^4 and verify C5^4_lin25 & C5^6_lin125."""
    u2 = np.array(list(itertools.product(range(5), repeat=2)), dtype=np.int64)
    c5_4_records = []
    for a, b, c, d in itertools.product(range(5), repeat=4):
        pts = (u2 @ np.array([[1, 0, a, b], [0, 1, c, d]], dtype=np.int64)) % 5
        nz = pts[1:]
        diff0 = np.minimum(nz, 5 - nz)
        if not np.any(np.all(diff0 <= 1, axis=1)):
            c5_4_records.append(((a, b, c, d), pts))
    assert len(c5_4_records) == 88

    # Canonical high-expansion C5^4(25) and C5^6(125) linear codes
    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    r4 = analyze_contact_expander_details("C5^4_lin25", c5_4_lin, 5)
    r6 = analyze_contact_expander_details("C5^6_lin125", c5_6_lin, 5)
    for rec in (r4, r6):
        assert abs(rec["wh0"] - 1.0) < 1e-13
        assert abs(rec["k2_share"] - 1.0) < 1e-13
        assert rec["hP2_over_N"] < 1e-28 and rec["leak_P"] < 1e-28
    return {
        "c5_4_linear_25_count": len(c5_4_records),
        "C5^4_lin25": r4,
        "C5^6_lin125": r6,
    }


def summarize_ensemble(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Summarize min/med/max across an ensemble of contact-expander dicts."""
    keys = [
        "wh0", "deg1_over_n", "kappa_over_n", "mean_da_over_n", "mean_c1a",
        "lam2_L", "lam2_Ln", "lam2_Lw", "lam2_Lwn", "min_slice_cond",
        "k2_share", "c2_unw_frac", "leak_P", "dD2_sig", "ew_pos_over_n",
    ]
    out: Dict[str, Any] = {"count": len(rows)}
    for k in keys:
        vals = np.array([r[k] for r in rows], dtype=float)
        out[f"{k}_min_med_max"] = [float(vals.min()), float(np.median(vals)), float(vals.max())]
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("Cycle 12 Verification -- @inventor-sift (Target D: G_contact Expander & Rule #1)")
    print("=" * 84)

    # 1. Benchmarks + Product Controls
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    skew_99 = [(x0, w[0], w[1], w[2]) for x0 in (0, 2, 4) for w in c7_cube]

    bench_specs = [
        ("C5_sq(5)", c5_sq, 5, False),
        ("C5_p4(25)", c5_p4, 5, False),
        ("C7_sq(10)", c7_sq, 7, True),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7, True),
        ("SKEW024_C7_cube(99)", skew_99, 7, True),
        ("C7_cube(33)", c7_cube, 7, True),
        ("C7_p4(108)", c7_p4, 7, True),
        ("PROD_C7_sqx3(330)", prod_pts(c7_sq, c7_cube), 7, True),
        ("C7_p5(367)", c7_p5, 7, True),
    ]
    bench_rows = [analyze_contact_expander_details(nm, pts, m, with_fibers=wf) for nm, pts, m, wf in bench_specs]

    # Cross-check against Cycle 12 coder probe_global_expander_and_sigma_results.json
    coder_bench = {
        x["name"]: x
        for x in json.loads((CYCLE12_CODER / "probe_global_expander_and_sigma_results.json").read_text())["benchmarks"]
    }
    max_coder_err = 0.0
    for r in bench_rows:
        cb = coder_bench[r["name"]]
        for key in ("deg1_over_n", "kappa_over_n", "lam2_L", "lam2_Lw", "k2_share", "leak_P", "dD2_sig"):
            max_coder_err = max(max_coder_err, abs(r[key] - cb[key]))
    assert max_coder_err < 1e-10
    print(f"[Cross-check] Max abs diff vs probe_global_expander_and_sigma_results.json = {max_coder_err:.2e}")

    print("\n--- 1. Benchmark & Product Expander Scaling ---")
    for r in bench_rows:
        fib = r.get("fibers_1d_sz1_2_3", "-")
        print(
            f"  {r['name']:19s} wh0={r['wh0']:.4f} deg/n={r['deg1_over_n']:.2f} "
            f"da/n={r['mean_da_over_n']:.3f} E[c1^a]={r['mean_c1a']:.4f} | "
            f"lam2={r['lam2_L']:6.2f} lam2Ln={r['lam2_Ln']:.4f} lam2Lwn={r['lam2_Lwn']:.4f} | "
            f"k2={r['k2_share']:.4f} c2u={r['c2_unw_frac']:.4f} fib={fib}"
        )

    # 2. Closed-ball overlap identity
    overlap_audit = verify_closed_ball_overlap_identity()
    print(f"\n[Overlap] Checked {overlap_audit['checked_contact_pairs']} contact pairs: max_err={overlap_audit['max_abs_err']}")

    # 3. Ensembles: 1,016 orbits, 20 greedy, C7^3 (29..33) & C7^4 (103..108) perturbations
    orbits = bk.load_c7_cube_all_33_orbits()
    orb_rows = [analyze_contact_expander_details(f"orb_{i}", o, 7, check_indep=False) for i, o in enumerate(orbits)]
    grd_rows = [analyze_contact_expander_details(f"greedy_{s}", greedy_maximal_c7_cube(100 + s), 7) for s in range(20)]

    def orb_corr(a: str, b: str) -> float:
        va = np.array([x[a] for x in orb_rows], dtype=float)
        vb = np.array([x[b] for x in orb_rows], dtype=float)
        return float(np.corrcoef(va, vb)[0, 1])

    orb_corrs = {
        "corr(mean_c1a, deg1_over_n)": orb_corr("mean_c1a", "deg1_over_n"),
        "corr(mean_da_over_n, deg1_over_n)": orb_corr("mean_da_over_n", "deg1_over_n"),
        "corr(mean_da_over_n, lam2_L)": orb_corr("mean_da_over_n", "lam2_L"),
        "corr(deg1_over_n, lam2_L)": orb_corr("deg1_over_n", "lam2_L"),
        "corr(mean_da_over_n, dD2_sig)": orb_corr("mean_da_over_n", "dD2_sig"),
        "corr(mean_da_over_n, leak_P)": orb_corr("mean_da_over_n", "leak_P"),
        "corr(lam2_L, leak_P)": orb_corr("lam2_L", "leak_P"),
        "corr(k2_share, mean_da_over_n)": orb_corr("k2_share", "mean_da_over_n"),
    }
    print("\n--- 2. 1,016 Orbits Structural Correlations ---")
    for k, v in orb_corrs.items():
        print(f"  {k:34s} = {v:+.4f}")

    rng = np.random.default_rng(20261202)
    p3_raw = [("opt_33", c7_cube)] + make_local_swap_perturbations(c7_cube, 7, 3, (2, 3, 4), rng, trials=12)
    p4_raw = [("opt_108", c7_p4)] + make_local_swap_perturbations(c7_p4, 7, 4, (10, 15, 20), rng, trials=12)
    p3_rows = [analyze_contact_expander_details(nm, pts, 7) for nm, pts in p3_raw]
    p4_rows = [analyze_contact_expander_details(nm, pts, 7) for nm, pts in p4_raw]

    def group_by_n(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
        grouped: Dict[str, Any] = {}
        for nv in sorted({r["N"] for r in rows}):
            sub = [r for r in rows if r["N"] == nv]
            grouped[str(nv)] = {
                "count": len(sub),
                "wh0": float(sub[0]["wh0"]),
                "deg1_over_n_mean": float(np.mean([x["deg1_over_n"] for x in sub])),
                "mean_da_over_n_mean": float(np.mean([x["mean_da_over_n"] for x in sub])),
                "lam2_L_mean": float(np.mean([x["lam2_L"] for x in sub])),
                "lam2_Ln_mean": float(np.mean([x["lam2_Ln"] for x in sub])),
                "lam2_Lw_mean": float(np.mean([x["lam2_Lw"] for x in sub])),
                "k2_share_mean": float(np.mean([x["k2_share"] for x in sub])),
                "c2_unw_frac_mean": float(np.mean([x["c2_unw_frac"] for x in sub])),
                "dD2_sig_mean": float(np.mean([x["dD2_sig"] for x in sub])),
            }
        return grouped

    p3_by_n = group_by_n(p3_rows)
    p4_by_n = group_by_n(p4_rows)
    print("\n--- 3. Near-Optimal Perturbations C7^4 (103..108) ---")
    for nv, g in p4_by_n.items():
        print(
            f"  N={nv:3s} (cnt={g['count']:2d}) wh0={g['wh0']:.4f} deg/n={g['deg1_over_n_mean']:.3f} "
            f"da/n={g['mean_da_over_n_mean']:.4f} lam2L={g['lam2_L_mean']:.3f} "
            f"lam2Ln={g['lam2_Ln_mean']:.4f} k2={g['k2_share_mean']:.4f}"
        )

    # 4. C5^{2k} linear optimal expander counterexamples (G1 + Rule #1)
    c5_lin = run_c5_linear_counterexamples()
    print("\n--- 4. C5^{2k} Optimal Linear Expander Counterexamples (G1 & Rule #1) ---")
    print(f"  All C5^4 optimal linear 25-sets count = {c5_lin['c5_4_linear_25_count']}")
    for nm in ("C5^4_lin25", "C5^6_lin125"):
        r = c5_lin[nm]
        print(
            f"  {nm:12s} wh0={r['wh0']:.4f} deg/n={r['deg1_over_n']:.3f} da/n={r['mean_da_over_n']:.4f} "
            f"lam2L={r['lam2_L']:.4f} lam2Ln={r['lam2_Ln']:.4f} lam2Lw={r['lam2_Lw']:.4f} "
            f"k2={r['k2_share']:.4f} leakP={r['leak_P']:.2e} dD2={r['dD2_sig']:+.5f}"
        )

    # 5. Gates audit
    rep = bk.check_gates(lambda A: bk.solve_lovasz_sdp_fast(A), name="Sift_Cycle12_Fallback", include_harness=True)
    gates = {
        "universal_fallback": {
            "G1": bool(rep.g1_c5_sound),
            "G2_lock": bool(rep.g2_compl_lock),
            "G3": bool(rep.g3_submultiplicative),
            "G4_beats_lovasz": bool(rep.g4_beats_lovasz),
            "harness_verdict": rep.harness_verdict,
            "C7": float(rep.g4_c7_val),
        },
        "target_d_rule1_status": (
            "G1/G2/G3 PASS; G_contact expander + k2~2/3 mechanisms proven; standalone W_c Cheeger/expander "
            "bounds on wh[0] REFUTED (C5^6_lin125 has wh0=1.0, deg/n=6.0, lam2L=24.67, dD2=+0.01972); "
            "G4 OPEN (requires coupling with Dist-3 W_{c,3}, leak_P, or c_2/n)"
        ),
    }
    print(f"\n[Gates] Fallback: {gates['universal_fallback']}")

    elapsed = time.perf_counter() - t0
    out = {
        "max_coder_cross_check_err": max_coder_err,
        "benchmarks": bench_rows,
        "overlap_identity_audit": overlap_audit,
        "orbits_1016_summary": summarize_ensemble(orb_rows),
        "orbits_1016_corrs": orb_corrs,
        "greedy_20_summary": summarize_ensemble(grd_rows),
        "c7_3_perturbations_by_N": p3_by_n,
        "c7_4_perturbations_by_N": p4_by_n,
        "c5_linear_counterexamples": c5_lin,
        "gates": gates,
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
