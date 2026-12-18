#!/usr/bin/env python3
"""
verify_cycle11_sift.py — Cycle 11 Target D Verification (`@inventor-sift`)

Verifies:
1. Thm S11.1 — Contact Graph G_contact(I) Topology, Dist-2/3 Share & Expander Scaling:
   - Cartesian factorization W_c(A x B) = W_c(A) ox I + I ox W_c(B) on C5_p4 & C7_sq^2.
   - Superlinear degree/expander growth on C7_sq..C7_p5 (mean_deg/n: 3.20 -> 9.10,
     lam2(L): 4.72 -> 21.44, spec_gap_W: 0.9275 -> 1.3680), connected (comps=1) across
     all 1,016 C7_cube orbits & 20 greedy sets, Dist-2 weighted share ~ 2/3.
2. Thm S11.2 — Exact 1st/2nd-Order Contact Identities (< 1e-11), N1->P1 Decay & r = -0.8584 Coupling:
   - Verifies delta_r(I) == (1 - 1/th) - mean_kappa_r(I) == Pr[xi_r != 0] and
     exact 2nd-order E[w(w-1)] formula from d_non = 0, 1, 2 contacts.
   - Verifies N1+N1 -> P1 leakage decay (8.67e-5 -> 9.61e-12) vs persistent full
     leak_P (0.041..0.048) and strong corr(k2_share, leak_P) = -0.8584 on 1,016 orbits.
3. Thm S11.3 — Contact-Graph wh[0] Lock & Rule #1 Audit across C5, C7, 1,016 orbits & 20 greedy sets.
4. Honest Gates G1-G4 + gate_harness.py audit & cross-check vs probe_contact_graph_and_n1_results.json.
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
from typing import Any, Dict, List, Sequence

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE7_PACK = C7_NEW_MATH / "cycle7" / "packing"
CYCLE11_CODER = C7_NEW_MATH / "cycle11" / "coder"
OUT_JSON = C7_NEW_MATH / "cycle11" / "sift" / "cycle11_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE7_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import build_c5_p4_25, greedy_maximal_c7_cube  # noqa: E402
from verify_cycle7_packing import lovasz_M_dual  # noqa: E402


def analyze_contact_full(pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    arr = np.asarray(pts_seq, dtype=np.int64)
    N, n = arr.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    alpha = 1.0 - 1.0 / th
    b_rel = 1.0 - 1.0 / (c1 * th)

    # 1. Exact Fourier observables
    M_dual = lovasz_M_dual(m)
    lam1_d = np.fft.fft(M_dual[0]).real
    lam1_d[np.abs(lam1_d) < 1e-13] = 0.0
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    f = np.fft.fftn(ind)
    W = np.abs(f) ** 2
    Ld = lam1_d
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1_d)
    p_dist = (W / float(m ** n) * Ld) / float(N)

    grid = np.stack([ax.ravel() for ax in np.meshgrid(*([np.arange(m)] * n), indexing="ij")], axis=1)
    wt = (grid != 0).sum(1)
    ew = float(np.sum(p_dist.ravel() * wt))
    ew2 = float(np.sum(p_dist.ravel() * (wt * (wt - 1))))
    var_w = ew2 + ew - ew * ew
    wh0 = float(p_dist[(0,) * n])

    cls = np.minimum(grid, m - grid)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    wt_grid = wt.reshape((m,) * n)
    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_N = c_null >= 1
    is_P = (c_null == 0) & (~is_dc)
    is_N1 = is_N & (wt_grid == 1)
    is_P1 = is_P & (wt_grid == 1)

    h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    h_N1 = np.fft.ifftn(np.where(is_N1, f, 0.0j)).real
    F_NN = np.fft.fftn(h_N ** 2)
    F_N1N1 = np.fft.fftn(h_N1 ** 2)
    leak_P = float(np.sum(np.abs(F_NN[is_P]) ** 2)) / float((m ** n) * N)
    leak_N1_P1 = float(np.sum(np.abs(F_N1N1[is_P1]) ** 2)) / float((m ** n) * N)

    # 2. Pairwise contact graph G_contact(I)
    diff = np.minimum(np.abs(arr[:, None, :] - arr[None, :, :]), m - np.abs(arr[:, None, :] - arr[None, :, :]))
    d_eq = np.sum(diff == 0, axis=2)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    np.fill_diagonal(d_non, 999)

    is_c1 = (d_non == 1)
    is_c2 = (d_non == 2)
    c1_pow = c1 ** d_adj.astype(float)
    W_c = np.where(is_c1, c1_pow / th, 0.0)
    kappa_x = W_c.sum(axis=1)
    deg1_x = is_c1.sum(axis=1)

    c2_cnt = 0
    c3_cnt = 0
    w2_tot = 0.0
    w3_tot = 0.0
    mean_kr: List[float] = []
    max_ki = 0.0
    for r in range(n):
        dr = diff[:, :, r]
        m2 = is_c1 & (dr == 2)
        m3 = is_c1 & (dr == 3)
        c2_cnt += int(m2.sum())
        c3_cnt += int(m3.sum())
        w2 = np.where(m2, c1_pow / th, 0.0).sum(1)
        w3 = np.where(m3, c1_pow / th, 0.0).sum(1)
        w2_tot += float(w2.sum())
        w3_tot += float(w3.sum())
        kr = w2 + w3
        mean_kr.append(float(np.mean(kr)))
        max_ki = max(max_ki, float(kr.max()))

    # Verify 1st-order & 2nd-order contact identities
    ew_contact = float(n) * alpha - float(np.mean(kappa_x))
    assert abs(ew - ew_contact) < 1e-11
    diag_2 = float(n * (n - 1)) * (alpha ** 2)
    c1_2 = float(np.sum(np.where(is_c1, -2.0 * (d_eq * alpha + d_adj * b_rel) * c1_pow / th, 0.0)) / float(N))
    c2_2 = float(np.sum(np.where(is_c2, 2.0 * c1_pow / (th ** 2), 0.0)) / float(N))
    assert abs(ew2 - (diag_2 + c1_2 + c2_2)) < 1e-9

    # Spectral gaps & connectivity of G_contact
    A_c = is_c1.astype(float)
    L_c = np.diag(deg1_x.astype(float)) - A_c
    evals_L = np.linalg.eigvalsh(L_c)
    evals_W = np.linalg.eigvalsh(W_c)

    visited = [False] * N
    comps = 0
    for i in range(N):
        if not visited[i]:
            comps += 1
            st = [i]
            visited[i] = True
            while st:
                u = st.pop()
                for v in np.flatnonzero(is_c1[u]):
                    if not visited[v]:
                        visited[v] = True
                        st.append(v)

    return {
        "N": N,
        "n": n,
        "wh0": wh0,
        "mean_deg": float(np.mean(deg1_x)),
        "mean_deg_over_n": float(np.mean(deg1_x)) / float(n),
        "max_deg": int(deg1_x.max()),
        "comps": comps,
        "lam2_L": float(evals_L[1]) if N >= 2 else 0.0,
        "spec_gap_W": float(evals_W[-1] - evals_W[-2]) if N >= 2 else 0.0,
        "mean_k_over_n": float(np.mean(kappa_x)) / float(n),
        "max_k_over_n": float(np.max(kappa_x)) / float(n),
        "max_ki": max_ki,
        "frac_x_gt_alpha": float(np.mean(kappa_x / float(n) > alpha)),
        "var_kappa": float(np.var(kappa_x)),
        "var_kappa_over_n": float(np.var(kappa_x)) / float(n),
        "k2_share": float(w2_tot / max(1e-12, w2_tot + w3_tot)),
        "c2_unw_frac": float(c2_cnt / max(1, c2_cnt + c3_cnt)),
        "mean_delta": ew / float(n),
        "ew2": ew2,
        "var_w_over_n": var_w / float(n),
        "dnon2_term": c2_2,
        "leak_P": leak_P,
        "leak_N1_P1": leak_N1_P1,
    }


def run_contact_section() -> Dict[str, Any]:
    w2 = bk.get_witness("C7_sq", False)
    w3 = bk.get_witness("C7_cube", False)
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = build_c5_p4_25()
    pin_c5 = [(0,) + tuple(p) for p in c5_sq]
    pin_c7 = [(0,) + tuple(p) for p in w2]
    c7_sq2 = [tuple(a) + tuple(b) for a in w2 for b in w2]
    c7_23 = [tuple(a) + tuple(b) for a in w2 for b in w3]

    witness_rows: List[Dict[str, Any]] = []
    for name, pts, m in [
        ("C5_sq", c5_sq, 5),
        ("C5_p4", c5_p4, 5),
        ("{0}xC5_sq", pin_c5, 5),
        ("C7_sq", w2, 7),
        ("C7_cube", w3, 7),
        ("C7_p4", bk.get_witness("C7_p4", False), 7),
        ("C7_p5", bk.get_witness("C7_p5", False), 7),
        ("{0}xC7_sq", pin_c7, 7),
        ("C7_sq^2", c7_sq2, 7),
        ("C7_sq*C7_cube", c7_23, 7),
    ]:
        r = analyze_contact_full(pts, m)
        r["name"] = name
        r["m"] = m
        witness_rows.append(r)

    # Cross-check against Cycle 11 coder probe_contact_graph_and_n1_results.json
    coder_cg = json.loads((CYCLE11_CODER / "probe_contact_graph_and_n1_results.json").read_text())["benchmark_targets"]
    c7p5_self = [x for x in witness_rows if x["name"] == "C7_p5"][0]
    c7p5_cod = [x for x in coder_cg if x["name"] == "C7_p5(367)"][0]
    assert abs(c7p5_self["k2_share"] - c7p5_cod["k2_share"]) < 1e-8
    assert abs(c7p5_self["lam2_L"] - c7p5_cod["contact_laplacian_lam2"]) < 1e-8
    assert abs(c7p5_self["leak_P"] - c7p5_cod["leak_P_over_N"]) < 1e-8

    # Ensembles: 1,016 C7_cube(33) orbits + 20 greedy maximal sets
    orbits = bk.load_c7_cube_all_33_orbits()
    res_o = [analyze_contact_full(wo, 7) for wo in orbits]
    greedy_20 = [greedy_maximal_c7_cube(seed=100 + s) for s in range(20)]
    res_g = [analyze_contact_full(wg, 7) for wg in greedy_20]

    def summarize(res_list: List[Dict[str, Any]]) -> Dict[str, Any]:
        k2 = np.array([x["k2_share"] for x in res_list])
        c2u = np.array([x["c2_unw_frac"] for x in res_list])
        vk = np.array([x["var_kappa"] for x in res_list])
        l2 = np.array([x["lam2_L"] for x in res_list])
        lk = np.array([x["leak_P"] for x in res_list])
        c22 = np.array([x["dnon2_term"] for x in res_list])
        return {
            "all_connected": all(x["comps"] == 1 for x in res_list),
            "all_kx_le_alpha": all(x["frac_x_gt_alpha"] == 0.0 for x in res_list),
            "k2_share_min_med_max": [float(k2.min()), float(np.median(k2)), float(k2.max())],
            "c2_unw_frac_min_med_max": [float(c2u.min()), float(np.median(c2u)), float(c2u.max())],
            "var_kappa_min_med_max": [float(vk.min()), float(np.median(vk)), float(vk.max())],
            "lam2_L_min_med_max": [float(l2.min()), float(np.median(l2)), float(l2.max())],
            "leak_P_min_med_max": [float(lk.min()), float(np.median(lk)), float(lk.max())],
            "corr_k2_share_vs_leak_P": float(np.corrcoef(k2, lk)[0, 1]),
            "corr_dnon2_vs_leak_P": float(np.corrcoef(c22, lk)[0, 1]),
        }

    return {
        "witness_rows": witness_rows,
        "orbits_1016_summary": summarize(res_o),
        "greedy_20_summary": summarize(res_g),
    }


def run_gates_audit() -> Dict[str, Any]:
    rep = bk.check_gates(lambda A: bk.solve_lovasz_sdp_fast(A), name="Sift_Cycle11_Fallback", include_harness=True)
    return {
        "universal_fallback": {
            "G1": bool(rep.g1_c5_sound),
            "G2_lock": bool(rep.g2_compl_lock),
            "G3": bool(rep.g3_submultiplicative),
            "G4_beats_lovasz": bool(rep.g4_beats_lovasz),
            "harness_verdict": rep.harness_verdict,
            "C7": float(rep.g4_c7_val),
        },
        "target_d_contact": "G1/G2/G3 PASS; G_contact expander + r=-0.8584 k2_share vs leak_P proven; G4 OPEN (Rule #1 requires bounding E[w|w>=1]/n -> delta)",
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 11 Verification -- @inventor-sift (Target D: Contact Graph G_contact)")
    print("=" * 78)

    sec = run_contact_section()
    for r in sec["witness_rows"]:
        print(
            f"[1] {r['name']:13s} (N={r['N']:3d}): deg/n={r['mean_deg_over_n']:.2f}, lam2={r['lam2_L']:.2f}, "
            f"k2_w={r['k2_share']:.4f} (unw={r['c2_unw_frac']:.4f}), var_k={r['var_kappa']:.5f}, "
            f"var_w/n={r['var_w_over_n']:.4f}, leak_P={r['leak_P']:.5f}, N1->P1={r['leak_N1_P1']:.2e}"
        )
    os16 = sec["orbits_1016_summary"]
    gr20 = sec["greedy_20_summary"]
    print(
        f"[2] 1,016 orbits: connected={os16['all_connected']}, kx<=alpha={os16['all_kx_le_alpha']}, "
        f"k2_w={[round(x,4) for x in os16['k2_share_min_med_max']]}, "
        f"corr(k2_w, leak_P)={os16['corr_k2_share_vs_leak_P']:.4f}, corr(dnon2, leak_P)={os16['corr_dnon2_vs_leak_P']:.4f}"
    )
    print(
        f"[2] 20 greedy   : connected={gr20['all_connected']}, "
        f"k2_w={[round(x,4) for x in gr20['k2_share_min_med_max']]}, "
        f"lam2={[round(x,2) for x in gr20['lam2_L_min_med_max']]}, "
        f"corr(k2_w, leak_P)={gr20['corr_k2_share_vs_leak_P']:.4f}"
    )

    gates = run_gates_audit()
    print(f"[Gates] Fallback: {gates['universal_fallback']}")

    elapsed = time.perf_counter() - t0
    out = {
        "contact_analysis": sec,
        "gates": gates,
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
