#!/usr/bin/env python3
"""
Cycle 18 Target D Verification (@inventor-sift):
  Thm S18.1: Exhaustive k=1,2 Subgroup Quotients Q_H = C_7^{box n}/H (n=3,4, sampled n=5)
             & Explicit Arbitrary-I Coset-Projection Refutation (C7_cube, C7_p4, C7_p5)
  Thm S18.2: Non-Linear O_K Norm-1 Product Algebra (AM-GM / L2_0*L2_1*L2_2 >= 1),
             W_Lov Refutation vs Rule #1 Exponential Decay, & (e1,e2,e3) in Z^3 Coupling
  Thm S18.3: Multi-Point L1/TV Cross-Check vs C5^{4,6}_lin Controls & Gate Verification

Run standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error \\
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/sift/verify_cycle18_sift.py
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
SIFT_DIR = ROOT / "cycle18" / "sift"
CODER_DIR = ROOT / "cycle18" / "coder"
C17_CODER_DIR = ROOT / "cycle17" / "coder"
C16_SIFT_DIR = ROOT / "cycle16" / "sift"

for _p in (ROOT, CODER_DIR, C17_CODER_DIR, C16_SIFT_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_linf_peak_and_galois import build_shift_symmetric_set, p_lov_eigs  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code, load_d6_witness  # noqa: E402


# ---------------------------------------------------------------------------
# Thm S18.1: Subgroup Quotients Q_H = C_7^{box n}/H & Arbitrary-I Audit
# ---------------------------------------------------------------------------

def cayley_theta_lp(n_dim: int, nbrs_list: Sequence[Tuple[int, ...]]) -> float:
    """Exact Lovasz theta(Cay(Z_7^{n_dim}, S)) via symmetric Fourier LP."""
    pairs: List[Tuple[int, ...]] = []
    seen = set()
    for r in nbrs_list:
        rt = tuple(int(x) % 7 for x in r)
        if rt == (0,) * n_dim or rt in seen:
            continue
        neg = tuple((-int(x)) % 7 for x in rt)
        seen.add(rt)
        seen.add(neg)
        pairs.append(rt)
    N_grp = 7 ** n_dim
    if not pairs:
        return float(N_grp)
    freqs = np.array(list(itertools.product(range(7), repeat=n_dim)), dtype=int)
    P_arr = np.array(pairs, dtype=int)
    C_mat = 2.0 * np.cos(2.0 * math.pi * (freqs @ P_arr.T) / 7.0)
    rhs = np.zeros(N_grp, dtype=float)
    rhs[0] = float(N_grp)
    y = cp.Variable(len(pairs))
    t = cp.Variable()
    prob = cp.Problem(cp.Minimize(t), [rhs + C_mat @ y <= t])
    prob.solve(solver=cp.HIGHS)
    assert prob.status == cp.OPTIMAL
    return float(prob.value)


def quotient_nbrs(n: int, basis_rows: Sequence[Sequence[int]], free_coords: Sequence[int]) -> List[Tuple[int, ...]]:
    """Connection set of quotient graph C_7^{box n} / H on free_coords."""
    B = np.array(basis_rows, dtype=int) % 7
    k = len(basis_rows)
    piv_cols = [c for c in range(n) if c not in free_coords]
    h_by_piv = {}
    for u in itertools.product(range(7), repeat=k):
        h = (np.array(u, dtype=int) @ B) % 7
        h_by_piv[tuple(int(h[c]) for c in piv_cols)] = h
    assert len(h_by_piv) == 7 ** k
    nbrs = set()
    for e in itertools.product([0, 1, 6], repeat=n):
        e_arr = np.array(e, dtype=int)
        h = h_by_piv[tuple(int(e_arr[c]) for c in piv_cols)]
        rep = tuple(int((e_arr[c] - h[c]) % 7) for c in free_coords)
        if any(rep):
            nbrs.add(rep)
    return sorted(nbrs)


def analyze_quotient_towers() -> Dict[str, Any]:
    """
    Exhaustive B_4 k=1 (22 orbits) & RREF k=2 (1,112 subspaces) quotients in C_7^4,
    sampled k=1,2 quotients in C_7^5, and explicit arbitrary-I counterexamples.
    """
    # 1. All 22 B_4-orbits of k=1 independent lines in C_7^4
    verts4 = list(itertools.product(range(7), repeat=4))
    b4_k1 = sorted(set(
        tuple(sorted((min(c, 7 - c) for c in v), reverse=True))
        for v in verts4 if len(set(min(c, 7 - c) for c in v) - {0}) >= 2
    ))
    assert len(b4_k1) == 22
    n4_k1_rows = []
    for sv in b4_k1:
        nbrs = quotient_nbrs(4, [sv], [1, 2, 3])
        th_q = cayley_theta_lp(3, nbrs)
        n4_k1_rows.append({
            "sv": list(sv),
            "deg": len(nbrs),
            "theta_Q": th_q,
            "seven_theta_Q": 7.0 * th_q,
        })
    n4_k1_below = [r for r in n4_k1_rows if r["seven_theta_Q"] < bk.THETA_C7_EXACT ** 4 - 1e-4]
    assert len(n4_k1_below) == 6

    # 2. All 1,112 k=2 independent 2-dim subspaces in Z_7^4
    n0_4 = set(itertools.product([0, 1, 6], repeat=4)) - {(0, 0, 0, 0)}
    rref_k2_all: List[Tuple[List[int], List[int], List[int]]] = []
    for p1 in range(4):
        for p2 in range(p1 + 1, 4):
            free = [c for c in range(4) if c not in (p1, p2)]
            r1_cols = [c for c in range(p1 + 1, 4) if c != p2]
            r2_cols = [c for c in range(p2 + 1, 4)]
            for v1 in itertools.product(range(7), repeat=len(r1_cols)):
                row1 = [0] * 4
                row1[p1] = 1
                for c, val in zip(r1_cols, v1):
                    row1[c] = val
                for v2 in itertools.product(range(7), repeat=len(r2_cols)):
                    row2 = [0] * 4
                    row2[p2] = 1
                    for c, val in zip(r2_cols, v2):
                        row2[c] = val
                    ok = True
                    for a in range(7):
                        for b in range(7):
                            if a == 0 and b == 0:
                                continue
                            h = tuple((a * row1[c] + b * row2[c]) % 7 for c in range(4))
                            if h in n0_4:
                                ok = False
                                break
                        if not ok:
                            break
                    if ok:
                        rref_k2_all.append((row1, row2, free))
    assert len(rref_k2_all) == 1112

    n4_k2_thetas: List[Tuple[float, int, List[int], List[int]]] = []
    for row1, row2, free in rref_k2_all:
        nbrs = quotient_nbrs(4, [row1, row2], free)
        th_q = cayley_theta_lp(2, nbrs)
        n4_k2_thetas.append((49.0 * th_q, len(nbrs), row1, row2))
    n4_k2_thetas.sort()
    distinct_k2 = sorted(set(round(x[0], 6) for x in n4_k2_thetas))
    assert len(distinct_k2) == 2
    assert abs(distinct_k2[0] - 49.0) < 1e-4
    assert abs(distinct_k2[1] - 49.0 * (7.0 / bk.THETA_C7_EXACT)) < 1e-4

    # 3. Sample n=5, k=1 and k=2 quotients
    n5_k1_samples = []
    for sv in [(2, 1, 0, 0, 0), (2, 2, 1, 0, 0), (2, 1, 1, 1, 0), (3, 2, 1, 0, 0), (3, 2, 1, 1, 1)]:
        nbrs = quotient_nbrs(5, [sv], [1, 2, 3, 4])
        th_q = cayley_theta_lp(4, nbrs)
        n5_k1_samples.append({"sv": list(sv), "deg": len(nbrs), "seven_theta_Q": 7.0 * th_q})

    n0_5 = set(itertools.product([0, 1, 6], repeat=5)) - {(0,) * 5}
    n5_k2_samples = []
    for r1, r2 in [
        ([1, 0, 0, 2, 0], [0, 1, 2, 0, 0]),
        ([1, 0, 6, 4, 0], [0, 1, 5, 2, 0]),
        ([1, 0, 2, 3, 1], [0, 1, 4, 2, 3]),
        ([1, 0, 3, 2, 5], [0, 1, 1, 5, 2]),
        ([1, 0, 2, 4, 6], [0, 1, 3, 5, 1]),
        ([1, 0, 1, 2, 3], [0, 1, 2, 4, 5]),
    ]:
        for a in range(7):
            for b in range(7):
                if a == 0 and b == 0:
                    continue
                assert tuple((a * r1[c] + b * r2[c]) % 7 for c in range(5)) not in n0_5
        nbrs = quotient_nbrs(5, [r1, r2], [2, 3, 4])
        th_q = cayley_theta_lp(3, nbrs)
        n5_k2_samples.append({"H": [r1, r2], "deg": len(nbrs), "forty_nine_theta_Q": 49.0 * th_q})

    # 4. Explicit arbitrary-I counterexamples showing |I| > 7^k * theta(Q_H)
    w3 = bk.get_witness("C7_cube", verify=True)
    cos3 = set(((x[1] - 4 * x[0]) % 7, x[2]) for x in w3)
    nbrs_3_210 = quotient_nbrs(3, [(2, 1, 0)], [1, 2])
    th_3_210 = 7.0 * cayley_theta_lp(2, nbrs_3_210)
    assert len(w3) == 33 > th_3_210

    w4 = bk.get_witness("C7_p4", verify=True)
    cos4 = set(((x[2] - 6 * x[0] - 5 * x[1]) % 7, (x[3] - 4 * x[0] - 2 * x[1]) % 7) for x in w4)
    assert len(w4) == 108 > distinct_k2[1]

    w5 = bk.get_witness("C7_p5", verify=True)
    assert len(w5) == 367 > n5_k2_samples[1]["forty_nine_theta_Q"]

    return {
        "n4_k1_total_B4_orbits": len(n4_k1_rows),
        "n4_k1_below_theta4": len(n4_k1_below),
        "n4_k1_levels": sorted(set(round(r["seven_theta_Q"], 6) for r in n4_k1_rows)),
        "n4_k2_total_subspaces": len(rref_k2_all),
        "n4_k2_distinct_49_theta_Q": distinct_k2,
        "n4_k2_min_witness": {"H": [n4_k2_thetas[0][2], n4_k2_thetas[0][3]], "deg": n4_k2_thetas[0][1], "val": n4_k2_thetas[0][0]},
        "n4_k2_max_witness": {"H": [n4_k2_thetas[-1][2], n4_k2_thetas[-1][3]], "deg": n4_k2_thetas[-1][1], "val": n4_k2_thetas[-1][0]},
        "n5_k1_samples": n5_k1_samples,
        "n5_k2_samples": n5_k2_samples,
        "arbitrary_I_counterexamples": {
            "C7_cube_33_vs_210": {"size": 33, "seven_theta_Q": th_3_210, "occupied_cosets": len(cos3), "total_cosets": 49},
            "C7_p4_108_vs_k2max": {"size": 108, "forty_nine_theta_Q_max": distinct_k2[1], "occupied_cosets": len(cos4), "total_cosets": 49},
            "C7_p5_367_vs_k2": {"size": 367, "forty_nine_theta_Q_pad": n5_k2_samples[1]["forty_nine_theta_Q"]},
        },
    }


# ---------------------------------------------------------------------------
# Thm S18.2 & S18.3: Non-Linear O_K Norm-1 Algebra, L2_0*L2_1*L2_2, & L1/TV
# ---------------------------------------------------------------------------

def analyze_nonlinear_norm_and_l1(name: str, pts_seq: Sequence[Tuple[int, ...]]) -> Dict[str, Any]:
    """Compute exact Q_j, L2_j, Parseval check on L2_0, (e1,e2,e3) in Z^3, and L1/TV."""
    A7 = bk.adj_cycle(7).astype(float)
    c_vals = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]
    M_umb = [np.eye(7) + cj * A7 for cj in c_vals]
    lam_1d = [np.fft.fft(M_umb[j][0]).real for j in (0, 1, 2)]
    ev_plov = p_lov_eigs(7)

    W = np.array(pts_seq, dtype=int)
    sz, n = W.shape
    N = 7 ** n
    M = N - sz
    ind = np.zeros([7] * n, dtype=float)
    ind[tuple(W.T)] = 1.0
    f = np.fft.fftn(ind)
    out = ind < 0.5

    D_out: List[np.ndarray] = []
    Qs: List[float] = []
    L2s: List[float] = []
    for j in (0, 1, 2):
        ev = lam_1d[j]
        for _ in range(n - 1):
            ev = np.multiply.outer(ev, lam_1d[j])
        phi_out = np.fft.ifftn(f * ev).real[out]
        diff = phi_out - 1.0
        abs_d = np.abs(diff)
        Qs.append(float(np.exp(np.mean(np.log(abs_d)))))
        L2s.append(float(np.sqrt(np.mean(diff ** 2))))
        D_out.append(diff)

    # Exact Parseval verification of (L2_0)^2 = (N/M)*[(|I|/th^n - 1)^2 + (|I|/th^n)^2 relVar(P_Y)]
    ev_pn = ev_plov
    for _ in range(n - 1):
        ev_pn = np.multiply.outer(ev_pn, ev_plov)
    ratio = float(N) * np.fft.ifftn(f * ev_pn).real / float(sz)
    rel_var_py = float(np.var(ratio))
    r_th = float(sz) / float(bk.THETA_C7_EXACT ** n)
    pred_l20_sq = (float(N) / float(M)) * ((r_th - 1.0) ** 2 + (r_th ** 2) * rel_var_py)
    l20_parseval_err = abs(L2s[0] ** 2 - pred_l20_sq)
    assert l20_parseval_err < 1e-11

    # AM-GM & L2-product inequalities: 1 <= P_geom = Q0*Q1*Q2 <= L2_0*L2_1*L2_2
    P_geom = Qs[0] * Qs[1] * Qs[2]
    L2_prod = L2s[0] * L2s[1] * L2s[2]
    assert P_geom >= 1.0 - 1e-12
    assert L2_prod >= P_geom - 1e-12

    # Parseval upper bound on L2_1: sqrt(N/M) * (5.493959^n * sqrt(sz/N) + 1)
    l21_ub = math.sqrt(float(N) / float(M)) * ((lam_1d[1][0] ** n) * math.sqrt(float(sz) / float(N)) + 1.0)
    assert L2s[1] <= l21_ub + 1e-9

    # Elementary symmetric integers e1, e2, e3 on I^c
    e1 = D_out[0] + D_out[1] + D_out[2]
    e2 = D_out[0] * D_out[1] + D_out[1] * D_out[2] + D_out[2] * D_out[0]
    e3 = D_out[0] * D_out[1] * D_out[2]
    e1_i = np.round(e1).astype(np.int64)
    e2_i = np.round(e2).astype(np.int64)
    e3_i = np.round(e3).astype(np.int64)
    max_e_int_err = max(
        float(np.max(np.abs(e1 - e1_i))),
        float(np.max(np.abs(e2 - e2_i))),
        float(np.max(np.abs(e3 - e3_i))),
    )
    assert max_e_int_err < 1e-10
    assert int(np.min(np.abs(e3_i))) >= 1

    # L1 / TV / L2_rel / sub1 of P_Y vs U_n
    l1_dist = float(np.mean(np.abs(ratio - 1.0)))
    tv_dist = 0.5 * l1_dist
    l2_rel = float(math.sqrt(rel_var_py))
    assert l1_dist <= l2_rel + 1e-12

    return {
        "name": name,
        "n": int(n),
        "size": int(sz),
        "Q_factors": Qs,
        "geom_mean_norm": float(P_geom),
        "L2_factors": L2s,
        "L2_product": float(L2_prod),
        "L2_0_parseval_err": float(l20_parseval_err),
        "L2_1_parseval_ub": float(l21_ub),
        "mean_e1": float(np.mean(e1_i)),
        "mean_e2": float(np.mean(e2_i)),
        "mean_e3": float(np.mean(e3_i)),
        "frac_unit_norm_1": float(np.mean(np.abs(e3_i) == 1)),
        "max_e_int_err": float(max_e_int_err),
        "L1_dist": l1_dist,
        "TV_dist": tv_dist,
        "L2_rel": l2_rel,
        "sub1_frac": float(np.mean(ratio < 1.0)),
    }


def main() -> None:
    t_start = time.time()

    with open(CODER_DIR / "probe_l1_tv_and_quotient_towers_results.json", "r", encoding="utf-8") as f:
        coder_data = json.load(f)

    # Mandatory controls + witnesses
    c5_lin25 = build_c5_linear_code(2)
    c5_lin125 = build_c5_linear_code(3)
    assert bk.verify_cycle_power_indep(c5_lin25, 5)
    assert bk.verify_cycle_power_indep(c5_lin125, 5)

    c7_sq = bk.get_witness("C7_sq", verify=True)
    c7_cube = bk.get_witness("C7_cube", verify=True)
    c7_p4 = bk.get_witness("C7_p4", verify=True)
    c7_p5 = bk.get_witness("C7_p5", verify=True)
    c7_p6_best = load_d6_witness()
    assert bk.verify_cycle_power_indep(c7_p6_best, 7)

    shift_3_28 = build_shift_symmetric_set(3, (1, 2, 3))
    shift_4_105 = build_shift_symmetric_set(4, (1, 2, 3, 1))

    # Thm S18.1: Subgroup quotients & arbitrary-I refutation
    quotient_results = analyze_quotient_towers()

    # Thm S18.2 & S18.3: Non-linear norm-1 products, AM-GM/L2, and L1/TV
    datasets = [
        ("C7_sq(10)", c7_sq),
        ("C7_cube(33)", c7_cube),
        ("C7_p4(108)", c7_p4),
        ("C7_p5(367)", c7_p5),
        ("C7_p6_best(1109)", c7_p6_best),
        ("C7^2_del3(7)", c7_sq[:7]),
        ("C7^3_del5(28)", c7_cube[:28]),
        ("C7^4_del3(105)", c7_p4[:105]),
        ("C7^5_del3(364)", c7_p5[:364]),
        ("C7^3_shift(28)", shift_3_28),
        ("C7^4_shift(105)", shift_4_105),
    ]
    norm_l1_profiles = {nm: analyze_nonlinear_norm_and_l1(nm, pts) for nm, pts in datasets}

    # Verify C5^{4,6}_lin L1=0, TV=0, e1=e2=e3=0 control
    A5 = bk.adj_cycle(5).astype(float)
    ev5_plov = p_lov_eigs(5)
    c5_controls = {}
    for c5_nm, c5_pts in [("C5^4_lin25(25)", c5_lin25), ("C5^6_lin125(125)", c5_lin125)]:
        W5 = np.array(c5_pts, dtype=int)
        n5 = W5.shape[1]
        ind5 = np.zeros([5] * n5, dtype=float)
        ind5[tuple(W5.T)] = 1.0
        ev5 = ev5_plov
        for _ in range(n5 - 1):
            ev5 = np.multiply.outer(ev5, ev5_plov)
        ratio5 = float(5 ** n5) * np.fft.ifftn(np.fft.fftn(ind5) * ev5).real / float(len(c5_pts))
        l1_5 = float(np.mean(np.abs(ratio5 - 1.0)))
        assert l1_5 < 1e-12
        c5_controls[c5_nm] = {"L1_dist": l1_5, "TV_dist": 0.5 * l1_5}

    # Cross-check vs #628 coder JSON
    coder_l1 = {r["name"]: r for r in coder_data["l1_tv_superlevel"]}
    coder_ok = {r["name"]: r for r in coder_data["ok_norm1_products"]}
    cross_diffs = []
    for nm in ["C7_sq(10)", "C7_cube(33)", "C7_p4(108)", "C7_p5(367)", "C7_p6_best(1109)", "C7^4_shift(105)", "C7^5_del3(364)"]:
        cross_diffs.append(abs(norm_l1_profiles[nm]["L1_dist"] - coder_l1[nm]["L1_dist"]))
        cross_diffs.append(abs(norm_l1_profiles[nm]["TV_dist"] - coder_l1[nm]["TV_dist"]))
        cross_diffs.append(abs(norm_l1_profiles[nm]["L2_rel"] - coder_l1[nm]["L2_rel"]))
    for nm in coder_ok:
        if nm in norm_l1_profiles:
            cross_diffs.append(abs(norm_l1_profiles[nm]["geom_mean_norm"] - coder_ok[nm]["geom_mean_norm"]))
            cross_diffs.append(abs(norm_l1_profiles[nm]["frac_unit_norm_1"] - coder_ok[nm]["frac_unit_1"]))
    # Also cross-check n4_k1 min & max theta_Q_x7
    min_k1 = min(r["seven_theta_Q"] for r in quotient_results["n4_k1_levels"] if False) if False else min(
        quotient_results["n4_k1_levels"]
    )
    cross_diffs.append(abs(min_k1 - coder_data["quotient_towers"]["n4_k1_summary"]["min_theta_Q_x7"]))
    max_coder_err = float(max(cross_diffs))
    assert max_coder_err < 1e-5

    # Gate harness baseline (Alon-1998 single-target + Rule #1)
    gate_report = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="Cycle18_TargetD_Quotients_OKNorm_Baseline",
        include_harness=True,
    )

    elapsed = time.time() - t_start
    results = {
        "cycle": 18,
        "agent": "inventor-sift",
        "max_coder_cross_check_err": max_coder_err,
        "thm_s18_1_quotient_towers": quotient_results,
        "thm_s18_2_and_3_norm_l1_profiles": norm_l1_profiles,
        "c5_linear_l1_controls": c5_controls,
        "gate_check_summary": gate_report.summary(),
        "elapsed_s": elapsed,
    }

    out_path = SIFT_DIR / "cycle18_sift_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(f"[verify_cycle18_sift] PASS in {elapsed:.2f}s | max_coder_err={max_coder_err:.2e}")
    print(f"  Thm S18.1 n=4 k=1 (22 B4 orbits): {quotient_results['n4_k1_below_theta4']}/22 < theta^4; k=2 (1112 subspaces): {quotient_results['n4_k2_distinct_49_theta_Q']}; arb-I counterexamples: 33>23.22, 108>103.39, 367>343")
    print(f"  Thm S18.2 C7_sq..C7_p6_best Q0*Q1*Q2: {[round(norm_l1_profiles[k]['geom_mean_norm'], 4) for k in ('C7_sq(10)', 'C7_cube(33)', 'C7_p4(108)', 'C7_p5(367)', 'C7_p6_best(1109)')]}, max_e_int_err={max(p['max_e_int_err'] for p in norm_l1_profiles.values()):.2e}")
    print(f"  Thm S18.3 L1(P_Y, U_n): C5_lin125={c5_controls['C5^6_lin125(125)']['L1_dist']:.2e}; C7_p5={norm_l1_profiles['C7_p5(367)']['L1_dist']:.5f}")
    print(f"  Gates: {gate_report.summary()}")


if __name__ == "__main__":
    main()
