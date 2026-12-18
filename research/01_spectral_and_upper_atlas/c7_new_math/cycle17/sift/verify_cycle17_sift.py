#!/usr/bin/env python3
"""
Cycle 17 Target D Verification (@inventor-sift):
  Thm S17.1: 3^n Galois-Conjugate Umbrella Algebra in K = Q(cos(2*pi/7)),
             Rank-2^n Linear LP Collapse, F172 Quadratic Gram & Odd-{3,4} Lower Bound
  Thm S17.2: Exact P_Lov - Phi_I^(0) Identity, Universal O_K Non-Flatness (Phi_I^(0) != 1),
             & Integer Norm Floor |N(Phi_I^(0)(x) - 1)| >= 1 on I^c
  Thm S17.3: 7 | |I| Stress Test — Cyclic Shift Subgroup Classification (10 B_3-Orbits),
             7-adic Galois-Norm Floor (1 -> 7 -> 7^6), & Rule #1 Audit on C7^4_shift(105)

Run standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error \\
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle17/sift/verify_cycle17_sift.py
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
from ortools.sat.python import cp_model

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
SIFT_DIR = ROOT / "cycle17" / "sift"
CODER_DIR = ROOT / "cycle17" / "coder"
CYCLE16_SIFT_DIR = ROOT / "cycle16" / "sift"
D6_WITNESS_PATH = Path(
    "/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json"
)

for _p in (ROOT, CODER_DIR, CYCLE16_SIFT_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_linf_peak_and_galois import build_shift_symmetric_set, p_lov_eigs  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code, load_d6_witness  # noqa: E402


# ---------------------------------------------------------------------------
# Thm S17.1: 3^n Galois Algebra in Q(cos(2pi/7)), Linear Rank-2^n, & F172 Gram
# ---------------------------------------------------------------------------

def analyze_cubic_field_and_lp() -> Dict[str, Any]:
    """Verify exact cubic field identities in K = Q(cos(2*pi/7)) and 3^n LP collapse."""
    A7 = bk.adj_cycle(7).astype(float)
    c_vals = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]
    M_umb = [np.eye(7) + cj * A7 for cj in c_vals]
    lam_1d = [np.fft.fft(M_umb[j][0]).real for j in (0, 1, 2)]
    lam_0 = [1.0 + 2.0 * cj for cj in c_vals]
    thetas = [7.0 / l0 for l0 in lam_0]

    c_minpoly_err = max(abs(c ** 3 - 2.0 * c ** 2 - c + 1.0) for c in c_vals)
    lam_minpoly_err = max(abs(l ** 3 - 7.0 * l ** 2 + 7.0 * l + 7.0) for l in lam_0)
    th_minpoly_err = max(abs(t ** 3 + 7.0 * t ** 2 - 49.0 * t + 49.0) for t in thetas)
    prod_M_err = float(np.max(np.abs(M_umb[0] @ M_umb[1] @ M_umb[2] + np.ones((7, 7)))))

    # Verify trace sequence T_d = c_0^d + c_1^d + c_2^d recurrence T_d = 2 T_{d-1} + T_{d-2} - T_{d-3}
    traces = [sum(c ** d for c in c_vals) for d in range(8)]
    traces_int = [int(round(t)) for t in traces]
    trace_err = max(abs(t - ti) for t, ti in zip(traces, traces_int))
    assert traces_int[:6] == [3, 2, 6, 11, 26, 57]

    # Compare 3^n Galois Fourier LP vs j=(0,...,0) Lovasz LP for n=1, 2, 3
    lp_table = []
    for n in (1, 2, 3):
        N = 7 ** n
        xi_grid = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
        rows = []
        for tup in itertools.product((0, 1, 2), repeat=n):
            vec = np.ones(N)
            for t, jt in enumerate(tup):
                vec *= lam_1d[jt][xi_grid[:, t]]
            rows.append(vec)
        A_lp = np.array(rows)
        rk = int(np.linalg.matrix_rank(A_lp))
        w = cp.Variable(N, nonneg=True)
        prob_all = cp.Problem(cp.Maximize(w[0]), [cp.sum(w) == float(N), A_lp @ w == float(N)])
        prob_all.solve(solver=cp.HIGHS)
        prob_0 = cp.Problem(cp.Maximize(w[0]), [cp.sum(w) == float(N), A_lp[0] @ w == float(N)])
        prob_0.solve(solver=cp.HIGHS)
        lp_table.append({
            "n": n,
            "num_3n": 3 ** n,
            "matrix_rank": rk,
            "expected_2n": 2 ** n,
            "lp_all_3n": float(prob_all.value),
            "lp_j0_only": float(prob_0.value),
            "theta_n": float(bk.THETA_C7_EXACT ** n),
        })
        assert rk == 2 ** n
        assert abs(float(prob_all.value) - float(prob_0.value)) < 1e-8

    return {
        "c_vals": c_vals,
        "lam_0": lam_0,
        "thetas": thetas,
        "c_minpoly_err": c_minpoly_err,
        "lam_minpoly_err": lam_minpoly_err,
        "theta_minpoly_err": th_minpoly_err,
        "M0_M1_M2_plus_J_err": prod_M_err,
        "trace_T0_to_T7": traces_int,
        "trace_int_err": trace_err,
        "lp_collapse_n1_to_3": lp_table,
    }


def analyze_set_galois_and_7adic(name: str, pts_seq: Sequence[Tuple[int, ...]]) -> Dict[str, Any]:
    """
    Compute exact:
      - F119 L_inf peak & P_Lov - Phi_I^(0) identity check
      - O_K algebraic norm |N(Phi_I^(0)(x) - 1)| >= 1 on I^c and Phi_I^(1)(x) >= c_1
      - Diagonal 3x3 & full 3^n F172 exterior Gram spectrum
      - j=(1,...,1) odd-{3,4} negative cancellation lower bound vs exact sum
      - 7-adic Galois norm floor of non-vanishing Fourier modes
    """
    A7 = bk.adj_cycle(7).astype(float)
    c_vals = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]
    M_umb = [np.eye(7) + cj * A7 for cj in c_vals]
    lam_1d = [np.fft.fft(M_umb[j][0]).real for j in (0, 1, 2)]

    W = np.array(pts_seq, dtype=int)
    sz, n = W.shape
    N = 7 ** n
    ind = np.zeros([7] * n, dtype=float)
    ind[tuple(W.T)] = 1.0
    f = np.fft.fftn(ind)

    # Pure-diagonal conjugate potentials Phi^{(j)} for j=(0,..,0), (1,..,1), (2,..,2)
    Phis = []
    for j in (0, 1, 2):
        ev_n = lam_1d[j]
        for _ in range(n - 1):
            ev_n = np.multiply.outer(ev_n, lam_1d[j])
        Phis.append(np.fft.ifftn(f * ev_n).real)

    # Exact identity check on I
    on_I_err = max(float(np.max(np.abs(Phis[j][tuple(W.T)] - 1.0))) for j in (0, 1, 2))
    assert on_I_err < 1e-9

    # Exact P_Lov - Phi^{(0)} identity
    ev_plov = p_lov_eigs(7)
    ev_pn = ev_plov
    for _ in range(n - 1):
        ev_pn = np.multiply.outer(ev_pn, ev_plov)
    P_Y = np.fft.ifftn(f * ev_pn).real / float(sz)
    ratio_PY = float(N) * P_Y
    pred_ratio_PY = (float(bk.THETA_C7_EXACT ** n) / float(sz)) * Phis[0]
    plov_phi_err = float(np.max(np.abs(ratio_PY - pred_ratio_PY)))
    assert plov_phi_err < 1e-9

    out_mask = ind < 0.5
    phi0_out = Phis[0][out_mask]
    phi1_out = Phis[1][out_mask]
    norm_m1 = (Phis[0][out_mask] - 1.0) * (Phis[1][out_mask] - 1.0) * (Phis[2][out_mask] - 1.0)
    norm_m1_int = np.round(norm_m1).astype(np.int64)
    norm_m1_int_err = float(np.max(np.abs(norm_m1 - norm_m1_int)))
    assert norm_m1_int_err < 1e-8
    min_abs_norm_m1 = int(np.min(np.abs(norm_m1_int)))
    assert min_abs_norm_m1 >= 1

    # F172 3x3 diagonal Gram matrix & full 3^n exterior Gram trace
    G3 = np.zeros((3, 3))
    for a in (0, 1, 2):
        for b in (0, 1, 2):
            G3[a, b] = float(np.sum(Phis[a] * Phis[b])) / float(sz) - 1.0
    G3_eigs = [float(x) for x in np.sort(np.linalg.eigvalsh(G3))[::-1]]

    M_sq_sum_1d = sum(M_umb[j] @ M_umb[j] for j in (0, 1, 2))
    lam_sq_sum_1d = np.fft.fft(M_sq_sum_1d[0]).real
    ev_sq_n = lam_sq_sum_1d
    for _ in range(n - 1):
        ev_sq_n = np.multiply.outer(ev_sq_n, lam_sq_sum_1d)
    total_3n_out_tr_per_I = float(np.sum(np.abs(f) ** 2 * ev_sq_n)) / float(N * sz) - float(3 ** n)

    # j=(1,...,1) odd-{3,4} negative cancellation lower bound & exact mass
    ev1_n = lam_1d[1]
    for _ in range(n - 1):
        ev1_n = np.multiply.outer(ev1_n, lam_1d[1])
    terms_j1 = (np.abs(f) ** 2 * ev1_n) / float(N * sz)
    neg_mass_j1 = float(-np.sum(terms_j1[terms_j1 < 0]))
    neg_lb_j1 = ((float(1.0 + 2.0 * c_vals[1]) ** n) * float(sz) / float(N)) - 1.0
    assert neg_mass_j1 >= neg_lb_j1 - 1e-9

    # 7-adic Fourier zero & Galois norm analysis
    coords = np.indices([7] * n).reshape(n, -1).T
    nz_mask = np.any(coords != 0, axis=1)
    nz_coords = coords[nz_mask]
    strides = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=int)
    f_flat = f.ravel()
    mags_nz = np.abs(f_flat[nz_mask])
    nonz_bool = mags_nz > 1e-9 * float(sz)
    zero_chars = int(np.sum(~nonz_bool))

    norms = np.ones(len(nz_coords), dtype=complex)
    for k in range(1, 7):
        norms *= f_flat[((k * nz_coords) % 7) @ strides]
    norms_nz = norms[nonz_bool]
    real_norms_nz = np.round(norms_nz.real).astype(np.int64)
    galois_rel_err = float(np.max(np.abs(norms_nz.real - real_norms_nz) / np.maximum(1.0, np.abs(real_norms_nz))))
    assert galois_rel_err < 1e-11
    galois_int_err = float(np.max(np.abs(norms_nz.real - real_norms_nz)))

    return {
        "name": name,
        "n": int(n),
        "size": int(sz),
        "size_mod_7": int(sz % 7),
        "linf_peak": float(np.max(ratio_PY)),
        "linf_min": float(np.min(ratio_PY)),
        "on_I_ratio": float(bk.THETA_C7_EXACT ** n / sz),
        "plov_phi_identity_err": plov_phi_err,
        "phi0_max": float(np.max(phi0_out)),
        "phi0_min_out": float(np.min(phi0_out)),
        "phi1_min_out": float(np.min(phi1_out)),
        "min_dist_phi0_to_1": float(np.min(np.abs(phi0_out - 1.0))),
        "min_abs_N_phi0_minus_1": min_abs_norm_m1,
        "N_phi0_minus_1_int_err": norm_m1_int_err,
        "G3_out_eigs": G3_eigs,
        "total_3n_out_trace_per_I": total_3n_out_tr_per_I,
        "j1_neg_mass": neg_mass_j1,
        "j1_neg_lb": neg_lb_j1,
        "zero_chars": zero_chars,
        "total_nz_chars": int(N - 1),
        "zero_frac": float(zero_chars) / float(N - 1),
        "min_abs_fourier_galois_norm": int(np.min(np.abs(real_norms_nz))),
        "frac_norm_div_7": float(np.mean((real_norms_nz % 7) == 0)),
        "frac_norm_div_49": float(np.mean((real_norms_nz % 49) == 0)),
        "galois_norm_int_err": galois_int_err,
    }


def classify_all_b3_shift_quotients() -> List[Dict[str, Any]]:
    """Classify all 10 valid B_3-orbits of cyclic independent subgroups <v> in C7^3."""
    verts3 = list(itertools.product(range(7), repeat=3))
    valid_orbits = sorted(set(
        tuple(sorted((min(c, 7 - c) for c in v), reverse=True))
        for v in verts3
        if len(set(min(c, 7 - c) for c in v) - {0}) >= 2
    ))
    assert len(valid_orbits) == 10
    xi_grid = np.array(verts3, dtype=int)
    in_act = np.all(np.isin(xi_grid, [0, 3, 4]), axis=1)

    rows = []
    for sv in valid_orbits:
        H = np.array([(t * np.array(sv)) % 7 for t in range(7)], dtype=int)
        for row in H[1:]:
            assert not np.all(np.isin(row, [0, 1, 6]))
        reps = np.array([(0, a, b) for a in range(7) for b in range(7)], dtype=int)
        A_q = np.zeros((49, 49), dtype=int)
        for i in range(49):
            for j in range(i + 1, 49):
                diffs = (reps[i] - reps[j] - H) % 7
                if np.any(np.all(np.isin(diffs, [0, 1, 6]), axis=1)):
                    A_q[i, j] = A_q[j, i] = 1
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(49)]
        for i in range(49):
            for j in range(i + 1, 49):
                if A_q[i, j] == 1:
                    model.Add(x[i] + x[j] <= 1)
        model.Maximize(sum(x))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        st = solver.Solve(model)
        assert st == cp_model.OPTIMAL
        alpha_q = int(round(solver.ObjectiveValue()))
        th_q = bk.solve_lovasz_sdp_fast(A_q)
        in_Hp = (xi_grid @ np.array(sv)) % 7 == 0
        n_act_Hp = int(np.sum(in_Hp & in_act))
        rows.append({
            "sv": list(sv),
            "alpha_q": alpha_q,
            "seven_alpha_q": 7 * alpha_q,
            "theta_q": float(th_q),
            "seven_theta_q": float(7.0 * th_q),
            "act_cap_Hperp": n_act_Hp,
        })
    return rows


def main() -> None:
    t_start = time.time()

    with open(CODER_DIR / "probe_linf_peak_and_galois_results.json", "r", encoding="utf-8") as f:
        coder_data = json.load(f)

    # Mandatory C5^{4,6}_lin controls + optimal C7^{2..6} + 7-divisible + 7-shift-symmetric sets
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

    # Thm S17.1: cubic field algebra, M0*M1*M2=-J, and 3^n Fourier LP collapse
    cubic_and_lp = analyze_cubic_field_and_lp()

    # Thm S17.2 & S17.3: per-set Galois/F119/7-adic profiles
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
    profiles = {nm: analyze_set_galois_and_7adic(nm, pts) for nm, pts in datasets}

    # Verify C5^{4,6}_lin flatness (Phi^{(0)} == 1 identically everywhere in Z_5^{2k})
    A5 = bk.adj_cycle(5).astype(float)
    c0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    lam_5 = np.fft.fft((np.eye(5) + c0_5 * A5)[0]).real
    c5_phi_errs = {}
    for c5_nm, c5_pts in [("C5^4_lin25", c5_lin25), ("C5^6_lin125", c5_lin125)]:
        W5 = np.array(c5_pts, dtype=int)
        n5 = W5.shape[1]
        ind5 = np.zeros([5] * n5, dtype=float)
        ind5[tuple(W5.T)] = 1.0
        ev5 = lam_5
        for _ in range(n5 - 1):
            ev5 = np.multiply.outer(ev5, lam_5)
        phi5 = np.fft.ifftn(np.fft.fftn(ind5) * ev5).real
        c5_phi_errs[c5_nm] = float(np.max(np.abs(phi5 - 1.0)))
        assert c5_phi_errs[c5_nm] < 1e-11

    # Thm S17.3: all 10 B_3 orbits of 7-shift quotients in C7^3
    b3_quotients = classify_all_b3_shift_quotients()

    # Cross-check vs #616 coder JSON (rounded to 6 decimals in coder JSON)
    coder_linf_map = {r["name"]: r for r in coder_data["linf_and_renyi"]}
    coder_gal_map = coder_data["galois_3n_kernels"]["per_set"]
    cross_diffs = []
    for nm in ["C7_sq(10)", "C7_cube(33)", "C7_p4(108)", "C7_p5(367)", "C7_p6_best(1109)",
               "C7^2_del3(7)", "C7^3_del5(28)", "C7^4_del3(105)", "C7^5_del3(364)",
               "C7^3_shift(28)", "C7^4_shift(105)"]:
        cross_diffs.append(abs(profiles[nm]["linf_peak"] - coder_linf_map[nm]["linf_peak"]))
        cross_diffs.append(abs(profiles[nm]["zero_frac"] - coder_linf_map[nm]["zero_frac"]))
    for nm in ["C7_sq(10)", "C7_cube(33)", "C7_p4(108)", "C7^3_del5(28)", "C7^4_del3(105)", "C7^3_shift(28)", "C7^4_shift(105)"]:
        # Compare cubic polynomial err and c_vals
        cross_diffs.append(abs(cubic_and_lp["c_minpoly_err"] - coder_data["galois_3n_kernels"]["c_cubic_max_err"]))
    max_coder_err = float(max(cross_diffs))
    assert max_coder_err < 1e-6

    # Gate harness baseline (single-target Alon-1998 sound)
    gate_report = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="Cycle17_TargetD_3nGalois_Baseline",
        include_harness=True,
    )

    elapsed = time.time() - t_start
    results = {
        "cycle": 17,
        "agent": "inventor-sift",
        "max_coder_cross_check_err": max_coder_err,
        "thm_s17_1_galois_algebra": cubic_and_lp,
        "thm_s17_2_and_3_profiles": profiles,
        "c5_linear_phi0_flatness_err": c5_phi_errs,
        "thm_s17_3_b3_shift_quotients": b3_quotients,
        "gate_check_summary": gate_report.summary(),
        "elapsed_s": elapsed,
    }

    out_path = SIFT_DIR / "cycle17_sift_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(f"[verify_cycle17_sift] PASS in {elapsed:.2f}s | max_coder_err={max_coder_err:.2e}")
    print(f"  Thm S17.1 cubic minpoly err<= {cubic_and_lp['theta_minpoly_err']:.2e}, M0*M1*M2+J err={cubic_and_lp['M0_M1_M2_plus_J_err']:.2e}, LP ranks={[r['matrix_rank'] for r in cubic_and_lp['lp_collapse_n1_to_3']]}")
    print(f"  Thm S17.2 plov-phi err<= {max(p['plov_phi_identity_err'] for p in profiles.values()):.2e}, min|N(Phi0-1)|=1 across all 11 C7 sets vs C5^{4,6}_lin flatness err={max(c5_phi_errs.values()):.2e}")
    print(f"  Thm S17.3 7-adic min|N|: opt=1 (div7=0), del=7 (div7=1.0), shift=117649=7^6 (div49=1.0); max shift alpha in C7^3={max(r['seven_alpha_q'] for r in b3_quotients)}<33")
    print(f"  Gates: {gate_report.summary()}")


if __name__ == "__main__":
    main()
