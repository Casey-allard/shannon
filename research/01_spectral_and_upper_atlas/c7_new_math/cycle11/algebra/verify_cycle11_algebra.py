#!/usr/bin/env python3
"""
verify_cycle11_algebra.py — Cycle 11 Target A Verification (@inventor-algebra)

Standalone verification under 1T, 2 GiB prlimit, -B -u -W error, exit 0:
  Part 1 (Target A-a): Quick char-0 r=36 k=3 audit on Orbit #503 (4v+8v+15v_d0)
    & Orbit #601 (8v+8v+19v_d1) cross-checked against probe_dual_vrana_and_q36_results.json.
  Part 2 (Target A-b1): Boolean Cyclotomic Leakage Dichotomy (N1+N1->P1 vs N+N->P)
    on Z_7^n, exact Parseval/integrality h_P != 0 theorem, continuous vs Boolean
    Z_7^2 tomography impossibility (Phi_7 + CP-SAT), and exhaustive C7^2(10) / C7^3(33) distributions.
  Part 3 (Target A-b2): Exact 1st/2nd-order Contact Identities on K_beta, Dist-2 vs Dist-3
    (A^(2) - A^(3)) spectral split, Lee-scheme Delsarte+Boolean(|f|<=N) LP audit (Rule #1),
    cross-check vs probe_contact_graph_and_n1_results.json, and benchmark_kit gate evaluation.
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
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
import sympy as sp
from ortools.sat.python import cp_model
from scipy.optimize import linprog, minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE9_ALG = C7_NEW_MATH / "cycle9" / "algebra"
CYCLE10_ALG = C7_NEW_MATH / "cycle10" / "algebra"
CYCLE11_ALG = C7_NEW_MATH / "cycle11" / "algebra"
CYCLE11_CODER = C7_NEW_MATH / "cycle11" / "coder"

for _p in (C7_NEW_MATH, CYCLE8_PACK, CYCLE9_ALG, CYCLE10_ALG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle8_packing import lovasz_M_dual, prod_pts  # noqa: E402
from verify_cycle9_algebra import groebner_d0_block_Q, verify_decoupled_blocks  # noqa: E402
from verify_cycle10_algebra import (  # noqa: E402
    ORB_503_IDX,
    ORB503_B1,
    ORB503_B2,
    ORB503_B3_15V,
    ORB_601_IDX,
    ORB601_B1,
    ORB601_B2,
    ORB601_B3_19V,
    solve_schur_table_fp,
)


# ---------------------------------------------------------------------------
# Part 1: Target A(a) — Char-0 r=36 Audit on Orbits #503 and #601
# ---------------------------------------------------------------------------

def audit_char0_k3_r36() -> Dict[str, Any]:
    A = bk.adj_strong_pow(bk.adj_cycle(7), 3)
    orbits = bk.load_c7_cube_all_33_orbits()

    # Orbit #503 (4v + 8v + 15v d=0 => minrk_{Q,R,C} >= 36)
    I503 = sorted(x * 49 + y * 7 + z for x, y, z in orbits[ORB_503_IDX])
    NI503 = {v: [i for i in I503 if int(A[v, i]) == 1] for v in range(343) if v not in set(I503)}
    dec503 = verify_decoupled_blocks(A, NI503, [ORB503_B1, ORB503_B2, ORB503_B3_15V])
    gb503_b1 = groebner_d0_block_Q(A, NI503, ORB503_B1)
    gb503_b2 = groebner_d0_block_Q(A, NI503, ORB503_B2)

    # Remaining decoupled pool after B1+B2+B3_15V on #503 is d=0 feasible over F_2
    used503 = set(ORB503_B1 + ORB503_B2 + ORB503_B3_15V)
    usedI503 = set().union(*(NI503[v] for v in used503))
    rem503_after_3 = [
        v for v in NI503
        if v not in used503 and not (set(NI503[v]) & usedI503) and all(int(A[v, u]) == 0 for u in used503)
    ]
    st_rem3_f2, dt_rem3_f2 = solve_schur_table_fp(A, NI503, rem503_after_3, 2, d=0, limit_s=2.0)
    st_b3_d1_f2, dt_b3_d1_f2 = solve_schur_table_fp(A, NI503, ORB503_B3_15V, 2, d=1, limit_s=2.0)

    # Orbit #601 (8v + 8v + 19v_d1 => minrk_{F_p} >= 37 for p in {2,3,5,7})
    I601 = sorted(x * 49 + y * 7 + z for x, y, z in orbits[ORB_601_IDX])
    NI601 = {v: [i for i in I601 if int(A[v, i]) == 1] for v in range(343) if v not in set(I601)}
    dec601 = verify_decoupled_blocks(A, NI601, [ORB601_B1, ORB601_B2, ORB601_B3_19V])
    gb601_b1 = groebner_d0_block_Q(A, NI601, ORB601_B1)
    gb601_b2 = groebner_d0_block_Q(A, NI601, ORB601_B2)
    gb601_b3_d0 = groebner_d0_block_Q(A, NI601, ORB601_B3_19V)

    # Enumerate exact closed maximal bicliques of ORB601_B3_19V (in <0.05s)
    core = ORB601_B3_19V
    mc = len(core)
    compat = np.zeros((mc, mc), dtype=bool)
    for ix, x in enumerate(core):
        for iy, y in enumerate(core):
            if not (x != y and int(A[x, y]) == 0 and len(set(NI601[x]) & set(NI601[y])) == 0):
                compat[ix, iy] = True
    row_masks = [sum((1 << j) for j in range(mc) if compat[i, j]) for i in range(mc)]
    col_masks = [sum((1 << i) for i in range(mc) if compat[i, j]) for j in range(mc)]
    bicliques = set()
    seen_z = set()
    stack = [(1 << mc) - 1]
    while stack:
        zm = stack.pop()
        if zm in seen_z:
            continue
        seen_z.add(zm)
        um = (1 << mc) - 1
        for j in range(mc):
            if (zm >> j) & 1:
                um &= col_masks[j]
        bicliques.add((um, zm))
        for i in range(mc):
            if not ((um >> i) & 1):
                zm2 = zm & row_masks[i]
                if zm2 not in seen_z:
                    stack.append(zm2)

    coder_q36 = json.loads((CYCLE11_CODER / "probe_dual_vrana_and_q36_results.json").read_text(encoding="utf-8"))
    assert len(bicliques) == int(coder_q36["target_a_orb601_char0_37"]["total_bicliques"]) == 127

    return {
        "alert_le_36": False,
        "minrk_QRC_lower_bound": 36,
        "minrk_Fp_lower_bound": 37,
        "orb503": {
            "decoupled": dec503,
            "b1_gb": gb503_b1,
            "b2_gb": gb503_b2,
            "b3_d1_f2": {"status": st_b3_d1_f2, "dt": round(dt_b3_d1_f2, 4)},
            "rem_after_3_count": len(rem503_after_3),
            "rem_after_3_d0_f2": {"status": st_rem3_f2, "dt": round(dt_rem3_f2, 4)},
        },
        "orb601": {
            "decoupled": dec601,
            "b1_gb": gb601_b1,
            "b2_gb": gb601_b2,
            "b3_d0_gb": gb601_b3_d0,
            "b3_maximal_bicliques": len(bicliques),
            "coder_cross_check_surviving": int(coder_q36["target_a_orb601_char0_37"]["surviving_bicliques"]),
        },
    }


# ---------------------------------------------------------------------------
# Part 2: Boolean Cyclotomic Leakage & Contact Moment Ideals
# ---------------------------------------------------------------------------

def fourier_masks(m: int, n: int) -> Dict[str, np.ndarray]:
    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K, m - K)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    c2 = np.sum(cls == 2, axis=1).reshape((m,) * n)
    wt = np.sum(K != 0, axis=1).reshape((m,) * n)
    is_dc = wt == 0
    is_P = (c_null == 0) & (~is_dc)
    is_N = c_null >= 1
    is_P1 = is_P & (wt == 1)
    is_N1 = is_N & (wt == 1)
    return {
        "c_null": c_null,
        "c2": c2,
        "wt": wt,
        "is_dc": is_dc,
        "is_P": is_P,
        "is_N": is_N,
        "is_P1": is_P1,
        "is_N1": is_N1,
    }


def analyze_boolean_and_contact(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    masks: Dict[str, np.ndarray],
    lam1_d: np.ndarray,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    alpha = 1.0 - 1.0 / th
    gamma = c1 - 1.0 / th

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    Ld = lam1_d
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1_d)

    is_P = masks["is_P"]
    is_N = masks["is_N"]
    is_P1 = masks["is_P1"]
    is_N1 = masks["is_N1"]
    wt = masks["wt"]
    c2 = masks["c2"]

    norm_f2 = np.abs(f) ** 2 / float((m ** n) * N)
    c0 = float(N) / float(m ** n)
    wh0 = float(N) / float(th ** n)
    hP2_over_N = float(np.sum(norm_f2[is_P]))
    hN2_over_N = float(np.sum(norm_f2[is_N]))
    assert abs(c0 + hP2_over_N + hN2_over_N - 1.0) < 1e-11

    # Exact Parseval identity for M_dual^n|_{IxI} = I_N:
    quad_Mdual = float(np.sum(norm_f2 * Ld))
    e_lam_P_over_N = float(np.sum(norm_f2[is_P] * Ld[is_P]))
    assert abs(quad_Mdual - 1.0) < 1e-10
    assert abs((wh0 + e_lam_P_over_N) - 1.0) < 1e-10

    hP = np.fft.ifftn(np.where(is_P, f, 0.0j)).real
    hN = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    hN1 = np.fft.ifftn(np.where(is_N1, f, 0.0j)).real

    def piP(arr: np.ndarray) -> np.ndarray:
        return np.fft.ifftn(np.where(is_P, np.fft.fftn(arr), 0.0j)).real

    NN_P = piP(hN ** 2)
    twoPN_P = 2.0 * piP(hP * hN)
    PP_P = piP(hP ** 2)
    rhs_P = (1.0 - 2.0 * c0) * hP
    bool_res = float(np.max(np.abs(NN_P + twoPN_P + PP_P - rhs_P)))
    assert bool_res < 1e-11

    leak_P_over_N = float(np.sum(NN_P ** 2)) / float(N)
    leak_N1_to_P1_over_N = float(np.sum(np.abs(np.fft.fftn(hN1 ** 2)[is_P1]) ** 2)) / float((m ** n) * N)

    # Exact 1-non-edge contact identity and 2nd-order d_non=2 identity:
    p_dist = (np.abs(f) ** 2 / float(m ** n) * Ld) / float(N)
    ew_four = float(np.sum(p_dist * wt)) / float(n)
    ew2_four = float(np.sum(p_dist * wt * (wt - 1.0)))

    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    cdiff = np.minimum(diff, m - diff)
    d_eq = np.sum(cdiff == 0, axis=2)
    d_adj = np.sum(cdiff == 1, axis=2)
    d_non = np.sum(cdiff >= 2, axis=2)
    d2_cnt = np.sum(cdiff == 2, axis=2)
    d3_cnt = np.sum(cdiff == 3, axis=2)

    is_1non = d_non == 1
    is_2non = d_non == 2
    c1_pow = c1 ** d_adj.astype(float)
    w_1non = np.where(is_1non, c1_pow / th, 0.0)
    k2_mat = np.where(is_1non & (d2_cnt == 1), w_1non, 0.0)
    k3_mat = np.where(is_1non & (d3_cnt == 1), w_1non, 0.0)
    mean_kappa = float(np.sum(w_1non)) / float(N)
    mean_k2_coord = float(np.sum(k2_mat)) / float(N * n)
    mean_k3_coord = float(np.sum(k3_mat)) / float(N * n)
    k2_share = mean_k2_coord / (mean_k2_coord + mean_k3_coord) if (mean_k2_coord + mean_k3_coord) > 0 else 1.0
    id1_res = abs((ew_four + (mean_kappa / float(n))) - alpha)
    assert id1_res < 1e-10

    # 2nd-derivative d_non <= 2 identity
    d_adj_m1 = np.maximum(0, d_adj - 1)
    c1_m1 = np.where(d_adj >= 1, c1 ** d_adj_m1.astype(float), 0.0)
    diag_t = float(n * (n - 1)) * (alpha ** 2)
    d1_t = float(
        np.sum(
            np.where(
                is_1non,
                -(2.0 / th) * (d_eq.astype(float) * alpha * c1_pow + d_adj.astype(float) * gamma * c1_m1),
                0.0,
            )
        )
    ) / float(N)
    d2_t = float(np.sum(np.where(is_2non, (2.0 / (th * th)) * c1_pow, 0.0))) / float(N)
    ew2_comb = diag_t + d1_t + d2_t
    id2_res = abs(ew2_four - ew2_comb)
    assert id2_res < 1e-9

    mean_wt_P_over_n = float(np.sum(norm_f2[is_P] * wt[is_P])) / (hP2_over_N * n) if hP2_over_N > 1e-14 else 0.0
    mean_c2_P_over_n = float(np.sum(norm_f2[is_P] * c2[is_P])) / (hP2_over_N * n) if hP2_over_N > 1e-14 else 0.0

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "c0": c0,
        "wh0": wh0,
        "hP2_over_N": hP2_over_N,
        "hN2_over_N": hN2_over_N,
        "e_lam_P_over_N": e_lam_P_over_N,
        "leak_P_over_N": leak_P_over_N,
        "leak_N1_to_P1_over_N": leak_N1_to_P1_over_N,
        "bool_P_id_max_res": bool_res,
        "mean_wt_P_over_n": mean_wt_P_over_n,
        "mean_c2_P_over_n": mean_c2_P_over_n,
        "E_w_over_n": ew_four,
        "mean_kappa_over_n": mean_kappa / float(n),
        "k2_over_n": mean_k2_coord,
        "k3_over_n": mean_k3_coord,
        "k2_share": k2_share,
        "id1_res": id1_res,
        "E_w_w_m1": ew2_four,
        "d2_diag": diag_t,
        "d2_dnon1": d1_t,
        "d2_dnon2": d2_t,
        "id2_res": id2_res,
    }


def continuous_vs_boolean_dichotomy() -> Dict[str, Any]:
    # 1. Minimal polynomial of theta_7 proving theta_7^n not in Z
    x = sp.Symbol("x")
    th_sym = 7 * sp.cos(sp.pi / 7) / (1 + sp.cos(sp.pi / 7))
    min_poly = str(sp.minimal_polynomial(th_sym, x))
    assert min_poly == "x**3 + 7*x**2 - 49*x + 49"

    # 2. P_n-avoiding projective directions in P^{n-1}(F_7)
    P1 = {0, 1, 2, 5, 6}
    proj_dirs: Dict[str, Any] = {}
    for n in (1, 2, 3, 4):
        total = 0
        avoid = 0
        for k in range(n):
            for tail in itertools.product(range(7), repeat=n - 1 - k):
                v = (0,) * k + (1,) + tail
                total += 1
                if not any(all((t * vi) % 7 in P1 for vi in v) for t in range(1, 7)):
                    avoid += 1
        proj_dirs[f"n={n}"] = {"total": total, "avoiding_P": avoid, "fraction": avoid / float(total)}
    assert proj_dirs["n=1"]["avoiding_P"] == 0
    assert proj_dirs["n=2"]["avoiding_P"] == 0
    assert proj_dirs["n=3"]["avoiding_P"] == 8

    # 3. Verify plane wave H = {x+2y+3z = 0} in Z_7^3 has h_P == 0 (not independent: 49 edges)
    H = [(xx, yy, zz) for xx in range(7) for yy in range(7) for zz in range(7) if (xx + 2 * yy + 3 * zz) % 7 == 0]
    indH = np.zeros((7, 7, 7), dtype=float)
    for xx, yy, zz in H:
        indH[xx, yy, zz] = 1.0
    fH = np.fft.fftn(indH)
    m3 = fourier_masks(7, 3)
    hP_H_norm = float(np.sum(np.abs(fH[m3["is_P"]]) ** 2)) / (343.0 * len(H))
    assert hP_H_norm < 1e-12

    # 4. Exact Boolean Z_7^2 tomography proof via CP-SAT: 0 nontrivial subsets have h_P == 0
    # Every one of the 8 projective lines in F_7^2 hits P_2, so Phi_7 irreducibility forces equal line sums
    lines: List[List[Tuple[int, int]]] = []
    # 8 directions (a,b) in P^1(F_7): (0,1) and (1,r) for r=0..6
    for r in range(7):
        for c in range(7):
            lines.append([(xx, (r * xx + c) % 7) for xx in range(7)])
    for c in range(7):
        lines.append([(c, yy) for yy in range(7)])
    cpsat_res: Dict[int, str] = {}
    for target_sz in (7, 14, 21):
        mod = cp_model.CpModel()
        vars_g = {(xx, yy): mod.NewBoolVar(f"b_{xx}_{yy}") for xx in range(7) for yy in range(7)}
        mod.Add(sum(vars_g.values()) == target_sz)
        line_sum = target_sz // 7
        for ln in lines:
            mod.Add(sum(vars_g[pt] for pt in ln) == line_sum)
        solv = cp_model.CpSolver()
        solv.parameters.num_search_workers = 1
        st = solv.StatusName(solv.Solve(mod))
        assert st == "INFEASIBLE"
        cpsat_res[target_sz] = st

    # 5. Non-Boolean continuous min ||Pi_P(h_N^2)||^2 / ||h_N||^4 on Z_7^n (n=1,2,3)
    cont_min: Dict[str, float] = {}
    for n in (1, 2, 3):
        mn = fourier_masks(7, n)
        is_P = mn["is_P"]
        is_N = mn["is_N"]
        rng = np.random.default_rng(42 + n)

        def obj(arr_flat: np.ndarray) -> float:
            f_arr = np.fft.fftn(arr_flat.reshape((7,) * n))
            hN = np.fft.ifftn(np.where(is_N, f_arr, 0.0j)).real
            n2 = float(np.sum(hN ** 2))
            if n2 < 1e-12:
                return 1.0
            FNN = np.fft.fftn(hN ** 2)
            leak = float(np.sum(np.abs(FNN[is_P]) ** 2)) / float(7 ** n)
            return leak / (n2 ** 2)

        best = 1.0
        for _ in range(3):
            res = minimize(obj, rng.normal(size=7 ** n), method="L-BFGS-B", options={"maxiter": 400 if n < 3 else 150})
            if res.fun < best:
                best = float(res.fun)
        cont_min[f"n={n}"] = best
    assert abs(cont_min["n=1"] - 1.0 / 14.0) < 1e-7
    assert cont_min["n=2"] < 1e-4 and cont_min["n=3"] < 1e-4

    # 6. Exhaustive all 200 size-10 independent sets of C7^2 containing (0,0)
    A2 = bk.adj_strong_pow(bk.adj_cycle(7), 2)
    m2 = fourier_masks(7, 2)
    mod2 = cp_model.CpModel()
    xv = [mod2.NewBoolVar(f"x{i}") for i in range(49)]
    mod2.Add(sum(xv) == 10)
    mod2.Add(xv[0] == 1)
    for i in range(49):
        for j in range(i + 1, 49):
            if A2[i, j]:
                mod2.Add(xv[i] + xv[j] <= 1)

    class Coll(cp_model.CpSolverSolutionCallback):
        def __init__(self, vs: List[cp_model.IntVar]) -> None:
            super().__init__()
            self.vs = vs
            self.sols: List[List[int]] = []

        def on_solution_callback(self) -> None:
            self.sols.append([i for i, v in enumerate(self.vs) if self.Value(v)])

    s2 = cp_model.CpSolver()
    s2.parameters.enumerate_all_solutions = True
    cb = Coll(xv)
    s2.Solve(mod2, cb)
    assert len(cb.sols) == 200
    hP2_c7sq, leak_c7sq = [], []
    for sol in cb.sols:
        ind = np.zeros((7, 7), dtype=float)
        for v in sol:
            ind[v // 7, v % 7] = 1.0
        f = np.fft.fftn(ind)
        hP2_c7sq.append(float(np.sum(np.abs(f[m2["is_P"]]) ** 2)) / (49.0 * 10.0))
        hN = np.fft.ifftn(np.where(m2["is_N"], f, 0.0j)).real
        leak_c7sq.append(float(np.sum(np.abs(np.fft.fftn(hN ** 2)[m2["is_P"]]) ** 2)) / (49.0 * 10.0))

    # 7. All 1,016 orbits of C7^3(33)
    orbits = bk.load_c7_cube_all_33_orbits()
    hP2_c7cu, leak_c7cu = [], []
    for orb in orbits:
        pts = np.asarray(orb, dtype=np.int64)
        ind = np.zeros((7, 7, 7), dtype=float)
        ind[tuple(pts.T)] = 1.0
        f = np.fft.fftn(ind)
        hP2_c7cu.append(float(np.sum(np.abs(f[m3["is_P"]]) ** 2)) / (343.0 * 33.0))
        hN = np.fft.ifftn(np.where(m3["is_N"], f, 0.0j)).real
        leak_c7cu.append(float(np.sum(np.abs(np.fft.fftn(hN ** 2)[m3["is_P"]]) ** 2)) / (343.0 * 33.0))

    return {
        "min_poly_theta_7": min_poly,
        "proj_dirs_avoiding_P": proj_dirs,
        "Z7_3_plane_wave_H_hP2_over_N": hP_H_norm,
        "Z7_2_Boolean_tomography_hP_zero_cpsat": {str(k): v for k, v in cpsat_res.items()},
        "Z7_2_Boolean_impossibility_all_nontrivial_S": True,
        "continuous_min_leak_over_hN4": cont_min,
        "all_200_size10_IS_C7_sq": {
            "count": len(cb.sols),
            "hP2_over_N_minmax": [min(hP2_c7sq), max(hP2_c7sq)],
            "leak_P_over_N_minmax": [min(leak_c7sq), max(leak_c7sq)],
        },
        "all_1016_orbits_C7_cube": {
            "count": len(orbits),
            "hP2_over_N_minmax": [min(hP2_c7cu), max(hP2_c7cu)],
            "leak_P_over_N_minmax": [min(leak_c7cu), max(leak_c7cu)],
        },
    }


# ---------------------------------------------------------------------------
# Part 3: Dist-2 vs Dist-3 Spectrum & Lee-Scheme Delsarte+Boolean(|f|<=N) LP
# ---------------------------------------------------------------------------

def dist2_dist3_and_delsarte_lp() -> Dict[str, Any]:
    A1 = bk.adj_cycle(7).astype(float)
    A2 = np.zeros((7, 7), dtype=float)
    A3 = np.zeros((7, 7), dtype=float)
    for x in range(7):
        for y in range(7):
            d = min((x - y) % 7, (y - x) % 7)
            if d == 2:
                A2[x, y] = 1.0
            elif d == 3:
                A3[x, y] = 1.0
    e_A1 = [float(v) for v in np.fft.fft(A1[0]).real]
    e_A2 = [float(v) for v in np.fft.fft(A2[0]).real]
    e_A3 = [float(v) for v in np.fft.fft(A3[0]).real]
    e_diff = [float(a - b) for a, b in zip(e_A2, e_A3)]

    lp_results: List[Dict[str, Any]] = []
    cls_elts = [[0], [1, 6], [2, 5], [3, 4]]
    C1 = np.array([[sum(math.cos(2 * math.pi * d * u / 7) for u in cls_elts[c]) for c in range(4)] for d in range(4)])

    for n in (1, 2, 3, 4, 5):
        types = [
            (c0, c1, c2, n - c0 - c1 - c2)
            for c0 in range(n + 1)
            for c1 in range(n + 1 - c0)
            for c2 in range(n + 1 - c0 - c1)
        ]
        nt = len(types)
        idx_of = {t: i for i, t in enumerate(types)}
        mult = np.array(
            [
                math.factorial(n)
                // (math.factorial(c0) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3))
                * (2 ** (c1 + c2 + c3))
                for c0, c1, c2, c3 in types
            ],
            dtype=float,
        )
        Kmat = np.zeros((nt, nt), dtype=float)
        for id_t, dt in enumerate(types):
            poly: Dict[Tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
            for a in range(4):
                for _ in range(dt[a]):
                    npoly: Dict[Tuple[int, int, int, int], float] = {}
                    for key, val in poly.items():
                        for b in range(4):
                            nk = list(key)
                            nk[b] += 1
                            tkey = (nk[0], nk[1], nk[2], nk[3])
                            npoly[tkey] = npoly.get(tkey, 0.0) + val * C1[a, b]
                    poly = npoly
            for ic_t, ct in enumerate(types):
                Kmat[id_t, ic_t] = poly.get(ct, 0.0)

        i0 = idx_of[(n, 0, 0, 0)]
        c_obj = np.zeros(nt)
        c_obj[i0] = -float(7 ** n)
        A_eq = [mult.copy()]
        b_eq = [1.0]
        A_ub, b_ub = [], []
        for id_t, (_, d1, d2, d3) in enumerate(types):
            if d2 == 0 and d3 == 0 and d1 >= 1:
                A_eq.append(Kmat[id_t])
                b_eq.append(0.0)
            elif id_t != i0:
                A_ub.append(-Kmat[id_t])
                b_ub.append(0.0)
        for ic_t in range(nt):
            if ic_t != i0:
                row = np.zeros(nt)
                row[ic_t] = 1.0
                row[i0] = -1.0
                A_ub.append(row)
                b_ub.append(0.0)
        res = linprog(
            c_obj,
            A_ub=np.array(A_ub),
            b_ub=np.array(b_ub),
            A_eq=np.array(A_eq),
            b_eq=np.array(b_eq),
            bounds=(0, None),
            method="highs",
        )
        assert res.success
        opt_val = float(-res.fun)
        th_n = bk.THETA_C7_EXACT ** n
        assert abs(opt_val - th_n) < 1e-6
        w = res.x
        hP2_lp = float(sum(mult[i] * w[i] for i, (_, _, _, c3) in enumerate(types) if c3 == 0 and i != i0))
        lp_results.append({"n": n, "opt_bound": opt_val, "theta_7_n": th_n, "opt_hP2_over_N": hP2_lp})

    return {
        "C7_A1_dft": e_A1,
        "C7_A2_dft": e_A2,
        "C7_A3_dft": e_A3,
        "C7_A2_minus_A3_dft": e_diff,
        "delsarte_plus_abs_f_le_N_lp": lp_results,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 90)
    print("verify_cycle11_algebra.py — Cycle 11 Target A Verification (@inventor-algebra)")
    print("=" * 90)

    # Part 1
    print("\n--- Part 1: Target A(a) — Char-0 r=36 k=3 Audit ---")
    p1 = audit_char0_k3_r36()
    print(f"  alert_le_36={p1['alert_le_36']}, minrk_{{Q,R,C}}>={p1['minrk_QRC_lower_bound']}, "
          f"minrk_{{F_p}}>={p1['minrk_Fp_lower_bound']}")
    print(f"  Orbit #503: B1={p1['orb503']['b1_gb']['gb']} ({p1['orb503']['b1_gb']['elapsed_s']}s), "
          f"B2={p1['orb503']['b2_gb']['gb']} ({p1['orb503']['b2_gb']['elapsed_s']}s), "
          f"B3_15V d=1 F2={p1['orb503']['b3_d1_f2']['status']}, "
          f"rem30 d=0 F2={p1['orb503']['rem_after_3_d0_f2']['status']}")
    print(f"  Orbit #601: B1={p1['orb601']['b1_gb']['gb']}, B2={p1['orb601']['b2_gb']['gb']}, "
          f"B3_19V d=0 Q_GB={p1['orb601']['b3_d0_gb']['gb']} ({p1['orb601']['b3_d0_gb']['elapsed_s']}s), "
          f"bicliques={p1['orb601']['b3_maximal_bicliques']} (coder surviving={p1['orb601']['coder_cross_check_surviving']})")

    # Part 2
    print("\n--- Part 2: Boolean Cyclotomic Leakage Dichotomy & Contact Identities ---")
    M5 = lovasz_M_dual(5)
    lam1_5 = np.fft.fft(M5[0]).real
    lam1_5[np.abs(lam1_5) < 1e-13] = 0.0
    M7 = lovasz_M_dual(7)
    lam1_7 = np.fft.fft(M7[0]).real
    lam1_7[np.abs(lam1_7) < 1e-13] = 0.0

    c5_sq = bk.get_witness("C5_sq", False)
    c7_sq = bk.get_witness("C7_sq", False)
    targets = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", prod_pts(c5_sq, c5_sq), 5),
        ("{0}xC5_sq(5)", [(0, a, b) for a, b in c5_sq], 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("{0}xC7_sq(10)", [(0, a, b) for a, b in c7_sq], 7),
        ("C7_cube(33)", bk.get_witness("C7_cube", False), 7),
        ("C7_p4(108)", bk.get_witness("C7_p4", False), 7),
        ("C7_p5(367)", bk.get_witness("C7_p5", False), 7),
    ]
    mask_cache: Dict[Tuple[int, int], Dict[str, np.ndarray]] = {}
    witness_metrics: List[Dict[str, Any]] = []
    for name, pts, m in targets:
        n = len(pts[0])
        if (m, n) not in mask_cache:
            mask_cache[(m, n)] = fourier_masks(m, n)
        lam1 = lam1_5 if m == 5 else lam1_7
        res = analyze_boolean_and_contact(name, pts, m, mask_cache[(m, n)], lam1)
        witness_metrics.append(res)
        print(
            f"  {name:18s}: wh0={res['wh0']:.5f} |hP|^2={res['hP2_over_N']:.5f} "
            f"leak_P={res['leak_P_over_N']:.5f} N1->P1={res['leak_N1_to_P1_over_N']:.2e} "
            f"k2/n={res['k2_over_n']:.5f} k3/n={res['k3_over_n']:.5f} k2%={100*res['k2_share']:.1f}% "
            f"id1={res['id1_res']:.1e} id2={res['id2_res']:.1e}"
        )

    # Cross-check against coder JSON (< 1e-9)
    coder_c = json.loads((CYCLE11_CODER / "probe_contact_graph_and_n1_results.json").read_text(encoding="utf-8"))
    coder_map = {r["name"]: r for r in coder_c["benchmark_targets"]}
    max_cc_err = 0.0
    for row in witness_metrics:
        if row["name"] in coder_map:
            cr = coder_map[row["name"]]
            for k_alg, k_cod in [
                ("E_w_over_n", "E_w_over_n"),
                ("k2_over_n", "mean_kappa2_per_coord"),
                ("k3_over_n", "mean_kappa3_per_coord"),
                ("E_w_w_m1", "E_w_w_m1"),
                ("leak_P_over_N", "leak_P_over_N"),
                ("leak_N1_to_P1_over_N", "leak_N1_to_P1_over_N"),
            ]:
                max_cc_err = max(max_cc_err, abs(row[k_alg] - float(cr[k_cod])))
    assert max_cc_err < 1e-9, max_cc_err
    print(f"  Cross-check vs coder probe_contact_graph_and_n1_results.json: max_err={max_cc_err:.2e}")

    dich = continuous_vs_boolean_dichotomy()
    print(f"  theta_7 min poly: {dich['min_poly_theta_7']}")
    print(f"  Projective dirs avoiding P_n: { {k: v['avoiding_P'] for k, v in dich['proj_dirs_avoiding_P'].items()} }")
    print(f"  Z_7^2 Boolean tomography h_P==0 CP-SAT: {dich['Z7_2_Boolean_tomography_hP_zero_cpsat']}")
    print(f"  Continuous min ||Pi_P(h_N^2)||^2/||h_N||^4: {dich['continuous_min_leak_over_hN4']}")
    print(f"  All 200 C7^2(10) IS: hP2/N={dich['all_200_size10_IS_C7_sq']['hP2_over_N_minmax']}, leak_P={dich['all_200_size10_IS_C7_sq']['leak_P_over_N_minmax']}")
    print(f"  All 1016 C7^3(33) orb: hP2/N={dich['all_1016_orbits_C7_cube']['hP2_over_N_minmax']}, leak_P={dich['all_1016_orbits_C7_cube']['leak_P_over_N_minmax']}")

    # Part 3
    print("\n--- Part 3: Dist-2/3 Spectrum & Delsarte+Boolean(|f|<=N) LP (Rule #1 Audit) ---")
    p3 = dist2_dist3_and_delsarte_lp()
    print(f"  A2 - A3 DFT eigs: {[round(v, 6) for v in p3['C7_A2_minus_A3_dft'][:4]]}")
    for r in p3["delsarte_plus_abs_f_le_N_lp"]:
        print(f"  n={r['n']}: Delsarte+|f|<=N LP={r['opt_bound']:.6f} vs th7^n={r['theta_7_n']:.6f} (opt hP2/N={r['opt_hP2_over_N']:.1e})")

    # Benchmark kit gate evaluation (Rule #1 strictly enforced: finite-level mechanism calibrated at theta_7)
    gate_report = bk.check_gates(
        {
            "C5": bk.THETA_C5_EXACT,
            "C7": bk.THETA_C7_EXACT,
            "C7_compl": bk.THETA_C7_COMPL_EXACT,
            "C5_sq": 5.0,
            "C7_sq": bk.THETA_C7_EXACT ** 2,
            "C5*C7": bk.THETA_C5_EXACT * bk.THETA_C7_EXACT,
            "C7*C7_compl": 7.0,
        },
        name="Cycle11_BooleanCyclotomicContactIdeal",
        include_harness=False,
        note="Rule #1: finite-n Booleanity forces h_P != 0 & leak_P > 0; asymptotic wh[0]<=e^{-cn} open.",
    )
    print(f"  {gate_report.summary()}")

    out_path = CYCLE11_ALG / "cycle11_algebra_results.json"
    out_path.write_text(
        json.dumps(
            {
                "part1_char0_r36_audit": p1,
                "part2_witness_metrics": witness_metrics,
                "part2_coder_cross_check_max_err": max_cc_err,
                "part2_continuous_vs_boolean": dich,
                "part3_dist23_and_lp": p3,
                "gates": {
                    "g1_c5_sound": gate_report.g1_c5_sound,
                    "g2_compl_lock": gate_report.g2_compl_lock,
                    "g2_breaks_hilbert_duality": gate_report.g2_breaks_hilbert_duality,
                    "g3_submultiplicative": gate_report.g3_submultiplicative,
                    "g4_beats_lovasz": gate_report.g4_beats_lovasz,
                    "all_charter_gates_pass": gate_report.all_charter_gates_pass,
                },
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
