#!/usr/bin/env python3
"""
Gen 4 Phase B — Probes G4-F1, G4-F2 (Radial LP), G4-F3 (Exact (8,3) Pure-Kernel CP-SAT)
for `@theorist-fourier`:
  - G4-F1: Test Conjecture G11-Conj — exact one-sided lower-tail MGF
           log E_{xi!=0}[exp(-t * lambda(xi))] vs Maurer quadratic -t + 0.5 t^2 Var(lambda)
           and exact Schrijver water-filling crossing tau* (|B_{tau*}| <= 0.5*lambda(0))
           across random & pure-kernel (9,3), (10,3), (11,4), (12,4), (13,5)!
  - G4-F2: Cutting-plane Radial LP (c_w per edge Hamming weight w=1..n) on 3-color
           pure-kernel (9,3), (10,3), (11,3) subspaces (complementing `#47` & `G4-S1`).
  - G4-F3: Exact symmetry-broken CP-SAT existence test for 3-color pure-kernel (8, 3)
           subspaces W = [I_3 | P] <= F_7^8 (calibrated on impossible (7, 3)!).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1
sys.path.insert(0, str(Path(__file__).parent))
import probe_spectrum_g4 as sg4


THETA7 = lh.THETA_C7_EXACT
C1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
COS_TAB = 2.0 * np.cos(2.0 * math.pi * np.arange(7) / 7.0)


# =============================================================================
# Probe G4-F1: One-Sided Lower-Tail MGF & Schrijver Water-Filling Crossing tau*
# =============================================================================

def eval_g11_stats(P: np.ndarray, t_grid: List[float]) -> Dict[str, Any]:
    r, k = P.shape
    n = r + k
    G = sg4.get_tern_nz(k)
    Y = (-G.astype(np.int16) @ P.T.astype(np.int16)) % 7
    Y = np.where(Y > 3, Y - 7, Y)
    mask = np.all(np.abs(Y) <= 1, axis=1)
    G_ok, Y_ok = G[mask], Y[mask]
    wts = (np.sum(G_ok != 0, axis=1) + np.sum(Y_ok != 0, axis=1)).astype(np.int64)
    coords = tuple((G_ok[:, j] % 7) for j in range(k))
    arr = np.zeros((7,) * k, dtype=np.float64)
    arr[(0,) * k] = 1.0
    if len(wts) > 0:
        arr[coords] = C1_7 ** wts
    ev = np.fft.fftn(arr).real.ravel()
    l0 = float(ev[0])
    perp = ev[1:]
    c_W = l0 / (float(7 ** k) / (THETA7 ** n)) - 1.0
    var_emp = float(np.mean((perp - 1.0) ** 2))
    lmin = float(np.min(perp))

    # Exact one-sided MGF: log E[exp(-t * lambda)] using log-sum-exp stability
    mgf_C = {}
    for t in t_grid:
        shifted = -t * (perp - lmin)
        log_e = -t * lmin + math.log(float(np.mean(np.exp(shifted))))
        c_eff = (log_e + t) / (t * t * var_emp) if var_emp > 1e-18 else 0.0
        mgf_C[str(t)] = float(c_eff)

    # Exact crossing tau* where |B_{tau*}| <= 0.5 * l0 (i.e. m_cut = floor(0.5 * l0)-th smallest eigenvalue!)
    m_cut = max(0, int(math.floor(0.5 * l0)))
    m_max = min(len(perp) - 1, max(m_cut + 2, int(math.ceil(l0)) + 2))
    smallest = np.partition(perp, m_max)[: m_max + 1]
    smallest.sort()
    tau_star = float(smallest[m_cut]) if m_cut < len(smallest) else float(smallest[-1])

    # Exact optimal Theorem G11(a2) water-filling ratio over m = 0..floor(l0)-1:
    best_wf_rat = 1.0 / (1.0 + c_W)
    for m in range(0, min(len(smallest), int(math.floor(l0)))):
        tau_m = float(smallest[m])
        denom = 1.0 - tau_m * (1.0 + m) / l0
        if denom > 1e-12:
            rat_m = (1.0 - tau_m) / ((1.0 + c_W) * denom)
            if rat_m < best_wf_rat:
                best_wf_rat = rat_m

    d_edge = int(np.min(wts)) if len(wts) > 0 else 0
    return {
        "deg": len(wts),
        "d_edge": d_edge,
        "l0": l0,
        "c_W": float(c_W),
        "lmin": lmin,
        "var_emp": var_emp,
        "tau_star": tau_star,
        "one_minus_tau_star": 1.0 - tau_star,
        "wf_ratio": float(best_wf_rat),
        "wf_per_coord": float(best_wf_rat ** (1.0 / n)),
        "C_eff": mgf_C,
    }


def run_g4_f1(rng: np.random.Generator) -> Dict[str, Any]:
    print("=== Probe G4-F1: Conjecture G11-Conj (One-Sided MGF & Water-Filling tau*) ===")
    t0 = time.perf_counter()
    t_grid = [1.0, 2.0, 5.0, 10.0, 15.0, 20.0]
    specs = [
        ("pk(9,3)", 9, 3, 25, True),
        ("rand(9,3)", 9, 3, 25, False),
        ("pk(10,3)", 10, 3, 25, True),
        ("rand(10,3)", 10, 3, 25, False),
        ("rand(11,4)", 11, 4, 25, False),
        ("rand(12,4)", 12, 4, 15, False),
        ("rand(13,5)", 13, 5, 15, False),
    ]
    rows = []
    for label, n, r, n_want, pk_only in specs:
        tc = time.perf_counter()
        k = n - r
        kappa = r / n
        if pk_only:
            Ps = sg4.sample_3color_pk(r, k, n_want, rng, max_trials=8000)
        else:
            Ps = []
            while len(Ps) < n_want:
                P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
                if s1.is_nondegenerate_P(P):
                    Ps.append(P)
        recs = [eval_g11_stats(P, t_grid) for P in Ps]
        c_med = {str(t): float(np.median([x["C_eff"][str(t)] for x in recs])) for t in t_grid}
        c_max = {str(t): float(np.max([x["C_eff"][str(t)] for x in recs])) for t in t_grid}
        omt = [x["one_minus_tau_star"] for x in recs]
        wfr = [x["wf_ratio"] for x in recs]
        wfpc = [x["wf_per_coord"] for x in recs]
        vrs = [x["var_emp"] for x in recs]

        entry = {
            "label": label, "n": n, "r": r, "k": k, "kappa": round(kappa, 6), "n_eval": len(recs),
            "var_med": float(np.median(vrs)),
            "one_minus_tau_star_med_min_max": [float(np.median(omt)), float(min(omt)), float(max(omt))],
            "wf_ratio_med_min_max": [float(np.median(wfr)), float(min(wfr)), float(max(wfr))],
            "wf_per_coord_med": float(np.median(wfpc)),
            "C_eff_med": c_med,
            "C_eff_max": c_max,
            "elapsed_s": time.perf_counter() - tc,
        }
        rows.append(entry)
        print(
            f"  {label:11s} (kap={kappa:.4f}, n={len(recs):2d}): Var_med={entry['var_med']:.4e} | "
            f"1-tau*_med={entry['one_minus_tau_star_med_min_max'][0]:.4f} | "
            f"WF_rat_med={entry['wf_ratio_med_min_max'][0]:.4f} (pc={entry['wf_per_coord_med']:.4f}) | "
            f"C_eff_med(t=1,5,10,20)=({c_med['1.0']:.3f},{c_med['5.0']:.3f},{c_med['10.0']:.3f},{c_med['20.0']:.3f}) "
            f"max(t=10)={c_max['10.0']:.3f} ({entry['elapsed_s']:.2f}s)"
        )
    return {"rows": rows, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G4-F2: Cutting-Plane Radial LP (c_w per edge Hamming weight) on pk(9,3),(10,3),(11,3)
# =============================================================================

def solve_radial_lp_cutting_plane(P: np.ndarray) -> Dict[str, Any]:
    """
    Exact certified cutting-plane Radial LP: Y(u) = c_{wt(u)} on E(G_U), Y(0) = 1,
    maximizing 1 + sum_w n_w c_w  s.t.  1 + sum_w c_w * A_w_hat(xi) >= 0 for all xi in F_7^k!
    Only <= n variables! Uses FFT to compute A_w_hat(xi) for each weight class w in 1..n!
    """
    t0 = time.perf_counter()
    r, k = P.shape
    n = r + k
    G = sg4.get_tern_nz(k)
    Y = (-G.astype(np.int16) @ P.T.astype(np.int16)) % 7
    Y = np.where(Y > 3, Y - 7, Y)
    mask = np.all(np.abs(Y) <= 1, axis=1)
    G_ok, Y_ok = G[mask], Y[mask]
    wts = (np.sum(G_ok != 0, axis=1) + np.sum(Y_ok != 0, axis=1)).astype(np.int64)
    uniq_w = sorted(set(int(w) for w in wts))
    nw = len(uniq_w)
    if nw == 0:
        return {"n": n, "r": r, "k": k, "radial_ratio": float(7 ** k) / (THETA7 ** n), "elapsed_s": time.perf_counter() - t0}

    # Compute exact A_w_hat(xi) for each weight w via ONE FFT per weight class (<= 9 FFTs!)
    # Use float32 storage for k >= 8 (saves 2x RAM under 2GB prlimit!)
    shape = (7,) * k
    N = 7 ** k
    col_dtype = np.float32 if k >= 8 else np.float64
    A_hat_cols = np.empty((N, nw), dtype=col_dtype)
    counts_w = np.zeros(nw, dtype=np.float64)
    for wi, w in enumerate(uniq_w):
        sel = (wts == w)
        Gw = G_ok[sel]
        counts_w[wi] = float(len(Gw))
        arr = np.zeros(shape, dtype=np.float64)
        arr[tuple((Gw[:, j] % 7) for j in range(k))] = 1.0
        A_hat_cols[:, wi] = np.fft.fftn(arr).real.ravel().astype(col_dtype)
        del arr

    # Cutting-plane LP over all N cosets: maximize 1 + counts_w . c  s.t.  1 + A_hat_cols @ c >= 0
    active = list(range(0, N, max(1, N // 400)))
    active_set = set(active)
    c_cur = np.zeros(nw, dtype=np.float64)
    for rnd in range(25):
        res = linprog(-counts_w, A_ub=-A_hat_cols[active].astype(np.float64), b_ub=np.ones(len(active)), bounds=(-1.0, 1.0), method="highs")
        assert res.success, f"Radial LP failed: {res.message}"
        c_cur = res.x
        vals = 1.0 + A_hat_cols @ c_cur.astype(col_dtype)
        min_v = float(np.min(vals))
        if min_v >= -1e-6:
            break
        worst = np.argpartition(vals, min(150, N - 1))[:150]
        added = 0
        for idx in worst:
            ii = int(idx)
            if vals[ii] < -1e-6 and ii not in active_set:
                active_set.add(ii); active.append(ii); added += 1
        if added == 0:
            break
    vals = 1.0 + A_hat_cols @ c_cur.astype(col_dtype)
    min_v = float(np.min(vals))
    c_feas = c_cur / (1.0 - min_v) if min_v < 0.0 else c_cur
    ub = float(N) / (1.0 + float(np.dot(counts_w, c_feas)))
    del A_hat_cols
    return {
        "n": n, "r": r, "k": k, "deg": int(len(wts)),
        "weights_present": uniq_w,
        "radial_ub": ub,
        "radial_ratio": ub / (THETA7 ** n),
        "c_opt": [round(float(x), 6) for x in c_feas],
        "elapsed_s": time.perf_counter() - t0,
    }


def run_g4_f2_radial(rng: np.random.Generator) -> Dict[str, Any]:
    print("\n=== Probe G4-F2: Cutting-Plane Radial LP (c_w) vs Super-Lovasz on pk(9,3), pk(10,3), pk(11,3) ===")
    t0 = time.perf_counter()
    res_list = []
    for n, r, n_want, enf_d5 in [(9, 3, 5, False), (10, 3, 5, True), (11, 3, 3, True)]:
        k = n - r
        Ps = sg4.sample_3color_pk(r, k, n_want, rng, max_trials=6000, enforce_d5=enf_d5)
        rows = []
        for P in Ps:
            sl = sg4.super_lovasz_fft_P(P, bisect_iters=14, assert_pure_kernel=True)
            rad = solve_radial_lp_cutting_plane(P)
            rows.append({"deg": sl["deg"], "n_zero": sl["n_zero"], "t_star": sl["t_star"], "superlov_ratio": sl["ratio"], "radial_ratio": rad["radial_ratio"], "elapsed_s": rad["elapsed_s"]})
        print(
            f"  pk({n},{r}) (d>=5={enf_d5}, n={len(rows)}): "
            f"SuperLov=[{min(x['superlov_ratio'] for x in rows):.5f}, {max(x['superlov_ratio'] for x in rows):.5f}] | "
            f"RadialLP=[{min(x['radial_ratio'] for x in rows):.5f}, {max(x['radial_ratio'] for x in rows):.5f}]"
        )
        res_list.append({"n": n, "r": r, "k": k, "enf_d5": enf_d5, "samples": rows})
    return {"cases": res_list, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G4-F3: Exact Symmetry-Broken CP-SAT for 3-Color Pure-Kernel (8, 3)
# =============================================================================

def solve_pk_r3_cpsat(n: int, time_limit_s: float = 35.0) -> Dict[str, Any]:
    """
    Exact B_n-symmetry-broken CP-SAT decision for existence of a 3-color pure-kernel
    3D subspace W = rowspace([I_3 | P]) <= F_7^n (r=3, k = n - 3):
      - Row 0: via B_k on cols 3..n-1, WLOG 0 <= P[0,0] <= ... <= P[0,k-1] <= 3!
      - Row 1 & Row 2: via signing (row_i, col_i) in B_n, WLOG first entry P[1,0], P[2,0] in {0,1,2,3}
        (wait: if P[1,0] == 0, signing row 1 still doesn't break P[1,0]==0; exact rule:
         P[1,0] in {0,1,2,3} AND P[2,0] in {0,1,2,3} is ALWAYS valid by flipping (row i, col i)!).
      - Swap (row 1, col 1) <-> (row 2, col 2): WLOG P[1,0] <= P[2,0]!
      - Whenever P[0, j] == P[0, j+1] and P[0, j] > 0: swapping cols j, j+1 fixes P[0], so WLOG P[1, j] <= P[1, j+1]!
    """
    t0 = time.perf_counter()
    r, k = 3, n - 3
    lines = [
        c for c in itertools.product(range(7), repeat=3)
        if c != (0, 0, 0) and next(v for v in c if v != 0) == 1
    ]

    # Enumerate valid canonical row-0 patterns (0 <= p0 <= ... <= p_{k-1} <= 3 with >=1 two and >=1 three!)
    row0_pats = [
        pat for pat in itertools.combinations_with_replacement(range(4), k)
        if (2 in pat) and (3 in pat)
    ]

    total_branches = 0
    total_conflicts = 0
    sat_witness = None
    pat_statuses = []

    for pi, pat in enumerate(row0_pats):
        rem_t = time_limit_s - (time.perf_counter() - t0)
        if rem_t <= 0.2:
            pat_statuses.append({"pat": list(pat), "status": "TIME_CAP"})
            continue

        mod = cp_model.CpModel()
        P = [[None] * k for _ in range(3)]
        for j in range(k):
            P[0][j] = mod.NewConstant(pat[j])
            P[1][j] = mod.NewIntVar(0, 6, f"p1_{j}")
            P[2][j] = mod.NewIntVar(0, 6, f"p2_{j}")

        # Exact B_n symmetry breaks preserving I_3 and fixed P[0] = pat:
        # 1. Flip (row 1, col 1) -> P[1, 0] in {0,1,2,3}; flip (row 2, col 2) -> P[2, 0] in {0,1,2,3}
        mod.Add(P[1][0] <= 3)
        mod.Add(P[2][0] <= 3)
        # 2. Swap (row 1, col 1) <-> (row 2, col 2) -> P[1, 0] <= P[2, 0]
        mod.Add(P[1][0] <= P[2][0])
        # 3. For any j where pat[j] == 0: flipping col j fixes P[0], so WLOG P[1, j] <= 3!
        for j in range(k):
            if pat[j] == 0:
                mod.Add(P[1][j] <= 3)
        # 4. For any adjacent equal entries pat[j] == pat[j+1] (both > 0, or both == 0):
        #    swapping cols j and j+1 fixes P[0], so WLOG P[1, j] <= P[1, j+1]!
        #    (Note: when j == 0 and pat[0] == pat[1], careful not to conflict with (1) & (2)!
        #     Actually (1) sets P[1,0] <= 3, (2) sets P[1,0] <= P[2,0], which uses col 0 specially,
        #     so ONLY apply column-swap ordering on pairs (j, j+1) with j >= 1 — 100% conflict-free!)
        for j in range(1, k - 1):
            if pat[j] == pat[j + 1]:
                mod.Add(P[1][j] <= P[1][j + 1])

        # Enforce 3-color condition on all 56 remaining lines (line (1,0,0) already satisfied by pat!)
        for li, c in enumerate(lines):
            if c == (1, 0, 0):
                continue
            c_has = {1: any(x in (1, 6) for x in c), 2: any(x in (2, 5) for x in c), 3: any(x in (3, 4) for x in c)}
            # Check if pat already contributes any classes for lines with c[1]==0 and c[2]==0? Already skipped!
            v_vars = []
            for j in range(k):
                vj = mod.NewIntVar(0, 6, f"v_{li}_{j}")
                q = mod.NewIntVar(0, 18, f"q_{li}_{j}")
                mod.Add(c[0] * P[0][j] + c[1] * P[1][j] + c[2] * P[2][j] == 7 * q + vj)
                v_vars.append(vj)
            for cls, vals in [(1, [1, 6]), (2, [2, 5]), (3, [3, 4])]:
                if c_has[cls]:
                    continue
                b_list = []
                for j, vj in enumerate(v_vars):
                    b = mod.NewBoolVar(f"b_{li}_{j}_{cls}")
                    mod.AddAllowedAssignments([vj, b], [(x, 1 if x in vals else 0) for x in range(7)])
                    b_list.append(b)
                mod.Add(sum(b_list) >= 1)

        sol = cp_model.CpSolver()
        sol.parameters.num_search_workers = 1
        sol.parameters.max_time_in_seconds = min(rem_t, 5.0)
        st = sol.Solve(mod)
        total_branches += int(sol.NumBranches())
        total_conflicts += int(sol.NumConflicts())
        st_name = sol.StatusName(st)
        pat_statuses.append({"pat": list(pat), "status": st_name, "t": round(sol.WallTime(), 3)})

        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            P_sol = [[int(pat[j]) for j in range(k)],
                     [int(sol.Value(P[1][j])) for j in range(k)],
                     [int(sol.Value(P[2][j])) for j in range(k)]]
            # Independent 3-color verification!
            P_np = np.array(P_sol, dtype=np.int64)
            assert s1.is_pure_kernel(P_np, np.array(lines, dtype=np.int64)), "CP-SAT witness failed 3-color audit!"
            sat_witness = P_sol
            break

    n_unsat = sum(1 for x in pat_statuses if x["status"] == "INFEASIBLE")
    overall = "SAT" if sat_witness is not None else ("EXACT_UNSAT" if n_unsat == len(row0_pats) else f"PARTIAL ({n_unsat}/{len(row0_pats)} UNSAT)")
    dt = time.perf_counter() - t0
    print(f"  CP-SAT 3-color pure-kernel (n={n}, r=3): {overall} in {dt:.2f}s (row0_pats={len(row0_pats)}, branches={total_branches}, conflicts={total_conflicts})")
    if sat_witness is not None:
        print(f"    VERIFIED SAT WITNESS P = {sat_witness}")
    return {
        "n": n, "r": 3, "k": k, "n_row0_pats": len(row0_pats),
        "n_pats_unsat": n_unsat, "overall": overall,
        "sat_witness": sat_witness, "branches": total_branches, "conflicts": total_conflicts,
        "elapsed_s": dt, "pat_statuses": pat_statuses,
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(4041)

    r_f1 = run_g4_f1(rng)
    r_f2 = run_g4_f2_radial(rng)
    print("\n=== Probe G4-F3: Exact Symmetry-Broken CP-SAT for 3-Color Pure-Kernel (7,3) [calib] & (8,3) ===")
    r_f3_7 = solve_pk_r3_cpsat(7, time_limit_s=5.0)
    r_f3_8 = solve_pk_r3_cpsat(8, time_limit_s=35.0)

    out = {
        "elapsed_s": time.perf_counter() - t0,
        "G4_F1": r_f1,
        "G4_F2_radial": r_f2,
        "G4_F3_calib_7_3": r_f3_7,
        "G4_F3_target_8_3": r_f3_8,
    }
    out_path = Path(__file__).with_name("probe_fourier_g4_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G4-F1/F2/F3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
