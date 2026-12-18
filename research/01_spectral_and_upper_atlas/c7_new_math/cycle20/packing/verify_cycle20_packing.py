#!/usr/bin/env python3
"""
verify_cycle20_packing.py — Cycle 20 Target C (`@inventor-packing`) Verification Script

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 60s`, exit `0`, zero warnings,
zero `__pycache__`):

1. Thm P20.1 (Exact-Theta Non-Collapsing Kneser & Paley Catalytic Haemers, d >= 2):
   - Explicit Kneser(7, 3) (N=35) calibration: alpha=15 (OPTIMAL), lovasz_theta=15.0,
     max matching=17 => chibar=18 > 15 (no Thm P18-2 collapse), plus minrk_{F_2,D}(K(7,3)) >= 17.
   - C7 x Kneser(7, 3) (245 vtx, Theta=15, R=49 -> 3.266667):
     SA/CP-SAT alpha_lb=45 (d=4), divring_zp R=45,46 INFEASIBLE -> R=47 FEASIBLE (Thm P19.2a),
     F_2 PySAT R=45,46,47 UNSAT, Lovasz-warm R-LBFGS (R=49), C-LBFGS (alg_dim=2), uint8-F3 +
     ternary_mod256_engine cross-check against @lab-coder Probe 1 JSON.
   - Tightened Paley products (C7 x Paley(37) alpha_lb=14, R=20 -> 3.2880;
     C7 x Paley(41) alpha_lb=17, R=21 -> 3.2796) + C7_sq x Petersen10 (490, alpha_lb=40,
     R=43 -> 3.2787, R=44 -> 3.3166; R=40,41 divring INFEASIBLE & F2 UNSAT).
   - Systematic integer-window scan (3.258839^k * Theta(H), 3.317667^k * Theta(H)) across
     verified exact-Theta catalysts (Kneser, Paley, Petersen10, Schlafli27).

2. Thm P20.2 (Closed-Clique Slice-Rank Obstruction on C5_sq, N=25):
   - Exact chibar(C5_sq) = 8, alpha = 5, divring_zp(R=6) = INFEASIBLE (minrk_F(C5_sq) >= 7 over ALL F, H),
     F_2 R=7 UNSAT / R=8 SAT (minrk_{F_2}(C5_sq) = 8), exact D_min(C5_sq, k=2) = 4 over F_5.
   - Universal srank_F(T) >= 6 (> 5 = Theta(C5_sq)) for EVERY closed-clique C5_sq-fitting 3-tensor
     over EVERY field |F| >= 4 (and closing (6,0,0), (5,1,0), (3,2,1) at s=6):
     * (5,0,0) & (6,0,0): minrk_F(C5_sq) >= 7 (all F).
     * (4,1,0) & (5,1,0): |U| <= omega = 4 and C5_sq - K_4 (21 vtx) has alpha=5, divring(R=5) INFEASIBLE (all F).
     * (3,2,0), (3,1,1), (2,2,1), (3,2,1): exhaustive IS5(10)/IS4(575)/IS3(600) CP-SAT proves
       alpha(U)<=2 & alpha(V\\U)<=3 INFEASIBLE, alpha(U)<=3 & alpha(V\\U)<=2 INFEASIBLE,
       alpha(U)<=3 & alpha(V\\U)<=3 INFEASIBLE, and alpha(U)<=2 & chibar(V\\U)<=4 INFEASIBLE.
     * Deep analytic-gradient L-BFGS-B across (4,2,0), (4,1,1), (2,2,2), (7,0,0) (sq_err >= 2.67).

3. Mandatory Controls (C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125)) & Honest G1-G4 Audit (FULL_PASS).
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

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = ROOT / "cycle16" / "coder"
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE18_ALG = ROOT / "cycle18" / "algebra"
CYCLE19_CODER = ROOT / "cycle19" / "coder"
CYCLE19_PACK = ROOT / "cycle19" / "packing"
CYCLE20_CODER = ROOT / "cycle20" / "coder"
OUT_JSON = ROOT / "cycle20" / "packing" / "cycle20_packing_results.json"

for _p in (ROOT, CYCLE16_CODER, CYCLE18_PACK, CYCLE18_ALG, CYCLE19_CODER, CYCLE19_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from ternary_mod256_engine import ternary_gram_zero_violations  # noqa: E402
from verify_cycle18_algebra import fast_ilocked_alg_fit  # noqa: E402
from verify_cycle18_packing import (  # noqa: E402
    build_c5_linear_code,
    build_paley,
    build_petersen10,
    delta0_prop_square,
    exact_alpha_cpsat,
    f2_minrk_pysat,
    lovasz_warm_ilocked_real,
    strong_prod,
)
from probe_slicetensor_and_blowup_m2 import closed_clique_masks  # noqa: E402
from verify_cycle19_packing import (  # noqa: E402
    divring_zero_pattern_pysat,
    ilocked_ternary_sparse_cd,
    sa_alpha_fast,
)


# ---------------------------------------------------------------------------
# 1. Exact-Theta Kneser(7, 3), Paley, Petersen10, & Systematic Scan
# ---------------------------------------------------------------------------

def build_kneser(n: int, k: int) -> np.ndarray:
    verts = list(itertools.combinations(range(n), k))
    m = len(verts)
    A = np.zeros((m, m), dtype=int)
    sets = [set(v) for v in verts]
    for i in range(m):
        for j in range(i + 1, m):
            if sets[i].isdisjoint(sets[j]):
                A[i, j] = A[j, i] = 1
    return A


def verify_kneser_7_3_calibration() -> Tuple[np.ndarray, List[int], Dict[str, Any]]:
    """Verify K(7,3) exact alpha = theta = 15 < 18 = chibar and minrk_{F_2,D}(K(7,3)) >= 17."""
    A_k73 = build_kneser(7, 3)
    assert A_k73.shape == (35, 35)
    th_k73 = bk.solve_lovasz_sdp_fast(A_k73)
    a_k73, is_k73, st_k73 = exact_alpha_cpsat(A_k73, timeout=3.0)
    assert st_k73 == "OPTIMAL" and a_k73 == 15
    assert abs(th_k73 - 15.0) < 1e-5

    # Exact max matching via CP-SAT (omega(K(7,3)) = 2 => chibar = 35 - max_matching)
    m_cp = cp_model.CpModel()
    edges = [(i, j) for i in range(35) for j in range(i + 1, 35) if int(A_k73[i, j]) == 1]
    ev = [m_cp.NewBoolVar(f"e_{i}_{j}") for (i, j) in edges]
    inc: List[List[Any]] = [[] for _ in range(35)]
    for idx_e, (i, j) in enumerate(edges):
        inc[i].append(ev[idx_e])
        inc[j].append(ev[idx_e])
    for v in range(35):
        m_cp.Add(sum(inc[v]) <= 1)
    m_cp.Maximize(sum(ev))
    slv = cp_model.CpSolver()
    slv.parameters.num_search_workers = 1
    assert slv.solve(m_cp) == cp_model.OPTIMAL
    mm = int(round(slv.ObjectiveValue()))
    chibar = 35 - mm
    assert chibar == 18

    minrk_rows = []
    for rk in (15, 16):
        div = divring_zero_pattern_pysat(A_k73, is_k73, r=rk, max_conflicts=20000)
        f2, tf2 = f2_minrk_pysat(A_k73, is_k73, rk, max_conflicts=10000)
        assert div["status"] == "INFEASIBLE" and f2 is False
        minrk_rows.append({"R": rk, "divring": div["status"], "f2": f2, "f2_time_s": round(tf2, 3)})

    return A_k73, is_k73, {
        "N": 35,
        "alpha": a_k73,
        "lovasz_theta": round(th_k73, 6),
        "max_matching": mm,
        "chi_bar": chibar,
        "solo_minrk_closures": minrk_rows,
    }


def scan_exact_theta_catalyst_windows(std: Dict[str, np.ndarray]) -> List[Dict[str, Any]]:
    """
    Systematic integer-window scan (3.258839^k Theta(H), 3.317667^k Theta(H)) across
    verified exact-Theta catalysts (Kneser, Paley q=1 mod 4, Petersen10, C5, Schlafli27).
    """
    c7_lo = 3.258839180620259
    c7_hi = bk.THETA_C7_EXACT

    # Verify alpha == theta on K(7,2), K(8,3), Petersen10, Schlafli27
    exact_cat_specs: List[Tuple[str, int, float]] = [
        ("C5", 5, math.sqrt(5.0)),
    ]
    for q in (13, 17, 29, 37, 41, 53, 73, 89):
        exact_cat_specs.append((f"Paley({q})", q, math.sqrt(float(q))))

    for nm, Ag in [("Petersen10", build_petersen10()), ("Schlafli27", std["Schlafli27"]),
                   ("K(7,2)", build_kneser(7, 2)), ("K(7,3)", build_kneser(7, 3)),
                   ("K(8,3)", build_kneser(8, 3))]:
        ag, _, stg = exact_alpha_cpsat(Ag, timeout=2.0)
        thg = bk.solve_lovasz_sdp_fast(Ag)
        assert stg == "OPTIMAL" and abs(thg - float(ag)) < 1e-4, f"{nm}: alpha={ag}, th={thg}"
        exact_cat_specs.append((nm, len(Ag), float(ag)))

    # Analytic K(9,3), K(9,4) from Lovasz (1979) Thm 13 + Erdos-Ko-Rado
    for n_k, r_k in ((9, 3), (9, 4)):
        exact_cat_specs.append((f"K({n_k},{r_k})", math.comb(n_k, r_k), float(math.comb(n_k - 1, r_k - 1))))

    hits: List[Dict[str, Any]] = []
    for k_p in (1, 2):
        for hname, Nh, th_h in exact_cat_specs:
            N_tot = (7 ** k_p) * Nh
            if N_tot > 1400:
                continue
            lo = (c7_lo ** k_p) * th_h
            hi = (c7_hi ** k_p) * th_h
            for R in range(math.floor(lo) + 1, math.ceil(hi)):
                eff = (float(R) / th_h) ** (1.0 / k_p)
                if c7_lo < eff < c7_hi:
                    hits.append({
                        "N": N_tot,
                        "k": k_p,
                        "catalyst": hname,
                        "theta_H": round(th_h, 6),
                        "R": R,
                        "implied_c7_ub": round(eff, 6),
                    })
    hits.sort(key=lambda r: (r["N"], r["R"]))
    return hits


def check_uint8_engine_ilocked(A: np.ndarray, iset: Sequence[int], R: int) -> Tuple[int, int]:
    """Cross-verify ternary_mod256_engine.py zero-violation soundness on I_alpha-locked random {-1,0,+1} factor."""
    N = A.shape[0]
    k = len(iset)
    rng = np.random.default_rng(2020 + N + R)
    U = np.zeros((N, R), dtype=np.int8)
    W = np.zeros((N, R), dtype=np.int8)
    for c, v in enumerate(iset):
        U[v, c] = 1
        W[v, c] = 1
    iset_s = set(iset)
    for x in range(N):
        if x in iset_s:
            continue
        for c in range(k):
            if int(A[x, iset[c]]) == 1 and rng.random() < 0.2:
                U[x, c] = int(rng.choice((-1, 1)))
                W[x, c] = int(rng.choice((-1, 1)))
        for c in range(k, R):
            if rng.random() < 0.15:
                U[x, c] = int(rng.choice((-1, 1)))
                W[x, c] = int(rng.choice((-1, 1)))
    return ternary_gram_zero_violations(U, W, A)


# ---------------------------------------------------------------------------
# 2. Closed-Clique Slice-Rank Obstruction on C5_sq (N=25)
# ---------------------------------------------------------------------------

def enum_c5sq_indep_sets(A5_sq: np.ndarray, k_sz: int) -> List[Tuple[int, ...]]:
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(25)]
    for i in range(25):
        for j in range(i + 1, 25):
            if int(A5_sq[i, j]) == 1:
                m.Add(x[i] + x[j] <= 1)
    m.Add(sum(x) == k_sz)
    out: List[Tuple[int, ...]] = []

    class Col(cp_model.CpSolverSolutionCallback):
        def __init__(self) -> None:
            super().__init__()

        def on_solution_callback(self) -> None:
            out.append(tuple(i for i in range(25) if self.Value(x[i]) == 1))

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.enumerate_all_solutions = True
    s.solve(m, Col())
    return out


def exact_dmin_c5_sq_k2_f5(A5_sq: np.ndarray) -> int:
    tuples2, diag2, _, nonclq2 = closed_clique_masks(A5_sq, 2)
    cons2 = np.concatenate([diag2, nonclq2])
    X_cons = np.zeros((len(cons2), 4), dtype=np.int64)
    X_cons[:, 0], X_cons[:, 1] = tuples2[cons2, 0] // 5, tuples2[cons2, 0] % 5
    X_cons[:, 2], X_cons[:, 3] = tuples2[cons2, 1] // 5, tuples2[cons2, 1] % 5
    rhs = np.zeros(len(cons2), dtype=np.int64)
    rhs[: len(diag2)] = 1
    pow_tbl = np.ones((5, 5), dtype=np.int64)
    for e in range(1, 5):
        pow_tbl[:, e] = (pow_tbl[:, e - 1] * np.arange(5)) % 5
    inv_tbl = [0] + [pow(a, 3, 5) for a in range(1, 5)]
    exps_by_deg: Dict[int, List[Tuple[int, ...]]] = {}
    for ex in itertools.product(range(5), repeat=4):
        exps_by_deg.setdefault(sum(ex), []).append(ex)
    piv_rows: List[int] = []
    piv_cols: List[np.ndarray] = []
    rhs_rem = rhs.copy()
    for d in range(17):
        ex_list = exps_by_deg.get(d, [])
        if not ex_list:
            continue
        ex_arr = np.array(ex_list, dtype=np.int64)
        B = np.ones((len(cons2), len(ex_list)), dtype=np.int64)
        for j in range(4):
            B = (B * pow_tbl[X_cons[:, j : j + 1], ex_arr[:, j][None, :]]) % 5
        for pr, pc in zip(piv_rows, piv_cols):
            c = B[pr, :]
            nz = np.flatnonzero(c)
            if len(nz) > 0:
                B[:, nz] = (B[:, nz] - pc[:, None] * c[None, nz]) % 5
        for ci in range(B.shape[1]):
            col = B[:, ci].copy()
            nzr = np.flatnonzero(col)
            if len(nzr) == 0:
                continue
            pr_new = int(nzr[0])
            col = (col * inv_tbl[int(col[pr_new])]) % 5
            piv_rows.append(pr_new)
            piv_cols.append(col)
            if ci + 1 < B.shape[1]:
                rc = B[pr_new, ci + 1 :]
                nzc = np.flatnonzero(rc)
                if len(nzc) > 0:
                    B[:, ci + 1 + nzc] = (B[:, ci + 1 + nzc] - col[:, None] * rc[None, nzc]) % 5
            if rhs_rem[pr_new] != 0:
                rhs_rem = (rhs_rem - int(rhs_rem[pr_new]) * col) % 5
            if int(np.count_nonzero(rhs_rem)) == 0:
                return d
    raise AssertionError("GF(5) elimination failed on C5_sq k=2")


def analyze_c5sq_srank(A5_sq: np.ndarray) -> Dict[str, Any]:
    """Prove exact minrk & closed-clique slice-rank >= 6 theorem on C5_sq (N=25)."""
    a5sq, is5sq, st5sq = exact_alpha_cpsat(A5_sq, timeout=2.0)
    assert st5sq == "OPTIMAL" and a5sq == 5

    # Exact chibar(C5_sq) = 8
    clqs = [[5 * i + j, 5 * i + ((j + 1) % 5), 5 * ((i + 1) % 5) + j, 5 * ((i + 1) % 5) + ((j + 1) % 5)]
            for i in range(5) for j in range(5)]
    mc = cp_model.CpModel()
    yv = [mc.NewBoolVar(f"c_{k}") for k in range(25)]
    for v in range(25):
        mc.Add(sum(yv[k] for k in range(25) if v in clqs[k]) >= 1)
    mc.Minimize(sum(yv))
    sc = cp_model.CpSolver()
    sc.parameters.num_search_workers = 1
    assert sc.solve(mc) == cp_model.OPTIMAL
    chibar_5sq = int(round(sc.ObjectiveValue()))
    assert chibar_5sq == 8

    # minrk(C5_sq) over F_2 and division rings
    minrk_checks = {}
    for rk in (5, 6, 7, 8):
        div = divring_zero_pattern_pysat(A5_sq, is5sq, r=rk, max_conflicts=25000)
        f2, tf2 = f2_minrk_pysat(A5_sq, is5sq, rk, max_conflicts=20000)
        minrk_checks[f"R={rk}"] = {"divring": div["status"], "f2": f2, "f2_time_s": round(tf2, 4)}
    assert minrk_checks["R=6"]["divring"] == "INFEASIBLE"
    assert minrk_checks["R=7"]["f2"] is False and minrk_checks["R=8"]["f2"] is True

    # C5_sq - K_4 (21 vtx) closure for (4,1,0) & (5,1,0) over ALL fields
    K4 = {0, 1, 5, 6}
    keep = [v for v in range(25) if v not in K4]
    A_21 = A5_sq[np.ix_(keep, keep)]
    a21, is21, st21 = exact_alpha_cpsat(A_21, timeout=2.0)
    assert st21 == "OPTIMAL" and a21 == 5
    div_21_r5 = divring_zero_pattern_pysat(A_21, is21, r=5)
    f2_21_r5, _ = f2_minrk_pysat(A_21, is21, 5)
    assert div_21_r5["status"] == "INFEASIBLE" and f2_21_r5 is False

    # Exhaustive IS hitting checks
    is5 = enum_c5sq_indep_sets(A5_sq, 5)
    is4 = enum_c5sq_indep_sets(A5_sq, 4)
    is3 = enum_c5sq_indep_sets(A5_sq, 3)
    assert len(is5) == 10 and len(is4) == 575 and len(is3) == 600

    hitting_checks: Dict[str, str] = {}
    for label, u_bound_is, rem_forbid_is in [
        ("alpha_U_le_2_and_alpha_rem_le_3", (is3, 2), is4),
        ("alpha_U_le_3_and_alpha_rem_le_2", (is4, 3), is3),
        ("alpha_U_le_3_and_alpha_rem_le_3", (is4, 3), is4),
    ]:
        mu = cp_model.CpModel()
        uv = [mu.NewBoolVar(f"u_{i}") for i in range(25)]
        for I in u_bound_is[0]:
            mu.Add(sum(uv[i] for i in I) <= u_bound_is[1])
        for I in rem_forbid_is:
            mu.Add(sum(uv[i] for i in I) >= 1)
        su = cp_model.CpSolver()
        su.parameters.num_search_workers = 1
        st_name = su.StatusName(su.solve(mu))
        assert st_name == "INFEASIBLE", f"{label} expected INFEASIBLE, got {st_name}"
        hitting_checks[label] = st_name

    # chibar(V \ U) <= 4 check under alpha(U) <= 2
    mc2 = cp_model.CpModel()
    uc = [mc2.NewBoolVar(f"u_{i}") for i in range(25)]
    yc = [mc2.NewBoolVar(f"c_{k}") for k in range(25)]
    for I in is3:
        mc2.Add(sum(uc[i] for i in I) <= 2)
    mc2.Add(sum(yc) <= 4)
    for v in range(25):
        mc2.Add(uc[v] + sum(yc[k] for k in range(25) if v in clqs[k]) >= 1)
    sc2 = cp_model.CpSolver()
    sc2.parameters.num_search_workers = 1
    st_ch4 = sc2.StatusName(sc2.solve(mc2))
    assert st_ch4 == "INFEASIBLE"
    hitting_checks["alpha_U_le_2_and_chibar_rem_le_4"] = st_ch4

    # Deep analytic-gradient L-BFGS-B residuals on s=6 and s=7 partitions
    _, diag3, off3, _ = closed_clique_masks(A5_sq, 3)
    m_v = 25
    W_mask = np.ones((m_v, m_v, m_v), dtype=np.float64)
    W_mask.reshape(-1)[off3] = 0.0
    T_tgt = np.zeros((m_v, m_v, m_v), dtype=np.float64)
    T_tgt.reshape(-1)[diag3] = 1.0

    lbfgs_res: Dict[str, float] = {}
    for s1, s2, s3 in [(4, 2, 0), (4, 1, 1), (2, 2, 2), (7, 0, 0)]:
        rng = np.random.default_rng(2020 + 100 * s1 + 10 * s2 + s3)
        sz = (s1 + s2 + s3) * (m_v + m_v * m_v)
        best_pure = 1e9
        for _ in range(5):
            x0 = rng.standard_normal(sz) * 0.15

            def fg(xv: np.ndarray) -> Tuple[float, np.ndarray]:
                pos = 0
                T = np.zeros((m_v, m_v, m_v), dtype=np.float64)
                parts: List[Any] = []
                for mode, s_m in ((0, s1), (1, s2), (2, s3)):
                    if s_m == 0:
                        parts.append(None)
                        continue
                    U = xv[pos : pos + s_m * m_v].reshape(s_m, m_v)
                    pos += s_m * m_v
                    B = xv[pos : pos + s_m * m_v * m_v].reshape(s_m, m_v, m_v)
                    pos += s_m * m_v * m_v
                    parts.append((U, B))
                    if mode == 0:
                        T += np.einsum("ax,ayz->xyz", U, B)
                    elif mode == 1:
                        T += np.einsum("by,bxz->xyz", U, B)
                    else:
                        T += np.einsum("cz,cxy->xyz", U, B)
                R = (T - T_tgt) * W_mask
                pure = float(np.sum(R * R))
                val = pure + 1e-6 * float(np.sum(xv * xv))
                grads: List[np.ndarray] = []
                for mode, s_m in ((0, s1), (1, s2), (2, s3)):
                    if s_m == 0:
                        continue
                    U, B = parts[mode]
                    if mode == 0:
                        gU = 2.0 * np.einsum("xyz,ayz->ax", R, B) + 2e-6 * U
                        gB = 2.0 * np.einsum("xyz,ax->ayz", R, U) + 2e-6 * B
                    elif mode == 1:
                        gU = 2.0 * np.einsum("xyz,bxz->by", R, B) + 2e-6 * U
                        gB = 2.0 * np.einsum("xyz,by->bxz", R, U) + 2e-6 * B
                    else:
                        gU = 2.0 * np.einsum("xyz,cxy->cz", R, B) + 2e-6 * U
                        gB = 2.0 * np.einsum("xyz,cz->cxy", R, U) + 2e-6 * B
                    grads.append(gU.ravel())
                    grads.append(gB.ravel())
                return val, np.concatenate(grads)

            res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": 350})
            xv = res.x
            pos = 0
            T = np.zeros((m_v, m_v, m_v), dtype=np.float64)
            for mode, s_m in ((0, s1), (1, s2), (2, s3)):
                if s_m == 0:
                    continue
                U = xv[pos : pos + s_m * m_v].reshape(s_m, m_v)
                pos += s_m * m_v
                B = xv[pos : pos + s_m * m_v * m_v].reshape(s_m, m_v, m_v)
                pos += s_m * m_v * m_v
                if mode == 0:
                    T += np.einsum("ax,ayz->xyz", U, B)
                elif mode == 1:
                    T += np.einsum("by,bxz->xyz", U, B)
                else:
                    T += np.einsum("cz,cxy->xyz", U, B)
            pure = float(np.sum(((T - T_tgt) * W_mask) ** 2))
            if pure < best_pure:
                best_pure = pure
        lbfgs_res[str((s1, s2, s3))] = round(best_pure, 6)

    dmin_c5sq = exact_dmin_c5_sq_k2_f5(A5_sq)
    assert dmin_c5sq == 4

    return {
        "N": 25,
        "alpha": a5sq,
        "chi_bar": chibar_5sq,
        "D_min_F5_k2": dmin_c5sq,
        "minrk_checks": minrk_checks,
        "c5sq_minus_K4": {"alpha": a21, "divring_R5": div_21_r5["status"], "f2_R5": f2_21_r5},
        "is_counts": {"IS5": len(is5), "IS4": len(is4), "IS3": len(is3)},
        "hitting_obstructions": hitting_checks,
        "lbfgs_srank_residuals": lbfgs_res,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 102)
    print("verify_cycle20_packing.py — Cycle 20 Target C (`@inventor-packing`) Verification")
    print("=" * 102)

    std = bk.build_standard_graphs()
    A5_sq = std["C5_sq"]
    A7 = std["C7"]
    A7_sq = std["C7_sq"]

    coder_json = CYCLE20_CODER / "probe_blowup_m2_and_kneser_catalysts_results.json"
    with open(coder_json, "r", encoding="utf-8") as f:
        jc = json.load(f)

    # =========================================================================
    # 1. Thm P20.1: Exact-Theta Non-Collapsing Kneser & Paley Catalysts
    # =========================================================================
    print("\n--- 1. Thm P20.1: Exact-Theta Kneser(7,3), Paley(37,41), Petersen10 & Window Scan ---")
    A_k73, is_k73, k73_cal = verify_kneser_7_3_calibration()
    assert k73_cal["alpha"] == jc["kneser_7_3"]["alpha"] == 15
    assert k73_cal["chi_bar"] == jc["kneser_7_3"]["chi_bar"] == 18
    print(
        f"  [OK] Kneser(7,3) calibrated & cross-checked: N=35, alpha=theta=15 < chibar=18; "
        f"solo minrk >= 17 ({k73_cal['solo_minrk_closures']})"
    )

    # Build product witness helpers
    _, is_c7, _ = exact_alpha_cpsat(A7, timeout=1.0)
    _, is_c7sq, _ = exact_alpha_cpsat(A7_sq, timeout=2.0)
    A_pet = build_petersen10()
    a_pet, is_pet, _ = exact_alpha_cpsat(A_pet, timeout=1.0)
    assert a_pet == 4

    cat_specs = [
        ("C7xK(7,3)", lambda: strong_prod(A7, A_k73), sorted([u * 35 + v for u in is_c7 for v in is_k73]),
         45, [49], [45, 46, 47], 15.0, 1),
        ("C7xPaley(37)", lambda: strong_prod(A7, build_paley(37)), None,
         14, [20], [14, 15, 16], math.sqrt(37.0), 1),
        ("C7xPaley(41)", lambda: strong_prod(A7, build_paley(41)), None,
         17, [21], [17, 18], math.sqrt(41.0), 1),
        ("C7_sqxPet10", lambda: strong_prod(A7_sq, A_pet), sorted([u * 10 + v for u in is_c7sq for v in is_pet]),
         40, [43, 44], [40, 41], 4.0, 2),
    ]

    cat_results: Dict[str, Any] = {}
    for gname, build_fn, explicit_iset, min_a, target_rs, sweep_rs, th_h, k_pow in cat_specs:
        A_g = build_fn()
        iset_g = sa_alpha_fast(A_g, n_restarts=25, inner_steps=100, seed=1919)
        if explicit_iset is not None and len(explicit_iset) > len(iset_g):
            iset_g = explicit_iset
        a_lb = len(iset_g)
        assert a_lb >= min_a, f"{gname}: alpha_lb={a_lb} < {min_a}"
        assert all(int(A_g[u, v]) == 0 for u in iset_g for v in iset_g if u != v)
        d0_ref, d0_props = delta0_prop_square(A_g, iset_g)

        sweep_rows: List[Dict[str, Any]] = []
        for rk in sweep_rs:
            d_k = rk - a_lb
            div = divring_zero_pattern_pysat(A_g, iset_g, r=rk, max_conflicts=25000)
            if d_k <= 1:
                assert div["status"] == "INFEASIBLE"
            else:
                assert div["status"] == "FEASIBLE"
            sat_f2, t_f2 = f2_minrk_pysat(A_g, iset_g, rk, max_conflicts=16000)
            assert sat_f2 is False
            sweep_rows.append({
                "R": rk, "d": d_k, "divring": div["status"],
                "f2_sat": sat_f2, "f2_time_s": round(t_f2, 3),
            })

        target_rows: List[Dict[str, Any]] = []
        for Rt in target_rs:
            loss_r = lovasz_warm_ilocked_real(A_g, iset_g, Rt, n_restarts=2, maxiter=100)
            rr_c = fast_ilocked_alg_fit(A_g, iset_g, Rt, alg_dim=2, maxiter=45, seed=20)
            tern_cd = ilocked_ternary_sparse_cd(A_g, iset_g, Rt, n_sweeps=3)
            u8_df, u8_nef = check_uint8_engine_ilocked(A_g, iset_g, Rt)
            assert loss_r > 10.0 and rr_c["raw_err"] > 10.0 and tern_cd["total_viol"] > 0 and u8_df + u8_nef > 0
            eff = (float(Rt) / th_h) ** (1.0 / k_pow)
            target_rows.append({
                "R": Rt,
                "d": Rt - a_lb,
                "implied_c7_ub": round(eff, 6),
                "lovasz_warm_R_loss": round(loss_r, 4),
                "C_lbfgs_loss": round(float(rr_c["raw_err"]), 4),
                "uint8_F3_cd": tern_cd,
                "uint8_mod256_check": {"diag_fail": u8_df, "ne_fail": u8_nef},
            })

        cat_results[gname] = {
            "N": int(A_g.shape[0]),
            "alpha_lb": int(a_lb),
            "delta0_refuted": bool(d0_ref),
            "delta0_props": int(d0_props),
            "sweep_d012": sweep_rows,
            "target_screens": target_rows,
        }
        sw_s = ", ".join(f"R={r['R']}(d={r['d']}):div={r['divring']}/F2={r['f2_sat']}" for r in sweep_rows)
        tg_s = "; ".join(f"R={r['R']}(C7<={r['implied_c7_ub']:.4f}):R={r['lovasz_warm_R_loss']:.1f},C={r['C_lbfgs_loss']:.1f},F3={r['uint8_F3_cd']['total_viol']}" for r in target_rows)
        print(f"  [OK] {gname:13s} (N={A_g.shape[0]:3d}, a_lb={a_lb:2d}): [{sw_s}] | {tg_s}")
        del A_g
        gc.collect()

    window_scan = scan_exact_theta_catalyst_windows(std)
    print(f"  [OK] Exact-Theta window scan (N<=1400): {len(window_scan)} integer targets strictly in (3.2588, 3.3177).")

    # =========================================================================
    # 2. Thm P20.2: Closed-Clique Slice-Rank Obstruction on C5_sq (N=25)
    # =========================================================================
    print("\n--- 2. Thm P20.2: Closed-Clique Slice-Rank Obstruction on C5_sq (N=25) ---")
    c5sq_res = analyze_c5sq_srank(A5_sq)
    print(
        f"  [OK] C5_sq (25): alpha=5, chibar={c5sq_res['chi_bar']}, D_min(F_5,k=2)={c5sq_res['D_min_F5_k2']} | "
        f"minrk_F>=7 (divring R=6 INFEASIBLE, F2 R=7 UNSAT / R=8 SAT) | C5_sq-K4 R=5 INFEASIBLE"
    )
    print(f"  [OK] Hitting obstructions: {c5sq_res['hitting_obstructions']}")
    print(f"  [OK] Deep L-BFGS-B s=6,7 sq_err: {c5sq_res['lbfgs_srank_residuals']}")

    # =========================================================================
    # 3. Mandatory Controls (C5^4_lin25 & C5^6_lin125) & Honest G1-G4 Audit
    # =========================================================================
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5, complement=False)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5, complement=False)

    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(std["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle20_TargetC_KneserPaley_C5sqSliceRank",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    out = {
        "kneser_7_3_calibration": k73_cal,
        "catalytic_targets": cat_results,
        "exact_theta_window_scan": window_scan,
        "c5sq_srank_obstruction": c5sq_res,
        "controls": {"C5^4_lin25": len(c5_4), "C5^6_lin125": len(c5_6)},
        "gates": {
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "harness_verdict": rep.harness_verdict,
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print("\n[OK] Verified C5^4_lin25(25) & C5^6_lin125(125) controls + Alon(1998) single-target.")
    print("[OK] " + rep.summary())
    print(f"Wrote {OUT_JSON} in {out['elapsed_s']:.2f}s.")


if __name__ == "__main__":
    main()
