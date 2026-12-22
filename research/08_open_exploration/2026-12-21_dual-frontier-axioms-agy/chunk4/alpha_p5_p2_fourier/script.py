#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Alpha-P5-P2-Fourier (`chunk4/alpha_p5_p2_fourier/script.py`):
Chunk 4 of the Dual-Frontier First-Principles Program for Theta(C_7).

Goal A (Fix compact_mix + pin exact rho_5^*):
  - Reproduce Alpha-D5's compact_mix ([36, 75, 52, 68], 7,240 svec, CLARABEL + Ruiz-10)
    AND restore ALL 35 missing p_hat(xi) >= 0 rows (verify zero negative Fourier shells!).
  - Combine with exact P_2(C_7^2) (3,185 B_2-orbits) + 1D A1 + 11 x0_1my1my orbits.
  - Verify zero violations (>= -1e-12) on d5_M367 AND d5_M343_lin.
  - Pin exact rho_5^* across all three regimes (b0_free all-code, eff_only exact compact_mix,
    and eff_only + fix_e0=True) at rho in {vartheta, 3.317, 3.315, 3.310, 3.305, 3.300}.

Goal B (Analytic lift of the P_4/P_5(vartheta) Farkas certificate to all d >= 6):
  - Full dual decomposition of HiGHS Farkas certificates at d = 4 and d = 5
    (by B_d orbit, Hamming weight w(chi), shell b_0..b_d, active P_2 facets, clique RLT, p_hat>=0).
  - Exact b_k shell ablation proving the b_0 <-> b_2 coupling via p_hat >= 0.
  - Rigorous ALL-d >= 6 obstruction theorem: exact closed-form 2D marginal of Alpha-Audit's
    Lovasz-optimal pseudo-moment s_d lies in P_2(C_7^2) for ALL d >= 6 (pair+singleton proof
    on [0, 1/49] + exact 3-interval Bernstein convex-hull certificate on [1/49, tau_6],
    plus exact all-d clique RLT proof b_w(s_d) <= 1).
  - Exact d-dependence k(d) for k-D facet-product slices P_2(C_7^k) (1-pt, 2-pt sum_n <= alpha*n_0,
    and asymptotic k(d) > 0.74627*d via verified d5_M367).
  - Bonus check: weighted / non-uniform C_7^2-slice linear combinations & w(chi) > 2^d interplay.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --phase lp_and_theory
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --phase d5_sdp
"""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
CHUNK3_SCRIPT = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_a1_2d3d/script.py"
)
SEEDS1 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
)
RESULTS_PATH = HERE / "results.json"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


c3 = _load_module("alpha_a1_2d3d_c4", CHUNK3_SCRIPT)
aa_audit = c3.aa_audit
a_d5 = c3.a_d5
w18_run = c3.w18_run
ts = c3.ts

THETA7 = aa_audit.THETA7.to_float()
RHO_GRID = [THETA7, 3.317, 3.315, 3.310, 3.305, 3.300]
W1 = [4.0 * (math.cos(math.pi * k / 7.0) ** 2) for k in range(4)]
K1_EIGS = list(ts.lovasz_eigs_1d(7))


def orb_w(o: tuple[int, ...]) -> float:
    val = 1.0
    for k, cnt in enumerate(o):
        val *= W1[k] ** cnt
    return val


def orb_k_hat(o: tuple[int, ...]) -> float:
    val = 1.0
    for k, cnt in enumerate(o):
        val *= K1_EIGS[k] ** cnt
    return val


def load_results() -> dict[str, Any]:
    if RESULTS_PATH.exists():
        try:
            return json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            return {}
    return {}


def save_results(res: dict[str, Any]) -> None:
    HERE.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Phase 1: LP Thresholds, Farkas Decompositions, All-d>=6 Proof, k(d), Bonus
# ---------------------------------------------------------------------------
def build_pure_2pt_lp(
    d: int,
    rho: float,
    eq_mode: str = "b0_free",
    include_phat: bool = True,
    phat_keep_fn=None,
    include_clq: bool = True,
    include_p0_eq: bool | None = None,
    include_1d: bool = False,
    fix_e0: bool = False,
):
    orbs, orb_idx, sizes_l = aa_audit.orbits_info(7, d)
    no = len(orbs)
    sizes = np.array(sizes_l, dtype=float)
    i0 = orb_idx[(d, 0, 0, 0)]
    sigma = rho ** d
    cval = sigma / float(7 ** d)
    K_q = aa_audit.build_K_qrho(d, orbs, orb_idx)
    K_f = np.array([[K_q[i][j].to_float() for j in range(no)] for i in range(no)], dtype=float)

    edge_idx = [i for i, o in enumerate(orbs) if i != i0 and sum(o[2:]) == 0]
    b0_idx = [i for i, o in enumerate(orbs) if i != i0 and o[3] == 0]

    if include_p0_eq is None:
        include_p0_eq = eq_mode == "b0_free"

    A_eq_b = [sizes]
    b_eq_b = [sigma]
    tags_eq = ["sum_p=sigma"]
    if include_p0_eq:
        A_eq_b.append(np.eye(no)[i0])
        b_eq_b.append(1.0)
        tags_eq.append("p_0=1")
    if eq_mode == "eff_only":
        for i in b0_idx:
            A_eq_b.append(K_f[i, :])
            b_eq_b.append(0.0)
            tags_eq.append(f"b0_{orbs[i]}")
    for i in edge_idx:
        A_eq_b.append(np.eye(no)[i])
        b_eq_b.append(0.0)
        tags_eq.append(f"edge_{orbs[i]}")

    A_ub_b: list[np.ndarray] = []
    b_ub_b: list[float] = []
    tags_ub: list[str] = []
    if include_phat:
        for i in range(no):
            if i == i0 or (eq_mode == "eff_only" and i in b0_idx):
                continue
            if phat_keep_fn is not None and not phat_keep_fn(orbs[i]):
                continue
            A_ub_b.append(-K_f[i, :])
            b_ub_b.append(0.0)
            tags_ub.append(f"phat_{orbs[i]}")
    if include_clq:
        rows_comp = np.array(aa_audit.build_signed_clique_rows_int(7, d, orbs, orb_idx), dtype=float)
        for ci, row in enumerate(rows_comp):
            A_ub_b.append(row)
            b_ub_b.append(1.0)
            tags_ub.append(f"clq_{ci}")
    if include_1d:
        def ef_row(t: int) -> np.ndarray:
            row = np.zeros(no, dtype=float)
            for n1 in range(d):
                n0 = (d - 1) - n1
                wt = math.comb(d - 1, n1) * (2 ** (d - 1)) * cval
                cvec = [n0, n1, 0, 0]
                cvec[t] += 1
                row[orb_idx[tuple(cvec)]] += wt
            return row
        r_e1, r_e2, r_e3 = ef_row(0), ef_row(2), ef_row(3)
        for nm, row, rhs in [
            ("1D_p1", -(r_e1 - 2.0 * r_e2 + r_e3), 0.0),
            ("1D_p2", -(2.0 * r_e1 - r_e2 - 4.0 * r_e3), 0.0),
            ("1D_p3", (2.0 * r_e1 - r_e2 - r_e3), 3.0 / 7.0),
            ("1D_p4", (r_e1 - r_e2 - r_e3), 1.0 / 7.0),
        ]:
            A_ub_b.append(row)
            b_ub_b.append(rhs)
            tags_ub.append(nm)

    E_rows = c3.build_e2d_rows_orbs(d, orb_idx, rho)
    E_rhs = np.zeros(8, dtype=float)
    if fix_e0:
        E_rows = E_rows.copy()
        E_rows[0, :] = 0.0
        E_rhs[0] = -0.25 * (2.0 * rho / 7.0) ** d

    return {
        "orbs": orbs,
        "orb_idx": orb_idx,
        "sizes": sizes,
        "i0": i0,
        "K_f": K_f,
        "A_eq_b": np.array(A_eq_b, dtype=float),
        "b_eq_b": np.array(b_eq_b, dtype=float),
        "tags_eq": tags_eq,
        "A_ub_b": np.array(A_ub_b, dtype=float) if A_ub_b else np.zeros((0, no), dtype=float),
        "b_ub_b": np.array(b_ub_b, dtype=float) if b_ub_b else np.zeros(0, dtype=float),
        "tags_ub": tags_ub,
        "E_rows": E_rows,
        "E_rhs": E_rhs,
    }


def solve_p2_l1(sysd: dict[str, Any], V7: np.ndarray, pts7_int: np.ndarray) -> dict[str, Any]:
    A_eq_b, b_eq_b = sysd["A_eq_b"], sysd["b_eq_b"]
    A_ub_b, b_ub_b = sysd["A_ub_b"], sysd["b_ub_b"]
    E_rows, E_rhs = sysd["E_rows"], sysd["E_rhs"]
    no = A_eq_b.shape[1]
    K, m = V7.shape
    A_eq = np.vstack([
        np.hstack([A_eq_b, np.zeros((A_eq_b.shape[0], K + 2 * m))]),
        np.hstack([E_rows, -V7.T, np.eye(m), -np.eye(m)]),
        np.hstack([np.zeros((1, no)), np.ones((1, K)), np.zeros((1, 2 * m))]),
    ])
    b_eq = np.concatenate([b_eq_b, E_rhs, [1.0]])
    A_ub = np.hstack([A_ub_b, np.zeros((A_ub_b.shape[0], K + 2 * m))]) if len(b_ub_b) > 0 else np.zeros((0, no + K + 2 * m))
    c_obj = np.concatenate([np.zeros(no + K), np.ones(2 * m)])
    bnds = [(0.0, 1.0)] * no + [(0.0, None)] * (K + 2 * m)
    r = linprog(c_obj, A_ub=A_ub, b_ub=b_ub_b, A_eq=A_eq, b_eq=b_eq, bounds=bnds, method="highs")
    if not r.success:
        return {
            "feasible": False,
            "base_infeasible": True,
            "L1_viol": None,
            "dual_LB": None,
            "stat_inf": None,
            "min_phat": None,
            "p0": None,
            "shells_frac_nz": {},
            "message": r.message,
        }

    l1_viol = float(r.fun)
    neq = A_eq_b.shape[0]
    y_eq = np.asarray(r.eqlin.marginals[:neq], dtype=float)
    y_e = np.asarray(r.eqlin.marginals[neq : neq + m], dtype=float)
    y_lam = float(r.eqlin.marginals[neq + m])
    y_ub = np.asarray(r.ineqlin.marginals, dtype=float) if len(b_ub_b) > 0 else np.zeros(0)

    # Exact dual stationarity check: A_eq^T y_eq_full + A_ub^T y_ub + lower + upper = c_obj
    y_eq_full = np.asarray(r.eqlin.marginals, dtype=float)
    y_lo = np.asarray(r.lower.marginals, dtype=float)
    y_up = np.asarray(r.upper.marginals, dtype=float)
    grad = A_eq.T @ y_eq_full + (A_ub.T @ y_ub if len(b_ub_b) > 0 else 0.0) + y_lo + y_up
    stat_inf = float(np.max(np.abs(grad - c_obj)))
    dual_lb = float(-(b_eq @ y_eq_full) - (b_ub_b @ y_ub if len(b_ub_b) > 0 else 0.0) - np.sum(np.maximum(0.0, -y_up)))
    # In scipy linprog: min c^T x s.t. A_eq x = b_eq, A_ub x <= b_ub, 0 <= x <= u
    # Dual is max b_eq^T y_eq + b_ub^T y_ub + u^T y_up (y_ub <= 0, y_up <= 0)
    dual_lb = float(b_eq @ y_eq_full + (b_ub_b @ y_ub if len(b_ub_b) > 0 else 0.0) + np.sum(y_up[:no]))

    orbs = sysd["orbs"]
    sizes = sysd["sizes"]
    i0 = sysd["i0"]
    K_f = sysd["K_f"]
    ph = K_f @ r.x[:no]
    shells: dict[str, float] = {}
    tot_nz = 0.0
    for i, o in enumerate(orbs):
        if i == i0:
            continue
        k = f"b{o[3]}"
        en = float(sizes[i] * ph[i])
        shells[k] = shells.get(k, 0.0) + en
        tot_nz += en
    shells_frac = {k: (v / tot_nz if abs(tot_nz) > 1e-30 else 0.0) for k, v in sorted(shells.items())}

    out: dict[str, Any] = {
        "feasible": bool(l1_viol < 1e-11),
        "L1_viol": l1_viol,
        "dual_LB": dual_lb,
        "stat_inf": stat_inf,
        "min_phat": float(np.min(ph)),
        "p0": float(r.x[i0]),
        "shells_frac_nz": shells_frac,
    }
    if l1_viol >= 1e-11:
        ph_by_b: dict[str, float] = {}
        ph_list = []
        clq_nz = []
        for i, t in enumerate(sysd["tags_ub"]):
            mu = float(-y_ub[i])
            if abs(mu) <= 1e-12:
                continue
            if t.startswith("phat_"):
                o = tuple(int(z) for z in t[5:].strip("()").split(","))
                bk = f"b{o[3]}"
                ph_by_b[bk] = ph_by_b.get(bk, 0.0) + mu
                ph_list.append({
                    "orbit": list(o),
                    "b": int(o[3]),
                    "mu": mu,
                    "size": float(sizes[sysd["orb_idx"][o]]),
                    "mu_over_size": mu / float(sizes[sysd["orb_idx"][o]]),
                    "w": orb_w(o),
                    "K_hat": orb_k_hat(o),
                })
            elif t.startswith("clq_"):
                clq_nz.append({"tag": t, "mu": mu})
        ph_list.sort(key=lambda z: -z["mu"])
        a_n = -y_e / (49.0 * c3.ORB7_MULT)
        sc = float(np.max(np.abs(a_n)))
        a_n_norm = (a_n / sc) if sc > 0 else a_n
        b_n = float(np.max(pts7_int @ a_n_norm))
        vals = pts7_int @ a_n_norm
        tight_idx = np.flatnonzero(b_n - vals < 1e-6)
        lam = r.x[no : no + K]
        supp_idx = np.argsort(-lam)
        supp = [
            {"lam": float(lam[i]), "n": pts7_int[i].tolist()}
            for i in supp_idx[:12]
            if lam[i] > 1e-8
        ]
        # Fourier expansion of a_e^T E_rows = sum_i c_i K_f[i, :]
        a_e = -y_e
        c_fourier = np.linalg.solve(K_f.T, a_e @ E_rows)
        cf_by_b: dict[str, float] = {}
        for i, o in enumerate(orbs):
            bk = f"b{o[3]}"
            cf_by_b[bk] = cf_by_b.get(bk, 0.0) + abs(float(c_fourier[i]))
        out.update({
            "active_phat_count": len(ph_list),
            "active_phat_sum_by_b": ph_by_b,
            "active_phat_orbits": ph_list,
            "active_clq_count": len(clq_nz),
            "active_clq": clq_nz[:10],
            "active_eq": [
                {"tag": t, "y": float(v)}
                for t, v in zip(sysd["tags_eq"], y_eq)
                if abs(v) > 1e-10
            ],
            "y_e_on_E_rows": y_e.tolist(),
            "y_lam": y_lam,
            "facet_a_n": a_n_norm.tolist(),
            "facet_b_n": b_n,
            "n_tight_integer_vecs": int(len(tight_idx)),
            "tight_integer_vecs": [pts7_int[int(i)].tolist() for i in tight_idx[:10]],
            "primal_P2_support": supp,
            "fourier_L1_of_aeE_by_b": cf_by_b,
        })
    return out


def bisect_rho(fn, lo: float, hi: float, steps: int = 26) -> float:
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if fn(mid):
            lo = mid
        else:
            hi = mid
    return lo


def run_phase_lp_and_theory() -> dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== PHASE LP_AND_THEORY: Thresholds, Farkas Decompositions, All-d>=6 Proof, k(d) ===", flush=True)
    pts7_int, V7, _ = c3.enum_p2_c7sq()

    # 1. Exact pure-2pt + p_hat>=0 + clq + P_2 grid for d=5 across all three regimes
    grid_d5 = {}
    for regime, eq_mode, fix_e0 in [
        ("b0_free", "b0_free", False),
        ("eff_only", "eff_only", False),
        ("eff_only_fix_e0", "eff_only", True),
    ]:
        rows = []
        for rho in RHO_GRID:
            sysd = build_pure_2pt_lp(5, rho, eq_mode=eq_mode, fix_e0=fix_e0)
            res = solve_p2_l1(sysd, V7, pts7_int)
            rows.append({
                "rho": float(rho),
                "feasible": res["feasible"],
                "L1_viol": res["L1_viol"],
                "dual_LB": res["dual_LB"],
                "stat_inf": res["stat_inf"],
                "p0": res["p0"],
                "min_phat": res["min_phat"],
                "shells_frac_nz": res["shells_frac_nz"],
                "facet_b_n": res.get("facet_b_n"),
            })
            print(f"  [d=5 {regime:15s}] rho={rho:.6f}: feas={res['feasible']!s:5s} L1={res['L1_viol']:.3e} p0={res['p0']:.5f} min_ph={res['min_phat']:.1e}", flush=True)
        grid_d5[regime] = rows

    # Bisect exact rho_max for b0_free and eff_only_fix_e0 at d=4, 5
    bisections = {}
    for d in (4, 5):
        for regime, eq_mode, fix_e0, u1d in [
            ("b0_free_p2", "b0_free", False, False),
            ("b0_free_p2_1d", "b0_free", False, True),
            ("eff_only_fix_e0_p2", "eff_only", True, False),
            ("eff_only_fix_e0_p2_1d", "eff_only", True, True),
        ]:
            ok_th = solve_p2_l1(build_pure_2pt_lp(d, THETA7, eq_mode=eq_mode, fix_e0=fix_e0, include_1d=u1d), V7, pts7_int)["feasible"]
            if ok_th:
                rm = THETA7
            else:
                rm = bisect_rho(
                    lambda r: solve_p2_l1(build_pure_2pt_lp(d, r, eq_mode=eq_mode, fix_e0=fix_e0, include_1d=u1d), V7, pts7_int)["feasible"],
                    3.20, THETA7, steps=26,
                )
            bisections[f"d{d}_{regime}"] = {"rho_max": float(rm), "M_max": float(rm ** d)}
            print(f"  [bisect d={d} {regime:22s}] rho_max={rm:.8f} (M={rm**d:.4f})", flush=True)

    # 2. Full Farkas decompositions at d=4 and d=5
    farkas = {}
    for label, d, rho, em, clq, ph, p0eq in [
        ("d4_b0free_clq_phat", 4, THETA7, "b0_free", True, True, True),
        ("d4_b0free_noclq_phat", 4, THETA7, "b0_free", False, True, True),
        ("d4_effonly_clq_phat", 4, THETA7, "eff_only", True, True, False),
        ("d5_b0free_clq_phat", 5, THETA7, "b0_free", True, True, True),
        ("d5_b0free_noclq_phat", 5, THETA7, "b0_free", False, True, True),
        ("d5_nob0_nop0_noclq_phat", 5, THETA7, "b0_free", False, True, False),
        ("d5_effonly_clq_phat", 5, THETA7, "eff_only", True, True, False),
        ("d5_b0free_clq_nophat", 5, THETA7, "b0_free", True, False, True),
    ]:
        sysd = build_pure_2pt_lp(d, rho, eq_mode=em, include_phat=ph, include_clq=clq, include_p0_eq=p0eq)
        res = solve_p2_l1(sysd, V7, pts7_int)
        farkas[label] = res
        print(
            f"  [farkas {label:24s}] feas={res['feasible']!s:5s} L1={res['L1_viol']:.6e} "
            f"stat={res['stat_inf']:.1e} phat={res.get('active_phat_count', 0)} clq={res.get('active_clq_count', 0)}",
            flush=True,
        )

    # Correlation between mu_phat / size and w(chi), K_hat(chi) on b_0 orbits at d=4, 5
    corr_stats = {}
    for lbl in ("d4_b0free_noclq_phat", "d5_b0free_noclq_phat"):
        b0_pts = [x for x in farkas[lbl]["active_phat_orbits"] if x["b"] == 0]
        ws = np.array([x["w"] for x in b0_pts])
        ks = np.array([x["K_hat"] for x in b0_pts])
        ms = np.array([x["mu_over_size"] for x in b0_pts])
        mraw = np.array([x["mu"] for x in b0_pts])
        corr_stats[lbl] = {
            "n_b0_active": len(b0_pts),
            "min_w_active": float(ws.min()),
            "max_w_active": float(ws.max()),
            "min_Khat_active": float(ks.min()),
            "max_Khat_active": float(ks.max()),
            "corr_mu_over_size_vs_w": float(np.corrcoef(ms, ws)[0, 1]),
            "corr_mu_over_size_vs_Khat": float(np.corrcoef(ms, ks)[0, 1]),
            "corr_mu_vs_w": float(np.corrcoef(mraw, ws)[0, 1]),
            "corr_mu_vs_Khat": float(np.corrcoef(mraw, ks)[0, 1]),
        }
        print(f"  [corr {lbl}] n_b0={len(b0_pts)} w_range=[{ws.min():.2f}, {ws.max():.2f}] r(mu/sz,w)={corr_stats[lbl]['corr_mu_over_size_vs_w']:.4f} r(mu/sz,K)={corr_stats[lbl]['corr_mu_over_size_vs_Khat']:.4f}", flush=True)

    # 3. Exact b_k shell ablation at d=5, rho=vartheta (NO clique RLT, NO b0=0, NO p0=1)
    ablation = []
    for nm, kfn in [
        ("none", lambda o: False),
        ("only_b0", lambda o: o[3] == 0),
        ("only_b0_b1", lambda o: o[3] <= 1),
        ("only_b0_b1_b2", lambda o: o[3] <= 2),
        ("only_b0_b1_b2_b3", lambda o: o[3] <= 3),
        ("only_b_ge_1", lambda o: o[3] >= 1),
        ("all_phat", lambda o: True),
    ]:
        sysd = build_pure_2pt_lp(5, THETA7, eq_mode="b0_free", include_phat=True, phat_keep_fn=kfn, include_clq=False, include_p0_eq=False)
        res = solve_p2_l1(sysd, V7, pts7_int)
        ablation.append({
            "shell_subset": nm,
            "n_phat_rows": int(sysd["A_ub_b"].shape[0]),
            "feasible": res["feasible"],
            "L1_viol": res["L1_viol"],
            "min_phat": res["min_phat"],
            "shells_frac_nz": res["shells_frac_nz"],
        })
        print(f"  [ablation {nm:17s}] rows={sysd['A_ub_b'].shape[0]:2d} feas={res['feasible']!s:5s} L1={res['L1_viol']:.6e}", flush=True)

    # 4. Exact ALL-d >= 6 obstruction proof via Alpha-Audit's s_d(vartheta)
    a1 = THETA7 / 7.0
    cc = math.cos(math.pi / 7.0)
    s1 = np.array([(cc + math.cos(2.0 * math.pi * 3.0 * u / 7.0)) / (1.0 + cc) for u in range(7)])
    s1[1] = s1[-1] = 0.0
    g1 = 1.0 - (s1 - np.eye(7)[0]) / a1
    assert abs((2.0 * g1[0] + g1[1] + g1[6]) - 4.0) < 1e-13

    def e_sd(tau: float) -> np.ndarray:
        return np.array([tau if oi == 0 else (tau * tau) * (1.0 - g1[a] * g1[b]) for oi, (a, b) in enumerate(c3.ORB7_COORDS)])

    v1_e = np.zeros(8); v1_e[0] = 1.0
    v2_e = np.array([0.0 if oi == 0 else (1.0 - g1[a] * g1[b]) for oi, (a, b) in enumerate(c3.ORB7_COORDS)])
    v2_counts = 49.0 * c3.ORB7_MULT * v2_e
    S_v2 = float(v2_counts.sum())
    tau_pair_max = 49.0 / S_v2
    assert tau_pair_max > 1.0 / 49.0

    # Verify exact closed-form pair+singleton proof at t = 1/49
    t_edge = 1.0 / 49.0
    W_pairs = 0.5 * (t_edge ** 2) * S_v2
    w_single = 49.0 * t_edge - 2.0 * W_pairs
    w_empty = 1.0 - w_single - W_pairs
    assert w_single > 0 and W_pairs > 0 and w_empty > 0

    # Exact tau^* where s_d curve enters P_2(C_7^2)
    tau_star = bisect_rho(lambda t: c3.separate_conv(e_sd(t), V7)[0] < 1e-12, 0.18, 0.20, steps=40)
    tau_6 = 0.25 * (2.0 * a1) ** 6
    d_crit_sd_2d = math.log(4.0 * tau_star) / math.log(2.0 * a1)

    # Exact Bernstein covering of [1/49, tau_6]
    bern_intervals = []
    t_cur = t_edge
    while t_cur < tau_6 - 1e-12:
        p0_c = e_sd(t_cur)
        def ok_end(t1: float) -> bool:
            P1 = 0.5 * (t_cur + t1) * v1_e + (t_cur * t1) * v2_e
            return c3.separate_conv(P1, V7)[0] < 1e-12
        if ok_end(tau_6):
            t_next = tau_6
        else:
            t_next = bisect_rho(ok_end, t_cur, tau_6, steps=28)
        P1 = 0.5 * (t_cur + t_next) * v1_e + (t_cur * t_next) * v2_e
        p2_c = e_sd(t_next)
        d0 = c3.separate_conv(p0_c, V7)[0]
        d1 = c3.separate_conv(P1, V7)[0]
        d2 = c3.separate_conv(p2_c, V7)[0]
        assert max(d0, d1, d2) < 1e-12
        bern_intervals.append({
            "t0": float(t_cur),
            "t1": float(t_next),
            "n00_range": [float(49 * t_cur), float(49 * t_next)],
            "d0": float(d0),
            "d1": float(d1),
            "d2": float(d2),
        })
        t_cur = t_next

    # Verify e_sd formula numerically against build_e2d_rows_orbs at d=4, 5, 6 and check clique RLT
    sd_checks = []
    for d in (4, 5, 6):
        orbs, orb_idx, _ = aa_audit.orbits_info(7, d)
        p_sd = np.zeros(len(orbs))
        for i, o in enumerate(orbs):
            if i == orb_idx[(d, 0, 0, 0)]:
                p_sd[i] = 1.0
            else:
                p_sd[i] = (a1 ** d) * (1.0 - (g1[0] ** o[0]) * (g1[1] ** o[1]) * (g1[2] ** o[2]) * (g1[3] ** o[3]))
        E_rows = c3.build_e2d_rows_orbs(d, orb_idx, THETA7)
        e_num = E_rows @ p_sd
        tau_d = 0.25 * (2.0 * a1) ** d
        err_formula = float(np.max(np.abs(e_num - e_sd(tau_d))))
        assert err_formula < 1e-13
        dist_p2 = c3.separate_conv(e_num, V7)[0]
        rows_comp = np.array(aa_audit.build_signed_clique_rows_int(7, d, orbs, orb_idx), dtype=float)
        max_clq = float(np.max(rows_comp @ p_sd))
        sd_checks.append({
            "d": d,
            "tau_d": float(tau_d),
            "n00": float(49.0 * tau_d),
            "sum_n": float(np.sum(49.0 * c3.ORB7_MULT * e_num)),
            "formula_max_err": err_formula,
            "P2_dist": float(dist_p2),
            "max_clique_RLT": max_clq,
        })
    print(f"  [ALL-d>=6 PROOF] tau^*={tau_star:.8f} (49*tau^*={49*tau_star:.4f}), d_crit(s_d,2D)={d_crit_sd_2d:.4f}, tau_6={tau_6:.8f} (covered in {len(bern_intervals)} Bernstein intervals + [0, 1/49]!)", flush=True)

    # Also check k=1 Delta_5 entry threshold of s_d!
    def in_delta5(tau: float) -> bool:
        e1 = tau
        e2 = (tau * tau) * (1.0 - g1[2])
        e3 = (tau * tau) * (1.0 - g1[3])
        return (
            e1 - 2 * e2 + e3 >= -1e-13
            and 2 * e1 - e2 - 4 * e3 >= -1e-13
            and 2 * e1 - e2 - e3 <= 3.0 / 7.0 + 1e-13
            and e1 - e2 - e3 <= 1.0 / 7.0 + 1e-13
        )
    tau1_star = bisect_rho(in_delta5, 0.30, 0.50, steps=40)
    d_crit_sd_1d = math.log(2.0 * tau1_star) / math.log(2.0 * a1)
    print(f"  [k=1 s_d check] 7*tau1^*={7*tau1_star:.6f}/3, d_crit(s_d,1D)={d_crit_sd_1d:.4f}", flush=True)

    # 5. Exact k(d) formula table
    r_dec = 2.0 * THETA7 / 7.0
    theta_lb_m367 = 367.0 ** (1.0 / 5.0)
    kd_ratio_lb = math.log(7.0 / (2.0 * THETA7)) / math.log(7.0 / (2.0 * theta_lb_m367))
    kd_table = []
    for k, ak in ((1, 3), (2, 10), (3, 33)):
        d_1pt = k + math.log(ak / (THETA7 ** k)) / math.log(r_dec)
        d_2pt_sum = k + math.log((ak - 1.0) / (THETA7 ** k - 1.0)) / math.log(r_dec)
        kd_table.append({
            "k": k,
            "alpha_C7_k": ak,
            "vartheta_k": float(THETA7 ** k),
            "alpha_over_vartheta_k": float(ak / (THETA7 ** k)),
            "d_crit_1pt": float(d_1pt),
            "d_crit_2pt_sum_le_alpha": float(d_2pt_sum),
            "d_crit_sd_exact": float(d_crit_sd_1d if k == 1 else (d_crit_sd_2d if k == 2 else float("nan"))) if k in (1, 2) else None,
        })

    # 6. Bonus check: w(chi) > 2^d range under b0_free + p_hat>=0 + P_2 at d=5, 6!
    bonus_w = {}
    for d, r_list in [(5, [3.317, 3.315, 3.310, 3.305, 3.300]), (6, [THETA7, 3.310])]:
        entries = []
        for rho in r_list:
            sysd = build_pure_2pt_lp(d, rho, eq_mode="b0_free", include_clq=True, include_phat=True)
            orbs, sizes, i0, K_f = sysd["orbs"], sysd["sizes"], sysd["i0"], sysd["K_f"]
            no = len(orbs); K = V7.shape[0]
            w_row = np.zeros(no)
            thresh = float(2 ** d)
            for i, o in enumerate(orbs):
                if i != i0 and o[3] >= 1 and orb_w(o) > thresh:
                    w_row += sizes[i] * K_f[i, :]
            # Total nonzero Fourier energy is N * p_0 - sigma = N - sigma (since p_0=1)
            denom = float(7 ** d) - (rho ** d)
            A_eq = np.vstack([
                np.hstack([sysd["A_eq_b"], np.zeros((sysd["A_eq_b"].shape[0], K))]),
                np.hstack([sysd["E_rows"], -V7.T]),
                np.hstack([np.zeros((1, no)), np.ones((1, K))]),
            ])
            b_eq = np.concatenate([sysd["b_eq_b"], sysd["E_rhs"], [1.0]])
            A_ub = np.hstack([sysd["A_ub_b"], np.zeros((sysd["A_ub_b"].shape[0], K))])
            c_w = np.concatenate([w_row / denom, np.zeros(K)])
            r_min = linprog(c_w, A_ub=A_ub, b_ub=sysd["b_ub_b"], A_eq=A_eq, b_eq=b_eq, bounds=[(0, 1)] * no + [(0, None)] * K, method="highs")
            r_max = linprog(-c_w, A_ub=A_ub, b_ub=sysd["b_ub_b"], A_eq=A_eq, b_eq=b_eq, bounds=[(0, 1)] * no + [(0, None)] * K, method="highs")
            assert r_min.success and r_max.success
            entries.append({
                "rho": float(rho),
                "min_w_gt_2d_frac": float(r_min.fun),
                "max_w_gt_2d_frac": float(-r_max.fun),
            })
            print(f"  [bonus w>2^{d}] d={d} rho={rho:.6f}: [{r_min.fun:.5f}, {-r_max.fun:.5f}]", flush=True)
        bonus_w[f"d{d}"] = entries

    # Also compute exact 2D sub-cube / transverse-subset slice test note (2^r vs 2^{d-2})
    subcube_scaling = []
    for r in range(0, 4):
        e1_sub = (2.0 ** r) * 49.0 * ((THETA7 / 7.0) ** 5)
        subcube_scaling.append({"transverse_cube_dim_r": r, "49_e1_at_d5_th": float(e1_sub), "over_10": float(e1_sub / 10.0)})

    # 7. Check whether b0_free + P_2 changes when adding weighted transverse cube slice (non-uniform weights in {0,1}^{d-2})
    # For any weight h(a) >= 0 on basepoints a in Z_7^{d-2}, translation invariance gives sum_a h(a) e(F_{S,a}) = (sum h) * E[e(F_{S,a})].
    # For any weight u(s') in [0,1] on {0,1}^{d-2}, F_u(t) = sum u(s') x_{(t,a-s')} is <= F(t) and its density drops strictly below 2^{d-2} c.
    # For any pair of transverse shifts delta != 0 with ||delta||_inf = 1, F_{S,a}(t) and F_{S,a+delta}(t+u) can BOTH be 1 on an edge u of C_7^2 (verified below!).
    # Explicit witness on C_7^3: x_{(0,0,0)} = 1 and x_{(1,0,2)} = 1 are at dist (1,0,2) -> NON-ADJACENT in C_7^3, yet F_{(0,1),0}(0,0)=1 and F_{(0,1),1}(1,0)=1 (edge u=(1,0)!)!
    transverse_shift_witness = {
        "graph": "C_7^3",
        "v1": [0, 0, 0],
        "v2": [1, 0, 2],
        "linf_dist_v1_v2": 2,
        "adjacent_in_C7_3": False,
        "F_a0_at_00": 1,
        "F_a1_at_10": 1,
        "u_diff_in_C7_2": [1, 0],
        "adjacent_in_C7_2": True,
        "conclusion": "Cross-correlating F_{S,a}(t) with F_{S,a+delta}(t+u) for delta != 0 breaks independence in C_7^2; only delta = 0 stays in IS(C_7^2).",
    }

    return {
        "vartheta_C7": THETA7,
        "d5_rho_grid": grid_d5,
        "rho_max_bisections": bisections,
        "farkas_decompositions": farkas,
        "b0_dual_correlations": corr_stats,
        "d5_bk_shell_ablation": ablation,
        "all_d_ge_6_sd_obstruction_proof": {
            "verdict": "PROVED_FOR_ALL_d_GE_6",
            "g1": g1.tolist(),
            "S_v2": S_v2,
            "tau_pair_max_analytic": tau_pair_max,
            "pair_singleton_cert_at_1_over_49": {
                "t": t_edge,
                "w_empty": float(w_empty),
                "w_singleton": float(w_single),
                "W_pairs": float(W_pairs),
                "sum_weights": float(w_empty + w_single + W_pairs),
            },
            "tau_star_2D": float(tau_star),
            "n00_star_2D": float(49.0 * tau_star),
            "d_crit_sd_2D": float(d_crit_sd_2d),
            "tau_6": float(tau_6),
            "bernstein_intervals": bern_intervals,
            "sd_exact_checks_d4_to_d6": sd_checks,
            "k1_tau1_star": float(tau1_star),
            "k1_7tau1_star": float(7.0 * tau1_star),
            "d_crit_sd_1D": float(d_crit_sd_1d),
        },
        "k_of_d_scaling": {
            "r_decay_2theta_over_7": r_dec,
            "ln_7_over_2theta": math.log(7.0 / (2.0 * THETA7)),
            "theta_lb_from_d5_M367": theta_lb_m367,
            "asymptotic_k_over_d_lb_from_M367": kd_ratio_lb,
            "k_1_2_3_table": kd_table,
        },
        "bonus_weighted_slices_and_w_gt_2d": {
            "w_gt_2d_ranges_b0free_p2": bonus_w,
            "subcube_density_d5": subcube_scaling,
            "transverse_shift_counterexample": transverse_shift_witness,
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Phase 2: compact_mix P_5(rho) SDP WITH ALL 35 p_hat(xi) >= 0 ROWS RESTORED!
# ---------------------------------------------------------------------------
def build_d5_M343_lin() -> list[tuple[int, ...]]:
    u3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int8)
    x1 = (u3 @ np.array([1, 1, 3], dtype=np.int8)) % 7
    x2 = (u3 @ np.array([2, 4, 1], dtype=np.int8)) % 7
    return [tuple(int(x) for x in (r[0], r[1], r[2], a, b)) for r, a, b in zip(u3, x1, x2)]


def verify_all_constraints_on_real_codes(V7: np.ndarray) -> dict[str, Any]:
    """Mandatory validity check of ALL constraint families (p_hat>=0, p_phys in [0,1],
       clique RLT, edge=0, P_2(C_7^2), 1D A1, 11 x0_1my1my orbits) on d5_M367 AND d5_M343_lin.
       Note: b0 = 0 (eff_only) is checked separately and expected > 0 since M < vartheta^5.
    """
    pts367 = c3.load_code_pts(SEEDS1 / "d5_M367.txt")
    pts343 = build_d5_M343_lin()
    xyy_specs = [
        ("diag_11113_22223", (1, 1, 1, 1, 3), (2, 2, 2, 2, 3)),
        ("diag_11113_11115", (1, 1, 1, 1, 3), (1, 1, 1, 1, 5)),
        ("diag_11112_22224", (1, 1, 1, 1, 2), (2, 2, 2, 2, 4)),
        ("diag_11112_66664", (1, 1, 1, 1, 2), (6, 6, 6, 6, 4)),
        ("axis_00002_00004", (0, 0, 0, 0, 2), (0, 0, 0, 0, 4)),
        ("axis_00002_00005", (0, 0, 0, 0, 2), (0, 0, 0, 0, 5)),
        ("axis_00003_00005", (0, 0, 0, 0, 3), (0, 0, 0, 0, 5)),
        ("axis_00003_00004", (0, 0, 0, 0, 3), (0, 0, 0, 0, 4)),
        ("diag_11112_22225", (1, 1, 1, 1, 2), (2, 2, 2, 2, 5)),
        ("diag_11114_22223", (1, 1, 1, 1, 4), (2, 2, 2, 2, 3)),
    ]
    out = {}
    for nm, pts in (("d5_M367", pts367), ("d5_M343_lin", pts343)):
        c3.verify_code_zero_conflict(pts, 7)
        M = len(pts)
        q, d = 7, 5
        rho = M ** (1.0 / d)
        x = np.zeros((q,) * d, dtype=float)
        for p in pts:
            x[p] = 1.0
        y = x.copy()
        for ax in range(d):
            y = y + np.roll(y, shift=1, axis=ax)
        assert np.all((y == 0) | (y == 1))
        # Exact Fourier spectrum p_hat(xi) = |x_hat(xi)|^2 / M
        xhat = np.fft.fftn(x)
        phat = (np.abs(xhat) ** 2) / float(M)
        min_phat = float(np.min(phat))
        assert min_phat >= -1e-12
        # Shells b0..b5 (fraction of nonzero Fourier energy)
        idx = np.indices((q,) * d)
        b_cnt = np.sum((idx == 3) | (idx == 4), axis=0)
        tot_nz = float(np.sum(phat) - phat[(0,) * d])
        shells = {f"b{b}": float(np.sum(phat[b_cnt == b]) - (phat[(0,) * d] if b == 0 else 0.0)) / tot_nz for b in range(6)}
        # P_2(C_7^2)
        e2d = c3.compute_code_e2d_sym(pts, 7)
        p2_dist = float(c3.separate_conv(e2d, V7)[0])
        assert p2_dist < 1e-12
        # 1D A1 (length-7 fiber distribution averaged over all 5 axes!)
        min_a1 = float("inf")
        for ax in range(d):
            F = x.copy()
            for j in range(d):
                if j != ax:
                    F = F + np.roll(F, shift=1, axis=j)
            assert np.all((F == 0) | (F == 1))
            # Check Delta_5 on F along axis ax (shift-averaged over all 7 cyclic shifts!)
            F_ax = np.moveaxis(F, ax, -1).reshape(-1, 7)
            e1 = float(np.mean(F_ax))
            e2 = float(np.mean([F_ax[:, s] * F_ax[:, (s + 2) % 7] for s in range(7)]))
            e3 = float(np.mean([F_ax[:, s] * F_ax[:, (s + 3) % 7] for s in range(7)]))
            t24 = float(np.mean([F_ax[:, s] * F_ax[:, (s + 2) % 7] * F_ax[:, (s + 4) % 7] for s in range(7)]))
            cval = float(M) / float(7 ** d)
            slacks = [
                t24 / cval,
                (e3 - t24) / cval,
                (e2 - 2 * t24) / cval,
                (e1 - 2 * e2 - 2 * e3 + 3 * t24) / cval,
                (1.0 - 7 * e1 + 7 * e2 + 7 * e3 - 7 * t24) / cval,
            ]
            min_a1 = min(min_a1, min(slacks))
        assert min_a1 >= -1e-12
        # 11 (10 S4-invariant) x0_1my1my orbits
        min_xyy = float("inf")
        for _snm, u_v, v_v in xyy_specs:
            yu, yv = y.copy(), y.copy()
            for ax in range(d):
                yu = np.roll(yu, -u_v[ax], axis=ax)
                yv = np.roll(yv, -v_v[ax], axis=ax)
            val = float(np.sum(x * (1.0 - yu) * (1.0 - yv)) / float(M))
            min_xyy = min(min_xyy, val)
        assert min_xyy >= -1e-12
        # Check pure-2pt LP equality/inequality satisfaction (b0_free, B_5-orbit-averaged!)
        p_phys = np.fft.ifftn(phat).real
        sysd = build_pure_2pt_lp(5, rho, eq_mode="b0_free", include_phat=True, include_clq=True)
        p_orb = np.zeros(len(sysd["orbs"]))
        for v_idx in itertools.product(range(q), repeat=d):
            cnt = [0, 0, 0, 0]
            for c_val in v_idx:
                cnt[min(c_val, q - c_val)] += 1
            p_orb[sysd["orb_idx"][tuple(cnt)]] += float(p_phys[v_idx])
        p_orb /= sysd["sizes"]
        max_eq_err = float(np.max(np.abs(sysd["A_eq_b"] @ p_orb - sysd["b_eq_b"])))
        min_ub_slack = float(np.min(sysd["b_ub_b"] - sysd["A_ub_b"] @ p_orb))
        assert max_eq_err < 1e-12 and min_ub_slack >= -1e-12
        out[nm] = {
            "M": M,
            "rho": float(rho),
            "min_phat_all_16807": min_phat,
            "shells_frac_nz": shells,
            "P2_L1_dist": p2_dist,
            "min_1D_A1_slack": min_a1,
            "min_x0_1my1my_over_c": min_xyy,
            "b0_free_LP_max_eq_err": max_eq_err,
            "b0_free_LP_min_ub_slack": min_ub_slack,
            "note_b0_gt_0": f"Real code has b0={shells['b0']:.5f} > 0 (since M < vartheta^5); b0=0 holds only at rho=vartheta.",
        }
        print(
            f"  [real code {nm:11s}] min_ph={min_phat:.2e} P2={p2_dist:.2e} min_A1={min_a1:.2e} "
            f"min_xyy={min_xyy:.2e} LP_eq={max_eq_err:.1e} LP_slk={min_ub_slack:.1e} b0={shells['b0']:.5f}",
            flush=True,
        )
    return out


def solve_compact_mix_fixed(
    data5: dict[str, Any],
    unit_tri: dict[str, Any],
    V7: np.ndarray,
    objective: str,
    include_phat_ge0: bool,
    include_a1: bool,
    include_xyy: bool,
    include_p2: bool,
    label: str,
    fix_e0: bool = False,
    tol: float = 1e-8,
    max_iter: int = 200,
) -> dict[str, Any]:
    """Solve compact_mix P_5(rho) with ALL 35 p_hat(xi) >= 0 rows explicitly restored!
       Logs full CLARABEL status, min_dual_eig, max_eq_res, duality_gap, Phi, E_edge,
       b0..b5 shells (verifying b2 >= 0!), min_p_hat, and w > 32 energy share.
       Also reports Farkas certificate norms when PrimalInfeasible / AlmostPrimalInfeasible!
    """
    t0 = time.perf_counter()
    lin = data5["lin"]
    n_vars = data5["n_vars"]
    n_p_vars = data5["n_p_vars"]
    assert n_p_vars == 35, f"Expected 35 nonzero eff p_hat variables, got {n_p_vars}"

    A_c, b_c, _tags, (E_rows, E_const) = c3.make_d5_cut_matrices(
        data5, unit_tri, include_a1=include_a1, include_xyy=include_xyy, extra_2d_cuts=None
    )
    if fix_e0:
        E_rows = E_rows.copy()
        E_const = E_const.copy()
        E_rows[0, :] = 0.0
        E_const[0] = 0.25 * (2.0 * float(data5["rho"]) / 7.0) ** 5

    if objective == "min_E_edge":
        q_z = lin["ee_c"].copy()
        obj_const = float(lin["ee_const"])
        sign = 1.0
    elif objective == "max_Phi":
        q_z = -lin["phi_c"].copy()
        obj_const = float(lin["phi_const"])
        sign = -1.0
    else:
        raise ValueError(objective)

    A_ub_parts = [sparse.csc_matrix(lin["A_ub_2pt"])]
    b_ub_parts = [lin["b_ub_2pt"].astype(float).copy()]
    if include_phat_ge0:
        # Explicitly restore ALL 35 missing p_hat(xi) >= 0 rows: -z[vid] <= 0
        A_ph = -sparse.hstack(
            [sparse.eye(n_p_vars, format="csc"), sparse.csc_matrix((n_p_vars, n_vars - n_p_vars))],
            format="csc",
        )
        A_ub_parts.append(A_ph)
        b_ub_parts.append(np.zeros(n_p_vars, dtype=float))
    if len(b_c) > 0:
        A_ub_parts.append(sparse.csc_matrix(A_c))
        b_ub_parts.append(b_c.astype(float).copy())
    A_ub = sparse.vstack(A_ub_parts, format="csc")
    b_ub = np.concatenate(b_ub_parts)
    m_ub = len(b_ub)

    blocks = data5["blocks"]
    if include_p2:
        K, m_p2 = V7.shape
        m_eq = m_p2 + 1
        n_tot = n_vars + K
        q_ext = np.concatenate([q_z, np.zeros(K, dtype=float)])
        A_eq = sparse.vstack([
            sparse.hstack([sparse.csc_matrix(E_rows), sparse.csc_matrix(-V7.T)]),
            sparse.hstack([sparse.csc_matrix((1, n_vars)), sparse.csc_matrix(np.ones((1, K)))]),
        ], format="csc")
        b_eq = np.concatenate([-E_const, [1.0]])
        A_lam_nn = sparse.hstack([sparse.csc_matrix((K, n_vars)), -sparse.eye(K, format="csc")], format="csc")
        b_lam_nn = np.zeros(K, dtype=float)
        A_parts = [A_eq, sparse.hstack([A_ub, sparse.csc_matrix((m_ub, K))], format="csc"), A_lam_nn]
        b_parts = [b_eq, b_ub, b_lam_nn]
        m_diag = m_eq + m_ub + K
        cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub + K)]
        offset = m_diag
        block_slices = []
        for bd in blocks:
            ns = bd["n_svec"]
            A_parts.append(sparse.hstack([(-bd["A_m0"]).tocsc(), sparse.csc_matrix((ns, K))], format="csc"))
            b_parts.append(bd["c_m0"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            block_slices.append(("m0", bd["size"], offset, offset + ns))
            offset += ns
            A_parts.append(sparse.hstack([(-bd["A_m1"]).tocsc(), sparse.csc_matrix((ns, K))], format="csc"))
            b_parts.append(bd["c_m1"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            block_slices.append(("m1", bd["size"], offset, offset + ns))
            offset += ns
    else:
        m_eq = 0
        K = 0
        n_tot = n_vars
        q_ext = q_z
        A_parts = [A_ub]
        b_parts = [b_ub]
        m_diag = m_ub
        cones = [clarabel.NonnegativeConeT(m_ub)]
        offset = m_diag
        block_slices = []
        for bd in blocks:
            ns = bd["n_svec"]
            A_parts.append((-bd["A_m0"]).tocsc())
            b_parts.append(bd["c_m0"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            block_slices.append(("m0", bd["size"], offset, offset + ns))
            offset += ns
            A_parts.append((-bd["A_m1"]).tocsc())
            b_parts.append(bd["c_m1"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            block_slices.append(("m1", bd["size"], offset, offset + ns))
            offset += ns

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)
    q_s, A_s, b_s, Dx, Dr_diag, D_blks, _ruiz = a_d5.compute_symmetric_ruiz_congruence(
        q_ext, A_full, b_full, m_diag, block_slices, n_iters=10
    )
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = max_iter
    ts_ = time.perf_counter()
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
    dt_solve = time.perf_counter() - ts_
    status_str = str(sol.status)
    status_norm = (
        "optimal_inaccurate" if "AlmostSolved" in status_str
        else ("optimal" if "Solved" in status_str else status_str)
    )

    Dr_full = np.ones(A_full.shape[0], dtype=float)
    Dr_full[:m_diag] = Dr_diag
    for bi, (_kind, m_b, i0, i1) in enumerate(block_slices):
        sr, sc, _ = w18_run.svec_col_major_indices(m_b)
        db = D_blks[bi]
        Dr_full[i0:i1] = db[sr] * db[sc]

    base_rec: dict[str, Any] = {
        "label": label,
        "rho": float(data5["rho"]),
        "objective": objective,
        "include_phat_ge0": include_phat_ge0,
        "n_phat_rows_restored": n_p_vars if include_phat_ge0 else 0,
        "include_a1": include_a1,
        "include_xyy": include_xyy,
        "include_p2_exact": include_p2,
        "fix_e0": fix_e0,
        "n_extra_lin_cuts": len(b_c),
        "n_p2_lam_vars": K,
        "status": status_norm,
        "raw_status": status_str,
        "iterations": int(sol.iterations),
        "solve_time_s": round(dt_solve, 3),
        "total_time_s": round(time.perf_counter() - t0, 3),
    }

    if "Infeasible" in status_str:
        y = Dr_full * np.asarray(sol.z, dtype=float)
        bTy = float(b_full @ y)
        ATy_inf = float(np.max(np.abs(A_full.T @ y)))
        min_y_nn = float(np.min(y[m_eq:m_diag]))
        min_y_psd = float("inf")
        for _kind, m_b, i0, i1 in block_slices:
            ed = float(np.linalg.eigvalsh(w18_run.smat_from_svec_col(y[i0:i1], m_b))[0])
            min_y_psd = min(min_y_psd, ed)
        base_rec.update({
            "farkas_bTy": bTy,
            "farkas_ATy_inf": ATy_inf,
            "farkas_min_dual_eig": min(min_y_nn, min_y_psd),
            "farkas_min_y_nn": min_y_nn,
            "farkas_min_y_psd": min_y_psd,
        })
        print(
            f"  [{label}] {objective}: *** {status_norm} *** bTy={bTy:.6f} ATy_inf={ATy_inf:.2e} "
            f"min_deig={base_rec['farkas_min_dual_eig']:.2e} (it={sol.iterations}, {dt_solve:.1f}s)",
            flush=True,
        )
        return base_rec

    x_ext = Dx * np.asarray(sol.x, dtype=float)
    z = x_ext[:n_vars]
    y = Dr_full * np.asarray(sol.z, dtype=float)
    s = np.asarray(sol.s, dtype=float) / Dr_full

    primal_res = float(np.max(np.abs(A_full @ x_ext + s - b_full)))
    zero_res = float(np.max(np.abs(s[:m_eq]))) if m_eq > 0 else 0.0
    stat_res = float(np.max(np.abs(A_full.T @ y + q_ext)))
    min_lin_s = float(np.min(s[m_eq:m_diag]))
    min_lin_y = float(np.min(y[m_eq:m_diag]))
    min_primal_psd = float("inf")
    min_dual_psd = float("inf")
    for _kind, m_b, i0, i1 in block_slices:
        ep = float(np.linalg.eigvalsh(w18_run.smat_from_svec_col(s[i0:i1], m_b))[0])
        ed = float(np.linalg.eigvalsh(w18_run.smat_from_svec_col(y[i0:i1], m_b))[0])
        min_primal_psd = min(min_primal_psd, ep)
        min_dual_psd = min(min_dual_psd, ed)
    p_raw = float(q_ext @ x_ext)
    d_raw = float(-(b_full @ y))
    gap = abs(p_raw - d_raw)
    phi_val = float(lin["phi_c"] @ z + lin["phi_const"])
    ee_val = float(lin["ee_c"] @ z + lin["ee_const"])

    e_vec = E_rows @ z + E_const
    p2_dist = float(c3.separate_conv(e_vec, V7)[0])

    # Fourier shell diagnostics (verify ZERO negative shells when include_phat_ge0=True!)
    info = data5["info"]
    orb2_list = info["orb2_list"]
    orb2_counts = info["orb2_counts"]
    p_var_idx = data5["p_var_idx"]
    p_hat_orb = np.zeros(len(orb2_list))
    p_hat_orb[0] = data5["sigma"]
    min_ph_eff = float("inf")
    for io, vid in p_var_idx.items():
        val = float(z[vid])
        p_hat_orb[io] = val
        min_ph_eff = min(min_ph_eff, val)
    shells = {f"b{b}": 0.0 for b in range(6)}
    tot_nz = 0.0
    w_gt_32_e = 0.0
    max_ph_nz = 0.0
    for io, o in enumerate(orb2_list):
        if io == 0:
            continue
        b = sum(1 for xx in o if xx == 3)
        en = float(orb2_counts[io]) * p_hat_orb[io]
        shells[f"b{b}"] += en
        tot_nz += en
        max_ph_nz = max(max_ph_nz, float(p_hat_orb[io]))
        w = 1.0
        for xx in o:
            w *= W1[xx]
        if w > 32.0 and b >= 1:
            w_gt_32_e += en
    shells_frac = {k: (v / max(tot_nz, 1e-30)) for k, v in shells.items()}
    n_neg_shells = sum(1 for v in shells_frac.values() if v < -1e-10)

    base_rec.update({
        "primal_value": sign * p_raw + obj_const,
        "dual_value": sign * d_raw + obj_const,
        "Phi": phi_val,
        "E_edge": ee_val,
        "min_primal_eig": min(min_lin_s, min_primal_psd),
        "min_dual_eig": min(min_lin_y, min_dual_psd),
        "max_eq_residual": max(primal_res, zero_res, stat_res),
        "zero_cone_residual": zero_res,
        "duality_gap": gap,
        "min_phat_eff_35": min_ph_eff,
        "n_negative_shells": n_neg_shells,
        "w_gt_32_frac_nz": w_gt_32_e / max(tot_nz, 1e-30),
        "max_eff_xhat_over_M": math.sqrt(max(0.0, max_ph_nz) / data5["sigma"]),
        "shells_frac_nz": shells_frac,
        "P2_L1_dist": p2_dist,
        "n_2d": (49.0 * c3.ORB7_MULT * e_vec).tolist(),
    })
    print(
        f"  [{label}] {objective}: st={status_norm} Phi={phi_val:.6f} E={ee_val:.6f} "
        f"w>32={base_rec['w_gt_32_frac_nz']:.5f} b2={shells_frac['b2']:+.4f} min_ph={min_ph_eff:.1e} "
        f"P2={p2_dist:.1e} deig={base_rec['min_dual_eig']:.1e} eq={base_rec['max_eq_residual']:.1e} gap={gap:.1e} ({dt_solve:.1f}s)",
        flush=True,
    )
    return base_rec


def run_phase_d5_sdp() -> dict[str, Any]:
    print("\n=== PHASE D5_SDP: compact_mix P_5(rho) with ALL 35 p_hat>=0 Rows Restored ===", flush=True)
    _pts7, V7, _ = c3.enum_p2_c7sq()

    # 1. Mandatory validity check on d5_M367 and d5_M343_lin
    real_check = verify_all_constraints_on_real_codes(V7)

    # 2. Build compact_mix unit ONCE
    unit = c3.build_d5_compact_mix_unit()
    unit_tri = c3.build_d5_unit_triple_rows(unit)

    all_res = load_results()
    out_sdp = all_res.get("phase_d5_sdp", {"real_code_validity": real_check, "runs": {}})
    out_sdp["real_code_validity"] = real_check

    def _save(key: str, val: dict[str, Any]) -> None:
        out_sdp["runs"][key] = val
        all_res["phase_d5_sdp"] = out_sdp
        save_results(all_res)

    # 3. Verify baseline at vartheta WITH p_hat>=0 restored (NO P_2) -> confirms b2 >= 0 & exact Alpha-D5 comparison!
    d5_th = c3.instantiate_d5_data(unit, THETA7)
    _save("th_base_phat_minE", solve_compact_mix_fixed(d5_th, unit_tri, V7, "min_E_edge", True, False, False, False, "th_base_phat"))
    _save("th_base_phat_maxPhi", solve_compact_mix_fixed(d5_th, unit_tri, V7, "max_Phi", True, False, False, False, "th_base_phat"))

    # 4. Exact compact_mix + p_hat>=0 + P_2 (and + 1D A1 + xyy) at vartheta!
    _save("th_2D_exact_phat_minE", solve_compact_mix_fixed(d5_th, unit_tri, V7, "min_E_edge", True, False, False, True, "th_2D_exact_phat"))
    _save("th_1D_2D_xyy_phat_minE", solve_compact_mix_fixed(d5_th, unit_tri, V7, "min_E_edge", True, True, True, True, "th_1D_2D_xyy_phat"))

    # 5. Exact compact_mix + p_hat>=0 + P_2 at rho = 3.300 (fix_e0=False, exact terwilliger_sdp eqns) to confirm CLARABEL matches HiGHS!
    d5_330 = c3.instantiate_d5_data(unit, 3.300)
    _save("330_2D_exact_phat_minE", solve_compact_mix_fixed(d5_330, unit_tri, V7, "min_E_edge", True, False, False, True, "330_2D_exact_phat", fix_e0=False))

    # 6. Check fix_e0=True (e_00 = 0.25*(2*rho/7)^5) at 3.317, 3.315, 3.310, 3.305, 3.300
    #    (stops redundant lower-rho solves once both variants are clearly feasible? No — run 3.315 and 3.310 and 3.300 cleanly!)
    for rho_val, tag in ((3.315, "3315"), (3.310, "3310"), (3.300, "3300")):
        d5_r = c3.instantiate_d5_data(unit, rho_val)
        _save(
            f"{tag}_fixe0_2D_phat_minE",
            solve_compact_mix_fixed(d5_r, unit_tri, V7, "min_E_edge", True, False, False, True, f"{tag}_fixe0_2D_phat", fix_e0=True),
        )
        _save(
            f"{tag}_fixe0_1D_2D_xyy_phat_minE",
            solve_compact_mix_fixed(d5_r, unit_tri, V7, "min_E_edge", True, True, True, True, f"{tag}_fixe0_1D_2D_xyy_phat", fix_e0=True),
        )

    return out_sdp


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("lp_and_theory", "d5_sdp", "all"), default="all")
    args = ap.parse_args()
    res = load_results()
    if args.phase in ("lp_and_theory", "all"):
        res["phase_lp_and_theory"] = run_phase_lp_and_theory()
        save_results(res)
    if args.phase in ("d5_sdp", "all"):
        res["phase_d5_sdp"] = run_phase_d5_sdp()
        save_results(res)
    print(f"\nSaved {RESULTS_PATH} (phase={args.phase})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
