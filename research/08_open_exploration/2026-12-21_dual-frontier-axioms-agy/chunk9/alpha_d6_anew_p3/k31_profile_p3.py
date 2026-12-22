#!/opt/homebrew/opt/python@3.15/bin/python3
"""Test P_3(C_7^3) + 3pt-physical-space strengthening of Chunk 8's 173/232
remaining OPEN k = 31 layer profiles!

Couples the exact Z_2 x D_4 40-orbit profile polytope (from Chunk 8 k31_profiles.py:
exact L0=(s2,a1,a2,a3), R_rlt, F40>=0, A1_40, plus LP-separated E2_12/E2_01/E_dx0
P_2(C_7^2) facets with exact pair-sum & single-layer size distributions!) directly
to the B_3-symmetric P_3 + 3pt SDP via:
    M_n @ z_B3 + c_n == P_B3 @ n_40.

Using LP-separated facets for the Z_2 x D_4 profile constraints adds ONLY 40 linear
variables (ZERO extra simplex blocks!) so every profile solves fast with a 100%
rigorous dual-residual upper bound:
    RIG_UB = b_full^T z_proj + obj_const + k * ||stat_z||_1 + ||stat_lam||_inf + ||stat_n40||_1 * k^2!
(Note: every n_40[i] satisfies 0 <= n_40[i] <= k^2; even tighter: sum_i n_40[i] = k^2,
so sum_i |stat_n40[i]| * n_40[i] <= k^2 * ||stat_n40||_inf!)
"""
from __future__ import annotations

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
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(C8))

import p3_solver as ps  # noqa: E402
import k31_profiles as kp  # noqa: E402
import exp_k14 as ek  # noqa: E402


def build_p_b3_matrix(base40: dict[str, Any]) -> np.ndarray:
    b3_map = {tuple(c): i for i, c in enumerate(ps.pc.s4.ORB7_3_COORDS)}
    P = np.zeros((17, 40), dtype=np.float64)
    for i, (dx, dy, dz) in enumerate(base40["orbs40"]):
        t = tuple(sorted((dx, dy, dz)))
        if t in b3_map:
            P[b3_map[t], i] = 1.0
    return P


def profile_rhs_and_dists(p: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    Lp = np.array([
        sum(x * x for x in p),
        sum(p[j] * p[(j + 1) % 7] for j in range(7)),
        sum(p[j] * p[(j + 2) % 7] for j in range(7)),
        sum(p[j] * p[(j + 3) % 7] for j in range(7)),
    ], dtype=np.float64)
    dist_p = np.zeros(11, dtype=np.float64)
    dist_s = np.zeros(11, dtype=np.float64)
    for j in range(7):
        dist_p[p[j] + p[(j + 1) % 7]] += 1.0 / 7.0
        dist_s[p[j]] += 1.0 / 7.0
    return Lp, dist_p, dist_s


def build_profile_p2_matrices(V7: np.ndarray, V7_sz: np.ndarray, dist_p: np.ndarray, dist_s: np.ndarray):
    """Return subset matrices of V7 matching the exact size distributions dist_p, dist_s."""
    # For a single point e_12 to lie in sum_m dist_p[m] * conv(V7_m), we can separate
    # directly with a tiny LP: max f^T e_12 - sum_m dist_p[m] * g_m  s.t. V7_m @ f <= g_m, |f|<=1!
    V_by_sz = [V7[V7_sz == m] for m in range(11)]
    return V_by_sz


def separate_dist_conv(e: np.ndarray, V_by_sz: list[np.ndarray], dist: np.ndarray, eps: float = 1e-4):
    """Separate e in R^8 from sum_{m: dist[m]>0} dist[m] * conv(V_by_sz[m])."""
    active_m = [m for m in range(11) if dist[m] > 1e-12]
    # Variables: f (8), g_idx (len(active_m))
    ng = len(active_m)
    c_obj = np.concatenate([-e, [dist[m] for m in active_m]])
    rows = []
    for gi, m in enumerate(active_m):
        Vm = V_by_sz[m]
        if len(Vm) == 0:
            return 1e9, None, 0.0
        G = np.zeros((len(Vm), ng))
        G[:, gi] = -1.0
        rows.append(np.hstack([Vm, G]))
    A_ub = np.vstack(rows)
    b_ub = np.zeros(len(A_ub))
    bounds = [(-1.0, 1.0)] * 8 + [(-10.0, 10.0)] * ng
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return 0.0, None, 0.0
    viol = float(-res.fun)
    if viol <= eps:
        return viol, None, 0.0
    f = res.x[:8].copy()
    g = float(sum(dist[m] * res.x[8 + gi] for gi, m in enumerate(active_m)))
    return viol, f, g


def solve_profile_p3(
    ctx: dict[str, Any],
    base40: dict[str, Any],
    P_b3: np.ndarray,
    V7: np.ndarray,
    V_by_sz: list[np.ndarray],
    prof: tuple[int, ...],
    a_n: np.ndarray,
    global_3pt_A: np.ndarray | None = None,
    global_3pt_b: np.ndarray | None = None,
    max_rounds: int = 4,
    tol: float = 1e-7,
) -> dict[str, Any]:
    """Solve B_3 P_3 + 3pt SDP coupled to exact Z_2 x D_4 profile constraints."""
    k = ctx["k"]
    n_vars = ctx["n_vars"]
    K = ctx["K"]
    n_tot = n_vars + K + 40

    Lp, dist_p, dist_s = profile_rhs_and_dists(prof)
    q_z = -(ctx["M_n"].T @ a_n)
    obj_const = float(a_n @ ctx["c_n"])
    q_ext = np.concatenate([q_z, np.zeros(K + 40)])

    # Equalities:
    #   ctx["A_eq"] on (z, lam)  [m_eq0 rows]
    #   M_n @ z - P_b3 @ n_40 = -c_n  [17 rows]
    #   base40["A_eq_base"] @ n_40 = base40["b_eq_base"]
    #   base40["L0"] @ n_40 = Lp  [4 rows]
    m_b0 = len(base40["b_eq_base"])
    A_eq = sparse.vstack([
        sparse.hstack([ctx["A_eq"], sparse.csc_matrix((ctx["m_eq"], 40))]),
        sparse.hstack([sparse.csc_matrix(ctx["M_n"]), sparse.csc_matrix((17, K)), sparse.csc_matrix(-P_b3)]),
        sparse.hstack([sparse.csc_matrix((m_b0, n_vars + K)), sparse.csc_matrix(base40["A_eq_base"])]),
        sparse.hstack([sparse.csc_matrix((4, n_vars + K)), sparse.csc_matrix(base40["L0"])]),
    ], format="csc")
    b_eq = np.concatenate([ctx["b_eq"], -ctx["c_n"], base40["b_eq_base"], Lp])
    m_eq = len(b_eq)

    # Base inequalities:
    #   ctx["A_ub_base"] + global_3pt on z
    #   lam >= 0
    #   n_40 >= 0
    #   F40 >= 0, R_rlt <= hi, R_rlt >= lo, A1_40 <= b1_40
    ub_z_list = [ctx["A_ub_base"]]
    bub_z_list = [ctx["b_ub_base"]]
    if global_3pt_A is not None and len(global_3pt_b) > 0:
        ub_z_list.append(sparse.csc_matrix(global_3pt_A))
        bub_z_list.append(global_3pt_b)
    A_ub_z = sparse.vstack(ub_z_list, format="csc")
    b_ub_z = np.concatenate(bub_z_list)
    m_ub_z = len(b_ub_z)

    A_ub_40_base = np.vstack([
        -base40["F"],
        base40["R_rlt"],
        -base40["R_rlt"],
        base40["A1_40"],
        -np.eye(40),
    ])
    b_ub_40_base = np.concatenate([
        np.zeros(40),
        base40["b_rlt_hi"],
        -base40["b_rlt_lo"],
        base40["b1_40"],
        np.zeros(40),
    ])

    extra_40_rows: list[np.ndarray] = []
    extra_40_rhs: list[float] = []
    E2_12 = base40["E2_12"]
    E2_01 = base40["E2_01"]
    E_dx0 = base40["E_dx0"]
    dist_all = np.ones(11)

    psd_A_pad = [sparse.hstack([A, sparse.csc_matrix((A.shape[0], 40))], format="csc") for A in ctx["psd_A_parts"]]
    A_lam_pad = sparse.hstack([ctx["A_lam"], sparse.csc_matrix((K, 40))], format="csc")

    hist = []
    for rd in range(max_rounds + 1):
        t0 = time.perf_counter()
        if extra_40_rows:
            A_ub_40 = np.vstack([A_ub_40_base, np.asarray(extra_40_rows)])
            b_ub_40 = np.concatenate([b_ub_40_base, np.asarray(extra_40_rhs)])
        else:
            A_ub_40 = A_ub_40_base
            b_ub_40 = b_ub_40_base
        m_ub_40 = len(b_ub_40)

        A_parts = [
            A_eq,
            sparse.hstack([A_ub_z, sparse.csc_matrix((m_ub_z, K + 40))], format="csc"),
            A_lam_pad,
            sparse.hstack([sparse.csc_matrix((m_ub_40, n_vars + K)), sparse.csc_matrix(A_ub_40)], format="csc"),
        ] + psd_A_pad
        b_parts = [b_eq, b_ub_z, np.zeros(K), b_ub_40] + ctx["psd_b_parts"]
        m_lin = m_eq + m_ub_z + K + m_ub_40
        cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub_z + K + m_ub_40)] + ctx["psd_cones"]
        A_full = sparse.vstack(A_parts, format="csc")
        b_full = np.concatenate(b_parts)

        q_s, A_s, b_s, Dx, Dr_full, c_cost = ps.ruiz_scale_sym(
            q_ext, A_full, b_full, m_lin, ctx["blk_sizes"], n_iters=10, cost_scale=True
        )
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = tol
        settings.tol_gap_rel = tol
        settings.tol_feas = tol
        settings.equilibrate_enable = False
        settings.max_iter = 300
        settings.iterative_refinement_enable = True
        sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
        st = str(sol.status)
        if "Infeasible" in st:
            return {"prof": list(prof), "status": st, "dual_UB": -1e9, "RIG_UB": -1e9, "round": rd}
        x_orig = Dx * np.asarray(sol.x, dtype=float)
        z_orig = (Dr_full * np.asarray(sol.z, dtype=float)) / c_cost

        # Project dual into K*
        y_nn = z_orig[m_eq:m_lin].copy()
        min_y_raw = float(y_nn.min())
        z_proj = z_orig.copy()
        if min_y_raw < 0.0:
            z_proj[m_eq:m_lin] = np.maximum(0.0, y_nn)
        min_eig_raw = float("inf")
        cur = m_lin
        sq2 = math.sqrt(2.0)
        for m_b in ctx["blk_sizes"]:
            ns = m_b * (m_b + 1) // 2
            Z_b = ps.pc.svec_to_sym(z_orig[cur:cur + ns], m_b)
            ev, U = np.linalg.eigh(Z_b)
            if ev[0] < min_eig_raw:
                min_eig_raw = float(ev[0])
            if ev[0] < 0.0:
                Z_p = (U * np.maximum(0.0, ev)[None, :]) @ U.T
                idx = 0
                for j in range(m_b):
                    for i in range(j + 1):
                        z_proj[cur + idx] = Z_p[i, j] * (1.0 if i == j else sq2)
                        idx += 1
            cur += ns

        stat = A_full.T @ z_proj + q_ext
        err_bnd = (
            float(k) * float(np.abs(stat[:n_vars]).sum())
            + float(np.abs(stat[n_vars:n_vars + K]).max())
            + float(k * k) * float(np.abs(stat[n_vars + K:]).max())
        )
        d_val = float(b_full @ z_proj) + obj_const
        p_val = -(float(q_ext @ x_orig) - obj_const)
        rig_ub = d_val + err_bnd
        n40 = x_orig[n_vars + K:]

        # Separate E2_12 (dist_p), E_dx0 (dist_s), and E2_01 (conv(V7))!
        v12, f12, g12 = separate_dist_conv(E2_12 @ n40, V_by_sz, dist_p, eps=1e-4)
        vs0, fs0, gs0 = separate_dist_conv(E_dx0 @ n40, V_by_sz, dist_s, eps=1e-4)
        import slab_p2_cuts as sp2
        v01, f01, g01 = sp2.separate_conv_v7(E2_01 @ n40, V7, eps=1e-4)

        added = 0
        if f12 is not None:
            extra_40_rows.append(f12 @ E2_12); extra_40_rhs.append(g12); added += 1
        if fs0 is not None:
            extra_40_rows.append(fs0 @ E_dx0); extra_40_rhs.append(gs0); added += 1
        if f01 is not None:
            extra_40_rows.append(f01 @ E2_01); extra_40_rhs.append(g01); added += 1

        hist.append({
            "round": rd, "status": st, "pv": p_val, "dv": d_val, "RIG_UB": rig_ub,
            "err_bnd": err_bnd, "minZ": min_eig_raw, "miny": min_y_raw,
            "v12": v12, "vs0": vs0, "v01": v01, "added": added, "s": time.perf_counter() - t0,
        })
        if rd == max_rounds or added == 0:
            break
    return {
        "prof": list(prof),
        "history": hist,
        "final": hist[-1],
        "n_p2_cuts": len(extra_40_rows),
    }


def main():
    res7 = json.loads((ps.C7 / "results.json").read_text())
    res8 = json.loads((C8 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    V_by_sz = [V7[V7_sz == m] for m in range(11)]

    # Self-test on k=31 witness profile first? Actually check k=31 [3,7,3,5,5,3,5] (max pure = -0.022205)!
    base31 = kp.build_axis0_lp_base(a_p, a_w, V7, k=31)
    P_b3 = build_p_b3_matrix(base31)
    ctx31 = ek.build_ctx_fast(31, V7)

    # First solve global k=31 active-set cuts to reuse on every profile!
    fams_use = ["s_ge_0", "s_le_p", "k8_u_C", "slab_u_10"]
    g_out = ps.solve_active_set(ctx31, "pure", a_p, fams_use, max_rounds=4, eps_add=1e-4, tol=1e-7, verbose=True)
    # Reconstruct exact active cut rows from g_out? Simpler: collect from a helper loop returning (ex_A, ex_b).
    # First rank all 173 OPEN k=31 profiles by their Chunk 8 d=3 LP UB!
    proved_set = {tuple(p["q"]) for p in res8["k31_partial_exact_enumeration"]["proved_profiles"]}
    profs31 = kp.get_d7_profiles(31)
    open_profs = [p for p in profs31 if p not in proved_set]
    print(f"Total D_7 k=31 profiles: {len(profs31)}, proved: {len(proved_set)}, OPEN: {len(open_profs)}")

    # Compute Chunk 8 LP UB for all 173 open profiles to pick the lowest ones!
    K = len(V7)
    S_sz = np.zeros((11, K))
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base31["b_eq_base"])
    A_eq_c = np.vstack([
        np.hstack([base31["A_eq_base"], np.zeros((m_b, 3 * K))]),
        np.hstack([base31["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
        np.hstack([base31["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
        np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
        np.hstack([base31["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
        np.hstack([base31["L0"], np.zeros((4, 3 * K))]),
        np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
        np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
    ])
    A_ub_c = np.vstack([
        np.hstack([-base31["F"], np.zeros((40, 3 * K))]),
        np.hstack([base31["R_rlt"], np.zeros((len(base31["R_rlt"]), 3 * K))]),
        np.hstack([-base31["R_rlt"], np.zeros((len(base31["R_rlt"]), 3 * K))]),
        np.hstack([base31["A1_40"], np.zeros((len(base31["A1_40"]), 3 * K))]),
    ])
    b_ub_c = np.concatenate([np.zeros(40), base31["b_rlt_hi"], -base31["b_rlt_lo"], base31["b1_40"]])
    cp_obj = np.zeros(40 + 3 * K); cp_obj[:40] = -base31["ap40"]

    ranked = []
    for p in open_profs:
        Lp, dp, ds = profile_rhs_and_dists(p)
        b_eq_p = np.concatenate([base31["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dp, ds])
        r = linprog(cp_obj, A_ub=A_ub_c, b_ub=b_ub_c, A_eq=A_eq_c, b_eq=b_eq_p, bounds=(0, None), method="highs")
        ranked.append((float(-r.fun) if r.success else -1e9, p))
    ranked.sort()
    print("Lowest 15 OPEN k=31 profiles by Chunk 8 d=3 LP:")
    for lp_ub, p in ranked[:15]:
        print(f"  {list(p)}: LP_ub = {lp_ub:+.6f}")

    # Test our coupled P_3 + 3pt + Z_2xD_4 profile SDP on the lowest 10 OPEN profiles!
    # Also include k=31 witness profile (3,7,3,5,5,3,5) as soundness sanity check!
    # Note: gather ALL violated s_ge_0 + k8_u_C from g_out? Better: run a tiny helper on k=31 to get active cuts.
    test_profs = [((3, 7, 3, 5, 5, 3, 5), "witness_check")] + [(p, f"lp={u:+.4f}") for u, p in ranked[:10]]
    out_rows = []
    for p, tag in test_profs:
        res_p = solve_profile_p3(ctx31, base31, P_b3, V7, V_by_sz, p, a_p, max_rounds=4, tol=1e-7)
        fin = res_p["final"]
        print(f"  prof {list(p)} [{tag:13s}]: st={fin['status']:14s} dv={fin['dv']:+.6f} RIG={fin['RIG_UB']:+.6f} "
              f"cuts={res_p['n_p2_cuts']} minZ={fin['minZ']:+.1e} miny={fin['miny']:+.1e} ({sum(h['s'] for h in res_p['history']):.1f}s)", flush=True)
        res_p["tag"] = tag
        out_rows.append(res_p)

    (HERE / "k31_profile_p3_results.json").write_text(json.dumps(out_rows, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
