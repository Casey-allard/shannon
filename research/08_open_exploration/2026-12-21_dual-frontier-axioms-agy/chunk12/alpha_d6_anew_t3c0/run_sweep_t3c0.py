#!/opt/homebrew/opt/python@3.15/bin/python3
"""Run Ruiz-10 SDP sweep with P_3 + 3pt + Exact 2-Color Slab (tc_a0..a3)
+ Exact t3_c0 (full 31D) on:
  - k = 16 (pure), k = 17 (pure)
  - 5 lowest OPEN k = 31 profiles + witness_k31 soundness check.

Saves ALL 10 required residual fields on every solve block.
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

HERE = Path(__file__).resolve().parent
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
C11 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color")
for _p in (str(HERE), str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import twocolor_slab as tc  # noqa: E402
import threelayer_c0 as t3c  # noqa: E402
import t3c0_exact as t3x  # noqa: E402
import run_k15_t3c0 as rk15  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402
import slab_p2_cuts as sp2  # noqa: E402
import k31_profiles as kp  # noqa: E402
import k31_profile_p3 as kp3  # noqa: E402


def solve_profile_t3c0(
    ctx: dict[str, Any],
    base40: dict[str, Any],
    P_b3: np.ndarray,
    V7: np.ndarray,
    V_by_sz: list[np.ndarray],
    tcmaps: dict[str, Any],
    tcseps: dict[str, Any],
    c0_A: np.ndarray,
    c0_c: np.ndarray,
    c0sep: t3x.T3C0ExactSeparator,
    c0_tag: str,
    prof: tuple[int, ...],
    a_n: np.ndarray,
    max_rounds: int = 12,
    eps_add: float = 1e-4,
    tol: float = 1e-7,
    max_iter: int = 300,
    safety_c0: float = 1e-11,
    verbose: bool = True,
) -> dict[str, Any]:
    k = ctx["k"]
    n_vars = ctx["n_vars"]
    K = ctx["K"]
    n_tot = n_vars + K + 40

    Lp, dist_p, dist_s = kp3.profile_rhs_and_dists(prof)
    q_z = -(ctx["M_n"].T @ a_n)
    obj_const = float(a_n @ ctx["c_n"])
    q_ext = np.concatenate([q_z, np.zeros(K + 40)])

    m_b0 = len(base40["b_eq_base"])
    A_eq = sparse.vstack([
        sparse.hstack([ctx["A_eq"], sparse.csc_matrix((ctx["m_eq"], 40))]),
        sparse.hstack([sparse.csc_matrix(ctx["M_n"]), sparse.csc_matrix((17, K)), sparse.csc_matrix(-P_b3)]),
        sparse.hstack([sparse.csc_matrix((m_b0, n_vars + K)), sparse.csc_matrix(base40["A_eq_base"])]),
        sparse.hstack([sparse.csc_matrix((4, n_vars + K)), sparse.csc_matrix(base40["L0"])]),
    ], format="csc")
    b_eq = np.concatenate([ctx["b_eq"], -ctx["c_n"], base40["b_eq_base"], Lp])
    m_eq = len(b_eq)

    pool_A_parts, pool_b_parts = [], []
    for nm in rk15.FAMS_BASE:
        A, b, _ = ctx["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A)
            pool_b_parts.append(b)
    pool_A = np.vstack(pool_A_parts)
    pool_b = np.concatenate(pool_b_parts)
    active_3pt = np.zeros(len(pool_b), dtype=bool)

    cut_z_rows: list[np.ndarray] = []
    cut_z_rhs: list[float] = []
    cut_z_tags: list[str] = []

    A_ub_40_base = np.vstack([
        -base40["F"], base40["R_rlt"], -base40["R_rlt"], base40["A1_40"], -np.eye(40),
    ])
    b_ub_40_base = np.concatenate([
        np.zeros(40), base40["b_rlt_hi"], -base40["b_rlt_lo"], base40["b1_40"], np.zeros(40),
    ])
    extra_40_rows: list[np.ndarray] = []
    extra_40_rhs: list[float] = []
    E2_12, E2_01, E_dx0 = base40["E2_12"], base40["E2_01"], base40["E_dx0"]
    psd_A_pad = [sparse.hstack([A, sparse.csc_matrix((A.shape[0], 40))], format="csc") for A in ctx["psd_A_parts"]]
    A_lam_pad = sparse.hstack([ctx["A_lam"], sparse.csc_matrix((K, 40))], format="csc")
    tcnames = ["tc_a0", "tc_a1", "tc_a2", "tc_a3"]

    hist = []
    best_rig = None
    for rd in range(max_rounds + 1):
        t0 = time.perf_counter()
        ub_z_list = [ctx["A_ub_base"]]
        bub_z_list = [ctx["b_ub_base"]]
        if np.any(active_3pt):
            ub_z_list.append(sparse.csc_matrix(pool_A[active_3pt]))
            bub_z_list.append(pool_b[active_3pt])
        if cut_z_rows:
            ub_z_list.append(sparse.csc_matrix(np.asarray(cut_z_rows)))
            bub_z_list.append(np.asarray(cut_z_rhs))
        A_ub_z = sparse.vstack(ub_z_list, format="csc")
        b_ub_z = np.concatenate(bub_z_list)
        m_ub_z = len(b_ub_z)

        if extra_40_rows:
            A_ub_40 = np.vstack([A_ub_40_base, np.asarray(extra_40_rows)])
            b_ub_40 = np.concatenate([b_ub_40_base, np.asarray(extra_40_rhs)])
        else:
            A_ub_40, b_ub_40 = A_ub_40_base, b_ub_40_base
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
        settings.max_iter = max_iter
        settings.iterative_refinement_enable = True
        sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
        st = str(sol.status)
        if "Infeasible" in st:
            return {"prof": list(prof), "solver_status": st, "dual_UB_proj": -1e9, "RIG_UB": -1e9, "round": rd}
        x_orig = Dx * np.asarray(sol.x, dtype=float)
        z_orig = (Dr_full * np.asarray(sol.z, dtype=float)) / c_cost

        y_nn = z_orig[m_eq:m_lin].copy()
        min_y_raw = float(y_nn.min())
        z_proj = z_orig.copy()
        n_proj_lin = int(np.sum(y_nn < 0.0))
        if n_proj_lin > 0:
            z_proj[m_eq:m_lin] = np.maximum(0.0, y_nn)
        min_eig_raw = float("inf")
        n_proj_blk = 0
        cur = m_lin
        sq2 = math.sqrt(2.0)
        for m_b in ctx["blk_sizes"]:
            ns = m_b * (m_b + 1) // 2
            Z_b = ps.pc.svec_to_sym(z_orig[cur:cur + ns], m_b)
            ev, U = np.linalg.eigh(Z_b)
            if ev[0] < min_eig_raw:
                min_eig_raw = float(ev[0])
            if ev[0] < 0.0:
                n_proj_blk += 1
                Z_p = (U * np.maximum(0.0, ev)[None, :]) @ U.T
                idx = 0
                for j in range(m_b):
                    for i in range(j + 1):
                        z_proj[cur + idx] = Z_p[i, j] * (1.0 if i == j else sq2)
                        idx += 1
            cur += ns

        stat = A_full.T @ z_proj + q_ext
        stat_z_l1 = float(np.abs(stat[:n_vars]).sum())
        stat_lam_inf = float(np.abs(stat[n_vars:n_vars + K]).max())
        stat_n40_inf = float(np.abs(stat[n_vars + K:]).max())
        err_bnd = float(k) * stat_z_l1 + stat_lam_inf + float(k * k) * stat_n40_inf
        d_val = float(b_full @ z_proj) + obj_const
        p_val = -(float(q_ext @ x_orig) - obj_const)
        rig_ub = d_val + err_bnd
        z_val = x_orig[:n_vars]
        n40 = x_orig[n_vars + K:]

        viols = pool_A @ z_val - pool_b
        rem_viols = np.where(~active_3pt, viols, -1e9)
        max_v3 = float(rem_viols.max())
        n_v3 = int(np.sum(rem_viols > eps_add))

        v12, f12, g12 = kp3.separate_dist_conv(E2_12 @ n40, V_by_sz, dist_p, eps=eps_add)
        vs0, fs0, gs0 = kp3.separate_dist_conv(E_dx0 @ n40, V_by_sz, dist_s, eps=eps_add)
        v01, f01, g01 = sp2.separate_conv_v7(E2_01 @ n40, V7, eps=eps_add)
        add40 = 0
        if f12 is not None:
            extra_40_rows.append(f12 @ E2_12); extra_40_rhs.append(g12); add40 += 1
        if fs0 is not None:
            extra_40_rows.append(fs0 @ E_dx0); extra_40_rhs.append(gs0); add40 += 1
        if f01 is not None:
            extra_40_rows.append(f01 @ E2_01); extra_40_rhs.append(g01); add40 += 1

        new_tc = 0
        max_vtc = -1e9
        for nm in tcnames:
            mp = tcmaps[nm]
            xv = mp["A"] @ z_val + mp["c"]
            v, f, g, _info = tcseps[nm].separate(xv, eps=eps_add, max_cg_iters=80, exact_rhs_safety=1e-12)
            max_vtc = max(max_vtc, float(v))
            if f is not None:
                cut_z_rows.append(f @ mp["A"])
                cut_z_rhs.append(float(g - float(f @ mp["c"])))
                cut_z_tags.append(nm)
                new_tc += 1

        t_c0 = time.perf_counter()
        vc0, fc0, gc0, ic0 = c0sep.separate(c0_A @ z_val + c0_c, eps=eps_add, max_cg_iters=80, safety=safety_c0)
        dt_c0 = time.perf_counter() - t_c0
        new_c0 = 0
        if fc0 is not None:
            cut_z_rows.append(fc0 @ c0_A)
            cut_z_rhs.append(float(gc0 - float(fc0 @ c0_c)))
            cut_z_tags.append(c0_tag)
            new_c0 = 1

        rec_r = {
            "round": rd,
            "solver_status": st,
            "primal_val": p_val,
            "dual_UB_proj": d_val,
            "stat_z_l1": stat_z_l1,
            "stat_lam_inf": stat_lam_inf,
            "stat_n40_inf": stat_n40_inf,
            "err_bnd": err_bnd,
            "RIG_UB": rig_ub,
            "minZ_raw": min_eig_raw,
            "miny_raw": min_y_raw,
            "n_proj": n_proj_lin + n_proj_blk,
            "n_3pt": int(active_3pt.sum()),
            "n_poly": len(cut_z_rhs),
            "n_40": len(extra_40_rhs),
            "max_v3": max_v3, "n_v3": n_v3,
            "max_v40": float(max(v12, vs0, v01)), "new_40": add40,
            "max_vtc": float(max_vtc), "new_tc": new_tc,
            "max_vc0": float(vc0), "new_c0": new_c0, "c0_info": ic0,
            "dt_s": time.perf_counter() - t0,
        }
        hist.append(rec_r)
        if min_eig_raw > 0.0 and min_y_raw > 0.0:
            if best_rig is None or rig_ub < best_rig["RIG_UB"]:
                best_rig = dict(rec_r)
        if verbose:
            print(
                f"    r={rd:2d} c3={rec_r['n_3pt']:3d} cp={rec_r['n_poly']:2d} c40={rec_r['n_40']:2d} "
                f"st={st:13s} dv={d_val:+.4f} RIG={rig_ub:+.4f} v3={max_v3:.1e}({n_v3:2d}) "
                f"v40={rec_r['max_v40']:.1e}({add40}) vtc={max_vtc:.1e}({new_tc}) "
                f"vc0={vc0:.1e}({new_c0},{dt_c0:.1f}s) ({rec_r['dt_s']:.1f}s)",
                flush=True,
            )
        if rd == max_rounds or (n_v3 == 0 and add40 == 0 and new_tc == 0 and new_c0 == 0):
            break
        if n_v3 > 0:
            cand = np.flatnonzero(~active_3pt & (viols > eps_add))
            if len(cand) > 400:
                cand = cand[np.argsort(-viols[cand])[:400]]
            active_3pt[cand] = True

    tcounts: dict[str, int] = {}
    for t in cut_z_tags:
        tcounts[t] = tcounts.get(t, 0) + 1
    return {
        "prof": list(prof),
        "history": hist,
        "final": hist[-1],
        "best_strict_rig": best_rig if best_rig is not None else hist[-1],
        "cut_counts": tcounts,
    }


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    res9 = json.loads((C9 / "results.json").read_text())
    res11_k31 = json.loads((C11 / "k31_profiles_2c.json").read_text())
    c11_k31_map = {r["tag"]: r["best_strict_rig"]["RIG_UB"] for r in res11_k31}

    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    V_by_sz = [V7[V7_sz == m] for m in range(11)]

    tc.compile_pricing_lib(force=False)
    t3x.compile_lib(force=False)
    meta = tc.build_c7sq_meta()
    cov_m = tc.build_packed_cover(meta, "tc_a0", use_z2_sym=True)
    u0_sym = t3x.build_u0_packed(meta, use_d4_sym=True)
    m2_sym = t3x.build_m2_flat(meta, cov_m, use_d4_sym=True)

    tcseps = {nm: tc.TwoColorSeparator(tc.build_packed_cover(meta, nm, use_z2_sym=True), meta, n_seed=60, n_threads=8)
              for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3")}
    c0sep31 = t3x.T3C0ExactSeparator(meta, mode="full", n_seed=40, n_threads=8, u0_packed=u0_sym, cov_m=cov_m, m2_flat=m2_sym)

    out: dict[str, Any] = {"tau": tau, "sizes": {}, "k31_profiles": []}

    for k in (16, 17):
        print(f"\n=== k={k} [pure]: tc_a0..a3 + EXACT t3_c0_full (31D) ===", flush=True)
        ctx = ek.build_ctx_fast(k, V7)
        tcmaps = tc.build_2color_maps(ctx["data"], ctx["lin"], ctx["phys"])
        mp_c0 = t3c.build_t3_c0_map(ctx["data"], ctx["lin"], ctx["phys"])
        rec = rk15.solve_k_with_t3c0(
            ctx, a_p, "pure_full31", tcmaps, tcseps,
            mp_c0["A"], mp_c0["c"], c0sep31, "t3_c0_full",
            max_rounds=16, eps_add=1e-4, tol=1e-7,
        )
        out["sizes"][str(k)] = rec
        (HERE / "sweep_t3c0.json").write_text(json.dumps(out, indent=2, allow_nan=False))

    # 5 lowest OPEN k=31 profiles + witness_k31 soundness check
    base31 = kp.build_axis0_lp_base(a_p, np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float), V7, k=31)
    P_b3 = kp3.build_p_b3_matrix(base31)
    ctx31 = ek.build_ctx_fast(31, V7)
    tcmaps31 = tc.build_2color_maps(ctx31["data"], ctx31["lin"], ctx31["phys"])
    mp_c0_31 = t3c.build_t3_c0_map(ctx31["data"], ctx31["lin"], ctx31["phys"])
    c9_profs = [r for r in res9["k31_profile_pruning"]["summary"] if r["tag"] in (
        "witness_k31", "open_rank1", "open_rank2", "open_rank3", "open_rank4", "open_rank5"
    )]
    for row in c9_profs:
        prof = tuple(row["prof"])
        tag = row["tag"]
        c11_rig = c11_k31_map.get(tag, float("nan"))
        print(f"\n=== k=31 profile {list(prof)} [{tag}] (C11 RIG={c11_rig:+.4f}) ===", flush=True)
        res_p = solve_profile_t3c0(
            ctx31, base31, P_b3, V7, V_by_sz, tcmaps31, tcseps,
            mp_c0_31["A"], mp_c0_31["c"], c0sep31, "t3_c0_full",
            prof, a_p, max_rounds=12, tol=1e-7, verbose=True,
        )
        br = res_p["best_strict_rig"]
        print(f"  => [{tag:12s}] C11_RIG={c11_rig:+.4f} -> C12_RIG={br['RIG_UB']:+.4f} "
              f"(dv={res_p['final']['dual_UB_proj']:+.4f}, dC11={br['RIG_UB']-c11_rig:+.4f}, "
              f"pruned={br['RIG_UB']<tau}) cuts={res_p['cut_counts']}", flush=True)
        res_p["tag"] = tag
        res_p["c11_rig_ub"] = c11_rig
        res_p["newly_pruned"] = bool(br["RIG_UB"] < tau)
        out["k31_profiles"].append(res_p)
        (HERE / "sweep_t3c0.json").write_text(json.dumps(out, indent=2, allow_nan=False))

    out["elapsed_s"] = time.perf_counter() - t0
    (HERE / "sweep_t3c0.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"\nALL SWEEP RUNS DONE in {out['elapsed_s']:.1f}s -> sweep_t3c0.json")


if __name__ == "__main__":
    main()
