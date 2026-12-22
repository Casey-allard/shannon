#!/opt/homebrew/opt/python@3.15/bin/python3
"""Push k=15 even harder with:
  Ruiz-10 B_3-symmetric P_3(C_7^3) + 3pt + Exact 2-Color 2-Layer Slab (tc_a0..a3)
  + Exact 3-Layer Forward Slab t3_a0 ({0,1,2}, 45D).

Also prints the exact k=15 optimal moment vector p(o) and slice sizes s_0..s_3
so we can diagnose the exact remaining gap to tau = +0.022992203!
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
for _p in (str(HERE), str(C9), str(C10)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import twocolor_slab as tc  # noqa: E402
import threelayer_slab as t3  # noqa: E402
import exp_2color as e2c  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402


def solve_k15_with_t3(
    ctx, a_n, label, tcmaps, tcseps, t3map, t3sep,
    max_rounds=16, eps_add=1e-4, tol=1e-7, max_iter=300,
):
    fams_use = [
        "s_ge_0", "s_le_p", "k8_u_C", "slab_u_10",
        "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1",
    ]
    pool_A_parts, pool_b_parts, pool_fam = [], [], []
    for nm in fams_use:
        A, b, _ = ctx["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A); pool_b_parts.append(b)
            pool_fam.extend([nm] * len(b))
    pool_A = np.vstack(pool_A_parts)
    pool_b = np.concatenate(pool_b_parts)
    active_mask = np.zeros(len(pool_b), dtype=bool)
    cut_A_rows, cut_b_rows, cut_tags = [], [], []
    tcnames = ["tc_a0", "tc_a1", "tc_a2", "tc_a3"]
    history = []
    best_rig = None
    last_z = None

    for rd in range(max_rounds + 1):
        pA, pb = [], []
        if np.any(active_mask):
            pA.append(pool_A[active_mask]); pb.append(pool_b[active_mask])
        if cut_A_rows:
            pA.append(np.asarray(cut_A_rows)); pb.append(np.asarray(cut_b_rows))
        ex_A = np.vstack(pA) if pA else None
        ex_b = np.concatenate(pb) if pb else None
        rec_raw, z_val = ps.solve_once(
            ctx, a_n, ex_A, ex_b,
            ruiz_iters=10, cost_scale=True, eq_enable=False, tol=tol, max_iter=max_iter,
        )
        last_z = z_val
        rec = e2c.normalize_receipt(rec_raw, stat_n40_inf=0.0)
        rec["round"] = rd; rec["mode"] = label
        rec["n_3pt_cuts"] = int(active_mask.sum())
        rec["n_poly_cuts"] = len(cut_b_rows)

        viols = pool_A @ z_val - pool_b
        rem_viols = np.where(~active_mask, viols, -1e9)
        max_v3 = float(rem_viols.max())
        n_v3 = int(np.sum(rem_viols > eps_add))

        t_tc = time.perf_counter()
        new_tc = 0; max_vtc = 0.0
        for nm in tcnames:
            mp = tcmaps[nm]
            xv = mp["A"] @ z_val + mp["c"]
            v, f, g, _info = tcseps[nm].separate(xv, eps=eps_add, max_cg_iters=80, exact_rhs_safety=1e-12)
            max_vtc = max(max_vtc, float(v))
            if f is not None:
                cut_A_rows.append(f @ mp["A"])
                cut_b_rows.append(float(g - float(f @ mp["c"])))
                cut_tags.append(nm); new_tc += 1
        dt_tc = time.perf_counter() - t_tc

        t_t3 = time.perf_counter()
        xv3 = t3map["A"] @ z_val + t3map["c"]
        v_t3, f_t3, g_t3, info_t3 = t3sep.separate(xv3, eps=eps_add, max_cg_iters=80, exact_rhs_safety=1e-12)
        new_t3 = 0
        if f_t3 is not None:
            cut_A_rows.append(f_t3 @ t3map["A"])
            cut_b_rows.append(float(g_t3 - float(f_t3 @ t3map["c"])))
            cut_tags.append("t3_a0"); new_t3 = 1
        dt_t3 = time.perf_counter() - t_t3

        rec.update({
            "max_v3": max_v3, "n_v3": n_v3,
            "max_vtc": max_vtc, "new_tc": new_tc,
            "max_vt3": float(v_t3), "new_t3": new_t3, "t3_cg": info_t3,
            "sep_tc_s": dt_tc, "sep_t3_s": dt_t3,
        })
        history.append(rec)
        if rec["minZ_raw"] > 0.0 and rec["miny_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)
        print(f"  k=15 [{label:4s}] r={rd:2d} c3={rec['n_3pt_cuts']:3d} cp={rec['n_poly_cuts']:3d} "
              f"st={rec['solver_status']:13s} pv={rec['primal_val']:+.6f} dv={rec['dual_UB_proj']:+.6f} "
              f"RIG={rec['RIG_UB']:+.6f} v3={max_v3:.1e}({n_v3:3d}) vtc={max_vtc:.1e}({new_tc}) "
              f"vt3={v_t3:.1e}({new_t3}) minZ={rec['minZ_raw']:+.1e} miny={rec['miny_raw']:+.1e} "
              f"({rec['solve_s']:.1f}+{dt_tc:.1f}+{dt_t3:.1f}s)", flush=True)
        if rd == max_rounds or (n_v3 == 0 and new_tc == 0 and new_t3 == 0):
            break
        if n_v3 > 0:
            cand = np.flatnonzero(~active_mask & (viols > eps_add))
            if len(cand) > 400:
                cand = cand[np.argsort(-viols[cand])[:400]]
            active_mask[cand] = True

    tag_counts = {}
    for t in cut_tags: tag_counts[t] = tag_counts.get(t, 0) + 1
    # Diagnose n_17 and s_0..s_3 at last_z!
    n17 = ctx["M_n"] @ last_z + ctx["c_n"]
    coords = ps.pc.s4.ORB7_3_COORDS
    mult = np.array([
        len({((s0*p[0])%7, (s1*p[1])%7, (s2*p[2])%7)
             for p in itertools.permutations((a_,b_,c_))
             for s0 in (1,-1) for s1 in (1,-1) for s2 in (1,-1)})
        for a_, b_, c_ in coords
    ], dtype=float)
    p17 = n17 / (15.0 * mult)
    s_avg = [0.0] * 4
    for oi, (a_, b_, c_) in enumerate(coords):
        pts = {((s0*p[0])%7, (s1*p[1])%7, (s2*p[2])%7)
               for p in itertools.permutations((a_,b_,c_))
               for s0 in (1,-1) for s1 in (1,-1) for s2 in (1,-1)}
        for t in range(4):
            s_avg[t] += sum(1 for (x, y, z) in pts if x == t) * p17[oi]
    return {
        "k": 15, "mode": label, "history": history, "final": history[-1],
        "best_strict_rig": best_rig, "poly_cut_counts": tag_counts,
        "diag_n17": n17.tolist(), "diag_p17": p17.tolist(), "diag_s_avg": s_avg,
    }


def main():
    t0 = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    tc.compile_pricing_lib(force=False)
    t3.compile_t3_lib(force=False)
    meta = tc.build_c7sq_meta()
    tcseps = {nm: tc.TwoColorSeparator(tc.build_packed_cover(meta, nm, use_z2_sym=True), meta, n_seed=60, n_threads=8)
              for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3")}
    t3sep = t3.ThreeLayerA0Separator(meta, n_seed=60, n_threads=8)

    ctx15 = ek.build_ctx_fast(15, V7)
    tcmaps15 = tc.build_2color_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    t3map15 = t3.build_t3_a0_map(ctx15["data"], ctx15["lin"], ctx15["phys"])

    print(f"=== k=15 PUSH: P_3 + 3pt + 2-Color Slab + 3-Layer t3_a0 (45D) (tau={tau:+.9f}) ===", flush=True)
    rec = solve_k15_with_t3(ctx15, a_p, "pure", tcmaps15, tcseps, t3map15, t3sep, max_rounds=16, eps_add=1e-4, tol=1e-7)
    br = rec["best_strict_rig"]
    print(f"\n  => k=15 [pure + t3_a0] final_dv={rec['final']['dual_UB_proj']:+.6f} "
          f"RIG={br['RIG_UB']:+.6f} cuts={rec['poly_cut_counts']}", flush=True)
    print(f"  => s_0..s_3 avg: {[round(x, 4) for x in rec['diag_s_avg']]}", flush=True)
    print(f"  => n17: {[round(x, 3) for x in rec['diag_n17']]}", flush=True)
    (HERE / "k15_push_t3.json").write_text(json.dumps(rec, indent=2, allow_nan=False))
    print(f"DONE in {time.perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
