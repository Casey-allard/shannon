#!/opt/homebrew/opt/python@3.15/bin/python3
"""Test P_3 + 3pt-physical-space + conditioned P_2(C_7^2) slab/layer cutting planes
on k in {15, 20, 26, 31} (plus k=32 soundness check) and save full dual-residual receipts.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p3_solver as ps
import exp_k14 as ek
import slab_p2_cuts as sp2


def solve_with_slab_p2(ctx, label, a_n, V7, fams_use, max_rounds=8, eps_add=1e-4, tol=1e-7):
    n_vars = ctx["n_vars"]
    V7_nz = V7[V7[:, 0] > 0.0]  # valid for lay_a0 and slab_a0 (since (0,0) is ALWAYS present!)
    maps = sp2.build_conditioned_e2d_maps(ctx["data"], ctx["lin"], ctx["phys"])

    pool_A_parts, pool_b_parts, pool_fam = [], [], []
    for nm in fams_use:
        A, b, _ = ctx["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A)
            pool_b_parts.append(b)
            pool_fam.extend([nm] * len(b))
    pool_A = np.vstack(pool_A_parts)
    pool_b = np.concatenate(pool_b_parts)
    active_mask = np.zeros(len(pool_b), dtype=bool)

    p2_A_rows: list[np.ndarray] = []
    p2_b_rows: list[float] = []
    p2_tags: list[str] = []
    history = []
    best_rig = None

    for rd in range(max_rounds + 1):
        parts_A = []
        parts_b = []
        if np.any(active_mask):
            parts_A.append(pool_A[active_mask])
            parts_b.append(pool_b[active_mask])
        if p2_A_rows:
            parts_A.append(np.asarray(p2_A_rows))
            parts_b.append(np.asarray(p2_b_rows))
        ex_A = np.vstack(parts_A) if parts_A else None
        ex_b = np.concatenate(parts_b) if parts_b else None

        rec, z_val = ps.solve_once(
            ctx, a_n, ex_A, ex_b,
            ruiz_iters=10, cost_scale=True, eq_enable=False, tol=tol, max_iter=300,
        )
        rec["round"] = rd
        rec["mode"] = label
        rec["n_p2_slab_cuts"] = len(p2_b_rows)

        # Evaluate 3pt pool violations
        viols = pool_A @ z_val - pool_b
        rem_viols = np.where(~active_mask, viols, -1e9)
        max_v3 = float(rem_viols.max())
        n_v3 = int(np.sum(rem_viols > eps_add))

        # Separate ALL 8 conditioned P_2(C_7^2) maps!
        new_p2 = 0
        max_vp2 = 0.0
        for nm, (E, c) in maps.items():
            e_val = E @ z_val + c
            V_use = V7_nz if nm in ("lay_a0", "slab_a0") else V7
            v, f, g = sp2.separate_conv_v7(e_val, V_use, eps=eps_add)
            if v > max_vp2:
                max_vp2 = v
            if f is not None:
                p2_A_rows.append(f @ E)
                p2_b_rows.append(g - float(f @ c))
                p2_tags.append(nm)
                new_p2 += 1

        rec["max_v3"] = max_v3
        rec["n_v3"] = n_v3
        rec["max_vp2"] = max_vp2
        rec["new_p2"] = new_p2
        history.append(rec)
        if rec["min_eig_raw"] > 0.0 and rec["min_y_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)

        print(f"  k={ctx['k']:2d} [{label:4s}] r={rd} c3={int(active_mask.sum()):3d} cp2={len(p2_b_rows):2d} "
              f"st={rec['status']:13s} it={rec['iters']:2d} pv={rec['primal_val']:+.6f} "
              f"dv={rec['dual_UB_proj']:+.6f} RIG={rec['RIG_UB']:+.6f} "
              f"v3={max_v3:.1e}({n_v3:3d}) vp2={max_vp2:.1e}({new_p2}) ({rec['solve_s']:.1f}s)", flush=True)

        if rd == max_rounds or (n_v3 == 0 and new_p2 == 0):
            break
        cand = np.flatnonzero(~active_mask & (viols > eps_add))
        if len(cand) > 400:
            cand = cand[np.argsort(-viols[cand])[:400]]
        active_mask[cand] = True

    p2_counts = {}
    for t in p2_tags:
        p2_counts[t] = p2_counts.get(t, 0) + 1
    f3_counts = {}
    for i in np.flatnonzero(active_mask):
        nm = pool_fam[int(i)]
        f3_counts[nm] = f3_counts.get(nm, 0) + 1

    # Return active cut matrices so k31_profile_p3 can reuse them too!
    ex_A_out = np.vstack(
        ([pool_A[active_mask]] if np.any(active_mask) else [])
        + ([np.asarray(p2_A_rows)] if p2_A_rows else [])
    )
    ex_b_out = np.concatenate(
        ([pool_b[active_mask]] if np.any(active_mask) else [])
        + ([np.asarray(p2_b_rows)] if p2_b_rows else [])
    )
    return {
        "k": int(ctx["k"]), "mode": label, "history": history, "final": history[-1],
        "best_strict_rig": best_rig, "f3_counts": f3_counts, "p2_counts": p2_counts,
    }, ex_A_out, ex_b_out


def main():
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    fams_use = ["s_ge_0", "s_le_p", "k8_u_C", "slab_u_10", "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1"]

    # First quickly verify V7_nz contains lay_a0 & slab_a0 on k=32 witness!
    lays32 = res7["exact_enumeration"]["k32"]["witness"]["layers_u64"]
    verts32 = sorted(x * 49 + i for x, m in enumerate(lays32) for i in range(49) if (m >> i) & 1)
    ctx32 = ek.build_ctx_fast(32, V7)
    maps32 = sp2.build_conditioned_e2d_maps(ctx32["data"], ctx32["lin"], ctx32["phys"])
    z32, _, _ = sp2.pt.witness_moments(verts32, ctx32["data"], ctx32["phys"])
    V7_nz = V7[V7[:, 0] > 0.0]
    for nm in ("lay_a0", "slab_a0"):
        E, c = maps32[nm]
        v, _, _ = sp2.separate_conv_v7(E @ z32 + c, V7_nz, eps=1e-12)
        print(f"V7_nz self-test {nm} (k=32 witness): viol={v:.3e}", flush=True)
        assert v <= 1e-10

    out_all = []
    for k in (15, 20, 26, 31):
        print(f"\n=== P_3 + 3pt + Conditioned P_2(C_7^2) Slab/Layer Cuts: k={k} [pure] (tau={tau:+.6f}) ===", flush=True)
        ctx = ek.build_ctx_fast(k, V7)
        rec, exA, exB = solve_with_slab_p2(ctx, "pure", a_p, V7, fams_use, max_rounds=8, eps_add=1e-4, tol=1e-7)
        print(f"  => k={k:2d} DONE: final_dv={rec['final']['dual_UB_proj']:+.6f} "
              f"RIG={rec['best_strict_rig']['RIG_UB']:+.6f} p2_cuts={rec['p2_counts']}", flush=True)
        out_all.append(rec)
        (HERE / "slab_p2_sweep.json").write_text(json.dumps(out_all, indent=2, allow_nan=False))
        # If k=15 pure dropped < tau, immediately check w3w5!
        if k == 15 and rec["best_strict_rig"]["RIG_UB"] < tau:
            rec_w, _, _ = solve_with_slab_p2(ctx, "w3w5", a_w, V7, fams_use, max_rounds=8, eps_add=1e-4, tol=1e-7)
            out_all.append(rec_w)
            (HERE / "slab_p2_sweep.json").write_text(json.dumps(out_all, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
