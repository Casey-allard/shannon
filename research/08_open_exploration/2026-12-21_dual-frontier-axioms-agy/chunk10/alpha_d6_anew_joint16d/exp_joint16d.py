#!/opt/homebrew/opt/python@3.15/bin/python3
"""Cutting-plane solver: Ruiz-10 B_3-symmetric P_3(C_7^3) + 3pt + slab-P_2 +
exact Joint 16D (q_J, e_{2d}(J)) polytope (lay_a0, slab_a0, lay_a1) [+ optional gen17].

Saves full dual-residual receipts directly to disk after every k.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
for _p in (str(HERE), str(C9)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import joint_p2 as jp  # noqa: E402
import p3_solver as ps  # noqa: E402
import exp_k14 as ek  # noqa: E402
import slab_p2_cuts as sp2  # noqa: E402

FAMS_BASE = [
    "s_ge_0", "s_le_p", "k8_u_C", "slab_u_10",
    "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1",
]


def solve_with_joint16d(
    ctx: dict[str, Any],
    label: str,
    a_n: np.ndarray,
    V7: np.ndarray,
    jmaps: dict[str, dict[str, Any]],
    seps: dict[str, jp.PolytopeSeparator],
    joint_names: list[str],
    p2_only_names: list[str] | None = None,
    fams_use: list[str] | None = None,
    max_rounds: int = 12,
    eps_add: float = 1e-4,
    max_3pt_per_round: int = 400,
    tol: float = 1e-7,
    max_iter: int = 300,
    extra_init_A: np.ndarray | None = None,
    extra_init_b: np.ndarray | None = None,
    verbose: bool = True,
) -> tuple[dict[str, Any], np.ndarray | None, np.ndarray | None]:
    """Active-set cutting-plane loop combining:
      1. 3pt physical-space families (`fams_use`)
      2. Conditioned P_2(C_7^2) `conv(V7)` cuts on `p2_only_names` (for slices without joint sep)
      3. Joint 16D `(q_J, 49*e_{2d}(J))` cuts on `joint_names` (via exact HiGHS LP separator!)
    Every round computes exact unscaled dual-residual bound:
      RIG_UB = b_full^T z_proj + obj_const + k * ||stat_z||_1 + ||stat_lam||_inf
    """
    if fams_use is None:
        fams_use = FAMS_BASE
    if p2_only_names is None:
        p2_only_names = []
    V7_nz = V7[V7[:, 0] > 0.0]

    pool_A_parts, pool_b_parts, pool_fam = [], [], []
    for nm in fams_use:
        A, b, _ = ctx["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A)
            pool_b_parts.append(b)
            pool_fam.extend([nm] * len(b))
    pool_A = np.vstack(pool_A_parts) if pool_A_parts else np.zeros((0, ctx["n_vars"]))
    pool_b = np.concatenate(pool_b_parts) if pool_b_parts else np.zeros(0)
    active_mask = np.zeros(len(pool_b), dtype=bool)

    cut_A_rows: list[np.ndarray] = []
    cut_b_rows: list[float] = []
    cut_tags: list[str] = []
    if extra_init_A is not None and extra_init_b is not None and len(extra_init_b) > 0:
        for i in range(len(extra_init_b)):
            cut_A_rows.append(extra_init_A[i].copy())
            cut_b_rows.append(float(extra_init_b[i]))
            cut_tags.append("init")

    history = []
    best_rig = None

    for rd in range(max_rounds + 1):
        parts_A, parts_b = [], []
        if np.any(active_mask):
            parts_A.append(pool_A[active_mask])
            parts_b.append(pool_b[active_mask])
        if cut_A_rows:
            parts_A.append(np.asarray(cut_A_rows, dtype=np.float64))
            parts_b.append(np.asarray(cut_b_rows, dtype=np.float64))
        ex_A = np.vstack(parts_A) if parts_A else None
        ex_b = np.concatenate(parts_b) if parts_b else None

        rec, z_val = ps.solve_once(
            ctx, a_n, ex_A, ex_b,
            ruiz_iters=10, cost_scale=True, eq_enable=False, tol=tol, max_iter=max_iter,
        )
        rec["round"] = rd
        rec["mode"] = label
        rec["n_3pt_cuts"] = int(active_mask.sum())
        rec["n_poly_cuts"] = len(cut_b_rows)

        # 3pt pool violations
        if len(pool_b) > 0:
            viols = pool_A @ z_val - pool_b
            rem_viols = np.where(~active_mask, viols, -1e9)
            max_v3 = float(rem_viols.max())
            n_v3 = int(np.sum(rem_viols > eps_add))
        else:
            viols = np.zeros(0)
            max_v3 = 0.0
            n_v3 = 0

        # Separate P_2(C_7^2) on p2_only_names
        new_p2 = 0
        max_vp2 = 0.0
        for nm in p2_only_names:
            mp = jmaps[nm]
            e_val = mp["E8"] @ z_val + mp["e8c"]
            V_use = V7_nz if nm in ("lay_a0", "slab_a0") else V7
            v, f, g = sp2.separate_conv_v7(e_val, V_use, eps=eps_add)
            if v > max_vp2:
                max_vp2 = v
            if f is not None:
                # Rigorous RHS safety check: g >= max(V_use @ f)
                g_ex = float(np.max(V_use @ f))
                if float(f @ e_val) - g_ex > eps_add:
                    cut_A_rows.append(f @ mp["E8"])
                    cut_b_rows.append(g_ex - float(f @ mp["e8c"]))
                    cut_tags.append(f"p2_{nm}")
                    new_p2 += 1

        # Separate Joint 16D (or 17D) on joint_names!
        new_j = 0
        max_vj = 0.0
        t_sep = time.perf_counter()
        j_viols = {}
        for nm in joint_names:
            mp = jmaps[nm]
            x_val = mp["A"] @ z_val + mp["c"]
            sep = seps[mp["poly"]]
            v, f, g = sep.separate(x_val, eps=eps_add)
            j_viols[nm] = float(v)
            if v > max_vj:
                max_vj = v
            if f is not None:
                cut_A_rows.append(f @ mp["A"])
                cut_b_rows.append(g - float(f @ mp["c"]))
                cut_tags.append(f"j_{nm}")
                new_j += 1
        dt_sep = time.perf_counter() - t_sep

        rec["max_v3"] = max_v3
        rec["n_v3"] = n_v3
        rec["max_vp2"] = max_vp2
        rec["new_p2"] = new_p2
        rec["max_vj"] = max_vj
        rec["new_j"] = new_j
        rec["j_viols"] = j_viols
        rec["sep_s"] = dt_sep
        history.append(rec)

        if rec["min_eig_raw"] > 0.0 and rec["min_y_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)

        if verbose:
            print(f"  k={ctx['k']:2d} [{label:4s}] r={rd:2d} c3={rec['n_3pt_cuts']:3d} cp={rec['n_poly_cuts']:3d} "
                  f"st={rec['status']:13s} it={rec['iters']:2d} pv={rec['primal_val']:+.6f} "
                  f"dv={rec['dual_UB_proj']:+.6f} RIG={rec['RIG_UB']:+.6f} "
                  f"v3={max_v3:.1e}({n_v3:3d}) vp2={max_vp2:.1e}({new_p2}) vj={max_vj:.1e}({new_j}) "
                  f"minZ={rec['min_eig_raw']:+.1e} miny={rec['min_y_raw']:+.1e} ({rec['solve_s']:.1f}+{dt_sep:.1f}s)",
                  flush=True)

        if rd == max_rounds or (n_v3 == 0 and new_p2 == 0 and new_j == 0):
            break
        if n_v3 > 0:
            cand = np.flatnonzero(~active_mask & (viols > eps_add))
            if len(cand) > max_3pt_per_round:
                cand = cand[np.argsort(-viols[cand])[:max_3pt_per_round]]
            active_mask[cand] = True

    tag_counts: dict[str, int] = {}
    for t in cut_tags:
        tag_counts[t] = tag_counts.get(t, 0) + 1
    f3_counts: dict[str, int] = {}
    for i in np.flatnonzero(active_mask):
        nm = pool_fam[int(i)]
        f3_counts[nm] = f3_counts.get(nm, 0) + 1

    ex_A_out = None
    ex_b_out = None
    pA, pb = [], []
    if np.any(active_mask):
        pA.append(pool_A[active_mask]); pb.append(pool_b[active_mask])
    if cut_A_rows:
        pA.append(np.asarray(cut_A_rows)); pb.append(np.asarray(cut_b_rows))
    if pA:
        ex_A_out = np.vstack(pA); ex_b_out = np.concatenate(pb)

    return {
        "k": int(ctx["k"]),
        "mode": label,
        "joint_names": joint_names,
        "p2_only_names": p2_only_names,
        "history": history,
        "final": history[-1],
        "best_strict_rig": best_rig,
        "f3_counts": f3_counts,
        "poly_cut_counts": tag_counts,
    }, ex_A_out, ex_b_out


def main():
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    poly = jp.enumerate_joint_has0_and_non0(verify_no_sym=False)
    seps = {
        "has0": jp.PolytopeSeparator(poly["V14_has0"]),
        "non0": jp.PolytopeSeparator(poly["V14_non0"]),
    }

    # Quick high-signal probe on k = 15 FIRST: compare:
    #  (A) joint16d on lay_a0 + slab_a0 (+ standard slab_p2 on the other 6)
    #  (B) joint16d on lay_a0 + slab_a0 + lay_a1 (+ standard slab_p2 on the other 5)
    print(f"=== PROBE k=15 [pure] (tau={tau:+.9f}, Chunk 9 best RIG=+0.132785) ===", flush=True)
    ctx15 = ek.build_ctx_fast(15, V7)
    jmaps15 = jp.build_joint_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])

    rec15_a, _, _ = solve_with_joint16d(
        ctx15, "pure", a_p, V7, jmaps15, seps,
        joint_names=["lay_a0", "slab_a0"],
        p2_only_names=["lay_a1", "lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3"],
        max_rounds=12, eps_add=1e-4, tol=1e-7,
    )
    print(f"  => k=15 (lay_a0+slab_a0) RIG={rec15_a['best_strict_rig']['RIG_UB']:+.6f} "
          f"cuts={rec15_a['poly_cut_counts']}", flush=True)

    rec15_b, _, _ = solve_with_joint16d(
        ctx15, "pure", a_p, V7, jmaps15, seps,
        joint_names=["lay_a0", "slab_a0", "lay_a1"],
        p2_only_names=["lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3"],
        max_rounds=12, eps_add=1e-4, tol=1e-7,
    )
    print(f"  => k=15 (lay_a0+slab_a0+lay_a1) RIG={rec15_b['best_strict_rig']['RIG_UB']:+.6f} "
          f"cuts={rec15_b['poly_cut_counts']}", flush=True)

    out = {"k15_has0_only": rec15_a, "k15_has0_plus_lay_a1": rec15_b}
    (HERE / "probe_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
