#!/opt/homebrew/opt/python@3.15/bin/python3
"""Run k=15 Ruiz-10 SDP with P_3 + 3pt + Exact 2-Color Slab (tc_a0..a3)
+ Exact t3_c0 (24D dx2 and full 31D) + optional Exact 45D t3_a0.

Saves full residual receipts (all 10 required fields) and n_17 / s_0..s_3 diagnostics.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
C11 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color")
for _p in (str(HERE), str(C11), str(C10), str(C9)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import twocolor_slab as tc  # noqa: E402
import threelayer_slab as t3  # noqa: E402
import threelayer_c0 as t3c  # noqa: E402
import t3c0_exact as t3x  # noqa: E402
import exp_2color as e2c  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402


FAMS_BASE = [
    "s_ge_0", "s_le_p", "k8_u_C", "slab_u_10",
    "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1",
]


def diag_n17_s(ctx: dict[str, Any], z_val: np.ndarray) -> tuple[list[float], list[float], list[float]]:
    k = float(ctx["k"])
    n17 = ctx["M_n"] @ z_val + ctx["c_n"]
    coords = ps.pc.s4.ORB7_3_COORDS
    mult = np.array([
        len({((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7)
             for p in itertools.permutations((a_, b_, c_))
             for s0 in (1, -1) for s1 in (1, -1) for s2 in (1, -1)})
        for a_, b_, c_ in coords
    ], dtype=float)
    p17 = n17 / (k * mult)
    s_avg = [0.0] * 4
    for oi, (a_, b_, c_) in enumerate(coords):
        pts = {((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7)
               for p in itertools.permutations((a_, b_, c_))
               for s0 in (1, -1) for s1 in (1, -1) for s2 in (1, -1)}
        for t in range(4):
            s_avg[t] += sum(1 for (x, _y, _z) in pts if x == t) * p17[oi]
    return n17.tolist(), p17.tolist(), s_avg


def solve_k_with_t3c0(
    ctx: dict[str, Any],
    a_n: np.ndarray,
    label: str,
    tcmaps: dict[str, Any],
    tcseps: dict[str, Any],
    c0_A: np.ndarray,
    c0_c: np.ndarray,
    c0sep: t3x.T3C0ExactSeparator,
    c0_tag: str,
    t3map: dict[str, Any] | None = None,
    t3sep: Any | None = None,
    max_rounds: int = 20,
    eps_add: float = 1e-4,
    tol: float = 1e-7,
    max_iter: int = 300,
    safety_c0: float = 1e-11,
) -> dict[str, Any]:
    k = ctx["k"]
    pool_A_parts, pool_b_parts = [], []
    for nm in FAMS_BASE:
        A, b, _ = ctx["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A)
            pool_b_parts.append(b)
    pool_A = np.vstack(pool_A_parts)
    pool_b = np.concatenate(pool_b_parts)
    active_mask = np.zeros(len(pool_b), dtype=bool)
    cut_A_rows: list[np.ndarray] = []
    cut_b_rows: list[float] = []
    cut_tags: list[str] = []
    tcnames = ["tc_a0", "tc_a1", "tc_a2", "tc_a3"]
    history = []
    best_rig = None
    last_z = None

    for rd in range(max_rounds + 1):
        pA, pb = [], []
        if np.any(active_mask):
            pA.append(pool_A[active_mask])
            pb.append(pool_b[active_mask])
        if cut_A_rows:
            pA.append(np.asarray(cut_A_rows, dtype=np.float64))
            pb.append(np.asarray(cut_b_rows, dtype=np.float64))
        ex_A = np.vstack(pA) if pA else None
        ex_b = np.concatenate(pb) if pb else None
        rec_raw, z_val = ps.solve_once(
            ctx, a_n, ex_A, ex_b,
            ruiz_iters=10, cost_scale=True, eq_enable=False, tol=tol, max_iter=max_iter,
        )
        last_z = z_val
        rec = e2c.normalize_receipt(rec_raw, stat_n40_inf=0.0)
        rec["round"] = rd
        rec["mode"] = label
        rec["n_3pt_cuts"] = int(active_mask.sum())
        rec["n_poly_cuts"] = len(cut_b_rows)

        viols = pool_A @ z_val - pool_b
        rem_viols = np.where(~active_mask, viols, -1e9)
        max_v3 = float(rem_viols.max())
        n_v3 = int(np.sum(rem_viols > eps_add))

        t_tc = time.perf_counter()
        new_tc = 0
        max_vtc = -1e9
        for nm in tcnames:
            mp = tcmaps[nm]
            xv = mp["A"] @ z_val + mp["c"]
            v, f, g, _info = tcseps[nm].separate(xv, eps=eps_add, max_cg_iters=80, exact_rhs_safety=1e-12)
            max_vtc = max(max_vtc, float(v))
            if f is not None:
                cut_A_rows.append(f @ mp["A"])
                cut_b_rows.append(float(g - float(f @ mp["c"])))
                cut_tags.append(nm)
                new_tc += 1
        dt_tc = time.perf_counter() - t_tc

        new_t3 = 0
        max_vt3 = 0.0
        dt_t3 = 0.0
        if t3map is not None and t3sep is not None:
            t_t3 = time.perf_counter()
            v3_, f3_, g3_, _i3 = t3sep.separate(t3map["A"] @ z_val + t3map["c"], eps=eps_add, max_cg_iters=80, exact_rhs_safety=1e-12)
            dt_t3 = time.perf_counter() - t_t3
            max_vt3 = float(v3_)
            if f3_ is not None:
                cut_A_rows.append(f3_ @ t3map["A"])
                cut_b_rows.append(float(g3_ - float(f3_ @ t3map["c"])))
                cut_tags.append("t3_a0")
                new_t3 = 1

        t_c0 = time.perf_counter()
        xc0 = c0_A @ z_val + c0_c
        vc0, fc0, gc0, ic0 = c0sep.separate(xc0, eps=eps_add, max_cg_iters=80, safety=safety_c0)
        dt_c0 = time.perf_counter() - t_c0
        new_c0 = 0
        if fc0 is not None:
            cut_A_rows.append(fc0 @ c0_A)
            cut_b_rows.append(float(gc0 - float(fc0 @ c0_c)))
            cut_tags.append(c0_tag)
            new_c0 = 1

        rec.update({
            "max_v3": max_v3, "n_v3": n_v3,
            "max_vtc": float(max_vtc), "new_tc": new_tc,
            "max_vt3": float(max_vt3), "new_t3": new_t3,
            "max_vc0": float(vc0), "new_c0": new_c0, "c0_info": ic0,
            "sep_tc_s": dt_tc, "sep_t3_s": dt_t3, "sep_c0_s": dt_c0,
        })
        history.append(rec)
        if rec["minZ_raw"] > 0.0 and rec["miny_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)

        print(
            f"  k={k} [{label}] r={rd:2d} c3={rec['n_3pt_cuts']:4d} cp={rec['n_poly_cuts']:2d} "
            f"st={rec['solver_status']:13s} dv={rec['dual_UB_proj']:+.6f} RIG={rec['RIG_UB']:+.6f} "
            f"v3={max_v3:.1e}({n_v3:3d}) vtc={max_vtc:.1e}({new_tc}) vt3={max_vt3:.1e}({new_t3}) "
            f"vc0={vc0:.1e}({new_c0},{dt_c0:.1f}s,{ic0['wins']}) "
            f"minZ={rec['minZ_raw']:+.1e} miny={rec['miny_raw']:+.1e} ({rec['solve_s']:.1f}s)",
            flush=True,
        )
        if rd == max_rounds or (n_v3 == 0 and new_tc == 0 and new_t3 == 0 and new_c0 == 0):
            break
        if n_v3 > 0:
            cand = np.flatnonzero(~active_mask & (viols > eps_add))
            if len(cand) > 400:
                cand = cand[np.argsort(-viols[cand])[:400]]
            active_mask[cand] = True

    tag_counts: dict[str, int] = {}
    for t in cut_tags:
        tag_counts[t] = tag_counts.get(t, 0) + 1
    n17, p17, s_avg = diag_n17_s(ctx, last_z)
    return {
        "k": k, "mode": label, "c0_tag": c0_tag,
        "history": history, "final": history[-1],
        "best_strict_rig": best_rig,
        "poly_cut_counts": tag_counts,
        "diag_n17": n17, "diag_p17": p17, "diag_s_avg": s_avg,
    }


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((t3x.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    tc.compile_pricing_lib(force=False)
    t3.compile_t3_lib(force=False)
    t3x.compile_lib(force=False)
    meta = tc.build_c7sq_meta()
    cov_m = tc.build_packed_cover(meta, "tc_a0", use_z2_sym=True)
    u0_sym = t3x.build_u0_packed(meta, use_d4_sym=True)
    m2_sym = t3x.build_m2_flat(meta, cov_m, use_d4_sym=True)

    tcseps = {nm: tc.TwoColorSeparator(tc.build_packed_cover(meta, nm, use_z2_sym=True), meta, n_seed=60, n_threads=8)
              for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3")}
    t3sep = t3.ThreeLayerA0Separator(meta, n_seed=60, n_threads=8)
    c0sep24 = t3x.T3C0ExactSeparator(meta, mode="dx2", n_seed=40, n_threads=8, u0_packed=u0_sym, cov_m=cov_m, m2_flat=m2_sym)
    c0sep31 = t3x.T3C0ExactSeparator(meta, mode="full", n_seed=40, n_threads=8, u0_packed=u0_sym, cov_m=cov_m, m2_flat=m2_sym)

    ctx15 = ek.build_ctx_fast(15, V7)
    tcmaps15 = tc.build_2color_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    t3map15 = t3.build_t3_a0_map(ctx15["data"], ctx15["lin"], ctx15["phys"])
    mp_c0_15 = t3c.build_t3_c0_map(ctx15["data"], ctx15["lin"], ctx15["phys"])

    out: dict[str, Any] = {"tau": tau, "runs": {}}
    print(f"=== k=15 EXPERIMENT 1: tc_a0..a3 + EXACT t3_c0_dx2 (24D) (tau={tau:+.9f}) ===", flush=True)
    r24 = solve_k_with_t3c0(
        ctx15, a_p, "pure_dx2", tcmaps15, tcseps,
        mp_c0_15["A"][:24], mp_c0_15["c"][:24], c0sep24, "t3_c0_dx2",
        max_rounds=20, eps_add=1e-4, tol=1e-7,
    )
    out["runs"]["k15_pure_dx2"] = r24
    (HERE / "k15_t3c0.json").write_text(json.dumps(out, indent=2, allow_nan=False))

    print(f"\n=== k=15 EXPERIMENT 2: tc_a0..a3 + t3_a0 (45D) + EXACT t3_c0_full (31D) ===", flush=True)
    r31 = solve_k_with_t3c0(
        ctx15, a_p, "pure_full31_t3a0", tcmaps15, tcseps,
        mp_c0_15["A"], mp_c0_15["c"], c0sep31, "t3_c0_full",
        t3map=t3map15, t3sep=t3sep,
        max_rounds=20, eps_add=1e-4, tol=1e-7,
    )
    out["runs"]["k15_pure_full31_t3a0"] = r31
    (HERE / "k15_t3c0.json").write_text(json.dumps(out, indent=2, allow_nan=False))

    print(f"\n=== k=15 EXPERIMENT 3: w3w5 tc_a0..a3 + t3_a0 (45D) + EXACT t3_c0_full (31D) ===", flush=True)
    rw = solve_k_with_t3c0(
        ctx15, a_w, "w3w5_full31_t3a0", tcmaps15, tcseps,
        mp_c0_15["A"], mp_c0_15["c"], c0sep31, "t3_c0_full",
        t3map=t3map15, t3sep=t3sep,
        max_rounds=20, eps_add=1e-4, tol=1e-7,
    )
    out["runs"]["k15_w3w5_full31_t3a0"] = rw
    out["elapsed_s"] = time.perf_counter() - t0
    (HERE / "k15_t3c0.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"\nDONE k=15 experiments in {out['elapsed_s']:.1f}s -> k15_t3c0.json")


if __name__ == "__main__":
    main()
