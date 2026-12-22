#!/opt/homebrew/opt/python@3.15/bin/python3
"""Test exact 4-layer distance-3 `t4_cond03` (15D) on global k=15 [pure]
(on top of P_3 + 3pt + tc_a0..a3 + exact 55D t3_a0_e02, AND standalone with P_3 + 3pt + tc_a0..a3!).
Saves ALL 10 required residual fields.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
C11 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color")
C12 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_d6_anew_t3c0")
for _p in (str(HERE), str(C12), str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import t4_cond03_exact as t4  # noqa: E402
import twocolor_slab as tc  # noqa: E402
import t3c0_exact as t3x  # noqa: E402
import t3a0_e02_exact as t3e  # noqa: E402
import run_k15_t3c0 as rk15  # noqa: E402
import exp_2color as e2c  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402


def run_k15_t4(
    ctx15: dict[str, Any],
    a_p: np.ndarray,
    tcmaps15: dict[str, Any],
    tcseps: dict[str, Any],
    mp_t4: dict[str, Any],
    sep_t4: t4.T4Cond03Separator,
    mp_e02: dict[str, Any] | None = None,
    sep_e02: Any | None = None,
    label: str = "pure_t4_cond03",
    max_rounds: int = 20,
    eps_add: float = 1e-4,
    tol: float = 1e-7,
    max_iter: int = 300,
) -> dict[str, Any]:
    pool_A_parts, pool_b_parts = [], []
    for nm in rk15.FAMS_BASE:
        A, b, _ = ctx15["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A); pool_b_parts.append(b)
    pool_A = np.vstack(pool_A_parts); pool_b = np.concatenate(pool_b_parts)
    active_mask = np.zeros(len(pool_b), dtype=bool)
    cut_A_rows: list[np.ndarray] = []
    cut_b_rows: list[float] = []
    cut_tags: list[str] = []
    hist = []
    best_rig = None
    last_z = None

    for rd in range(max_rounds + 1):
        pA, pb = [], []
        if np.any(active_mask):
            pA.append(pool_A[active_mask]); pb.append(pool_b[active_mask])
        if cut_A_rows:
            pA.append(np.asarray(cut_A_rows)); pb.append(np.asarray(cut_b_rows))
        rec_raw, z_val = ps.solve_once(
            ctx15, a_p,
            np.vstack(pA) if pA else None, np.concatenate(pb) if pb else None,
            ruiz_iters=10, cost_scale=True, eq_enable=False, tol=tol, max_iter=max_iter,
        )
        last_z = z_val
        rec = e2c.normalize_receipt(rec_raw, stat_n40_inf=0.0)
        rec["round"] = rd
        viols = pool_A @ z_val - pool_b
        rem_v = np.where(~active_mask, viols, -1e9)
        mv3 = float(rem_v.max()); nv3 = int(np.sum(rem_v > eps_add))

        ntc = 0; mvtc = -1e9
        for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3"):
            mp = tcmaps15[nm]
            v, f, g, _ = tcseps[nm].separate(mp["A"] @ z_val + mp["c"], eps=eps_add, max_cg_iters=80, exact_rhs_safety=1e-12)
            mvtc = max(mvtc, float(v))
            if f is not None:
                cut_A_rows.append(f @ mp["A"]); cut_b_rows.append(float(g - float(f @ mp["c"]))); cut_tags.append(nm); ntc += 1

        ne = 0; mve = 0.0
        if mp_e02 is not None and sep_e02 is not None:
            ve, fe, ge, _ = sep_e02.separate(mp_e02["A"] @ z_val + mp_e02["c"], eps=eps_add, max_cg_iters=80, safety=1e-11)
            mve = float(ve)
            if fe is not None:
                cut_A_rows.append(fe @ mp_e02["A"]); cut_b_rows.append(float(ge - float(fe @ mp_e02["c"]))); cut_tags.append("t3_a0_e02"); ne = 1

        vt4, ft4, gt4, it4 = sep_t4.separate(mp_t4["A"] @ z_val + mp_t4["c"], eps=eps_add, max_cg_iters=80, safety=1e-12)
        nt4 = 0
        if ft4 is not None:
            cut_A_rows.append(ft4 @ mp_t4["A"]); cut_b_rows.append(float(gt4 - float(ft4 @ mp_t4["c"]))); cut_tags.append("t4_cond03"); nt4 = 1

        rec.update({
            "n_3pt_cuts": int(active_mask.sum()), "n_poly_cuts": len(cut_b_rows),
            "max_v3": mv3, "n_v3": nv3, "max_vtc": mvtc, "new_tc": ntc,
            "max_ve02": mve, "new_e02": ne, "max_vt4": float(vt4), "new_t4": nt4, "t4_info": it4,
        })
        hist.append(rec)
        if rec["minZ_raw"] > 0.0 and rec["miny_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)
        print(
            f"  k=15 [{label}] r={rd:2d} c3={rec['n_3pt_cuts']:3d} cp={rec['n_poly_cuts']:2d} "
            f"st={rec['solver_status']:13s} dv={rec['dual_UB_proj']:+.6f} RIG={rec['RIG_UB']:+.6f} "
            f"v3={mv3:.1e}({nv3:3d}) vtc={mvtc:.1e}({ntc}) ve02={mve:.1e}({ne}) "
            f"vt4={vt4:.1e}({nt4},{it4['s']:.1f}s) minZ={rec['minZ_raw']:+.1e} miny={rec['miny_raw']:+.1e}",
            flush=True,
        )
        if rd == max_rounds or (nv3 == 0 and ntc == 0 and ne == 0 and nt4 == 0):
            break
        if nv3 > 0:
            cand = np.flatnonzero(~active_mask & (viols > eps_add))
            if len(cand) > 400:
                cand = cand[np.argsort(-viols[cand])[:400]]
            active_mask[cand] = True

    tcounts: dict[str, int] = {}
    for tg in cut_tags:
        tcounts[tg] = tcounts.get(tg, 0) + 1
    n17, p17, s_avg = rk15.diag_n17_s(ctx15, last_z)
    return {
        "k": 15, "mode": label, "history": history_clean(hist),
        "final": hist[-1], "best_strict_rig": best_rig,
        "poly_cut_counts": tcounts, "diag_n17": n17, "diag_p17": p17, "diag_s_avg": s_avg,
    }


def history_clean(hist: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return hist


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    tc.compile_pricing_lib(force=False)
    t3e.compile_lib(force=False)
    meta = tc.build_c7sq_meta()
    u0_sym = t3x.build_u0_packed(meta, use_d4_sym=True)
    tcseps = {nm: tc.TwoColorSeparator(tc.build_packed_cover(meta, nm, use_z2_sym=True), meta, n_seed=60, n_threads=8)
              for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3")}
    sep_t4 = t4.T4Cond03Separator(meta, u0_sym, n_seed=40, n_threads=8)
    sep_e02 = t3e.T3A0E02ExactSeparator(meta, u0_sym, n_seed=40, n_threads=8)

    ctx15 = ek.build_ctx_fast(15, V7)
    tcmaps15 = tc.build_2color_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    mp_t4 = t4.build_t4_cond03_map(ctx15["data"], ctx15["lin"], ctx15["phys"])
    mp_e02 = t3e.build_t3_a0_e02_map(ctx15["data"], ctx15["lin"], ctx15["phys"])

    print(f"=== k=15 [pure]: P_3 + 3pt + tc_a0..a3 + t3_a0_e02 (55D) + EXACT 4-layer t4_cond03 (15D) (tau={tau:+.9f}) ===", flush=True)
    r_full = run_k15_t4(
        ctx15, a_p, tcmaps15, tcseps, mp_t4, sep_t4,
        mp_e02=mp_e02, sep_e02=sep_e02, label="pure_e02_t4cond03", max_rounds=22,
    )
    out = {"tau": tau, "run_pure_e02_t4cond03": r_full, "elapsed_s": time.perf_counter() - t0}
    (HERE / "test_t4_cond03_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    br = r_full["best_strict_rig"]
    print(f"\nDONE in {out['elapsed_s']:.1f}s: final_dv={r_full['final']['dual_UB_proj']:+.6f} "
          f"best_RIG={br['RIG_UB']:+.6f} cuts={r_full['poly_cut_counts']}", flush=True)


if __name__ == "__main__":
    main()
