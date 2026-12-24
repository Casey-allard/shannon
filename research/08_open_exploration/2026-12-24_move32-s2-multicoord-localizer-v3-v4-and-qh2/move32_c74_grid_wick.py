#!/usr/bin/env python3
"""Move 32 — 2-wave parallel grid (8 workers, 1 core each) for C_7^4 V_4(C_7).

Reads checkpointed 1+vt'(Nbar) from move32_multicoord_v3_v4_qh2_wick_out.json,
then brackets V_4(C_7) in 2 parallel waves of 8 direct-SCS (CPU_INDIRECT) solves
with full primal/dual residual and PSD-cone eigenvalue checks.
"""
from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

from move32_c74_scs_fast import _to_scs_psd_csc, solve_direct_scs
from move32_multicoord_v3_v4_qh2_wick import build_cycle_bk_model, build_solver_matrices

_MOD4 = None
_BLKS4 = None
_SCS_BLKS4 = None


def _init_worker() -> None:
    global _MOD4, _BLKS4, _SCS_BLKS4
    _MOD4 = build_cycle_bk_model(7, 4)
    _BLKS4 = build_solver_matrices(_MOD4)
    _SCS_BLKS4 = [(nm, rk, _to_scs_psd_csc(B, rk)) for nm, rk, B in _BLKS4]


def _eval_k(args: tuple[float, int, float]) -> tuple[float, dict]:
    k_val, max_iters, eps = args
    r = solve_direct_scs(
        _MOD4, _BLKS4, _SCS_BLKS4, k_val,
        coupled=True, eps=eps, max_iters=max_iters, use_indirect=True,
    )
    return k_val, r


def main() -> None:
    t0 = time.perf_counter()
    out_path = Path(__file__).with_name("move32_multicoord_v3_v4_qh2_wick_out.json")
    results = json.loads(out_path.read_text())
    c4 = results["cases"]["C7_4"]
    nb4 = c4["one_plus_vtp_nbar_SCS_direct"]
    assert nb4["ok"] and nb4["one_plus_val"] is not None, "Need checkpointed C7_4 1+vt'(Nbar) first!"

    hi_top = min(121.1522, nb4["one_plus_dual_ub"] + 0.02)
    # Wave 1: 8 points spanning [hi_top - 0.35, hi_top - 0.005] (or tighter since def4 << def3!)
    # Recall def3 = 0.026 out of 36.35 (0.07% of V_3); at d=4, def4 is likely <= 0.05..0.15!
    lo_grid = hi_top - 0.35
    ks1 = list(np.linspace(lo_grid, hi_top - 0.005, 8))
    print(f"=== Wave 1 (8 workers): { [round(float(k), 5) for k in ks1] } ===", flush=True)
    evals: list[tuple[float, bool, dict]] = []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as pool:
        for kv, r in pool.map(_eval_k, [(float(k), 20000, 1e-5) for k in ks1]):
            feas = bool(r["ok"] and r["sumW"] >= r["target"] - 2e-3)
            print(
                f"  k={kv:.5f} sumW={r['sumW']:.4f} dub={r['dual_ub']:.4f} tgt={r['target']:.4f} "
                f"feas={feas} p={r['p_res']:.1e} d={r['d_res']:.1e} pe={r['min_peig']:.1e} de={r['min_deig']:.1e} "
                f"it={r['iters']} s={r['elapsed_s']}",
                flush=True,
            )
            evals.append((kv, feas, r))

    # Find tightest bracket; if all infeasible, expand downward with Wave 1b!
    ok_pts = [e for e in evals if e[1]]
    fail_pts = [e for e in evals if not e[1]]
    if not ok_pts:
        ks1b = list(np.linspace(116.0, lo_grid - 0.05, 8))
        print(f"=== Wave 1b (expand down, 8 workers): { [round(float(k), 4) for k in ks1b] } ===", flush=True)
        with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as pool:
            for kv, r in pool.map(_eval_k, [(float(k), 20000, 1e-5) for k in ks1b]):
                feas = bool(r["ok"] and r["sumW"] >= r["target"] - 2e-3)
                print(
                    f"  k={kv:.5f} sumW={r['sumW']:.4f} dub={r['dual_ub']:.4f} tgt={r['target']:.4f} "
                    f"feas={feas} it={r['iters']} s={r['elapsed_s']}",
                    flush=True,
                )
                evals.append((kv, feas, r))
        ok_pts = [e for e in evals if e[1]]
        fail_pts = [e for e in evals if not e[1]]

    lo_e = max(ok_pts, key=lambda e: e[0])
    hi_candidates = [e for e in fail_pts if e[0] > lo_e[0]]
    hi_e = min(hi_candidates, key=lambda e: e[0]) if hi_candidates else (hi_top, False, None)

    # Wave 2: 8 interior points to tighten bracket to <= (hi - lo) / 9 (~0.005 or better!)
    ks2 = list(np.linspace(lo_e[0], hi_e[0], 10)[1:-1])
    print(f"=== Wave 2 (8 workers) in [{lo_e[0]:.5f}, {hi_e[0]:.5f}]: { [round(float(k), 5) for k in ks2] } ===", flush=True)
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as pool:
        for kv, r in pool.map(_eval_k, [(float(k), 20000, 1e-5) for k in ks2]):
            feas = bool(r["ok"] and r["sumW"] >= r["target"] - 2e-3)
            print(
                f"  k={kv:.5f} sumW={r['sumW']:.4f} dub={r['dual_ub']:.4f} tgt={r['target']:.4f} "
                f"feas={feas} p={r['p_res']:.1e} d={r['d_res']:.1e} pe={r['min_peig']:.1e} de={r['min_deig']:.1e} "
                f"it={r['iters']} s={r['elapsed_s']}",
                flush=True,
            )
            evals.append((kv, feas, r))

    ok_all = [e for e in evals if e[1]]
    best_lo = max(ok_all, key=lambda e: e[0])
    fail_above = [e for e in evals if (not e[1]) and e[0] > best_lo[0]]
    if fail_above:
        best_hi = min(fail_above, key=lambda e: e[0])
        hi_v, last_fail = best_hi[0], best_hi[2]
    else:
        hi_v, last_fail = hi_top, None

    # Optional Wave 3 if width > 0.004 to reach <= 0.001 precision!
    if hi_v - best_lo[0] > 0.004:
        ks3 = list(np.linspace(best_lo[0], hi_v, 10)[1:-1])
        print(f"=== Wave 3 (8 workers) in [{best_lo[0]:.5f}, {hi_v:.5f}] ===", flush=True)
        with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as pool:
            for kv, r in pool.map(_eval_k, [(float(k), 25000, 1e-5) for k in ks3]):
                feas = bool(r["ok"] and r["sumW"] >= r["target"] - 2e-3)
                print(
                    f"  k={kv:.5f} sumW={r['sumW']:.4f} dub={r['dual_ub']:.4f} tgt={r['target']:.4f} "
                    f"feas={feas} p={r['p_res']:.1e} d={r['d_res']:.1e} pe={r['min_peig']:.1e} de={r['min_deig']:.1e} "
                    f"it={r['iters']} s={r['elapsed_s']}",
                    flush=True,
                )
                evals.append((kv, feas, r))
        ok_all = [e for e in evals if e[1]]
        best_lo = max(ok_all, key=lambda e: e[0])
        fail_above = [e for e in evals if (not e[1]) and e[0] > best_lo[0]]
        if fail_above:
            best_hi = min(fail_above, key=lambda e: e[0])
            hi_v, last_fail = best_hi[0], best_hi[2]

    lo_v = best_lo[0]
    results["cases"]["C7_4"]["V_SCS_direct"] = {
        "V_lo": lo_v, "V_hi": hi_v,
        "V_root_lo": lo_v ** 0.25, "V_root_hi": hi_v ** 0.25,
        "last_ok": best_lo[2], "last_fail": last_fail,
        "n_grid_evals": len(evals),
    }
    results["c74_direct_scs_s"] = round(time.perf_counter() - t0, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(
        f"\nDONE C_7^4 grid: V_4=[{lo_v:.6f}, {hi_v:.6f}] "
        f"(rt=[{lo_v**0.25:.6f}, {hi_v**0.25:.6f}]) in {results['c74_direct_scs_s']}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
