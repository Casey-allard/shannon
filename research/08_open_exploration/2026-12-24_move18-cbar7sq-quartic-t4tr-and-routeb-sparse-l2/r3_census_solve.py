#!/usr/bin/env python3
"""Move 18 Track 1 (Part C2): Solve E_+*(M), E_2*(M), and core_type_L2 on every distinct r=3
spectral class from r3_census_classes.json (parallel Pool on wick CPU, 1 thread/worker).

If distinct_classes <= 2000: solve E_+*, E_2*, and core_type_L2 on ALL classes.
If distinct_classes > 2000: solve E_2* on ALL classes, then exact E_+* + core_type_L2 on
the lowest 150 by E_2* plus top 20 by E_2*.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import cvxpy as cp
import numpy as np

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = TH_7 ** 2 / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

GRID = np.indices((7, 7, 7)).reshape(3, -1).T
POWS = np.array([49, 7, 1], dtype=np.int64)
NEG_IDX = ((-GRID) % 7) @ POWS
F03 = F0_7 ** 3


def solve_one(args: tuple[dict, bool]) -> dict:
    cls, full_pos = args
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[k] = "1"
    os.environ["CUDA_VISIBLE_DEVICES"] = ""

    M = np.array(cls["rep_M"], dtype=np.int64)
    P = np.hstack([np.eye(3, dtype=np.int64), M % 7])
    V = (GRID @ P) % 7
    W = np.prod(W7[V], axis=1)
    sc = float(np.sum(W[1:]))
    f0 = np.fft.ifftn(((VBAR_7 ** 6) * W).reshape(7, 7, 7)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    assert len(Z_idx) == cls["n_Z"], f"n_Z mismatch for {cls['rep_M']}: {len(Z_idx)} vs {cls['n_Z']}"
    core_idx = np.where(W[1:] > 1e-14)[0] + 1
    cp_idx = np.unique(np.minimum(core_idx, NEG_IDX[core_idx]))
    cp_idx = cp_idx[cp_idx != 0]
    zp_idx = np.unique(np.minimum(Z_idx, NEG_IDX[Z_idx]))
    zp_idx = zp_idx[zp_idx != 0]
    p_cp = (2.0 * W[cp_idx]) / sc
    C = np.cos((2.0 * math.pi / 7.0) * ((GRID[zp_idx] @ GRID[cp_idx].T) % 7))
    sp = np.sqrt(p_cp)
    n_zp = len(zp_idx)

    # E_2*(M) — fast QP
    mu2 = cp.Variable(n_zp)
    Y2 = -sc * (C.T @ mu2)
    prob2 = cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(sp, Y2))), [mu2 >= 0, cp.sum(mu2) == 1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob2.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    E_2 = float(prob2.value)

    out = {
        "rep_M": cls["rep_M"],
        "count": cls["count"],
        "n_Z": int(len(Z_idx)),
        "n_core": int(len(core_idx)),
        "n_cp": int(len(cp_idx)),
        "n_zp": int(n_zp),
        "R2": float(np.sum(W[1:] ** 2)),
        "E_2": E_2,
        "E_pos2": None,
        "rt_CS": None,
        "core_type_E_lb": None,
        "core_type_rt_CS": None,
    }
    if full_pos:
        mu1 = cp.Variable(n_zp)
        Y1 = -sc * (C.T @ mu1)
        prob1 = cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(sp, cp.pos(Y1)))), [mu1 >= 0, cp.sum(mu1) == 1])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob1.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        E_pos2 = float(prob1.value)
        out["E_pos2"] = E_pos2
        out["rt_CS"] = ((1.0 + sc / math.sqrt(E_pos2)) / F03) ** (1.0 / 3.0)

        # core_type_L2
        Vc = V[cp_idx]
        w1_c = np.sum((Vc == 1) | (Vc == 6), axis=1)
        w2_c = np.sum((Vc == 2) | (Vc == 5), axis=1)
        types = sorted({(int(a), int(b)) for a, b in zip(w1_c, w2_c)})
        t_idx = {tp: i for i, tp in enumerate(types)}
        p_t = np.zeros(len(types), dtype=float)
        C_t = np.zeros((n_zp, len(types)), dtype=float)
        for i, (a, b) in enumerate(zip(w1_c, w2_c)):
            ti = t_idx[(int(a), int(b))]
            p_t[ti] += p_cp[i]
            C_t[:, ti] += p_cp[i] * C[:, i]
        g = cp.Variable(len(types))
        pg = cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(np.sqrt(p_t), g))), [g >= 0, -C_t @ g >= 1.0])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            pg.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        if pg.status in ("optimal", "optimal_inaccurate") and pg.value is not None:
            v = float(pg.value)
            out["core_type_E_lb"] = (sc * sc) / v
            out["core_type_rt_CS"] = ((1.0 + math.sqrt(v)) / F03) ** (1.0 / 3.0)
    return out


def main() -> None:
    in_path = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    t0 = time.perf_counter()
    data = json.loads(in_path.read_text())
    classes = data["classes"]
    n_cls = len(classes)
    print(f"Loaded {n_cls} distinct r=3 classes (ef_with_Z={data['edge_free_with_Z']})", flush=True)

    full_all = (n_cls <= 2000)
    with Pool(processes=16) as pool:
        if full_all:
            rows = pool.map(solve_one, [(c, True) for c in classes])
        else:
            rows_e2 = pool.map(solve_one, [(c, False) for c in classes])
            rows_e2.sort(key=lambda x: x["E_2"])
            pick = rows_e2[:150] + rows_e2[-20:]
            solved = pool.map(solve_one, [(c, True) for c in pick])
            by_m = {tuple(tuple(r) for r in s["rep_M"]): s for s in solved}
            rows = [by_m.get(tuple(tuple(r) for r in x["rep_M"]), x) for x in rows_e2]

    rows_pos = [r for r in rows if r["E_pos2"] is not None]
    rows_pos.sort(key=lambda x: x["E_pos2"])
    rows_e2_all = sorted(rows, key=lambda x: x["E_2"])
    ct_vals = [r["core_type_rt_CS"] for r in rows_pos if r["core_type_rt_CS"] is not None]
    ct_beats = sum(1 for v in ct_vals if v < 1.0)
    out = {
        "total_scanned": data["total_scanned"],
        "edge_free_count": data["edge_free_count"],
        "edge_free_with_Z": data["edge_free_with_Z"],
        "distinct_classes": n_cls,
        "full_pos_all_classes": full_all,
        "cpp_elapsed_s": data["elapsed_s"],
        "solve_elapsed_s": round(time.perf_counter() - t0, 2),
        "global_min_E_2": rows_e2_all[0]["E_2"],
        "global_min_E_2_rep": rows_e2_all[0]["rep_M"],
        "global_min_E_pos2": rows_pos[0]["E_pos2"],
        "global_min_E_pos2_rep": rows_pos[0]["rep_M"],
        "global_min_E_pos2_info": rows_pos[0],
        "global_max_E_pos2": rows_pos[-1]["E_pos2"],
        "global_max_E_pos2_rep": rows_pos[-1]["rep_M"],
        "core_type_solved_count": len(ct_vals),
        "core_type_beats_1_count": ct_beats,
        "core_type_worst_rt_CS": max(ct_vals) if ct_vals else None,
        "core_type_best_rt_CS": min(ct_vals) if ct_vals else None,
        "bottom_20_by_E_pos2": rows_pos[:20],
        "top_10_by_E_pos2": rows_pos[-10:],
        "all_classes_summary": (
            [{k: r[k] for k in ("rep_M", "count", "n_Z", "n_core", "R2", "E_2", "E_pos2", "rt_CS", "core_type_rt_CS")} for r in rows_pos]
            if full_all else None
        ),
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(
        f"DONE r=3: min_E2={out['global_min_E_2']:.6f} min_E+*={out['global_min_E_pos2']:.6f} "
        f"max_E+*={out['global_max_E_pos2']:.6f} ct_beats_1={ct_beats}/{len(ct_vals)} "
        f"worst_ct_rt={out['core_type_worst_rt_CS']} ({out['solve_elapsed_s']}s)",
        flush=True,
    )


if __name__ == "__main__":
    main()
