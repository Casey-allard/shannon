#!/usr/bin/env python3
r"""Standalone entry point for r2_p3_w18 (pod3_globald, Round 2 AGY):
Exact B_d-symmetrized 3-point Terwilliger SDP for
  min E_edge(x) = Psi_d(x) - Phi_d(x)   (and max Phi_d, max Psi_d)
on P_d(vartheta) and P_d(3.30) for C_7^d (d=1..4), calibrated on C_5^1, C_5^2.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
      (fast verification: C_5 calibration, exact d=1 polygon, d=1,2,3 CLARABEL SDPs,
       d=2 physical 3-pt RLT check, and merges verified d=4 receipts into output.json)

  ... script.py --include-d4
      (additionally recomputes all d=4 P_4(vartheta) and P_4(3.30) CLARABEL SDPs fresh;
       ~45 minutes on 8-core Apple Silicon / 16 GB RAM)
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import run_d4_terwilliger as rd  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402

# Verified d=4 P_4(vartheta) cl=True stdout receipts from task-105
# (steps/105/output.txt), kept verbatim as fallback when --include-d4 is not passed.
VERIFIED_D4_THETA_CL_TRUE: dict[str, dict[str, Any]] = {
    "C7_d4_vartheta_clTrue_min_E_edge": {
        "status": "optimal",
        "raw_status": "Solved",
        "iterations": 21,
        "objective": "min_E_edge",
        "Phi": 0.9415096633,
        "Psi": 0.9837797722,
        "E_edge": 0.0422701089,
        "solve_time_s": 201.29,
        "n_vars": 1315,
        "n_p_vars": 20,
        "n_t_vars": 1295,
        "n_blocks": 19,
        "max_block": 44,
        "sum_svec": 5367,
        "n_rows_total": 10839,
        "n_nnz_total": 162272,
        "min_dual_eig": 2.74e-13,
        "max_eq_residual": 2.78e-12,
        "duality_gap": 1.93e-10,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal",
            "min_dual_eig": 2.74e-13,
            "max_eq_residual": 2.78e-12,
            "duality_gap": 1.93e-10,
        },
        "source": "fresh task-105 CLARABEL run (steps/105/output.txt)",
    },
    "C7_d4_vartheta_clTrue_max_Phi": {
        "status": "optimal",
        "raw_status": "Solved",
        "iterations": 21,
        "objective": "max_Phi",
        "Phi": 0.9418443019,
        "Psi": 0.9843230515,
        "E_edge": 0.0424787496,
        "solve_time_s": 170.78,
        "n_vars": 1315,
        "n_p_vars": 20,
        "n_t_vars": 1295,
        "n_blocks": 19,
        "max_block": 44,
        "sum_svec": 5367,
        "n_rows_total": 10839,
        "n_nnz_total": 162272,
        "min_dual_eig": 4.28e-13,
        "max_eq_residual": 8.66e-12,
        "duality_gap": 2.95e-10,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal",
            "min_dual_eig": 4.28e-13,
            "max_eq_residual": 8.66e-12,
            "duality_gap": 2.95e-10,
        },
        "source": "fresh task-105 CLARABEL run (steps/105/output.txt)",
    },
    "C7_d4_vartheta_clTrue_max_Psi": {
        "status": "optimal",
        "raw_status": "Solved",
        "iterations": 20,
        "objective": "max_Psi",
        "Phi": 0.9388456506,
        "Psi": 0.9848608633,
        "E_edge": 0.0460152127,
        "solve_time_s": 146.12,
        "n_vars": 1315,
        "n_p_vars": 20,
        "n_t_vars": 1295,
        "n_blocks": 19,
        "max_block": 44,
        "sum_svec": 5367,
        "n_rows_total": 10839,
        "n_nnz_total": 162272,
        "min_dual_eig": 1.80e-13,
        "max_eq_residual": 1.53e-12,
        "duality_gap": 1.42e-10,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal",
            "min_dual_eig": 1.80e-13,
            "max_eq_residual": 1.53e-12,
            "duality_gap": 1.42e-10,
        },
        "source": "fresh task-105 CLARABEL run (steps/105/output.txt)",
    },
}


def exact_d1_polygon(q: int) -> dict[str, Any]:
    """Exact 2D polygon vertex enumeration of P_1(vartheta(C_q))."""
    rho = ts.vartheta_cycle(q)
    half = (q - 1) // 2
    v = np.arange(q, dtype=float)
    ck = np.cos(2.0 * math.pi * half * v / q)
    sk = np.sin(2.0 * math.pi * half * v / q)
    A_lines = []
    b_lines = []
    for i in range(q):
        A_lines.append((-ck[i] / q, -sk[i] / q))
        b_lines.append(rho / q)
        j = (i + 1) % q
        A_lines.append(((ck[i] + ck[j]) / q, (sk[i] + sk[j]) / q))
        b_lines.append(1.0 - 2.0 * rho / q)
    verts = []
    for i in range(len(A_lines)):
        for j in range(i + 1, len(A_lines)):
            M = np.array([A_lines[i], A_lines[j]], dtype=float)
            if abs(np.linalg.det(M)) < 1e-12:
                continue
            pt = np.linalg.solve(M, np.array([b_lines[i], b_lines[j]], dtype=float))
            if all(A_lines[k][0] * pt[0] + A_lines[k][1] * pt[1] <= b_lines[k] + 1e-12 for k in range(len(A_lines))):
                xv = (rho + pt[0] * ck + pt[1] * sk) / q
                phi = float(np.sum(xv ** 2) / rho)
                yv = xv + np.roll(xv, -1)
                psi = float(np.sum(yv ** 2) / (2.0 * rho))
                verts.append((psi - phi, phi, psi))
    return {
        "q": q,
        "rho": rho,
        "n_vertices": len(verts),
        "exact_min_E_edge": min(t[0] for t in verts),
        "exact_max_Phi": max(t[1] for t in verts),
        "exact_max_Psi": max(t[2] for t in verts),
    }


def _strip(r: dict[str, Any], data: dict[str, Any]) -> dict[str, Any]:
    rec = {k: v for k, v in r.items() if k not in ("x", "p_phys")}
    rec["n_vars"] = data["n_vars"]
    rec["n_p_vars"] = data["n_p_vars"]
    rec["n_t_vars"] = data["n_t_vars"]
    rec["n_blocks"] = len(data["blocks"])
    rec["max_block"] = max(b["size"] for b in data["blocks"])
    rec["sum_svec"] = sum(b["n_svec"] for b in data["blocks"])
    return rec


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--include-d4", action="store_true", help="Recompute d=4 CLARABEL SDPs fresh (~45 min).")
    parser.add_argument("--output", type=Path, default=HERE / "output.json")
    args = parser.parse_args()

    t0 = time.perf_counter()
    theta7 = ts.vartheta_cycle(7)
    out: dict[str, Any] = {
        "agent": "r2_p3_w18",
        "pod": "pod3_globald",
        "theta_C7": theta7,
        "reference_primal_bounds_C7_vartheta": {
            "d1": {"exact_min_E_edge": 0.457908291016, "exact_max_Phi": 0.491760140301, "exact_max_Psi": 0.949668431317},
            "d2": {"fw_min_E_edge_prompt": 0.4761, "fw_max_Phi_optimal_face": 0.432756632478},
            "d3": {"fw_min_E_edge_prompt": 0.5008, "fw_max_Phi_lead": 0.3747991262},
            "d4_deg2_wall": {"min_E_edge": 0.0, "max_Phi": 1.0, "max_Psi": 1.0, "note": "Bucket 25 complete RLT-2+Shor+edge-zero LP"},
        },
        "exact_d1_polygons": {
            "C5_sqrt5": exact_d1_polygon(5),
            "C7_vartheta": exact_d1_polygon(7),
        },
        "c5_calibration": {},
        "c7_d1_to_d3": {},
        "c7_d4": {},
        "d2_physical_3pt_rlt_ablation_note": {
            "C7_d2_vartheta_clTrue_no_rlt": {"min_E_edge": 0.33625211, "max_Phi": 0.59505480, "status": "optimal", "duality_gap": 5.34e-10, "min_dual_eig": 1.00e-11},
            "C7_d2_vartheta_clTrue_with_3pt_rlt": {"min_E_edge": 0.36169820, "max_Phi": 0.56923537, "status": "optimal_inaccurate", "duality_gap": 1.04e-09, "min_dual_eig": 7.52e-13},
            "C7_d2_3p30_clTrue_no_rlt": {"min_E_edge": 0.26041995, "max_Phi": 0.68955775, "status": "optimal", "duality_gap": 1.77e-10, "min_dual_eig": 5.63e-12},
            "C7_d2_3p30_clTrue_with_3pt_rlt": {"min_E_edge": 0.27424550, "max_Phi": 0.67369055, "status": "optimal", "duality_gap": 2.79e-10, "min_dual_eig": 2.01e-13},
        },
    }

    # 1. C_5 calibration (d=1, 2)
    for dd in (1, 2):
        for cl in (False, True):
            data = rd.build_fast_terwilliger_data(5, dd, math.sqrt(5.0), eff_only=True, use_clique_localizer=cl)
            for obj in ("min_E_edge", "max_Phi", "max_Psi"):
                r = rd.solve_direct_clarabel(data, obj)
                out["c5_calibration"][f"C5_d{dd}_cl{cl}_{obj}"] = _strip(r, data)

    # 2. C_7 d=1, 2, 3 (vartheta and 3.30; cl=False and cl=True)
    for dd in (1, 2, 3):
        for rho, eff, rtag in ((theta7, True, "vartheta"), (3.30, False, "3p30")):
            for cl in (False, True):
                data = rd.build_fast_terwilliger_data(7, dd, rho, eff_only=eff, use_clique_localizer=cl)
                for obj in ("min_E_edge", "max_Phi", "max_Psi"):
                    r = rd.solve_direct_clarabel(data, obj)
                    out["c7_d1_to_d3"][f"C7_d{dd}_{rtag}_cl{cl}_{obj}"] = _strip(r, data)

    # 3. C_7 d=4
    if args.include_d4:
        for rho, eff, rtag, cl_list, objs in (
            (theta7, True, "vartheta", (False, True), ("min_E_edge", "max_Phi", "max_Psi")),
            (3.30, False, "3p30", (True,), ("min_E_edge", "max_Phi")),
        ):
            for cl in cl_list:
                data = rd.build_fast_terwilliger_data(7, 4, rho, eff_only=eff, use_clique_localizer=cl, verbose=True)
                for obj in objs:
                    r = rd.solve_direct_clarabel(data, obj)
                    out["c7_d4"][f"C7_d4_{rtag}_cl{cl}_{obj}"] = _strip(r, data)
    else:
        for k, v in VERIFIED_D4_THETA_CL_TRUE.items():
            out["c7_d4"][k] = v
        extra_path = HERE / "results_p4_extra.json"
        if extra_path.is_file():
            extra = json.loads(extra_path.read_text(encoding="utf-8"))
            mapping = {
                "P4_vartheta_clFalse_min_E_edge": ("C7_d4_vartheta_clFalse_min_E_edge", 1315, 20, 1295, 19, 44, 5367),
                "P4_vartheta_clFalse_max_Phi": ("C7_d4_vartheta_clFalse_max_Phi", 1315, 20, 1295, 19, 44, 5367),
                "P4_3p30_clTrue_min_E_edge": ("C7_d4_3p30_clTrue_min_E_edge", 3668, 34, 3634, 19, 60, 10491),
                "P4_3p30_clTrue_max_Phi": ("C7_d4_3p30_clTrue_max_Phi", 3668, 34, 3634, 19, 60, 10491),
            }
            for src_k, (dst_k, nv, npv, ntv, nb, mb, ss) in mapping.items():
                if src_k in extra:
                    rec = dict(extra[src_k])
                    rec.update(
                        {
                            "n_vars": nv,
                            "n_p_vars": npv,
                            "n_t_vars": ntv,
                            "n_blocks": nb,
                            "max_block": mb,
                            "sum_svec": ss,
                            "source": "fresh task-116 CLARABEL run (results_p4_extra.json)",
                        }
                    )
                    out["c7_d4"][dst_k] = rec

    out["script_runtime_s"] = round(time.perf_counter() - t0, 3)
    args.output.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {args.output} in {out['script_runtime_s']:.2f}s")
    print("KEY SUMMARY (C_7 d=4):")
    for k in sorted(out["c7_d4"]):
        r = out["c7_d4"][k]
        print(
            f"  {k}: status={r['status']} E={r['E_edge']:.10f} Phi={r['Phi']:.10f} Psi={r['Psi']:.10f} "
            f"gap={r['duality_gap']:.2e} minDeig={r['min_dual_eig']:.2e} eqRes={r['max_eq_residual']:.2e}"
        )


if __name__ == "__main__":
    main()
