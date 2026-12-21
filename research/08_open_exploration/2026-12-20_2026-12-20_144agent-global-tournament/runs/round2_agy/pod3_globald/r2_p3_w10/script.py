"""Exact H_0-reduced 3-point Terwilliger SDP block ablation (Bucket 27 check).

Compares (E^d)-only, k=0 (all E^{otimes d}), cumulative k-sectors (k<=0..d),
k=0 + k=j isolations, single-block (E^d + b_i), leave-one-out (ALL \\ b_i),
and FULL H_0-reduced 3-point Terwilliger blocks on C_5 (d=1,2) and C_7 (d=1..4).

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \\
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --mode fast
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \\
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --mode full-d4
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List

import numpy as np

from terwilliger_sw import build_terwilliger_system, solve_terwilliger_sdp


def theta_cycle(n: int) -> float:
    return float(n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n)))


def summarize_receipt(name: str, rec: dict, ref: float, c_norm: float) -> dict:
    val = float(rec["primal_obj"])
    stat_res = rec.get("dual_stationarity_residual")
    return {
        "name": name,
        "n_active_blocks": int(rec["n_active_blocks"]),
        "active_blocks": rec["active_blocks"],
        "status": rec["status"],
        "primal_obj": val,
        "dual_obj": rec.get("dual_obj"),
        "ratio_to_theta_d": val / ref,
        "drop_below_theta_d": ref - val,
        "per_dim_root": val ** (1.0 / max(1, rec.get("d", 1))) if "d" in rec else None,
        "duality_gap": rec.get("duality_gap"),
        "min_primal_eig": rec.get("min_primal_eig"),
        "min_dual_eig": rec.get("min_dual_eig"),
        "min_dual_nn": rec.get("min_dual_nn"),
        "min_dual_p": rec.get("min_dual_p"),
        "y0_residual": rec.get("y0_residual"),
        "dual_stationarity_residual": stat_res,
        "rel_dual_stationarity_residual": (stat_res / max(1.0, c_norm)) if stat_res is not None else None,
        "primal_ineq_residual": rec.get("primal_ineq_residual"),
        "num_iters": rec.get("num_iters"),
        "wall_sec": rec.get("wall_sec"),
    }


def run_small_graph(n: int, d: int, do_ablations: bool = True) -> dict:
    ref = theta_cycle(n) ** d
    sd = build_terwilliger_system(n, d, verify_self=True)
    blocks = sd["blocks"]
    c_norm = float(np.max(sd["single_mult"]))
    e_idx = [i for i, b in enumerate(blocks) if b["k"] == 0 and b["lam"] == (d,)][0]
    all_idx = list(range(len(blocks)))
    tol = 1e-9 if d <= 2 else 1e-8

    def solve_entry(name: str, idxs: List[int], t_use: float = tol) -> dict:
        rec, _ = solve_terwilliger_sdp(sd, idxs, tol=t_use, max_iter=300)
        rec["d"] = d
        return summarize_receipt(name, rec, ref, c_norm)

    out: Dict[str, object] = {
        "n": n,
        "d": d,
        "theta_d": ref,
        "build_sec": sd["build_sec"],
        "N": sd["N"],
        "mS": sd["mS"],
        "n_orbs": sd["n_orbs"],
        "n_single": sd["n_single"],
        "n_triple": sd["n_triple"],
        "max_c_mult": c_norm,
        "max_sym_err": max(b["sym_err"] for b in blocks),
        "max_diag_err": max(b["diag_err"] for b in blocks),
        "blocks": [
            {
                "label": b["label"],
                "k": b["k"],
                "lam": list(b["lam"]),
                "mu": list(b["mu"]),
                "size": b["size"],
                "deg": b["deg"],
                "nnz": b["nnz"],
            }
            for b in blocks
        ],
        "e_d_only": solve_entry(f"E^{d}_only", [e_idx]),
        "full": solve_entry("FULL", all_idx),
        "k_cumulative": [],
    }
    for kmax in range(d + 1):
        idxs = [i for i, b in enumerate(blocks) if b["k"] <= kmax]
        out["k_cumulative"].append(solve_entry(f"k<={kmax}", idxs))

    if do_ablations:
        plus_e = []
        for i, b in enumerate(blocks):
            if i == e_idx:
                continue
            plus_e.append(solve_entry(f"E^{d}+{b['label']}", [e_idx, i]))
        loo = []
        for i, b in enumerate(blocks):
            sub = [j for j in all_idx if j != i]
            loo.append(solve_entry(f"ALL\\{b['label']}", sub))
        out["e_d_plus_single"] = plus_e
        out["leave_one_out"] = loo

    return out


def run_d4(include_heavy: bool) -> dict:
    n, d = 7, 4
    ref = theta_cycle(n) ** d
    sd = build_terwilliger_system(n, d, verify_self=True)
    blocks = sd["blocks"]
    c_norm = float(np.max(sd["single_mult"]))

    def solve_entry(name: str, idxs: List[int]) -> dict:
        rec, _ = solve_terwilliger_sdp(sd, idxs, tol=1e-8, max_iter=200)
        rec["d"] = d
        return summarize_receipt(name, rec, ref, c_norm)

    e4 = [i for i, b in enumerate(blocks) if b["k"] == 0 and b["lam"] == (4,)]
    k0 = [i for i, b in enumerate(blocks) if b["k"] == 0]
    k01 = [i for i, b in enumerate(blocks) if b["k"] <= 1]
    k012 = [i for i, b in enumerate(blocks) if b["k"] <= 2]
    k0123 = [i for i, b in enumerate(blocks) if b["k"] <= 3]
    k2 = [i for i, b in enumerate(blocks) if b["k"] == 2]
    k3 = [i for i, b in enumerate(blocks) if b["k"] == 3]
    k4 = [i for i, b in enumerate(blocks) if b["k"] == 4]
    all_b = list(range(len(blocks)))

    out: Dict[str, object] = {
        "n": n,
        "d": d,
        "theta_d": ref,
        "vt_lb_raw": (1.0 - (3.0 / 7.0) ** 4) * ref,
        "vt_lb_plus1": 1.0 + (1.0 - (3.0 / 7.0) ** 4) * ref,
        "build_sec": sd["build_sec"],
        "N": sd["N"],
        "mS": sd["mS"],
        "n_orbs": sd["n_orbs"],
        "n_single": sd["n_single"],
        "n_triple": sd["n_triple"],
        "max_c_mult": c_norm,
        "total_nnz": sum(b["nnz"] for b in blocks),
        "total_svec": sum(b["size"] * (b["size"] + 1) // 2 for b in blocks),
        "max_sym_err": max(b["sym_err"] for b in blocks),
        "max_diag_err": max(b["diag_err"] for b in blocks),
        "blocks": [
            {
                "label": b["label"],
                "k": b["k"],
                "lam": list(b["lam"]),
                "mu": list(b["mu"]),
                "size": b["size"],
                "deg": b["deg"],
                "nnz": b["nnz"],
                "sym_err": b["sym_err"],
                "diag_err": b["diag_err"],
            }
            for b in blocks
        ],
        "e_d_only": solve_entry("E^4_only", e4),
        "k0_only": solve_entry("k=0_all_E4", k0),
    }

    if include_heavy:
        out["k_cumulative"] = [
            out["k0_only"],
            solve_entry("k<=1", k01),
            solve_entry("k<=2", k012),
            solve_entry("k<=3", k0123),
            solve_entry("FULL_19_blocks", all_b),
        ]
        out["full"] = out["k_cumulative"][-1]
        out["k0_plus_single_k"] = [
            solve_entry("k=0+k=2", k0 + k2),
            solve_entry("k=0+k=3", k0 + k3),
            solve_entry("k=0+k=4", k0 + k4),
            solve_entry("E^4+k=2", e4 + k2),
        ] + [solve_entry(f"k=0+{blocks[idx]['label']}", k0 + [idx]) for idx in k2]

    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["fast", "full-d4"], default="fast")
    parser.add_argument("--out", default="output.json")
    args = parser.parse_args()

    out_path = Path(__file__).resolve().parent / args.out
    result = {
        "agent": "r2_p3_w10",
        "pod": "pod3_globald",
        "bucket": 27,
        "mode": args.mode,
        "theta_c7": theta_cycle(7),
        "theta_c5": theta_cycle(5),
        "c5_calibration": {
            "d1": run_small_graph(5, 1, do_ablations=False),
            "d2": run_small_graph(5, 2, do_ablations=False),
        },
        "c7_small": {
            "d1": run_small_graph(7, 1, do_ablations=True),
            "d2": run_small_graph(7, 2, do_ablations=True),
            "d3": run_small_graph(7, 3, do_ablations=True),
        },
        "c7_d4": run_d4(include_heavy=(args.mode == "full-d4")),
    }
    out_path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
