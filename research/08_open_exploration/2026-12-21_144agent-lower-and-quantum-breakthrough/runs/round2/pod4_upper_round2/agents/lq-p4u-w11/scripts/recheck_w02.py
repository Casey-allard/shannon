#!/usr/bin/env python3
"""Independent recheck of w02 Round-2 saved CLARABEL mode-X m=11 arrays.

Rebuilds the mode-X m=11 SDP data from w02's (read-only) scripts in memory,
then recomputes from the saved x/z/s vectors:
  * array sha256 matches JSON digests,
  * primal equality/inequality residual, p,
  * minimum eigenvalue of every primal PSD block,
  * dual PSD block minimum eigenvalue, min inequality multiplier, dual
    stationarity, dual objective,
  * cone-slack s PSD check,
and compares against outputs/run_X_m11.json.  Writes only to this agent's owndir.

Run locked:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/recheck_w02.py
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent.parent
R2 = HERE.parent.parent
W02 = R2 / "agents" / "lq-p4u-w02"
OUT = HERE / "outputs" / "w02_X_m11_independent_recheck.json"


def sha_arr(a):
    return hashlib.sha256(np.ascontiguousarray(a, dtype=np.float64).tobytes()).hexdigest()


def eigmin(M):
    M = 0.5 * (M + M.T)
    return float(np.linalg.eigvalsh(M)[0])


def main():
    t0 = time.time()
    sys.path.insert(0, str(W02 / "scripts"))
    from clique_data import build_clique_data  # noqa: E402
    from direct_sdp import (  # noqa: E402
        build_conic, column_norm_scale, block_scale_frobenius, smat,
    )
    with open(W02 / "outputs" / "run_X_m11.json", "r", encoding="utf-8") as fh:
        js = json.load(fh)
    with np.load(W02 / "outputs" / "run_X_m11_arrays.npz", allow_pickle=False) as z:
        arrays = {k: np.asarray(z[k]) for k in z.keys()}
    out = {"script": "recheck_w02.py", "source_json": str(W02 / "outputs" / "run_X_m11.json"),
           "source_npz": str(W02 / "outputs" / "run_X_m11_arrays.npz"),
           "build_start": time.time(), "runs": {}}

    data, aux = build_clique_data(11, "X")
    out["build_time_s"] = time.time() - t0
    out["n_vars"] = int(data.n)
    out["block_sizes"] = [int(b.size) for b in data.blocks]
    out["eq_rows"] = int(data.eq_rows.shape[0])
    out["ineq_rows"] = int(data.ineq_rows.shape[0])
    sc = column_norm_scale(data, include_rows=True)
    bs = block_scale_frobenius(data)
    spec = {
        "maxp_default": dict(var_scale=sc, objective="max_p"),
        "maxp_tight_none": dict(objective="max_p"),
        "phase1_colnorm_blockscale": dict(
            var_scale=sc, block_scale=bs, phase1=True,
            phase1_block_coeff=np.ones(len(data.blocks)), objective="phase1"),
    }
    for label, kw in spec.items():
        jr = js["runs"][label]
        xk = f"{label}_x"
        zk = f"{label}_z"
        sk = f"{label}_s"
        r = {"available": {k: k in arrays for k in (xk, zk, sk)}}
        if not all(k in arrays for k in (xk, zk, sk)):
            out["runs"][label] = r
            continue
        x = arrays[xk].astype(float)
        z = arrays[zk].astype(float)
        s = arrays[sk].astype(float)
        r["array_hashes"] = {}
        for nm, arr in (("x", x), ("z", z), ("s", s)):
            h = sha_arr(arr)
            r["array_hashes"][nm] = {"sha256": h,
                                     "matches_json": h == jr.get(nm + "_sha256"),
                                     "shape": list(arr.shape),
                                     "shape_matches": list(arr.shape) == jr.get(nm + "_shape"),
                                     "norm_matches":
                                         abs(float(np.linalg.norm(arr)) - float(jr.get(nm + "_l2", 0))) <= 1e-9 * max(1.0, float(np.linalg.norm(arr)))}
        # primal scalars / blocks
        eqv, ineqv = data.eval_scalars(x)
        blks = []
        for k, blk in enumerate(data.blocks):
            M = data.eval_block(k, x)
            ev = np.linalg.eigvalsh(0.5 * (M + M.T))
            jb = jr.get("primal", {}).get("blocks", [])
            jmins = None
            if k < len(jb):
                jmins = jb[k].get("min_eig")
            blks.append({"name": blk.name, "size": int(blk.size),
                         "min_eig_recomputed": float(ev[0]),
                         "max_eig_recomputed": float(ev[-1]),
                         "json_min_eig": jmins,
                         "min_eig_match": (jmins is not None and abs(float(ev[0]) - float(jmins)) <= 1e-7 * max(1.0, abs(float(ev[0]))))})
        r["primal"] = {
            "p": float(x[data.p_idx]),
            "max_abs_eq_residual": float(eqv),
            "max_ineq_violation": float(ineqv),
            "min_block_eig": float(min(b["min_eig_recomputed"] for b in blks)),
            "json_min_block_eig": (jr.get("primal") or {}).get("min_block_eig"),
            "blocks": blks,
            "all_block_min_eigs_match_json": all(b["min_eig_match"] for b in blks),
            "primal_feasible_at_1e-7": bool(eqv <= 1e-6 and ineqv <= 1e-6
                                            and min(b["min_eig_recomputed"] for b in blks) >= -1e-7),
        }
        # rebuild same conic problem and split z
        prob = build_conic(data, **kw)
        me = data.eq_rows.shape[0] + (1 if prob.meta.get("p_fixed") is not None else 0)
        mi = data.ineq_rows.shape[0] + (1 if prob.meta.get("phase1") else 0)
        z_eq = z[:me]
        z_ineq = z[me:me + mi]
        pos = me + mi
        dual_blocks = []
        for k, blk in enumerate(data.blocks):
            nb = blk.size * (blk.size + 1) // 2
            Zk = smat(np.asarray(z[pos:pos + nb], dtype=float), blk.size)
            ev = np.linalg.eigvalsh(0.5 * (Zk + Zk.T))
            jb = jr.get("dual", {}).get("blocks", [])
            jmins = jb[k].get("min_eig") if k < len(jb) else None
            dual_blocks.append({"name": blk.name, "size": int(blk.size),
                                "min_eig_recomputed": float(ev[0]),
                                "max_eig_recomputed": float(ev[-1]),
                                "json_min_eig": jmins,
                                "min_eig_match": (jmins is not None and abs(float(ev[0]) - float(jmins)) <= 1e-6 * max(1.0, abs(float(ev[0]))))})
            pos += nb
        stat = prob.A.T @ z + prob.q
        r["dual"] = {
            "min_dual_block_eig": float(min(b["min_eig_recomputed"] for b in dual_blocks)),
            "json_min_dual_block_eig": (jr.get("dual") or {}).get("min_dual_block_eig"),
            "min_z_ineq": float(np.min(z_ineq)) if z_ineq.size else None,
            "json_min_z_ineq": (jr.get("dual") or {}).get("min_z_ineq"),
            "stationarity_inf": float(np.max(np.abs(stat))) if stat.size else 0.0,
            "json_stationarity_inf": (jr.get("dual") or {}).get("stationarity_inf"),
            "b_dot_z": float(prob.b @ z),
            "json_b_dot_z": (jr.get("dual") or {}).get("b_dot_z"),
            "obj_dual": float(-(prob.b @ z)),
            "json_obj_dual": (jr.get("dual") or {}).get("obj_dual"),
            "blocks": dual_blocks,
            "all_block_min_eigs_match_json": all(b["min_eig_match"] for b in dual_blocks),
            "dual_stationarity_max_abs": float(np.max(np.abs(stat))) if stat.size else 0.0,
            "dual_feasible_tol": bool(
                min(b["min_eig_recomputed"] for b in dual_blocks) >= -1e-7
                and (z_ineq.size == 0 or np.min(z_ineq) >= -1e-7)
                and (stat.size == 0 or np.max(np.abs(stat)) <= 1e-5)),
        }
        # cone slack s: PSD blocks after row multipliers
        r["s_psd_blocks"] = []
        pos = me + mi
        for k, blk in enumerate(data.blocks):
            nb = blk.size * (blk.size + 1) // 2
            Sk = smat(np.asarray(s[pos:pos + nb], dtype=float), blk.size)
            r["s_psd_blocks"].append({"name": blk.name,
                                       "min_eig": eigmin(Sk)})
            pos += nb
        r["s_min_block_eig"] = float(min(b["min_eig"] for b in r["s_psd_blocks"]))
        # compare top-level JSON scalars
        jp = jr.get("primal") or {}
        jd = jr.get("dual") or {}
        r["json_compare"] = {
            "p": {"json": jp.get("p"), "recomputed": r["primal"]["p"]},
            "eq": {"json": jp.get("max_abs_eq_residual"), "recomputed": eqv},
            "ineq": {"json": jp.get("max_ineq_violation"), "recomputed": ineqv},
            "dual_obj": {"json": jd.get("obj_dual"), "recomputed": r["dual"]["obj_dual"]},
            "stat_inf": {"json": jd.get("stationarity_inf"), "recomputed": r["dual"]["stationarity_inf"]},
        }
        r["verdict"] = {
            "status_in_json": jr.get("status"),
            "raw_status": jr.get("raw_status"),
            "certificate_possible": bool(
                jr.get("status") in ("Solved", "AlmostSolved")
                and r["primal"]["primal_feasible_at_1e-7"]
                and r["dual"]["dual_feasible_tol"]),
            "reason": "NumericalError/infeasible primal block eigenvalues: not a certificate"
            if jr.get("status") == "NumericalError" else
            ("AlmostSolved but primal min block eig strongly negative: not feasible/certificate"
             if not r["primal"]["primal_feasible_at_1e-7"] else "see dual/stationarity"),
        }
        out["runs"][label] = r
        print(label, "x_hash", r["array_hashes"]["x"]["matches_json"],
              "p", r["primal"]["p"], "eq", r["primal"]["max_abs_eq_residual"],
              "ineq", r["primal"]["max_ineq_violation"],
              "min_primal_eig", r["primal"]["min_block_eig"],
              "min_dual_eig", r["dual"]["min_dual_block_eig"],
              "stat_inf", r["dual"]["stationarity_inf"], flush=True)
    out["total_elapsed_s"] = time.time() - t0
    out["generated_unix"] = time.time()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=str)
    print("wrote", OUT, "elapsed", round(out["total_elapsed_s"], 1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
