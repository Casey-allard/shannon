#!/usr/bin/env python3
"""Seat 5: CLARABEL conditioning, phase-I, and bisection/decision at m=11.

Runs direct-CLARABEL (no CVXPY canonicalisation) experiments on:
  * the validated degree-3 NPA-2 reduced SDP (m=10 positive control, m=11);
  * a well-defined degree-4 reduced instance: the 2x2 clique-localizer lift of
    w06 on top of the degree-3 system (modes X, E, HE, HmB, K; see
    clique_data.py and README.md).

Every run appends a compact receipt to outputs/conditioning.json:
status, p, primal/dual objectives, primal/dual residual maxima, minimum
eigenvalues of all primal PSD blocks, dual PSD minimum eigenvalue / margin,
iterations, time, scaling, settings.  No SCS is used anywhere.

Usage:
  python3 -B -W error d4_conditioning.py --stage deg3
  python3 -B -W error d4_conditioning.py --stage deg4 --mode X --m 11
  python3 -B -W error d4_conditioning.py --stage summary
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from direct_sdp import (
    SvecBlock,
    block_scale_frobenius,
    column_norm_scale,
    column_max_scale,
    row_scale_equalities,
    row_scale_inequalities,
    settings_dict,
    solve,
)

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE.parent / "outputs"
OUT_PATH = OUT_DIR / "conditioning.json"


# ---------------------------------------------------------------------------
# JSON helpers
# ---------------------------------------------------------------------------
def load_out():
    if OUT_PATH.exists():
        with open(OUT_PATH, encoding="utf-8") as fh:
            return json.load(fh)
    return {
        "agent": "lq-p4u-w05",
        "pod": "pod4_upper",
        "seat": 5,
        "scope": "CLARABEL conditioning / phase-I / bisection at m=11 (degree-4 NPA with degree-3 validation)",
        "solver": "CLARABEL 0.11.1 direct Python API (no CVXPY canonicalisation); SCS never used",
        "normalization": (
            "tau=Tr/d, tau(1)=1, tau(H)=1/d; tau(HX)=tau(X) is NOT used. "
            "p=tau(A_a), M2=tau(A_a A_b), T3=tau(A_a A_b A_c); "
            "valid boundedness consequences p>=0, Np<=1, S_a=S_b, S<=p, a_d,b_d<=S, a_d,b_d>=0."
        ),
        "runs": {},
        "notes": [],
    }


def save_out(out):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tmp = OUT_PATH.with_suffix(".json.tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, default=str)
    tmp.replace(OUT_PATH)


def compact_block_list(blocks, max_items=40):
    items = []
    for b in blocks[:max_items]:
        items.append(
            {
                "name": b["name"],
                "size": b["size"],
                "min_eig": b["min_eig"],
                "max_eig": b["max_eig"],
                "norm_max_abs": b["norm_max_abs"],
                "rel_min_eig": b["rel_min_eig"],
            }
        )
    return items


def summarize(rec, data, run_meta):
    """Compact, JSON-safe receipt (drops the raw vectors)."""
    out = {
        "run_meta": run_meta,
        "solver": "CLARABEL",
        "status": rec.get("status"),
        "raw_status": rec.get("raw_status"),
        "exception": rec.get("exception"),
        "iterations": rec.get("iterations"),
        "wall_time_s": rec.get("wall_time_s"),
        "solve_time_s": rec.get("solve_time_s"),
        "solver_obj_primal": rec.get("raw_obj_primal"),
        "solver_obj_dual": rec.get("raw_obj_dual"),
        "solver_r_prim": rec.get("r_prim_clarabel"),
        "solver_r_dual": rec.get("r_dual_clarabel"),
        "conic": rec.get("conic"),
    }
    pr = rec.get("primal", {})
    du = rec.get("dual", {})
    if pr:
        out["primal"] = {
            "p": pr.get("p"),
            "phase1_t": pr.get("phase1_t"),
            "p_fixed_residual": pr.get("p_fixed_residual"),
            "max_abs_eq_residual": pr.get("max_abs_eq_residual"),
            "max_ineq_violation": pr.get("max_ineq_violation"),
            "max_abs_x": pr.get("max_abs_x"),
            "l2_x": pr.get("l2_x"),
            "min_block_eig": pr.get("min_block_eig"),
            "min_rel_block_eig": pr.get("min_rel_block_eig"),
            "blocks": compact_block_list(pr.get("blocks", [])),
        }
    if du:
        out["dual"] = {
            "min_dual_block_eig": du.get("min_dual_block_eig"),
            "min_dual_rel_eig": du.get("min_dual_rel_eig"),
            "min_z_ineq": du.get("min_z_ineq"),
            "z_eq_l2": du.get("z_eq_l2"),
            "z_ineq_l2": du.get("z_ineq_l2"),
            "z_l2": du.get("z_l2"),
            "stationarity_inf": du.get("stationarity_inf"),
            "stationarity_l2": du.get("stationarity_l2"),
            "stationarity_x_inf": du.get("stationarity_x_inf"),
            "stationarity_t": du.get("stationarity_t"),
            "b_dot_z": du.get("b_dot_z"),
            "obj_dual": du.get("obj_dual"),
            "farkas_margin": du.get("farkas_margin_b_dot_z_over_norm"),
            "blocks": compact_block_list(du.get("blocks", []), max_items=10),
        }
        # dual margin summary: the weakest PSD dual eigenvalue divided by the
        # largest block scale (verifiable certificate margin).
        dual_blocks = du.get("blocks", [])
        if dual_blocks:
            out["dual"]["dual_margin_abs_min_eig"] = min(b["min_eig"] for b in dual_blocks)
            out["dual"]["dual_margin_rel_min_eig"] = min(b["rel_min_eig"] for b in dual_blocks)
    if rec.get("z") is not None and out.get("dual") is not None:
        # keep a normalized infeasibility/optimality direction digest only
        z = np.asarray(rec["z"], dtype=float)
        out["dual"]["z_sha256"] = __import__("hashlib").sha256(z.astype("<f8").tobytes()).hexdigest()
    if rec.get("x") is not None:
        x = np.asarray(rec["x"], dtype=float)
        out["primal_x_l2"] = float(np.linalg.norm(x))
        out["primal_x_sha256"] = __import__("hashlib").sha256(x.astype("<f8").tobytes()).hexdigest()
        out["primal_x"] = [float(v) for v in x] if len(x) <= 5000 else None
    return out


# ---------------------------------------------------------------------------
# Scaling / settings presets
# ---------------------------------------------------------------------------
def scale_variants(data):
    """Named diagonal variable scalings (x = d * y)."""
    n = data.n
    return {
        "none": np.ones(n),
        "column_norm": column_norm_scale(data, include_rows=True),
        "column_norm_blocks_only": column_norm_scale(data, include_rows=False),
        "column_max": column_max_scale(data, include_rows=True),
    }


def settings_variants():
    return {
        "default": settings_dict(verbose=False),
        "tight_1e-9": settings_dict(verbose=False, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300),
        "loose_1e-7": settings_dict(verbose=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200),
        "no_presolve": settings_dict(verbose=False, presolve_enable=False, max_iter=200),
        "no_equilibrate": settings_dict(verbose=False, equilibrate_enable=False, max_iter=200),
        "no_iter_refine": settings_dict(verbose=False, iterative_refinement_enable=False, max_iter=200),
        "equilibrate_30": settings_dict(verbose=False, equilibrate_enable=True, equilibrate_max_iter=30, equilibrate_min_scaling=1e-6, equilibrate_max_scaling=1e8, max_iter=200),
        "max_iter_500": settings_dict(verbose=False, max_iter=500),
    }


def settings_used(s):
    keys = (
        "tol_gap_abs", "tol_gap_rel", "tol_feas", "max_iter", "presolve_enable",
        "equilibrate_enable", "equilibrate_max_iter", "iterative_refinement_enable",
        "static_regularization_enable", "dynamic_regularization_enable",
    )
    return {k: getattr(s, k) for k in keys if hasattr(s, k)}


def record_run(out, key, rec, data, data_meta, scaling_name, scaling_desc, settings_name, settings, extra=None):
    meta = {
        "problem": data.meta.get("formulation", "?"),
        "m": data.meta.get("m"),
        "mode": data.meta.get("mode", "degree3_old"),
        "n_variables": data.n,
        "n_blocks": len(data.blocks),
        "scaling": scaling_name,
        "scaling_description": scaling_desc,
        "settings": settings_used(settings),
    }
    if extra:
        meta.update(extra)
    out["runs"][key] = summarize(rec, data, meta)
    save_out(out)
    r = out["runs"][key]
    pr = r.get("primal", {})
    du = r.get("dual", {})
    print(
        f"[{key}] status={r.get('status')} exception={r.get('exception')} "
        f"p={pr.get('p')} t={pr.get('phase1_t')} min_eig={pr.get('min_block_eig')} "
        f"eq={pr.get('max_abs_eq_residual')} ineq={pr.get('max_ineq_violation')} "
        f"dual_obj={du.get('obj_dual')} dual_min_eig={du.get('min_dual_block_eig')} "
        f"b.z={du.get('b_dot_z')} iters={r.get('iterations')} time={r.get('wall_time_s')}",
        flush=True,
    )
    return r


# ---------------------------------------------------------------------------
# Degree-3 validation stage
# ---------------------------------------------------------------------------
def stage_deg3(out, which="all"):
    from npa3_data import build_npa3

    sv = settings_variants()
    if which in ("all", "m10"):
        d10, aux10 = build_npa3(10)
        out.setdefault("problem_sizes", {})["degree3_m10"] = {
            "n_variables": d10.n,
            "block_names": [b.name for b in d10.blocks],
            "block_sizes": [b.size for b in d10.blocks],
            "n_equality_rows": int(d10.eq_rows.shape[0]),
            "n_inequality_rows": int(d10.ineq_rows.shape[0]),
        }
        save_out(out)
        # positive control, default scaling
        r = solve(d10, settings=sv["tight_1e-9"], objective="max_p")
        record_run(
            out, "deg3_m10_maxp_tight_none", r, d10, None,
            "none", "x = y (unscaled reduced variables)",
            "tight_1e-9", sv["tight_1e-9"],
            {"objective": "max_p", "expected": "feasible p0 = 1/49 = 0.0204081632653..."},
        )
        # positive control, column-norm scaling
        sc = scale_variants(d10)["column_norm"]
        r = solve(d10, settings=sv["default"], var_scale=sc, objective="max_p")
        record_run(
            out, "deg3_m10_maxp_default_columnnorm", r, d10, None,
            "column_norm", "x_i = y_i / sqrt(sum_blocks ||B_{k,i}||_F^2 + rows)",
            "default", sv["default"], {"objective": "max_p"},
        )
        # column-norm scaling with block Frobenius scaling
        bs = block_scale_frobenius(d10)
        r = solve(d10, settings=sv["default"], var_scale=sc, block_scale=bs, objective="max_p")
        record_run(
            out, "deg3_m10_maxp_default_colnorm_blockscale", r, d10, None,
            "column_norm+block_frob", "diagonal variable scaling plus w_k=1/max|coeff block k|",
            "default", sv["default"], {"objective": "max_p"},
        )
    if which in ("all", "m11"):
        d11, aux11 = build_npa3(11)
        out.setdefault("problem_sizes", {})["degree3_m11"] = {
            "n_variables": d11.n,
            "block_names": [b.name for b in d11.blocks],
            "block_sizes": [b.size for b in d11.blocks],
            "n_equality_rows": int(d11.eq_rows.shape[0]),
            "n_inequality_rows": int(d11.ineq_rows.shape[0]),
        }
        save_out(out)
        # 1) unscaled max-p (old campaign: NumericalError; record direct API status)
        r = solve(d11, settings=sv["default"], objective="max_p")
        record_run(
            out, "deg3_m11_maxp_default_none", r, d11, None,
            "none", "x = y (unscaled)",
            "default", sv["default"], {"objective": "max_p"},
        )
        # 2) max-p scaled
        sc = scale_variants(d11)["column_norm"]
        r = solve(d11, settings=sv["tight_1e-9"], var_scale=sc, objective="max_p")
        record_run(
            out, "deg3_m11_maxp_tight_columnnorm", r, d11, None,
            "column_norm", "x_i = y_i / ||column_i||_2 over all blocks and rows",
            "tight_1e-9", sv["tight_1e-9"], {"objective": "max_p"},
        )
        # 3) fixed-p feasibility grid (short listed values)
        for pfix in (0.001, 0.0005, 0.0001):
            r = solve(d11, settings=sv["default"], var_scale=sc, p_fixed=pfix, objective="feas")
            record_run(
                out, f"deg3_m11_fixedp_{pfix}_default_colnorm", r, d11, None,
                "column_norm", "x = diag(scale) y, column-norm scaling",
                "default", sv["default"], {"objective": "feasibility", "p_fixed": pfix},
            )
        # 4) phase-I: minimize t relaxing normalized blocks/ineqs; t=0 <=> feasible
        bs = block_scale_frobenius(d11)
        r = solve(
            d11, settings=sv["default"], var_scale=sc, block_scale=bs,
            phase1=True, phase1_block_coeff=np.ones(len(d11.blocks)),
            phase1_t_scale=1.0, objective="phase1",
        )
        record_run(
            out, "deg3_m11_phase1_default_colnorm_blockscale", r, d11, None,
            "column_norm+block_frob+phase1", "x=d y; M_k -> w_k M_k + t I; Gx <= h + t; min t>=0",
            "default", sv["default"], {"objective": "phase1_min_t"},
        )
        # 5) phase-I, unscaled, looser settings
        r = solve(d11, settings=sv["loose_1e-7"], phase1=True, objective="phase1")
        record_run(
            out, "deg3_m11_phase1_loose_none", r, d11, None,
            "none+phase1", "M_k -> M_k + t I; Gx <= h + t; min t>=0 (unscaled)",
            "loose_1e-7", sv["loose_1e-7"], {"objective": "phase1_min_t"},
        )
        # 6) settings sweep on fixed-p=0.001 scaled (short)
        for sname in ("no_presolve", "no_equilibrate", "no_iter_refine", "equilibrate_30"):
            r = solve(d11, settings=sv[sname], var_scale=sc, p_fixed=0.001, objective="feas")
            record_run(
                out, f"deg3_m11_fixedp_0.001_{sname}_colnorm", r, d11, None,
                "column_norm", "column-norm scaling; settings sweep",
                sname, sv[sname], {"objective": "feasibility", "p_fixed": 0.001},
            )


# ---------------------------------------------------------------------------
# Degree-4 clique-localizer reduced-instance stage
# ---------------------------------------------------------------------------
def stage_deg4(out, mode="X", m=11, tasks="maxp,phase1", p_grid=(0.001, 0.0005)):
    from clique_data import build_clique_data

    t0 = time.perf_counter()
    data, aux = build_clique_data(m, mode)
    out.setdefault("problem_sizes", {})[f"degree4_{mode}_m{m}"] = {
        "n_variables": data.n,
        "n_old_vars": data.meta.get("nold"),
        "nX": data.meta.get("nX"),
        "nE": data.meta.get("nE"),
        "nT": data.meta.get("nT"),
        "n_blocks": len(data.blocks),
        "block_names": [b.name for b in data.blocks],
        "block_sizes": [b.size for b in data.blocks],
        "conic_nnz_estimate": int(sum(b.coef_svec.nnz for b in data.blocks)),
        "n_equality_rows": int(data.eq_rows.shape[0]),
        "n_inequality_rows": int(data.ineq_rows.shape[0]),
        "build_time_s": aux["build_time_s"],
    }
    save_out(out)
    sv = settings_variants()
    sc = column_norm_scale(data, include_rows=True)
    bs = block_scale_frobenius(data)
    task_list = [t.strip() for t in tasks.split(",") if t.strip()]
    if "maxp" in task_list:
        r = solve(data, settings=sv["tight_1e-9"], objective="max_p")
        record_run(
            out, f"deg4_{mode}_m{m}_maxp_tight_none", r, data, None,
            "none", "x = y (unscaled)", "tight_1e-9", sv["tight_1e-9"],
            {"objective": "max_p"},
        )
        r = solve(data, settings=sv["default"], var_scale=sc, objective="max_p")
        record_run(
            out, f"deg4_{mode}_m{m}_maxp_default_columnnorm", r, data, None,
            "column_norm", "x_i = y_i / ||column_i||_2 over all blocks and rows",
            "default", sv["default"], {"objective": "max_p"},
        )
    if "phase1" in task_list:
        r = solve(
            data, settings=sv["default"], var_scale=sc, block_scale=bs,
            phase1=True, phase1_block_coeff=np.ones(len(data.blocks)),
            phase1_t_scale=1.0, objective="phase1",
        )
        record_run(
            out, f"deg4_{mode}_m{m}_phase1_default_colnorm_blockscale", r, data, None,
            "column_norm+block_frob+phase1", "x=d y; M_k -> w_k M_k + t I; Gx<=h+t; min t>=0",
            "default", sv["default"], {"objective": "phase1_min_t"},
        )
        r = solve(data, settings=sv["default"], phase1=True, objective="phase1")
        record_run(
            out, f"deg4_{mode}_m{m}_phase1_default_none", r, data, None,
            "none+phase1", "M_k -> M_k + t I; Gx<=h+t; min t>=0 (unscaled)",
            "default", sv["default"], {"objective": "phase1_min_t"},
        )
    if "fixedp" in task_list:
        for pfix in p_grid:
            r = solve(data, settings=sv["default"], var_scale=sc, p_fixed=float(pfix), objective="feas")
            record_run(
                out, f"deg4_{mode}_m{m}_fixedp_{pfix}_default_colnorm", r, data, None,
                "column_norm", "column-norm scaling", "default", sv["default"],
                {"objective": "feasibility", "p_fixed": float(pfix)},
            )


def stage_summary(out):
    lines = []
    for key, r in out.get("runs", {}).items():
        pr = r.get("primal", {})
        du = r.get("dual", {})
        lines.append(
            f"{key}: status={r.get('status')} p={pr.get('p')} t={pr.get('phase1_t')} "
            f"min_eig={pr.get('min_block_eig')} eq={pr.get('max_abs_eq_residual')} "
            f"ineq={pr.get('max_ineq_violation')} dual_obj={du.get('obj_dual')} "
            f"dual_min_eig={du.get('min_dual_block_eig')} b.z={du.get('b_dot_z')}"
        )
    out["summary_lines"] = lines
    save_out(out)
    print("\n".join(lines) if lines else "no runs yet")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="deg3", choices=["deg3", "deg4", "summary"])
    ap.add_argument("--which", default="all")
    ap.add_argument("--mode", default="X")
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--tasks", default="maxp,phase1")
    ap.add_argument("--p-grid", default="0.001,0.0005")
    args = ap.parse_args()
    out = load_out()
    if args.stage == "deg3":
        stage_deg3(out, args.which)
    elif args.stage == "deg4":
        pg = tuple(float(x) for x in args.p_grid.split(",") if x)
        stage_deg4(out, args.mode, args.m, args.tasks, pg)
    stage_summary(out)


if __name__ == "__main__":
    main()
