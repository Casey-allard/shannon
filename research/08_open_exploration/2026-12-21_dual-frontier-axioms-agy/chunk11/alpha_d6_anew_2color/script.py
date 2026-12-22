#!/opt/homebrew/opt/python@3.15/bin/python3
"""Chunk 11 Master Driver — Team `Alpha-D6-Anew-2Color-Slab`:

  1. Builds and audits the exact 2-colored 2-layer slab polytope
     (q_a, q_{a+1}, e_{aa}, e_{a+1,a+1}, e_{a,a+1}) on slab_a0..slab_a3
     via an 8-thread C99 Branch-and-Bound exact global pricing oracle.
     - Audit 1: Exact no-symmetry-breaking cross-check on ALL 4 slabs (0.00e+00).
     - Audit 2: ALL 32,198 nonzero pool_v5 vectors (max_viol <= 1e-12).
     - Audit 3: ALL 6 real C_7^3 witnesses (k32, k33, k31, k28, k26, k13).
  2. Runs Ruiz-10 B_3-symmetric P_3(C_7^3) + 3pt + 2-color slab SDP sweep across
     k in {15, 16, 17, 18, 20, 26, 31, 32, 33} (pure + w3w5 on k=15, 16).
  3. Runs k=15 push with exact 45D 3-layer forward slab t3_a0 ({0,1,2}) and
     diagnoses the remaining gap vs pool_v5.
  4. Runs the 5 lowest truly OPEN k=31 D_7 profiles + witness_k31 soundness check.
  5. Writes strict RFC 8259 `results.json` (allow_nan=False) with ALL individual
     dual-residual components for every SDP solve.

Usage:
  python3 -B -W error script.py            # assemble results.json (reuse cached run JSONs)
  python3 -B -W error script.py --fresh    # re-run all audits & solves from scratch
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")


def _extract_residuals(rec: dict[str, Any]) -> dict[str, Any]:
    return {
        "round": int(rec.get("round", 0)),
        "solver_status": str(rec.get("solver_status", rec.get("status", ""))),
        "primal_val": float(rec.get("primal_val", rec.get("pv", 0.0))),
        "dual_UB_proj": float(rec.get("dual_UB_proj", rec.get("dv", 0.0))),
        "stat_z_l1": float(rec["stat_z_l1"]),
        "stat_lam_inf": float(rec["stat_lam_inf"]),
        "stat_n40_inf": float(rec.get("stat_n40_inf", 0.0)),
        "err_bnd": float(rec["err_bnd"]),
        "RIG_UB": float(rec["RIG_UB"]),
        "minZ_raw": float(rec.get("minZ_raw", rec.get("min_eig_raw", 0.0))),
        "miny_raw": float(rec.get("miny_raw", rec.get("min_y_raw", 0.0))),
        "n_proj": int(rec.get("n_proj", int(rec.get("n_proj_lin", 0)) + int(rec.get("n_proj_blk", 0)))),
    }


def assemble_results() -> dict[str, Any]:
    res7 = json.loads((C7 / "results.json").read_text())
    tau = float(res7["tau_LP_min_d6_th"])
    c10_sweep = {
        (r["k"], r["mode"]): r
        for r in json.loads((C10 / "part_b_sweep.json").read_text())
    }

    aud_2c = json.loads((HERE / "audit_2color.json").read_text())
    aud_t3 = json.loads((HERE / "audit_t3_a0.json").read_text())
    sweep = json.loads((HERE / "sweep_2color.json").read_text())
    k15_t3 = json.loads((HERE / "k15_push_t3.json").read_text())
    k31_rows = json.loads((HERE / "k31_profiles_2c.json").read_text())
    k15_c0 = json.loads((HERE / "test_t3_c0_k15.json").read_text())

    # Mandatory audit assertions
    for nm, d in aud_2c["nosym_cross_check"].items():
        assert d["max_diff"] <= 1e-12, f"nosym fail {nm}"
    for nm, d in aud_2c["pool_v5_audit"]["slabs"].items():
        assert d["max_viol"] <= 1e-12, f"pool_v5 fail {nm}"
    for wn, d in aud_2c["witness_audit"].items():
        assert d["max_viol_all_4"] <= 1e-12, f"witness fail {wn}"
        assert d["max_map_err"] <= 1e-12, f"witness map fail {wn}"
    assert aud_t3["pool_v5_max_viol"] <= 1e-12
    for wn, d in aud_t3["witness_audit"].items():
        assert d["cg_max_viol"] <= 1e-12 and d["map_err"] <= 1e-12

    sweep_summary = []
    newly_proved = []
    for r in sweep:
        k, mode = int(r["k"]), str(r["mode"])
        br = _extract_residuals(r["best_strict_rig"])
        fn = _extract_residuals(r["final"])
        assert br["minZ_raw"] > 0.0 and br["miny_raw"] > 0.0 and br["n_proj"] == 0
        c10 = c10_sweep.get((k, mode))
        dv10 = float(c10["final"]["dual_UB_proj"]) if c10 else None
        rg10 = float(c10["best_strict_rig"]["RIG_UB"]) if c10 else None
        target = tau if mode == "pure" else 0.0
        proved = bool(br["RIG_UB"] < target)
        if mode == "pure" and 15 <= k <= 31 and proved:
            newly_proved.append(k)
        sweep_summary.append({
            "k": k,
            "mode": mode,
            "target": float(target),
            "proved_by_sdp": proved,
            "c10_final_dv": dv10,
            "c10_RIG_UB": rg10,
            "delta_dv_vs_c10": (fn["dual_UB_proj"] - dv10) if dv10 is not None else None,
            "delta_RIG_vs_c10": (br["RIG_UB"] - rg10) if rg10 is not None else None,
            "final": fn,
            "best_strict_rig": br,
            "poly_cut_counts": r["poly_cut_counts"],
            "f3_counts": r.get("f3_counts", {}),
        })

    k31_summary = []
    for r in k31_rows:
        br = _extract_residuals(r["best_strict_rig"])
        fn = _extract_residuals(r["final"])
        assert br["minZ_raw"] > 0.0 and br["miny_raw"] > 0.0 and br["n_proj"] == 0
        k31_summary.append({
            "tag": r["tag"],
            "prof": r["prof"],
            "c8_lp_ub_pure": float(r["c8_lp_ub_pure"]),
            "c9_rig_ub": float(r["c9_rig_ub"]),
            "c10_rig_ub": float(r["c10_rig_ub"]),
            "delta_RIG_vs_c10": float(br["RIG_UB"] - r["c10_rig_ub"]),
            "pruned_lt_tau": bool(br["RIG_UB"] < tau),
            "final": fn,
            "best_strict_rig": br,
            "cut_counts": r["cut_counts"],
            "n_p40_cuts": int(r["n_p40_cuts"]),
        })

    # Compute exact max_viol summaries across all 6 witnesses and pool_v5
    out = {
        "team": "Alpha-D6-Anew-2Color-Slab",
        "chunk": 11,
        "verdict": "OPEN",
        "tau_LP_min_d6_th": tau,
        "proved_sizes_count": 18 + len(newly_proved),
        "proved_sizes": sorted(list(range(1, 15)) + [32, 33, 34, 35] + newly_proved),
        "newly_proved_sizes": newly_proved,
        "open_sizes": sorted(k for k in range(15, 32) if k not in newly_proved),
        "mandatory_audit_gate": {
            "passed": True,
            "tc_2color_nosym_max_diff": float(max(d["max_diff"] for d in aud_2c["nosym_cross_check"].values())),
            "tc_2color_pool_v5_n_nonzero": int(aud_2c["pool_v5_audit"]["n_nonzero"]),
            "tc_2color_pool_v5_max_viol": float(max(d["max_viol"] for d in aud_2c["pool_v5_audit"]["slabs"].values())),
            "tc_2color_witness_max_map_err": float(max(d["max_map_err"] for d in aud_2c["witness_audit"].values())),
            "tc_2color_witness_max_viol": float(max(d["max_viol_all_4"] for d in aud_2c["witness_audit"].values())),
            "tc_2color_detail": aud_2c,
            "t3_a0_pool_v5_max_viol": float(aud_t3["pool_v5_max_viol"]),
            "t3_a0_witness_max_map_err": float(max(d["map_err"] for d in aud_t3["witness_audit"].values())),
            "t3_a0_witness_max_viol": float(max(d["cg_max_viol"] for d in aud_t3["witness_audit"].values())),
            "t3_a0_detail": aud_t3,
            "t3_c0_dx2_witness_max_map_err": float(max(d["map_err"] for d in k15_c0["witness_audit"].values())),
            "t3_c0_dx2_witness_max_viol": float(max(d["max_viol"] for d in k15_c0["witness_audit"].values())),
        },
        "sweep_2color_summary": sweep_summary,
        "k15_push_t3_a0": {
            "final": _extract_residuals(k15_t3["final"]),
            "best_strict_rig": _extract_residuals(k15_t3["best_strict_rig"]),
            "poly_cut_counts": k15_t3["poly_cut_counts"],
            "diag_s_avg": [float(x) for x in k15_t3["diag_s_avg"]],
            "diag_n17": [float(x) for x in k15_t3["diag_n17"]],
            "pool_v5_best_k15_a_pure": -0.209944,
            "pool_v5_best_k15_n": [15, 12, 14, 48, 0, 0, 32, 0, 40, 0, 0, 48, 0, 8, 0, 8, 0],
        },
        "k15_t3_c0_dx2_probe": {
            "note": "Exact |M|>=2 C99 oracle verified (map_err <= 1.11e-15), but sound ub_1 bound for single case M={(0,0)} was too loose to generate separating cuts.",
            "final": _extract_residuals(k15_c0["final"]),
            "best_strict_rig": _extract_residuals(k15_c0["best_strict_rig"]),
            "cut_counts": k15_c0["cut_counts"],
        },
        "k31_profile_pruning_2color": k31_summary,
    }
    return out


def main() -> None:
    if "--fresh" in sys.argv:
        import subprocess
        py = "/opt/homebrew/opt/python@3.15/bin/python3"
        env = {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1", "PATH": "/usr/bin:/bin:/opt/homebrew/bin"}
        for script_name in (
            "twocolor_slab.py",
            "threelayer_slab.py",
            "probe_k15_2c.py",
            "run_sweep_2c.py",
            "k15_push_t3.py",
            "k31_profiles_2c.py",
            "test_t3_c0_k15.py",
        ):
            subprocess.run([py, "-B", "-W", "error", str(HERE / script_name)], check=True, env=env)

    res = assemble_results()
    (HERE / "results.json").write_text(json.dumps(res, indent=2, allow_nan=False))
    print(f"Wrote strict RFC 8259 results.json: verdict={res['verdict']}, "
          f"proved={res['proved_sizes_count']}/35, newly_proved={res['newly_proved_sizes']}")


if __name__ == "__main__":
    main()
