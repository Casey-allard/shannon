#!/opt/homebrew/opt/python@3.15/bin/python3
"""Chunk 12 Verification & Aggregation Entrypoint (`Alpha-D6-Anew-T3C0-Bilinear`).

Modes:
  - default: aggregates saved audit/experiment JSONs into strict RFC 8259 `results.json`
             and validates every audit gate and all 10 required residual fields.
  - `--verify-only`: fast integrity check on `results.json`, all audit gates, residual
             identities, and directory cleanliness (zero long solver time, zero binaries left).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
C11 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color")

REQUIRED_RESIDUAL_FIELDS = (
    "dual_UB_proj",
    "stat_z_l1",
    "stat_lam_inf",
    "stat_n40_inf",
    "err_bnd",
    "RIG_UB",
    "minZ_raw",
    "miny_raw",
    "n_proj",
    "solver_status",
)


def _check_finite_json(obj: Any, path: str = "$") -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_finite_json(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _check_finite_json(v, f"{path}[{i}]")


def _extract_receipt(block: dict[str, Any], require_strict_rig: bool = True) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for f in REQUIRED_RESIDUAL_FIELDS:
        if f not in block:
            raise KeyError(f"Missing required residual field '{f}'")
        out[f] = block[f]
    if require_strict_rig:
        assert float(out["minZ_raw"]) > 0.0, f"minZ_raw <= 0: {out['minZ_raw']}"
        assert float(out["miny_raw"]) > 0.0, f"miny_raw <= 0: {out['miny_raw']}"
        assert int(out["n_proj"]) == 0, f"n_proj != 0: {out['n_proj']}"
        rig_check = float(out["dual_UB_proj"]) + float(out["err_bnd"])
        assert abs(float(out["RIG_UB"]) - rig_check) <= 1e-10, (
            f"RIG_UB mismatch: {out['RIG_UB']} vs {rig_check}"
        )
    for extra in ("round", "n_3pt_cuts", "n_3pt", "n_poly_cuts", "n_poly", "n_40"):
        if extra in block:
            out[extra] = block[extra]
    return out


def build_results() -> dict[str, Any]:
    aud_c0 = json.loads((HERE / "audit_t3c0_exact.json").read_text())
    k15_d = json.loads((HERE / "k15_t3c0.json").read_text())
    sw_d = json.loads((HERE / "sweep_t3c0.json").read_text())
    e02_d = json.loads((HERE / "test_t3a0_e02_k15.json").read_text())
    c11_res = json.loads((C11 / "results.json").read_text())
    tau = float(k15_d["tau"])

    # Mandatory audit assertions (zero slack tolerance <= 1e-12)
    assert aud_c0["audit1_dp_vs_bruteforce"]["max_diff"] <= 1e-12
    assert aud_c0["audit2_nosym_crosscheck"]["m1_max_diff"] <= 1e-12
    assert aud_c0["audit2_nosym_crosscheck"]["m2_max_diff"] <= 1e-12
    assert aud_c0["audit2_nosym_crosscheck"]["full_vs_242972M_max_diff"] <= 1e-12
    for mode_k in ("dx2_24d", "full_31d"):
        for wn, wv in aud_c0["audit3_witnesses"][mode_k].items():
            assert wv["map_err"] <= 1e-12, f"t3_c0 {mode_k} map_err fail {wn}"
            assert wv["max_viol"] <= 1e-12, f"t3_c0 {mode_k} max_viol fail {wn}"
    assert aud_c0["audit4_pool_v5"]["max_viol"] <= 1e-12

    e02_aud = e02_d["audit"]
    assert e02_aud["dp_c7_max_diff"] <= 1e-12
    assert e02_aud["nosym_m0_max_diff"] <= 1e-12
    assert e02_aud["nosym_ge2_gap"] <= 1e-12
    for wn, wv in e02_aud["witnesses"].items():
        assert wv["map_err"] <= 1e-12, f"t3_a0_e02 map_err fail {wn}"
        assert wv["max_viol"] <= 1e-12, f"t3_a0_e02 max_viol fail {wn}"
    assert e02_aud["pool_v5_max_viol"] <= 1e-12

    # Build clean solve blocks with ALL 10 required residual fields
    solves: dict[str, Any] = {}
    for key, run in k15_d["runs"].items():
        solves[key] = {
            "k": 15,
            "mode": run["mode"],
            "c0_tag": run["c0_tag"],
            "final": _extract_receipt(run["final"], require_strict_rig=True),
            "best_strict_rig": _extract_receipt(run["best_strict_rig"], require_strict_rig=True),
            "poly_cut_counts": run["poly_cut_counts"],
            "diag_s_avg": run["diag_s_avg"],
            "diag_n17": run["diag_n17"],
            "proved_below_tau": bool(run["best_strict_rig"]["RIG_UB"] < tau),
        }

    solves["k15_pure_t3a0_e02"] = {
        "k": 15,
        "mode": "pure_t3a0_e02_55d",
        "c0_tag": "t3_a0_e02",
        "final": _extract_receipt(e02_d["final"], require_strict_rig=True),
        "best_strict_rig": _extract_receipt(e02_d["best_strict_rig"], require_strict_rig=True),
        "poly_cut_counts": e02_d["poly_cut_counts"],
        "diag_s_avg": e02_d["diag_s_avg"],
        "diag_n17": e02_d["diag_n17"],
        "proved_below_tau": bool(e02_d["best_strict_rig"]["RIG_UB"] < tau),
    }

    for k_str in ("16", "17"):
        run = sw_d["sizes"][k_str]
        solves[f"k{k_str}_pure_full31"] = {
            "k": int(k_str),
            "mode": run["mode"],
            "c0_tag": run["c0_tag"],
            "final": _extract_receipt(run["final"], require_strict_rig=True),
            "best_strict_rig": _extract_receipt(run["best_strict_rig"], require_strict_rig=True),
            "poly_cut_counts": run["poly_cut_counts"],
            "diag_s_avg": run["diag_s_avg"],
            "diag_n17": run["diag_n17"],
            "proved_below_tau": bool(run["best_strict_rig"]["RIG_UB"] < tau),
        }

    k31_profiles: list[dict[str, Any]] = []
    for p in sw_d["k31_profiles"]:
        k31_profiles.append({
            "tag": p["tag"],
            "prof": p["prof"],
            "c11_rig_ub": float(p["c11_rig_ub"]),
            "final": _extract_receipt(p["final"], require_strict_rig=True),
            "best_strict_rig": _extract_receipt(p["best_strict_rig"], require_strict_rig=True),
            "delta_rig_vs_c11": float(p["best_strict_rig"]["RIG_UB"]) - float(p["c11_rig_ub"]),
            "cut_counts": p["cut_counts"],
            "newly_pruned": bool(p["newly_pruned"]),
        })

    # Compute overall max_viol summaries across all 6 witnesses and pool_v5
    out = {
        "team": "Alpha-D6-Anew-T3C0-Bilinear",
        "chunk": 12,
        "verdict_a_new": "OPEN",
        "proved_sizes_count": "18 / 35",
        "proved_sizes": list(range(1, 15)) + [32, 33, 34, 35],
        "open_sizes": list(range(15, 32)),
        "tau": tau,
        "chunk11_reference": {
            "k15_pure_best_dv": 0.089708,
            "k15_pure_best_rig": 0.094164,
            "k15_pure_t3a0_rig": 0.095732,
            "k15_w3w5_dv": 0.098273,
            "k15_w3w5_rig": 0.103289,
            "k16_pure_dv": 0.312386,
            "k16_pure_rig": 0.317227,
            "k17_pure_dv": 0.525941,
            "k17_pure_rig": 0.530607,
            "c11_verdict": c11_res.get("verdict_a_new", c11_res.get("verdict", "OPEN")),
        },
        "audits": {
            "t3_c0_exact": {
                "u0_counts": aud_c0["u0_counts"],
                "m2_counts": aud_c0["m2_counts"],
                "m_counts": aud_c0["m_counts"],
                "dp_vs_bruteforce_max_diff": float(aud_c0["audit1_dp_vs_bruteforce"]["max_diff"]),
                "nosym_m1_max_diff": float(aud_c0["audit2_nosym_crosscheck"]["m1_max_diff"]),
                "nosym_m2_max_diff": float(aud_c0["audit2_nosym_crosscheck"]["m2_max_diff"]),
                "nosym_full_vs_242972M_max_diff": float(aud_c0["audit2_nosym_crosscheck"]["full_vs_242972M_max_diff"]),
                "avg_m1_ms": float(aud_c0["audit2_nosym_crosscheck"]["avg_m1_ms"]),
                "avg_ge3_ms": float(aud_c0["audit2_nosym_crosscheck"]["avg_ge3_ms"]),
                "avg_m2_ms": float(aud_c0["audit2_nosym_crosscheck"]["avg_m2_ms"]),
                "witnesses_24d_max_map_err": float(max(w["map_err"] for w in aud_c0["audit3_witnesses"]["dx2_24d"].values())),
                "witnesses_24d_max_viol": float(max(w["max_viol"] for w in aud_c0["audit3_witnesses"]["dx2_24d"].values())),
                "witnesses_31d_max_map_err": float(max(w["map_err"] for w in aud_c0["audit3_witnesses"]["full_31d"].values())),
                "witnesses_31d_max_viol": float(max(w["max_viol"] for w in aud_c0["audit3_witnesses"]["full_31d"].values())),
                "witnesses_detail": aud_c0["audit3_witnesses"],
                "pool_v5_n_nonzero": int(aud_c0["audit4_pool_v5"]["n_nonzero"]),
                "pool_v5_n_dirs": int(aud_c0["audit4_pool_v5"]["n_dirs"]),
                "pool_v5_max_viol": float(aud_c0["audit4_pool_v5"]["max_viol"]),
                "pool_v5_note": aud_c0["audit4_pool_v5"]["note"],
            },
            "t3_a0_e02_55d": {
                "dp_c7_max_diff": float(e02_aud["dp_c7_max_diff"]),
                "nosym_m0_max_diff": float(e02_aud["nosym_m0_max_diff"]),
                "nosym_ge2_gap": float(e02_aud["nosym_ge2_gap"]),
                "witnesses_max_map_err": float(max(w["map_err"] for w in e02_aud["witnesses"].values())),
                "witnesses_max_viol": float(max(w["max_viol"] for w in e02_aud["witnesses"].values())),
                "witnesses_detail": e02_aud["witnesses"],
                "pool_v5_n_nonzero": int(e02_aud["pool_v5_n_nonzero"]),
                "pool_v5_n_dirs": int(e02_aud["pool_v5_n_dirs"]),
                "pool_v5_max_viol": float(e02_aud["pool_v5_max_viol"]),
            },
        },
        "solves": solves,
        "k31_profiles": k31_profiles,
        "k15_gap_diagnosis": {
            "pool_v5_best_k15_a_pure": -0.209944,
            "pool_v5_best_k15_n17": [15, 12, 14, 48, 0, 0, 32, 0, 40, 0, 0, 48, 0, 8, 0, 8, 0],
            "pool_v5_second_best_k15_a_pure": -2.522836,
            "pool_v5_best_k15_s_avg": [3.9333, 1.9556, 2.3556, 1.2222],
            "best_c12_k15_pure_dv": float(min(solves[k]["final"]["dual_UB_proj"] for k in ("k15_pure_dx2", "k15_pure_full31_t3a0", "k15_pure_t3a0_e02"))),
            "best_c12_k15_pure_rig": float(min(solves[k]["best_strict_rig"]["RIG_UB"] for k in ("k15_pure_dx2", "k15_pure_full31_t3a0", "k15_pure_t3a0_e02"))),
            "gap_dv_to_tau": float(min(solves[k]["final"]["dual_UB_proj"] for k in ("k15_pure_dx2", "k15_pure_full31_t3a0", "k15_pure_t3a0_e02"))) - tau,
            "gap_rig_to_tau": float(min(solves[k]["best_strict_rig"]["RIG_UB"] for k in ("k15_pure_dx2", "k15_pure_full31_t3a0", "k15_pure_t3a0_e02"))) - tau,
            "conclusion": (
                "Both exact 3-layer dx=2 slab polytopes — centered t3_c0_full (31D, e_{-1,1}[0..9]) "
                "and forward t3_a0_e02 (55D, e_{0,2}[0..9]) — are satisfied to <1e-4 at k=15 dv=+0.089421 "
                "(RIG_UB=+0.091373). Remaining +0.0664 gap above tau lies beyond 3-layer slabs (global "
                "7-layer / 4-layer e_{0,3} / integrality around the isolated neg8=0 k=15 outlier)."
            ),
        },
    }
    _check_finite_json(out)
    return out


def verify_only() -> None:
    res_path = HERE / "results.json"
    if not res_path.exists():
        raise FileNotFoundError(f"Missing {res_path}")
    data = json.loads(res_path.read_text(encoding="utf-8"))
    # Strict RFC 8259 round-trip check
    json.dumps(data, allow_nan=False)
    _check_finite_json(data)

    # Verify audits
    ac = data["audits"]["t3_c0_exact"]
    assert ac["dp_vs_bruteforce_max_diff"] <= 1e-12
    assert ac["nosym_m1_max_diff"] <= 1e-12
    assert ac["nosym_m2_max_diff"] <= 1e-12
    assert ac["nosym_full_vs_242972M_max_diff"] <= 1e-12
    assert ac["witnesses_24d_max_map_err"] <= 1e-12
    assert ac["witnesses_24d_max_viol"] <= 1e-12
    assert ac["witnesses_31d_max_map_err"] <= 1e-12
    assert ac["witnesses_31d_max_viol"] <= 1e-12
    assert ac["pool_v5_n_nonzero"] == 32198
    assert ac["pool_v5_max_viol"] <= 1e-12

    ae = data["audits"]["t3_a0_e02_55d"]
    assert ae["dp_c7_max_diff"] <= 1e-12
    assert ae["nosym_m0_max_diff"] <= 1e-12
    assert ae["nosym_ge2_gap"] <= 1e-12
    assert ae["witnesses_max_map_err"] <= 1e-12
    assert ae["witnesses_max_viol"] <= 1e-12
    assert ae["pool_v5_n_nonzero"] == 32198
    assert ae["pool_v5_max_viol"] <= 1e-12

    # Verify all 10 required residual fields and strict RIG identities on every solve & k=31 profile
    for name, blk in data["solves"].items():
        _extract_receipt(blk["final"], require_strict_rig=True)
        _extract_receipt(blk["best_strict_rig"], require_strict_rig=True)
    for prof in data["k31_profiles"]:
        _extract_receipt(prof["final"], require_strict_rig=True)
        _extract_receipt(prof["best_strict_rig"], require_strict_rig=True)

    # Hygiene check: zero compiled binaries, zero __pycache__, zero .npz/.npy/.log/.stdout, zero '* 2.*'
    bad = []
    for p in HERE.rglob("*"):
        nm = p.name
        if nm == "__pycache__" or nm.endswith((".dylib", ".so", ".o", ".c", ".npz", ".npy", ".log", ".stdout")) or " 2." in nm:
            bad.append(str(p.relative_to(HERE)))
    assert not bad, f"Hygiene check failed; forbidden files present: {bad}"

    print(
        f"VERIFY-ONLY OK | solves={len(data['solves'])} | k31_profiles={len(data['k31_profiles'])} | "
        f"t3_c0 nosym_full={ac['nosym_full_vs_242972M_max_diff']:.2e} wit31={ac['witnesses_31d_max_viol']:+.2e} p5={ac['pool_v5_max_viol']:+.2e} | "
        f"t3_a0_e02 nosym_m0={ae['nosym_m0_max_diff']:.2e} wit={ae['witnesses_max_viol']:+.2e} p5={ae['pool_v5_max_viol']:+.2e} | "
        f"best_k15_dv={data['k15_gap_diagnosis']['best_c12_k15_pure_dv']:+.6f} "
        f"best_k15_RIG={data['k15_gap_diagnosis']['best_c12_k15_pure_rig']:+.6f} | hygiene=CLEAN"
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()
    if args.verify_only:
        verify_only()
        return
    res = build_results()
    (HERE / "results.json").write_text(json.dumps(res, indent=2, allow_nan=False), encoding="utf-8")
    verify_only()


if __name__ == "__main__":
    main()
