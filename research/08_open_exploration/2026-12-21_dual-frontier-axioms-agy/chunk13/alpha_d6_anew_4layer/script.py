#!/opt/homebrew/opt/python@3.15/bin/python3
"""Chunk 13 Verification & Aggregation Entrypoint (`Alpha-D6-Anew-4Layer-And-Split`).

Modes:
  - default: aggregates saved audit/profile/SDP/exact-B&B JSONs into strict RFC 8259
             `results.json` and validates every audit gate and all 10 required residual fields.
  - `--verify-only`: fast integrity check on `results.json`, all audit gates, residual
             identities, exact profile counts, and directory cleanliness (zero binaries left).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
C12 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_d6_anew_t3c0")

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
    for extra in ("round", "n_3pt_cuts", "n_poly_cuts"):
        if extra in block:
            out[extra] = block[extra]
    return out


def build_results() -> dict[str, Any]:
    lp15 = json.loads((HERE / "lp_screen_k15.json").read_text())
    lp16 = json.loads((HERE / "lp_screen_k16.json").read_text())
    aud_t4 = json.loads((HERE / "audit_t4_cond03.json").read_text())
    t4_k15 = json.loads((HERE / "test_t4_cond03_k15.json").read_text())
    ex10 = json.loads((HERE / "exact_special_k15.json").read_text())
    b15 = json.loads((HERE / "benders_k15_results.json").read_text())
    c12_res = json.loads((C12 / "results.json").read_text())
    tau = float(lp15["tau"])

    # Mandatory Audit Gate 1: fixed E2_01_sym 40-orbit Z_2 x D_4 LP (all 6 real witnesses + k15_00005010)
    lp_aud = lp15["audit"]
    assert len(lp_aud) == 7
    max_e01_sym = 0.0
    max_e01_orig = 0.0
    for wn, wv in lp_aud.items():
        assert wv["eq_err"] <= 1e-12
        assert wv["l0_err"] <= 1e-12
        assert wv["e12_err"] <= 1e-12
        assert wv["e01_sym_err"] <= 1e-12, f"e01_sym_err fail on {wn}: {wv['e01_sym_err']}"
        assert wv["ed0_err"] <= 1e-12
        assert wv["F_min"] >= -1e-12
        assert wv["rlt_hi_v"] <= 1e-12 and wv["rlt_lo_v"] <= 1e-12 and wv["a1_v"] <= 1e-12
        assert wv["lp_ub_pure"] + 1e-9 >= wv["q_true"]
        max_e01_sym = max(max_e01_sym, float(wv["e01_sym_err"]))
        max_e01_orig = max(max_e01_orig, float(wv["e01_orig_err"]))

    # Mandatory Audit Gate 2: exact 4-layer distance-3 t4_cond03 (15D)
    assert aud_t4["dp1_max_diff"] <= 1e-12
    assert aud_t4["dp2_max_diff"] <= 1e-12
    assert aud_t4["nosym_max_diff"] <= 1e-12
    for wn, wv in aud_t4["witnesses"].items():
        assert wv["map_err"] <= 1e-12, f"t4_cond03 map_err fail {wn}: {wv['map_err']}"
        assert wv["max_viol"] <= 1e-12, f"t4_cond03 max_viol fail {wn}: {wv['max_viol']}"
    assert aud_t4["pool_v5_max_viol"] <= 1e-12

    # Exact special k=15 profile proofs (6 n_10>=1 + 4 3-layer = 10 profiles)
    assert len(ex10["n10_exact"]) == 6
    assert len(ex10["three_layer_exact"]) == 4
    n10_total_is = 0
    for r in ex10["n10_exact"]:
        assert r["proved_below_tau"] and r["exact_max_pure"] < tau and not r["found_ce"]
        n10_total_is += int(r["n_is_exact"])
    for r in ex10["three_layer_exact"]:
        assert r["proved_below_tau"]

    # k=15 profile totals (no double counting: all 10 exact profiles were in LP-open set!)
    lp_pruned_15 = int(lp15["k15"]["n_pruned"])
    lp_open_15 = int(lp15["k15"]["n_open"])
    total_15 = int(lp15["k15"]["total_profiles"])
    assert lp_pruned_15 + lp_open_15 == total_15 == 3276
    total_proved_15 = lp_pruned_15 + len(ex10["n10_exact"]) + len(ex10["three_layer_exact"])
    still_open_15 = total_15 - total_proved_15

    # Extract SDP receipts with ALL 10 required residual fields
    run_t4 = t4_k15["k15_pure_tc_t4cond03"]
    c12_e02_cut = b15["cuts"][0]
    out = {
        "team": "Alpha-D6-Anew-4Layer-And-Split",
        "chunk": 13,
        "verdict_a_new": "OPEN",
        "proved_sizes_count": "18 / 35",
        "proved_sizes": list(range(1, 15)) + [32, 33, 34, 35],
        "open_sizes": list(range(15, 32)),
        "tau": tau,
        "chunk12_reference": {
            "k15_pure_t3a0_e02_dv": 0.089421,
            "k15_pure_t3a0_e02_rig": 0.091373,
            "verdict": c12_res.get("verdict_a_new", "OPEN"),
        },
        "e2_01_sym_bug_fix": {
            "location_readonly": "chunk8/alpha_d6_anew_k31/k31_profiles.py:153-156",
            "issue": "E2_01 mapped (dx=a, dy=b, dz in {0,1}) to D_4-symmetric V7 without averaging (a,b) and (b,a) when a != b.",
            "impact_example": "Realizable k=15 IS (0,0,0,0,5,0,10) was falsely reported INFEAS by original E2_01 (err=1.17e-02); fixed E2_01_sym has err=2.78e-17 and ub=-1.2903.",
            "max_e01_sym_err_7_real_IS": max_e01_sym,
            "max_e01_orig_err_7_real_IS": max_e01_orig,
            "per_witness_audit": lp_aud,
        },
        "attack1_d7_profile_splitting": {
            "k15": {
                "total_d7_profiles": total_15,
                "unique_lp_keys": int(lp15["k15"]["unique_keys"]),
                "pruned_by_fixed_40orbit_lp": lp_pruned_15,
                "lp_infeas": int(lp15["k15"]["n_infeas"]),
                "lp_err": int(lp15["k15"]["n_err"]),
                "lp_open": lp_open_15,
                "lp_max_ub": float(lp15["k15"]["max_ub"]),
                "lp_hist_ub": lp15["k15"]["hist_ub"],
                "proved_by_exact_bnb_n10": len(ex10["n10_exact"]),
                "n10_total_IS_enumerated": n10_total_is,
                "n10_exact_details": ex10["n10_exact"],
                "proved_by_exact_3layer_cpp": len(ex10["three_layer_exact"]),
                "three_layer_exact_details": ex10["three_layer_exact"],
                "total_proved_below_tau": total_proved_15,
                "still_open": still_open_15,
                "pct_proved": 100.0 * total_proved_15 / float(total_15),
                "max_ub_after_c12_a_pure_cut": float(b15["rescreen_summary"]["max_ub_after"]),
                "top15_lp_open": lp15["k15"]["top25_open"][:15],
                "note_benders_base_p3": "Base P_3(k=15) without 3pt cuts gives RIG=+0.38980, so un-cut P_3 cannot separate n_17 points already bounded by Chunk 12's t3_a0_e02 cut (+0.091373).",
            },
            "k16": {
                "total_d7_profiles": int(lp16["total_profiles"]),
                "unique_lp_keys": int(lp16["unique_keys"]),
                "pruned_by_fixed_40orbit_lp": int(lp16["n_pruned"]),
                "lp_infeas": int(lp16["n_infeas"]),
                "lp_err": int(lp16["n_err"]),
                "still_open": int(lp16["n_open"]),
                "lp_max_ub": float(lp16["max_ub"]),
                "lp_hist_ub": lp16["hist_ub"],
                "pct_proved": 100.0 * int(lp16["n_pruned"]) / float(lp16["total_profiles"]),
            },
        },
        "attack2_t4_cond03_4layer": {
            "definition": "15D polytope (p_{03}, q_{03}[1..7], q_{12}[1..7]) on {0,1,2,3} x Z_7^2 conditioned on {(0,0,0), (3,0,0)} subseteq I_w (targeting n_2 = (0,0,3)). Exact oracle via D_4-reduced J_1 (30,617 orbits) + 7-row cyclic P_4-C_7 1-layer & 2-layer DPs (42.5 ms/call on 8 cores).",
            "audits": {
                "dp1_vs_bruteforce_max_diff": float(aud_t4["dp1_max_diff"]),
                "dp2_vs_bruteforce_max_diff": float(aud_t4["dp2_max_diff"]),
                "nosym_242972_max_diff": float(aud_t4["nosym_max_diff"]),
                "avg_oracle_ms": float(aud_t4["avg_oracle_ms"]),
                "witnesses_max_map_err": float(max(w["map_err"] for w in aud_t4["witnesses"].values())),
                "witnesses_max_viol": float(max(w["max_viol"] for w in aud_t4["witnesses"].values())),
                "witnesses_detail": aud_t4["witnesses"],
                "pool_v5_n_nonzero": int(aud_t4["pool_v5_n_nonzero"]),
                "pool_v5_n_dirs": int(aud_t4["pool_v5_n_dirs"]),
                "pool_v5_max_viol": float(aud_t4["pool_v5_max_viol"]),
            },
            "k15_pure_tc_t4cond03": {
                "final": _extract_receipt(run_t4["final"], require_strict_rig=True),
                "best_strict_rig": _extract_receipt(run_t4["best_strict_rig"], require_strict_rig=True),
                "poly_cut_counts": run_t4["poly_cut_counts"],
                "diag_s_avg": run_t4["diag_s_avg"],
                "diag_n17": run_t4["diag_n17"],
                "t4_cuts_fired": [
                    {"round": h["round"], "max_vt4": float(h["max_vt4"]), "sep_s": float(h["t4_info"]["s"])}
                    for h in run_t4["history"] if int(h.get("new_t4", 0)) > 0
                ],
                "final_max_vt4": float(run_t4["final"]["max_vt4"]),
                "proved_below_tau": bool(run_t4["best_strict_rig"]["RIG_UB"] < tau),
            },
        },
        "benders_c12_cut_receipt": {
            "c12_a_pure_t3a0_e02": _extract_receipt(c12_e02_cut["receipt"], require_strict_rig=True),
        },
    }
    _check_finite_json(out)
    return out


def verify_only() -> None:
    rp = HERE / "results.json"
    assert rp.exists(), "Missing results.json"
    text = rp.read_text()
    data = json.loads(text)
    _check_finite_json(data)
    # Check strict RFC 8259 round-trip
    json.dumps(data, allow_nan=False)

    # Check E2_01_sym audit <= 1e-12
    assert data["e2_01_sym_bug_fix"]["max_e01_sym_err_7_real_IS"] <= 1e-12
    # Check t4_cond03 audit <= 1e-12
    t4a = data["attack2_t4_cond03_4layer"]["audits"]
    assert t4a["dp1_vs_bruteforce_max_diff"] <= 1e-12
    assert t4a["dp2_vs_bruteforce_max_diff"] <= 1e-12
    assert t4a["nosym_242972_max_diff"] <= 1e-12
    assert t4a["witnesses_max_map_err"] <= 1e-12
    assert t4a["witnesses_max_viol"] <= 1e-12
    assert t4a["pool_v5_max_viol"] <= 1e-12
    assert t4a["pool_v5_n_nonzero"] == 32198

    # Check ALL 10 required residual fields on every SDP block
    for block in (
        data["attack2_t4_cond03_4layer"]["k15_pure_tc_t4cond03"]["final"],
        data["attack2_t4_cond03_4layer"]["k15_pure_tc_t4cond03"]["best_strict_rig"],
        data["benders_c12_cut_receipt"]["c12_a_pure_t3a0_e02"],
    ):
        _extract_receipt(block, require_strict_rig=True)

    # Check profile counts sum cleanly
    k15 = data["attack1_d7_profile_splitting"]["k15"]
    assert k15["total_d7_profiles"] == 3276
    assert k15["pruned_by_fixed_40orbit_lp"] + k15["lp_open"] == 3276
    assert k15["total_proved_below_tau"] + k15["still_open"] == 3276
    assert k15["total_proved_below_tau"] == k15["pruned_by_fixed_40orbit_lp"] + 10
    k16 = data["attack1_d7_profile_splitting"]["k16"]
    assert k16["total_d7_profiles"] == 4116
    assert k16["pruned_by_fixed_40orbit_lp"] + k16["still_open"] == 4116

    # Check directory hygiene: zero binaries, zero __pycache__, zero npz/npy/log/stdout, zero iCloud "* 2.*"
    forbidden_ext = {".c", ".cpp", ".dylib", ".so", ".o", ".npz", ".npy", ".log", ".stdout"}
    bad = []
    for p in HERE.rglob("*"):
        if p.name == "__pycache__" or " 2." in p.name or p.suffix in forbidden_ext:
            bad.append(str(p.relative_to(HERE)))
    assert not bad, f"Forbidden files found in {HERE}: {bad}"

    print(
        f"VERIFY PASS: verdict={data['verdict_a_new']} ({data['proved_sizes_count']}), "
        f"k15_profiles={k15['total_proved_below_tau']}/{k15['total_d7_profiles']} proved ({k15['pct_proved']:.1f}%), "
        f"k16_profiles={k16['pruned_by_fixed_40orbit_lp']}/{k16['total_d7_profiles']} proved ({k16['pct_proved']:.1f}%), "
        f"t4_cond03_RIG={data['attack2_t4_cond03_4layer']['k15_pure_tc_t4cond03']['best_strict_rig']['RIG_UB']:+.6f}, "
        f"all 10 residual fields & audits <= 1e-12 & hygiene OK."
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()
    if args.verify_only:
        verify_only()
        return
    res = build_results()
    (HERE / "results.json").write_text(json.dumps(res, indent=2, allow_nan=False))
    print("Wrote results.json (strict RFC 8259).")
    verify_only()


if __name__ == "__main__":
    main()
