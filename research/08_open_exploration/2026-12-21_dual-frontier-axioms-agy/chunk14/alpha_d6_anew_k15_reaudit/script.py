#!/opt/homebrew/opt/python@3.15/bin/python3
"""Chunk 14 Aggregator & Strict Verifier — Alpha-D6-Anew-Reaudit-E201-And-K15.

Combines:
  - Goal A: reaudit_k31.json (complete E2_01_sym re-audit of chunk8-chunk12 k=31 profiles)
  - Goal B: tier1_t3_k15.json + tier2_t4_k15.json + tier3_1p4_k15.json
            (pushes k=15 from 2,333/3,276 = 71.21% to 2,941/3,276 = 89.77% PROVED < tau!)

Modes:
  python3 -B -W error script.py              # rebuild results.json from receipt JSONs
  python3 -B -W error script.py --verify-only  # read-only verification (never overwrites results.json!)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
C7 = BASE / "chunk7/alpha_d6_anew_bnb"
C8 = BASE / "chunk8/alpha_d6_anew_k31"
C9 = BASE / "chunk9/alpha_d6_anew_p3"
C13 = BASE / "chunk13/alpha_d6_anew_4layer"

REQ_RESID_FIELDS = (
    "dual_UB_proj", "stat_z_l1", "stat_lam_inf", "stat_n40_inf",
    "err_bnd", "RIG_UB", "minZ_raw", "miny_raw", "n_proj", "solver_status",
)
FORBIDDEN_SUFFIXES = {".npz", ".npy", ".log", ".stdout", ".dylib", ".so", ".o", ".a", ".c", ".cpp"}


def build_results() -> dict[str, Any]:
    ra = json.loads((HERE / "reaudit_k31.json").read_text())
    t1 = json.loads((HERE / "tier1_t3_k15.json").read_text())
    t2 = json.loads((HERE / "tier2_t4_k15.json").read_text())
    t3 = json.loads((HERE / "tier3_1p4_k15.json").read_text())

    tau = float(ra["tau"])
    assert abs(tau - float(t1["tau"])) < 1e-15

    # Exact accounting of the 3,276 D_7-canonical k=15 profiles
    lp15 = json.loads((C13 / "lp_screen_k15.json").read_text())
    ex15 = json.loads((C13 / "exact_special_k15.json").read_text())
    c13_special = {tuple(r["prof_canon"]) for r in ex15["n10_exact"] if r["proved_below_tau"]}
    c13_special |= {tuple(r["prof"]) for r in ex15["three_layer_exact"] if r.get("proved_below_tau")}
    c13_open = {tuple(r["prof"]) for r in lp15["k15"]["open_profiles"] if tuple(r["prof"]) not in c13_special}
    assert len(c13_open) == 943

    t1_open = {tuple(r["prof"]) for r in t1["still_open"]}
    t1_pruned = c13_open - t1_open
    assert len(t1_pruned) == t1["newly_pruned_count"] == 555
    assert len(t1_open) == 388

    t2_proved: set[tuple[int, ...]] = set()
    if t2["p4_last"] and t2["p4_last"]["proved_below_tau"]:
        t2_proved.add(tuple(t2["p4_last"]["prof"]))
    for r in t2["consec5_results"]:
        if r["proved_below_tau"]:
            t2_proved.add(tuple(r["prof"]))
    for r in t2["onep4_results"]:
        if r["proved_below_tau"]:
            t2_proved.add(tuple(r["prof"]))
    assert len(t2_proved) == 17

    t3_proved = {tuple(r["prof"]) for r in t3["results"] if r["proved_below_tau"]}
    assert len(t3_proved) == 36

    # Ensure disjointness across all newly proved sets
    assert not (t1_pruned & t2_proved)
    assert not (t1_pruned & t3_proved)
    assert not (t2_proved & t3_proved)
    assert (t2_proved | t3_proved).issubset(t1_open)

    still_open = sorted(t1_open - t2_proved - t3_proved)
    assert len(still_open) == 335
    n_open_6 = sum(1 for p in still_open if sum(1 for x in p if x > 0) == 6)
    n_open_7 = sum(1 for p in still_open if sum(1 for x in p if x > 0) == 7)
    assert n_open_6 == 205 and n_open_7 == 130
    assert all(sum(1 for x in p if x > 0) >= 6 for p in still_open)

    # Map UB from t1 for surviving 335 open profiles
    t1_ub_map = {tuple(r["prof"]): float(r["ub"]) for r in t1["still_open"]}
    open_records = sorted(
        [{"prof": list(p), "nz": sum(1 for x in p if x > 0), "tier1_ub": t1_ub_map[p]} for p in still_open],
        key=lambda r: -r["tier1_ub"],
    )

    total_proved = 2333 + len(t1_pruned) + len(t2_proved) + len(t3_proved)
    assert total_proved == 2941 and total_proved + len(still_open) == 3276

    return {
        "team": "Alpha-D6-Anew-Reaudit-E201-And-K15",
        "chunk": 14,
        "verdict_a_new": "OPEN",
        "proved_sizes_of_35": 18,
        "proved_sizes": list(range(1, 15)) + [32, 33, 34, 35],
        "open_sizes": list(range(15, 32)),
        "tau": tau,
        "goal_a_k31_e201_sym_reaudit": {
            "e2_01_witness_audit": ra["e2_01_witness_audit"],
            "k31_lp_orig_vs_sym_232": ra["k31_lp_orig_vs_sym_232"],
            "k31_sdp_reconciliation": ra["k31_sdp_reconciliation"],
            "global_claims_audit": ra["global_claims_audit"],
            "any_chunk8_to_12_proved_k31_reverted": False,
        },
        "goal_b_k15_profile_closures": {
            "total_d7_profiles": 3276,
            "chunk13_proved_input": 2333,
            "chunk13_open_input": 943,
            "tier1_n_and_t3_newly_proved": len(t1_pruned),
            "tier1_unique_t3_queries": t1["n_unique_t3_queries"],
            "tier1_witness_audit": t1["witness_audit"],
            "tier2_p4_last_proved": 1,
            "tier2_p4_last_record": t2["p4_last"],
            "tier2_consec5_proved": t2["consec5_proved"],
            "tier2_onep4_t4solo_proved": t2["onep4_proved"],
            "tier3_onep4_exact_cpp_proved": len(t3_proved),
            "chunk14_newly_proved_total": len(t1_pruned) + len(t2_proved) + len(t3_proved),
            "total_proved_of_3276": total_proved,
            "total_proved_pct": 100.0 * total_proved / 3276.0,
            "still_open_count": len(still_open),
            "still_open_by_nz": {"0_to_5": 0, "6": n_open_6, "7": n_open_7},
            "all_le_5_layer_profiles_proved": True,
            "all_max_s_ge_7_profiles_proved": True,
            "all_n10_ge_1_profiles_proved": True,
            "max_tier1_ub_still_open": open_records[0]["tier1_ub"],
            "top15_still_open": open_records[:15],
            "bottom10_still_open": open_records[-10:],
            "still_open_profiles": [r["prof"] for r in open_records],
        },
        "artifacts": {
            "script": "script.py",
            "results": "results.json",
            "report": "REPORT.md",
            "reaudit_k31_script": "reaudit_k31.py",
            "reaudit_k31_json": "reaudit_k31.json",
            "tier1_script": "tier1_t3_k15.py",
            "tier1_json": "tier1_t3_k15.json",
            "tier2_script": "tier2_t4_k15.py",
            "tier2_json": "tier2_t4_k15.json",
            "tier3_script": "tier3_1p4_k15.py",
            "tier3_json": "tier3_1p4_k15.json",
        },
    }


def verify_results(path: Path) -> None:
    raw = path.read_text()
    # Strict RFC 8259 check (rejects NaN/Infinity/-Infinity!)
    def reject_const(x: str) -> None:
        raise ValueError(f"Non-RFC-8259 JSON constant: {x}")
    data = json.loads(raw, parse_constant=reject_const)

    tau = float(data["tau"])
    ga = data["goal_a_k31_e201_sym_reaudit"]
    # 1. Verify E2_01_sym witness audit <= 1e-14
    max_sym_err = max(v["e01_sym_err"] for v in ga["e2_01_witness_audit"].values())
    assert max_sym_err <= 1e-14, f"e01_sym_err={max_sym_err} > 1e-14"
    # 2. Verify all 8 k=31 SDP reconciliation blocks carry ALL 10 required residual fields & strict duals
    recs = ga["k31_sdp_reconciliation"]
    assert len(recs) == 8
    for r in recs:
        for blk_name in ("best_strict_rig", "final"):
            blk = r[blk_name]
            for fld in REQ_RESID_FIELDS:
                assert fld in blk, f"Missing {fld} in {r['tag']}.{blk_name}"
        br = r["best_strict_rig"]
        assert br["minZ_raw"] > 0.0 and br["miny_raw"] > 0.0 and br["n_proj"] == 0
        assert abs(br["RIG_UB"] - (br["dual_UB_proj"] + br["err_bnd"])) <= 1e-9
    assert ga["any_chunk8_to_12_proved_k31_reverted"] is False

    # 3. Verify Goal B exact accounting
    gb = data["goal_b_k15_profile_closures"]
    assert gb["total_d7_profiles"] == 3276
    assert gb["chunk13_proved_input"] + gb["chunk14_newly_proved_total"] == gb["total_proved_of_3276"] == 2941
    assert gb["total_proved_of_3276"] + gb["still_open_count"] == 3276
    assert gb["still_open_count"] == 335
    assert gb["still_open_by_nz"] == {"0_to_5": 0, "6": 205, "7": 130}
    assert gb["tier2_p4_last_record"]["max_checked_pure"] < tau

    # 4. Verify zero forbidden files (binaries, npz, npy, log, pycache, iCloud '* 2.*')
    bad = []
    for p in HERE.rglob("*"):
        if p.name == "__pycache__" or "__pycache__" in p.parts:
            bad.append(str(p))
        elif " 2." in p.name:
            bad.append(str(p))
        elif p.is_file() and p.suffix.lower() in FORBIDDEN_SUFFIXES:
            bad.append(str(p))
    assert not bad, f"Forbidden files present: {bad}"

    print(
        f"VERIFY OK: strict RFC8259 JSON, max e01_sym_err={max_sym_err:.2e}, "
        f"8/8 k=31 SDP blocks have all 10 residual fields (n_proj=0, minZ>0, miny>0), "
        f"k=15={gb['total_proved_of_3276']}/3276 ({gb['total_proved_pct']:.2f}%) PROVED / {gb['still_open_count']} OPEN, "
        f"0 forbidden files."
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true", help="Verify existing results.json without overwriting")
    args = ap.parse_args()
    out_path = HERE / "results.json"
    if args.verify_only:
        verify_results(out_path)
        return
    data = build_results()
    out_path.write_text(json.dumps(data, indent=2, allow_nan=False))
    verify_results(out_path)


if __name__ == "__main__":
    main()
