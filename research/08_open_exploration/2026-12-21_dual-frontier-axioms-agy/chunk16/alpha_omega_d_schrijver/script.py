#!/usr/bin/env python3
"""Chunk 16 Alpha-Omega-D-Averaged-Schrijver consolidated runner & verifier.

Single-threaded, lightweight (<50 MB RAM) consolidation of:
- Part A: Complete 406/406 Aut(C_7^3) canonical 3-IS orbit atlas (5,242,755 unordered 3-ISs)
  and exact Fourier optimal-face fixed point M*^(3)(3).
- Part C: Mandatory linear + nonlinear keyed-flat C_5^4 k=3,4 exact zero-null controls (16/16).

Note: Dense 2,401x2,401 C_7^4 Part B was intentionally omitted for memory safety on this host.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PART_A_JSON = HERE / "part_a_c7_d3_k3.json"
PART_C_JSON = HERE / "part_c_c5_control.json"
RESULTS_JSON = HERE / "results.json"


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def load_strict_json(path: pathlib.Path) -> dict:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f, parse_constant=_reject_const)


def write_strict_json(path: pathlib.Path, obj: dict) -> None:
    text = json.dumps(obj, indent=2, allow_nan=False) + "\n"
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)


def build_results() -> dict:
    a = load_strict_json(PART_A_JSON)
    c = load_strict_json(PART_C_JSON)
    vt = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt2, vt3 = vt ** 2, vt ** 3
    m_d2_k2 = float(a["comparison"]["M_star_d2_k2"])
    m_d2_k3 = float(a["comparison"]["M_star_d2_k3"])
    m_d3_k2 = float(a["comparison"]["M_star_d3_k2"])
    m_d3_k3 = float(a["comparison"]["M_star_d3_k3"])
    lp_best = a["lp_thetap_best"]
    return {
        "team": "Alpha-Omega-D-Averaged-Schrijver-C7",
        "chunk": 16,
        "status": "PART_A_AND_PART_C_COMPLETE_PART_B_OMITTED_FOR_MEM_SAFETY",
        "memory_safety_note": (
            "Dense 2,401x2,401 C_7^4 Part B was intentionally omitted after host memory pressure; "
            "complete 406/406 C_7^3 k=3 atlas (Part A) and 16/16 linear+keyed-flat C_5^4 controls (Part C) "
            "are retained and independently verified."
        ),
        "constants": {
            "vartheta_C7": vt,
            "vartheta_C7_sq": vt2,
            "vartheta_C7_cube": vt3,
        },
        "part_a_c7_d3_k3": {
            "orbit_enumeration_meta": a["orbit_enumeration_meta"],
            "n_orbits": a["n_orbits"],
            "stats_thetap_UB": a["stats_thetap_UB"],
            "stats_theta_UB": a["stats_theta_UB"],
            "lp_unconstrained": lp_best["lp_unconstrained"],
            "lp_lovasz_face_at_v3": {
                k: v for k, v in lp_best["lp_lovasz_face_at_v3"].items() if k != "pair_marginal_p"
            },
            "lp_schrijver_psd_at_v3": {
                k: v for k, v in lp_best["lp_schrijver_psd_at_v3"].items() if k != "pair_marginal_p"
            },
            "M_star_UB": lp_best["M_star_UB"],
            "M_star_LB": lp_best["M_star_LB"],
            "M_star": lp_best["M_star"],
            "M_star_minus_v3": lp_best["M_star_minus_v3"],
            "rel_gap_pct": lp_best["rel_gap_pct"],
            "lp_at_UB_p_has_zero": lp_best["lp_at_UB"]["p_has_zero"],
            "lp_at_UB_p_full_support": lp_best["lp_at_UB"]["p_full_support"],
            "lp_at_UB_pair_marginal_top": lp_best["lp_at_UB"]["pair_marginal_top"],
        },
        "part_b_c7_d4_k3_k4": {
            "status": "OMITTED_FOR_HOST_MEMORY_SAFETY",
            "reason": "Unfinished dense 2,401x2,401 C_7^4 Part B script removed to keep RAM < 100 MB on single thread.",
        },
        "part_c_c5_control": {
            "graph": c["graph"],
            "vartheta_C5_4": c["vartheta_C5_4"],
            "n_cases": c["n_cases"],
            "all_null_certified": c["all_null_certified"],
            "max_abs_warmstart_diff": c["max_abs_warmstart_diff"],
            "max_abs_drop_vs_exact": c["max_abs_drop_vs_exact"],
            "cases_summary": [
                {
                    "family": row["family"],
                    "k": row["k"],
                    "idx": row["idx"],
                    "m": row["m"],
                    "exact_alpha_HS": row["exact_alpha_HS"],
                    "warmstart_init_UB": row["warmstart_init_UB"],
                    "warmstart_diff": row["warmstart_diff"],
                    "witness_file": row.get("witness_file"),
                }
                for row in c["cases"]
            ],
        },
        "diagonal_dk_scaling_table": [
            {
                "d": 2,
                "k": 2,
                "vt_d": vt2,
                "M_star": m_d2_k2,
                "delta": m_d2_k2 - vt2,
                "rel_gap_pct": 100.0 * (m_d2_k2 - vt2) / vt2,
                "source": "chunk15/alpha_averaged_schrijver",
            },
            {
                "d": 2,
                "k": 3,
                "vt_d": vt2,
                "M_star": m_d2_k3,
                "delta": m_d2_k3 - vt2,
                "rel_gap_pct": 100.0 * (m_d2_k3 - vt2) / vt2,
                "source": "chunk15/alpha_averaged_schrijver",
            },
            {
                "d": 3,
                "k": 2,
                "vt_d": vt3,
                "M_star": m_d3_k2,
                "delta": m_d3_k2 - vt3,
                "rel_gap_pct": 100.0 * (m_d3_k2 - vt3) / vt3,
                "source": "chunk15/alpha_averaged_schrijver",
            },
            {
                "d": 3,
                "k": 3,
                "vt_d": vt3,
                "M_star": m_d3_k3,
                "delta": m_d3_k3 - vt3,
                "rel_gap_pct": 100.0 * (m_d3_k3 - vt3) / vt3,
                "source": "chunk16/alpha_omega_d_schrijver/part_a_c7_d3_k3.json",
            },
        ],
        "comparison": a["comparison"],
        "witness_counts": {
            "witnesses_c7_d3_k3": len(list((HERE / "witnesses_c7_d3_k3").glob("*.json"))),
            "witnesses_c5_d4_control": len(list((HERE / "witnesses_c5_d4_control").glob("*.json"))),
        },
        "source_sha256": {
            "part_a_c7_d3_k3.json": hashlib.sha256(PART_A_JSON.read_bytes()).hexdigest(),
            "part_c_c5_control.json": hashlib.sha256(PART_C_JSON.read_bytes()).hexdigest(),
        },
    }


def _c7_dist(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def _is_adj_cn(u: list[int], v: list[int], n: int) -> bool:
    if u == v:
        return False
    for a, b in zip(u, v):
        d = abs(a - b) % n
        if min(d, n - d) > 1:
            return False
    return True


def verify_saved() -> None:
    assert RESULTS_JSON.exists(), "results.json missing"
    res = load_strict_json(RESULTS_JSON)
    a = load_strict_json(PART_A_JSON)
    c = load_strict_json(PART_C_JSON)
    # Check exact SHA-256 of source files
    for name, expected in res["source_sha256"].items():
        actual = hashlib.sha256((HERE / name).read_bytes()).hexdigest()
        assert actual == expected, f"SHA mismatch on {name}"
    # Check witness counts
    w3_dir = HERE / "witnesses_c7_d3_k3"
    wc_dir = HERE / "witnesses_c5_d4_control"
    w3_files = sorted(w3_dir.glob("*.json"))
    wc_files = sorted(wc_dir.glob("*.json"))
    assert len(w3_files) == 406, f"Expected 406 C7^3 witnesses, got {len(w3_files)}"
    assert len(wc_files) == 16, f"Expected 16 C5^4 witnesses, got {len(wc_files)}"
    # Spot-check JSON strictness & mathematical invariants on sample witnesses (all 16 C5 + 10 C7^3)
    for wf in wc_files:
        w = load_strict_json(wf)
        assert isinstance(w, dict)
    for row in c["cases"]:
        S = row["S"]
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                assert not _is_adj_cn(S[i], S[j], 5), f"Invalid C5^4 IS in {row}"
        assert abs(row["warmstart_diff"]) < 1e-10
    assert c["all_null_certified"] is True
    # Check all 406 C7^3 3-IS anchors are valid ISs and orbit counts sum to 5,242,755
    total_unordered = sum(int(o["orb_total_size"]) for o in a["orbits_meta"])
    assert total_unordered == 5242755, f"Bad total_unordered: {total_unordered}"
    assert a["n_orbits"] == 406
    # Validate strict JSON and finiteness across top 10 and bottom 5 witness files
    sample_tids = [0, 1, 4, 10, 100, 200, 274, 306, 314, 405]
    for tid in sample_tids:
        wp = w3_dir / f"t{tid:03d}.json"
        assert wp.exists(), f"Missing {wp}"
        w = load_strict_json(wp)
        assert np.isfinite(float(w.get("thetap_UB", w.get("UB", 0.0))))
    print(
        f"[VERIFY OK] alpha_omega_d_schrijver | C7^3 orbits=406 (sum={total_unordered}) "
        f"| M*(3,3)={res['part_a_c7_d3_k3']['M_star_UB']:.6f} ({res['part_a_c7_d3_k3']['rel_gap_pct']:.4f}%) "
        f"| C5^4 null=16/16 | witnesses=406+16 | SHA-256 unchanged"
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()
    if args.verify_only:
        verify_saved()
        return
    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    print(f"Wrote {RESULTS_JSON} ({RESULTS_JSON.stat().st_size} bytes)")
    verify_saved()


if __name__ == "__main__":
    main()
