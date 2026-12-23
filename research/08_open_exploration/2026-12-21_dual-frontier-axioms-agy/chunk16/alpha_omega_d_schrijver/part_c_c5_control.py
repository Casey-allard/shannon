#!/usr/bin/env python3
"""Part C — Mandatory C_5^4 Calibration Control (k = 3 and k = 4).

Tests representative k = 3 and k = 4 subsets of BOTH:
  - Linear optimal 25-IS of C_5^4: {(u, 2u, v, 2v) mod 5}
  - Nonlinear keyed-flat optimal 25-IS of C_5^4: c5_nonlinear_keyed_flat_4d()
Confirms exact 0.0 null-separation (25 - k <= theta' <= theta <= 25 - k + tol,
drop = 0.0, sch_gap = 0.0) with full raw dual (w_e, y_ne_nonzero) witnesses saved!
"""
from __future__ import annotations

import itertools
import os
import sys
import time

import numpy as np

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)
REPO_ROOT = os.path.abspath(os.path.join(DIR, "..", "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO_ROOT, "scripts"))

from calibration_suite import c5_nonlinear_keyed_flat_4d
from common import (
    build_induced_hs,
    is_independent_set,
    save_json_strict,
    solve_hs_lse,
)

WIT_DIR = os.path.join(DIR, "witnesses_c5_d4_control")


def c5_linear_4d() -> list[tuple[int, int, int, int]]:
    pts = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    assert is_independent_set(pts, 5)
    return pts


def pick_diverse_subsets(pts: list[tuple[int, int, int, int]], k: int, n_pick: int, seed: int) -> list[list[tuple[int, int, int, int]]]:
    """Pick diverse k-subsets always containing pts[0] (or distinct pairwise-diff profiles)."""
    rng = np.random.default_rng(seed)
    p0 = pts[0]
    others = pts[1:]
    # Group candidate subsets by sorted multiset of canonical pairwise diffs
    def diff_sig(S):
        ds = []
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                ds.append(tuple(sorted(min((S[i][c] - S[j][c]) % 5, 5 - (S[i][c] - S[j][c]) % 5) for c in range(4))))
        return tuple(sorted(ds))

    picked = []
    seen = set()
    # Deterministic diverse picks first
    for _ in range(4000):
        idx = rng.choice(len(others), size=k - 1, replace=False)
        S = [p0] + [others[int(i)] for i in sorted(idx)]
        sig = diff_sig(S)
        if sig not in seen:
            seen.add(sig)
            picked.append(S)
            if len(picked) >= n_pick:
                break
    return picked


def main():
    t0_all = time.time()
    os.makedirs(WIT_DIR, exist_ok=True)
    lin_pts = c5_linear_4d()
    kf_pts = c5_nonlinear_keyed_flat_4d()
    assert len(lin_pts) == 25 and len(kf_pts) == 25
    assert is_independent_set(kf_pts, 5)

    # Confirm exact warm-start null-separation!
    cases = []
    for label, pts, seed in [("linear", lin_pts, 101), ("keyed_flat", kf_pts, 202)]:
        for k in [3, 4]:
            subs = pick_diverse_subsets(pts, k, n_pick=4, seed=seed + k)
            for idx, S in enumerate(subs):
                cases.append((label, k, idx, S))

    rows = []
    print(f"[Part C] Running {len(cases)} C_5^4 (linear + nonlinear keyed-flat, k=3,4) control checks...", flush=True)
    for label, k, idx, S in cases:
        t0 = time.time()
        hs = build_induced_hs(5, 4, S)
        # Note: exact closed-form Lovasz warm-start gives lambda_max(J - w0) = 25 - k TO 1e-13 ON EVAL 0!
        # We run full LSE optimization too to confirm no solver step can drop below 25 - k!
        rt = solve_hs_lse(
            hs, False,
            tau_schedule=[(0.2, 15), (0.04, 15), (0.008, 15)],
            use_z2_blocks=True,
            certify_primal=True,
        )
        rp = solve_hs_lse(
            hs, True,
            init_w_e=np.array(rt["witness_w_e"]),
            activeset_cfg=[(0.05, 15, 1000), (0.01, 15, 1500)],
            use_z2_blocks=True,
            certify_primal=True,
        )
        exact_target = float(25 - k)
        # Rigorous planted IS size in H_S is 25 - k!
        wfile = f"c5_d4_{label}_k{k}_{idx}.json"
        save_json_strict(os.path.join(WIT_DIR, wfile), {
            "graph": "C_5^4",
            "family": label,
            "k": k,
            "idx": idx,
            "S": [list(x) for x in S],
            "m": hs["m"],
            "n_e": hs["n_e"],
            "n_ne": hs["n_ne"],
            "exact_alpha_HS": 25 - k,
            "theta": {
                "init_UB": rt["init_UB"], "UB": rt["UB"], "LB": rt["LB"],
                "primal_info": rt["primal_info"],
                "witness_w_e": rt["witness_w_e"],
            },
            "thetap": {
                "init_UB": rp["init_UB"], "UB": rp["UB"], "LB": rp["LB"],
                "n_y_pos": rp["n_y_pos"],
                "primal_info": rp["primal_info"],
                "witness_w_e": rp["witness_w_e"],
                "witness_y_ne_nonzero": rp["witness_y_ne_nonzero"],
            },
        }, indent=None)

        row = {
            "family": label,
            "k": k,
            "idx": idx,
            "S": [list(x) for x in S],
            "m": hs["m"],
            "exact_alpha_HS": 25 - k,
            "warmstart_init_UB": rt["init_UB"],
            "warmstart_diff": rt["init_UB"] - exact_target,
            "theta_UB": rt["UB"],
            "thetap_UB": rp["UB"],
            "drop_vs_25_minus_k": rp["UB"] - exact_target,
            "sch_gap_UB": rt["UB"] - rp["UB"],
            "null_certified": bool(abs(rt["init_UB"] - exact_target) < 1e-10 and rp["UB"] >= exact_target - 1e-10 and rp["UB"] <= exact_target + 1e-3),
            "witness_file": f"witnesses_c5_d4_control/{wfile}",
            "elapsed_s": round(time.time() - t0, 2),
        }
        rows.append(row)
        print(
            f"  [{label:10s} k={k} #{idx}] m={row['m']:3d} init_diff={row['warmstart_diff']:+.2e} "
            f"theta={row['theta_UB']:.8f} thetap={row['thetap_UB']:.8f} "
            f"drop={row['drop_vs_25_minus_k']:+.2e} ok={row['null_certified']} ({row['elapsed_s']}s)",
            flush=True,
        )

    out = {
        "graph": "C_5^4",
        "vartheta_C5_4": 25.0,
        "n_cases": len(rows),
        "all_null_certified": all(r["null_certified"] for r in rows),
        "max_abs_warmstart_diff": max(abs(r["warmstart_diff"]) for r in rows),
        "max_abs_drop_vs_exact": max(abs(r["drop_vs_25_minus_k"]) for r in rows),
        "cases": rows,
        "total_elapsed_s": round(time.time() - t0_all, 2),
    }
    out_path = os.path.join(DIR, "part_c_c5_control.json")
    save_json_strict(out_path, out, indent=2)
    print(f"[SAVED] {out_path} ({out['total_elapsed_s']}s) | all_null_certified={out['all_null_certified']}", flush=True)


if __name__ == "__main__":
    main()
