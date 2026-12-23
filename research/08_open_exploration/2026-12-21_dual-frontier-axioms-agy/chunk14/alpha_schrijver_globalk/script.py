#!/usr/bin/env python3
"""Chunk 14 (Team Alpha-Schrijver-Global-K-Scaling) unified runner & verifier.

Evaluates Lovasz theta(H(U_k)) and Schrijver theta'(H(U_k)) on symmetric
k-anchor independent sets U_k in C_7^d (d = 3, 4, 5) and C_5^d (d = 3, 4, 5)
where H(U_k) = C_n^d \\ N[U_k].

Exact solver dispatch:
  - tot_vars <= 2800: CVXPY + CLARABEL (1e-9..1e-10 primal/dual certified optimum)
  - tot_vars >  2800: Multiplicity-weighted active-set LSE L-BFGS-B (Frobenius-preconditioned)

Every witness JSON is strict RFC 8259 (allow_nan=False) containing full raw
primal Z_tilde and dual (W_e, Y_ne) orbit arrays plus all residual components.

Usage:
  python3 -B -W error script.py --run                 # run all missing/selected cases & write results.json
  python3 -B -W error script.py --run --only a,b      # run subset (updates results.json)
  python3 -B -W error script.py --build-results       # rebuild results.json from existing witness JSONs
  python3 -B -W error script.py --verify-only         # re-verify all witnesses without touching results.json
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)

from globalk_sym import (
    ExactSubgroupTransform,
    solve_clarabel,
    solve_lse_lbfgsb,
    vartheta_cn,
    verify_dual_witness,
    verify_primal_witness,
)


def span(gens: list[tuple[int, ...]], n: int, d: int) -> list[tuple[int, ...]]:
    U = set()
    for cs in itertools.product(range(n), repeat=len(gens)):
        U.add(tuple(sum(cs[i] * gens[i][c] for i in range(len(gens))) % n for c in range(d)))
    return sorted(U)


def cosets(gens: list[tuple[int, ...]], shifts: list[tuple[int, ...]], n: int, d: int) -> list[tuple[int, ...]]:
    base = span(gens, n, d)
    U = set()
    for s in shifts:
        for u in base:
            U.add(tuple((u[c] + s[c]) % n for c in range(d)))
    return sorted(U)


def refl_inv(neg_coords: tuple[int, ...], shifts: dict[int, int], d: int):
    """Build affine involution flipping ALL coordinates with optional shift r_c on coord c."""
    p = tuple(range(d))
    s = tuple(-1 if c in neg_coords else 1 for c in range(d))
    b = tuple(shifts.get(c, 0) for c in range(d))
    return (p, s, b)


def build_case_specs() -> list[dict]:
    """Complete Goal A (C_7^d) and Goal B (C_5^d) benchmark matrix."""
    specs = [
        # ---- Goal A: C_7^2 hypercube anchor ----
        {
            "id": "c7_d2_k4_03sq",
            "family": "C7_hypercube_03d",
            "n": 7, "d": 2,
            "desc": "Disjoint-nbhd square {0,3}^2 (d_inf=3, ovlp=0, B_2)",
            "U": list(itertools.product((0, 3), repeat=2)),
            "mode": "hyperoct", "cfg": {"subgroup": "B", "refl": 3},
        },
        # ---- Goal A: C_7^3 ----
        {
            "id": "c7_d3_k4_3w1",
            "family": "C7_d3_pack_S3",
            "n": 7, "d": 3,
            "desc": "S_3 orbit {000, 300, 030, 003}",
            "U": [(0, 0, 0), (3, 0, 0), (0, 3, 0), (0, 0, 3)],
            "mode": "hyperoct", "cfg": {"subgroup": "S", "refl": 0},
            "lse_theta": [(0.2, 80, 0), (0.04, 80, 0), (0.008, 100, 0), (0.0015, 100, 0)],
            "lse_thetap": [(0.2, 80, 3000), (0.04, 100, 3000), (0.008, 120, -1), (0.0015, 120, -1)],
        },
        {
            "id": "c7_d3_k5_3w1_333",
            "family": "C7_d3_pack_S3",
            "n": 7, "d": 3,
            "desc": "S_3 orbit {000, 300, 030, 003, 333}",
            "U": [(0, 0, 0), (3, 0, 0), (0, 3, 0), (0, 0, 3), (3, 3, 3)],
            "mode": "hyperoct", "cfg": {"subgroup": "S", "refl": 0},
            "lse_theta": [(0.2, 80, 0), (0.04, 80, 0), (0.008, 100, 0), (0.0015, 100, 0)],
            "lse_thetap": [(0.2, 80, 3000), (0.04, 100, 3000), (0.008, 120, -1), (0.0015, 120, -1)],
        },
        {
            "id": "c7_d3_k7_123",
            "family": "C7_linear_1D_min3",
            "n": 7, "d": 3,
            "desc": "Linear 1D code <(1,2,3)> (d_inf=3, ovlp=0)",
            "U": span([(1, 2, 3)], 7, 3),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 3)]},
        },
        {
            "id": "c7_d3_k7_122",
            "family": "C7_linear_1D_ovlp",
            "n": 7, "d": 3,
            "desc": "Linear 1D code <(1,2,2)> (ovlp=14)",
            "U": span([(1, 2, 2)], 7, 3),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 2)]},
        },
        {
            "id": "c7_d3_k7_121",
            "family": "C7_linear_1D_ovlp",
            "n": 7, "d": 3,
            "desc": "Linear 1D code <(1,2,1)> (ovlp=28)",
            "U": span([(1, 2, 1)], 7, 3),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 1)]},
        },
        {
            "id": "c7_d3_k7_120",
            "family": "C7_linear_1D_prod",
            "n": 7, "d": 3,
            "desc": "Linear 1D code <(1,2,0)> (H = C_7^2 x P_4, exact 2*theta^2)",
            "U": span([(1, 2, 0)], 7, 3),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 0)]},
            "closed_form": 2.0 * (vartheta_cn(7) ** 2),
        },
        {
            "id": "c7_d3_k8_03cube",
            "family": "C7_hypercube_03d",
            "n": 7, "d": 3,
            "desc": "Disjoint-nbhd cube {0,3}^3 (d_inf=3, ovlp=0, B_3)",
            "U": list(itertools.product((0, 3), repeat=3)),
            "mode": "hyperoct", "cfg": {"subgroup": "B", "refl": 3},
        },
        {
            "id": "c7_d3_k14_123_c003",
            "family": "C7_coset_union",
            "n": 7, "d": 3,
            "desc": "2 cosets <(1,2,3)> + {(0,0,0),(0,0,3)}",
            "U": cosets([(1, 2, 3)], [(0, 0, 0), (0, 0, 3)], 7, 3),
            "mode": "none", "cfg": {},
        },
        {
            "id": "c7_d3_k21_123_c021",
            "family": "C7_coset_union",
            "n": 7, "d": 3,
            "desc": "3 cosets <(1,2,3)> + {(0,0,0),(0,2,1),(0,5,6)} (vertex-transitive!)",
            "U": cosets([(1, 2, 3)], [(0, 0, 0), (0, 2, 1), (0, 5, 6)], 7, 3),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 3)]},
        },
        # ---- Goal A: C_7^4 ----
        {
            "id": "c7_d4_k5_3w1",
            "family": "C7_d4_pack_S4",
            "n": 7, "d": 4,
            "desc": "S_4 orbit {0000, 3-weight1} (d_inf=3, ovlp=0)",
            "U": [(0, 0, 0, 0), (3, 0, 0, 0), (0, 3, 0, 0), (0, 0, 3, 0), (0, 0, 0, 3)],
            "mode": "hyperoct", "cfg": {"subgroup": "S", "refl": 0},
            "lse_theta": [(0.5, 80, 0), (0.1, 100, 0), (0.02, 120, 0), (0.005, 120, 0)],
            "lse_thetap": [(0.5, 60, 8000), (0.1, 80, 12000), (0.02, 100, 15000), (0.005, 100, 15000)],
        },
        {
            "id": "c7_d4_k7_1230",
            "family": "C7_linear_1D_min3",
            "n": 7, "d": 4,
            "desc": "Linear 1D code <(1,2,3,0)> (d_inf=3, ovlp=0, |G|=84)",
            "U": span([(1, 2, 3, 0)], 7, 4),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 3, 0)]},
            "lse_theta": [(0.5, 80, 0), (0.1, 100, 0), (0.02, 120, 0), (0.004, 150, 0), (0.001, 150, 0)],
            "lse_thetap": [(0.5, 60, 5000), (0.1, 80, 8000), (0.02, 120, 10000), (0.004, 150, 12000), (0.001, 150, -1)],
        },
        {
            "id": "c7_d4_k8_03even",
            "family": "C7_d4_pack_D4",
            "n": 7, "d": 4,
            "desc": "Even-parity {0,3}^4 (d_inf=3, ovlp=0, D_4)",
            "U": [v for v in itertools.product((0, 3), repeat=4) if (sum(v) // 3) % 2 == 0],
            "mode": "hyperoct", "cfg": {"subgroup": "D", "refl": 3},
            "lse_theta": [(0.5, 80, 0), (0.1, 100, 0), (0.02, 120, 0), (0.004, 150, 0), (0.001, 150, 0)],
            "lse_thetap": [(0.5, 60, 4000), (0.1, 80, 6000), (0.02, 120, -1), (0.004, 150, -1), (0.001, 150, -1)],
        },
        {
            "id": "c7_d4_k14_1230_c0003",
            "family": "C7_coset_union",
            "n": 7, "d": 4,
            "desc": "2 cosets <(1,2,3,0)> + {(0,0,0,0),(0,0,0,3)} (d_inf=3, ovlp=0!)",
            "U": cosets([(1, 2, 3, 0)], [(0, 0, 0, 0), (0, 0, 0, 3)], 7, 4),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 3, 0)], "inv_elem": refl_inv((0, 1, 2, 3), {3: 3}, 4)},
            "lse_theta": [(0.5, 80, 0), (0.1, 100, 0), (0.02, 120, 0), (0.004, 150, 0), (0.001, 150, 0)],
            "lse_thetap": [(0.5, 60, 6000), (0.1, 80, 10000), (0.02, 120, 12000), (0.004, 150, 15000), (0.001, 150, 15000)],
        },
        {
            "id": "c7_d4_k16_03hyp",
            "family": "C7_hypercube_03d",
            "n": 7, "d": 4,
            "desc": "Disjoint-nbhd hypercube {0,3}^4 (d_inf=3, ovlp=0, B_4)",
            "U": list(itertools.product((0, 3), repeat=4)),
            "mode": "hyperoct", "cfg": {"subgroup": "B", "refl": 3},
        },
        {
            "id": "c7_d4_k21_1230_c00024",
            "family": "C7_coset_union",
            "n": 7, "d": 4,
            "desc": "3 cosets <(1,2,3,0)> + {(0,0,0,0),(0,0,0,2),(0,0,0,4)} (H = H_123 x C_7, exact 21*theta)",
            "U": cosets([(1, 2, 3, 0)], [(0, 0, 0, 0), (0, 0, 0, 2), (0, 0, 0, 4)], 7, 4),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 3, 0)], "inv_elem": refl_inv((0, 1, 2, 3), {3: 4}, 4)},
            "closed_form": 21.0 * vartheta_cn(7),
            "lse_theta": [(0.5, 80, 0), (0.1, 100, 0), (0.02, 120, 0), (0.004, 150, 0), (0.001, 150, 0)],
            "lse_thetap": [(0.5, 60, 5000), (0.1, 80, 8000), (0.02, 120, 10000), (0.004, 150, 12000), (0.001, 150, 12000)],
        },
        # ---- Goal A: C_7^5 k = 32 ({0,3}^5 B_5) and k = 49 (2D linear code!) ----
        {
            "id": "c7_d5_k32_03hyp",
            "family": "C7_hypercube_03d",
            "n": 7, "d": 5,
            "desc": "Disjoint-nbhd hypercube {0,3}^5 (d_inf=3, ovlp=0, B_5)",
            "U": list(itertools.product((0, 3), repeat=5)),
            "mode": "hyperoct", "cfg": {"subgroup": "B", "refl": 3},
            "lse_theta": [(1.0, 80, 0), (0.2, 120, 0), (0.04, 150, 0), (0.008, 250, 0), (0.0015, 350, 0)],
            "lse_thetap": [(0.1, 120, 6000), (0.02, 200, 10000), (0.004, 300, -1), (0.0008, 400, -1)],
        },
        {
            "id": "c7_d5_k49_12300_00123",
            "family": "C7_linear_2D_d5",
            "n": 7, "d": 5,
            "desc": "Linear 2D code <(1,2,3,0,0),(0,0,1,2,3)> (k=49, |V|=5880, |G|=98)",
            "U": span([(1, 2, 3, 0, 0), (0, 0, 1, 2, 3)], 7, 5),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 3, 0, 0), (0, 0, 1, 2, 3)], "skip_full_h0": True},
            "lse_theta": [(1.0, 60, 0), (0.2, 80, 0), (0.04, 100, 0), (0.008, 120, 0), (0.002, 120, 0)],
            "lse_thetap": [(1.0, 50, 8000), (0.2, 70, 12000), (0.04, 90, 15000), (0.008, 110, 18000), (0.002, 110, 18000)],
        },
        # ---- Goal B: C_5^3 Calibration Controls ----
        {
            "id": "c5_d3_k4_2w1",
            "family": "C5_d3_pack_S3",
            "n": 5, "d": 3,
            "desc": "S_3 orbit {000, 200, 020, 002}",
            "U": [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2)],
            "mode": "hyperoct", "cfg": {"subgroup": "S", "refl": 0},
        },
        {
            "id": "c5_d3_k4_02even",
            "family": "C5_d3_pack_D3",
            "n": 5, "d": 3,
            "desc": "Even-parity {0,2}^3 (D_3)",
            "U": [v for v in itertools.product((0, 2), repeat=3) if (sum(v) // 2) % 2 == 0],
            "mode": "hyperoct", "cfg": {"subgroup": "D", "refl": 2},
        },
        {
            "id": "c5_d3_k5_121",
            "family": "C5_linear_1D",
            "n": 5, "d": 3,
            "desc": "Linear 1D code <(1,2,1)>",
            "U": span([(1, 2, 1)], 5, 3),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 1)]},
        },
        {
            "id": "c5_d3_k5_120",
            "family": "C5_linear_1D_prod",
            "n": 5, "d": 3,
            "desc": "Linear 1D code <(1,2,0)> (H = C_5^2 x P_2, exact 5)",
            "U": span([(1, 2, 0)], 5, 3),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 0)]},
            "closed_form": 5.0,
        },
        # ---- Goal B: C_5^4 Calibration Controls ----
        {
            "id": "c5_d4_k5_2w1",
            "family": "C5_d4_pack_S4",
            "n": 5, "d": 4,
            "desc": "S_4 orbit {0000, 2-weight1}",
            "U": [(0, 0, 0, 0), (2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2)],
            "mode": "hyperoct", "cfg": {"subgroup": "S", "refl": 0},
            "lse_theta": [(0.2, 80, 0), (0.04, 100, 0), (0.008, 120, 0), (0.001, 120, 0)],
            "lse_thetap": [(0.2, 80, 2500), (0.04, 100, -1), (0.008, 120, -1), (0.001, 120, -1)],
        },
        {
            "id": "c5_d4_k5_1212",
            "family": "C5_linear_1D",
            "n": 5, "d": 4,
            "desc": "Linear 1D code <(1,2,1,2)> (non-product, |G|=80)",
            "U": span([(1, 2, 1, 2)], 5, 4),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 1, 2)]},
        },
        {
            "id": "c5_d4_k8_02even",
            "family": "C5_d4_pack_D4",
            "n": 5, "d": 4,
            "desc": "Even-parity {0,2}^4 (D_4)",
            "U": [v for v in itertools.product((0, 2), repeat=4) if (sum(v) // 2) % 2 == 0],
            "mode": "hyperoct", "cfg": {"subgroup": "D", "refl": 2},
        },
        {
            "id": "c5_d4_k10_1212_c0022",
            "family": "C5_coset_union",
            "n": 5, "d": 4,
            "desc": "2 cosets <(1,2,1,2)> + {(0,0,0,0),(0,0,2,2)}",
            "U": cosets([(1, 2, 1, 2)], [(0, 0, 0, 0), (0, 0, 2, 2)], 5, 4),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 2, 1, 2)], "inv_elem": refl_inv((0, 1, 2, 3), {2: 2, 3: 2}, 4)},
        },
        # ---- Goal B: C_5^5 k = 25 (2D linear code!) ----
        {
            "id": "c5_d5_k25_10212_01131",
            "family": "C5_linear_2D_d5",
            "n": 5, "d": 5,
            "desc": "Linear 2D code <(1,0,2,1,2),(0,1,1,3,1)> (k=25, |V|=500, |G|=50)",
            "U": span([(1, 0, 2, 1, 2), (0, 1, 1, 3, 1)], 5, 5),
            "mode": "linear_subgroup", "cfg": {"gens": [(1, 0, 2, 1, 2), (0, 1, 1, 3, 1)], "skip_full_h0": True},
        },
    ]
    return specs


def witness_path(case_id: str, mode_name: str) -> str:
    return os.path.join(BASE_DIR, f"{case_id}_{mode_name}.json")


def save_json_strict(path: str, obj: dict) -> None:
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, allow_nan=False)
    os.replace(tmp, path)


def run_one(spec: dict, force: bool = False) -> None:
    cid = spec["id"]
    n, d = spec["n"], spec["d"]
    U = spec["U"]
    k = len(U)
    ref = vartheta_cn(n) ** d - float(k)

    p_th = witness_path(cid, "theta")
    p_tp = witness_path(cid, "thetap")
    if not force and os.path.exists(p_th) and os.path.exists(p_tp):
        print(f"[SKIP] {cid} (both witness JSONs already exist)", flush=True)
        return

    print(f"=== [{cid}] {spec['desc']} (C_{n}^{d}, k={k}, ref={ref:.8f}) ===", flush=True)
    trf = ExactSubgroupTransform(n, d, U, spec["mode"], spec["cfg"], verbose=True)
    use_clarabel = trf.tot_vars <= 2800

    for mode_name, enforce_ne, out_p in [("theta", False, p_th), ("thetap", True, p_tp)]:
        if not force and os.path.exists(out_p):
            print(f"  [SKIP] {mode_name}", flush=True)
            continue
        if use_clarabel:
            res = solve_clarabel(trf, enforce_ne=enforce_ne, verbose=False)
        else:
            rounds = spec["lse_thetap"] if enforce_ne else spec["lse_theta"]
            res = solve_lse_lbfgsb(trf, enforce_ne=enforce_ne, rounds_cfg=rounds, verbose=True)

        rec = {
            "id": cid,
            "family": spec["family"],
            "desc": spec["desc"],
            "n": n,
            "d": d,
            "k": k,
            "U_anchors": [list(u) for u in trf.U],
            "mode": "theta'" if enforce_ne else "theta",
            "enforce_ne": enforce_ne,
            "sym_mode": spec["mode"],
            "ref_vartheta_d_minus_k": ref,
            "closed_form": spec.get("closed_form"),
            "build": trf.build_stats,
            **res,
            "LB_minus_ref": float(res["best_rigorous_LB"] - ref),
            "UB_minus_ref": float(res["best_rigorous_UB"] - ref),
            "k_plus_UB": float(k + res["best_rigorous_UB"]),
            "per_anchor_UB_drop": float((res["best_rigorous_UB"] - ref) / k),
        }
        save_json_strict(out_p, rec)
        print(
            f"  [DONE {mode_name:6s}] {res['solver']:23s} "
            f"LB={res['best_rigorous_LB']:.8f} UB={res['best_rigorous_UB']:.8f} "
            f"UB-ref={rec['UB_minus_ref']:+.8f} (per_k={rec['per_anchor_UB_drop']:+.6f}) "
            f"gap={res['verified_gap']:.2e} ({res['elapsed_s']:.2f}s)",
            flush=True,
        )


def build_results_dict(specs: list[dict], verify_full: bool = False) -> dict:
    entries = []
    for spec in specs:
        cid = spec["id"]
        p_th = witness_path(cid, "theta")
        p_tp = witness_path(cid, "thetap")
        if not (os.path.exists(p_th) and os.path.exists(p_tp)):
            continue
        with open(p_th, "r", encoding="utf-8") as f:
            r_th = json.load(f)
        with open(p_tp, "r", encoding="utf-8") as f:
            r_tp = json.load(f)

        if verify_full:
            trf = ExactSubgroupTransform(spec["n"], spec["d"], spec["U"], spec["mode"], spec["cfg"], verbose=False)
            for tag, r, enf in [("theta", r_th, False), ("thetap", r_tp, True)]:
                d_chk = verify_dual_witness(trf, r["witness_w_e"], r["witness_y_ne_nonzero"], enf)
                p_chk = verify_primal_witness(trf, r["witness_z_tilde_orbits"], enf)
                assert abs(d_chk["recomputed_UB"] - r["best_rigorous_UB"]) < 1e-8, f"Dual mismatch {cid} {tag}"
                assert abs(p_chk["recomputed_LB"] - r["best_rigorous_LB"]) < 1e-8, f"Primal mismatch {cid} {tag}"
                assert p_chk["e_max_abs"] <= 1e-12, f"Edge residual {cid} {tag}: {p_chk['e_max_abs']}"
                if enf:
                    assert p_chk["min_ne"] >= -1e-12, f"Neg NE primal {cid} {tag}: {p_chk['min_ne']}"
                    assert d_chk["y_min"] >= 0.0, f"Neg Y dual {cid} {tag}: {d_chk['y_min']}"

        th_lb, th_ub = r_th["best_rigorous_LB"], r_th["best_rigorous_UB"]
        tp_lb, tp_ub = r_tp["best_rigorous_LB"], r_tp["best_rigorous_UB"]
        k = r_tp["k"]
        ref = r_tp["ref_vartheta_d_minus_k"]
        bs = r_tp["build"]
        # Rigorous Schrijver gap interval: [max(0, th_lb - tp_ub), th_ub - tp_lb]
        sch_lb = max(0.0, th_lb - tp_ub)
        sch_ub = th_ub - tp_lb
        total_drop_lb = tp_lb - ref
        total_drop_ub = tp_ub - ref
        entries.append({
            "id": cid,
            "family": spec["family"],
            "desc": spec["desc"],
            "n": spec["n"],
            "d": spec["d"],
            "k": k,
            "min_dinf": bs["min_dinf"],
            "coverage": bs["coverage"],
            "overlap": bs["overlap"],
            "n_verts": bs["n_verts"],
            "group_order": bs["group_order"],
            "n_e": bs["n_e"],
            "n_ne": bs["n_ne"],
            "max_blk": bs["max_blk"],
            "tot_vars": bs["tot_vars"],
            "ref_vartheta_d_minus_k": ref,
            "closed_form": spec.get("closed_form"),
            "theta_solver": r_th["solver"],
            "theta_LB": th_lb,
            "theta_UB": th_ub,
            "theta_gap": th_ub - th_lb,
            "thetap_solver": r_tp["solver"],
            "thetap_LB": tp_lb,
            "thetap_UB": tp_ub,
            "thetap_gap": tp_ub - tp_lb,
            "thetap_n_y_pos": r_tp["n_y_pos"],
            "thetap_y_max": r_tp["y_max"],
            "k_plus_thetap_UB": k + tp_ub,
            "total_drop_LB": total_drop_lb,
            "total_drop_UB": total_drop_ub,
            "per_anchor_drop_LB": total_drop_lb / k,
            "per_anchor_drop_UB": total_drop_ub / k,
            "sch_gap_LB": sch_lb,
            "sch_gap_UB": sch_ub,
            "per_anchor_sch_gap_LB": sch_lb / k,
            "per_anchor_sch_gap_UB": sch_ub / k,
            "theta_witness_file": os.path.basename(p_th),
            "thetap_witness_file": os.path.basename(p_tp),
            "theta_residuals": {
                "primal_e_max": r_th["verified_primal"]["e_max_abs"],
                "primal_tr_err": r_th["verified_primal"]["trace_err"],
                "primal_lam_min": r_th["verified_primal"]["lam_min"],
                "dual_y_nnz": r_th["verified_dual"]["y_nnz"],
            },
            "thetap_residuals": {
                "primal_e_max": r_tp["verified_primal"]["e_max_abs"],
                "primal_tr_err": r_tp["verified_primal"]["trace_err"],
                "primal_min_ne": r_tp["verified_primal"]["min_ne"],
                "primal_lam_min": r_tp["verified_primal"]["lam_min"],
                "dual_y_min": r_tp["verified_dual"]["y_min"],
                "dual_y_nnz": r_tp["verified_dual"]["y_nnz"],
            },
        })

    return {
        "chunk": 14,
        "team": "Alpha-Schrijver-Global-K-Scaling",
        "constants": {
            "vartheta_C7": vartheta_cn(7),
            "vartheta_C7_3": vartheta_cn(7) ** 3,
            "vartheta_C7_4": vartheta_cn(7) ** 4,
            "vartheta_C7_5": vartheta_cn(7) ** 5,
            "vartheta_C5": vartheta_cn(5),
            "vartheta_C5_3": vartheta_cn(5) ** 3,
            "vartheta_C5_4": vartheta_cn(5) ** 4,
            "vartheta_C5_5": vartheta_cn(5) ** 5,
            "alpha_C7_2": 10,
            "alpha_C7_3": 33,
            "alpha_C5_2": 5,
            "alpha_C5_3": 10,
            "alpha_C5_4": 25,
            "alpha_C5_5": 50,
        },
        "n_cases": len(entries),
        "cases": entries,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--only", type=str, default=None, help="comma-separated case ids")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--build-results", action="store_true")
    ap.add_argument("--verify-only", action="store_true")
    ap.add_argument("--skip-lse", action="store_true")
    args = ap.parse_args()

    specs = build_case_specs()
    results_path = os.path.join(BASE_DIR, "results.json")

    if args.verify_only:
        assert os.path.exists(results_path), "results.json missing"
        with open(results_path, "rb") as f:
            before_sha = hashlib.sha256(f.read()).hexdigest()
        with open(results_path, "r", encoding="utf-8") as f:
            saved = json.load(f)
        recomputed = build_results_dict(specs, verify_full=True)
        assert recomputed["n_cases"] == saved["n_cases"], f"n_cases mismatch {recomputed['n_cases']} != {saved['n_cases']}"
        for c_new, c_old in zip(recomputed["cases"], saved["cases"]):
            assert c_new["id"] == c_old["id"]
            for key in ("theta_LB", "theta_UB", "thetap_LB", "thetap_UB", "sch_gap_LB", "sch_gap_UB"):
                diff = abs(c_new[key] - c_old[key])
                assert diff < 1e-9, f"{c_new['id']}.{key} mismatch {diff}"
        with open(results_path, "rb") as f:
            after_sha = hashlib.sha256(f.read()).hexdigest()
        assert before_sha == after_sha
        print(f"[VERIFY OK] {recomputed['n_cases']} cases re-verified from scratch; results.json SHA-256 unchanged: {after_sha}", flush=True)
        return

    if args.run:
        only_set = set(args.only.split(",")) if args.only else None
        for spec in specs:
            if only_set and spec["id"] not in only_set:
                continue
            if args.skip_lse and spec.get("lse_theta") is not None:
                continue
            run_one(spec, force=args.force)

    if args.run or args.build_results:
        res = build_results_dict(specs, verify_full=True)
        save_json_strict(results_path, res)
        print(f"[SAVED] {results_path} ({res['n_cases']} verified cases)", flush=True)


if __name__ == "__main__":
    main()
