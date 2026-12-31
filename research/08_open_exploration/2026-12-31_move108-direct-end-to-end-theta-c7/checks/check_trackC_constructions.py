#!/usr/bin/env python3
"""Standalone verifier for Move 108 Track C (C1, C2, C3 asymptotic constructions).

Passes under single-threaded Mac constraints with `python3 -B -W error`:
  - No sympy, no ortools, no multiprocessing.
  - All dense float64 matrices strictly N <= 500 (CLARABEL SDP checks use N <= 49).
"""
from __future__ import annotations

import json
import math
import os
import sys
from itertools import product
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
DATA_PATH = CAMPAIGN_DIR / "data" / "trackC_constructions.json"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

MOVE96_DIR = REPO_ROOT / "research" / "08_open_exploration" / "2026-12-27_move96-tilted-activity"
sys.path.insert(0, str(MOVE96_DIR))
from extract import extract  # noqa: E402


def verify_product_is_vectorized(pts: list[list[int]], d7: int, d5: int) -> None:
    """Verify zero conflicts in C_7^{boxtimes d7} x C_5^{boxtimes d5} without dense float64 N x N."""
    arr = np.asarray(pts, dtype=np.int8)
    n, d = arr.shape
    assert d == d7 + d5
    # Verify distinctness
    assert len({tuple(row.tolist()) for row in arr}) == n, "Duplicate vertices"
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        block = arr[i0:i1]
        ok = np.zeros((i1 - i0, n), dtype=bool)
        if d7 > 0:
            diff7 = np.abs(block[:, None, :d7] - arr[None, :, :d7])
            diff7 = np.minimum(diff7, 7 - diff7)
            ok |= (diff7.max(axis=2) >= 2)
        if d5 > 0:
            diff5 = np.abs(block[:, None, d7:] - arr[None, :, d7:])
            diff5 = np.minimum(diff5, 5 - diff5)
            ok |= (diff5.max(axis=2) >= 2)
        for loc in range(i1 - i0):
            ok[loc, i0 + loc] = True
        assert bool(ok.all()), f"Conflict detected in block {i0}:{i1}"


def glue_last_c5(pts: list[list[int]], d7: int, d5: int) -> list[list[int]]:
    """Constructive Lemma C3.1 gluing along the last C_5 factor (H = C_5 -> bar(C_5) via 2h mod 5)."""
    assert d5 >= 1
    by_h: dict[int, list[list[int]]] = {h: [] for h in range(5)}
    for p in pts:
        by_h[p[-1]].append(p[:-1])
    best: list[list[int]] = []
    for s in (1, 4):
        for t in range(5):
            out: list[list[int]] = []
            for h in range(5):
                h2 = (2 * (s * h + t)) % 5
                for p1 in by_h[h]:
                    for p2 in by_h[h2]:
                        out.append(p1[:d7] + p2[:d7] + p1[d7:] + p2[d7:])
            if len(out) > len(best):
                best = out
    return best


def verify_c1_checks(data: dict) -> dict:
    # 1. Torus collapse (R/3.5 Z)^n <-> C_7^n & Z_14 collapse on C_7^2
    rng = np.random.default_rng(2026108)
    pts2 = data["c3_gluing_and_covering_towers"]["witnesses"]["C7_2_x_C5_1"]
    # Extract one C_5 fiber of size 5 in C_7^2 (an IS) and test continuous torus lift + perturbation
    fiber0 = np.array([p[:2] for p in pts2 if p[2] == 0], dtype=float)
    assert len(fiber0) >= 4
    # v -> v/2 gives disjoint unit cubes; perturbed by [0, 0.45) stays in same floor(2x) mod 7
    cont = 0.5 * fiber0 + rng.uniform(0.0, 0.45, size=fiber0.shape)
    retracted = (np.floor(2.0 * cont).astype(int)) % 7
    assert np.array_equal(retracted, fiber0.astype(int))
    verify_product_is_vectorized(retracted.tolist(), 2, 0)

    # 2. Check CLARABEL vartheta = 3.0 on 12-pt T_{3.5} Mackey set & 8-pt Z_{14} set (N <= 12 <= 500)
    pts_1d = data["c1_torus_and_mackey"]["mackey_4slot_12pt_T35"]
    n1 = len(pts_1d)
    assert n1 == 12
    adj1 = np.zeros((n1, n1), dtype=np.int8)
    for i in range(n1):
        for j in range(i + 1, n1):
            d = abs(pts_1d[i] - pts_1d[j]) % 3.5
            if min(d, 3.5 - d) < 1.0 - 1e-12:
                adj1[i, j] = adj1[j, i] = 1
    vt_12 = cs.lovasz_vartheta_sdp(adj1)
    assert abs(vt_12 - 3.0) < 1e-6, f"vt_12={vt_12}"

    z14_pts = data["c1_torus_and_mackey"]["z14_8pt_set"]
    n14 = len(z14_pts)
    assert n14 == 8
    adj14 = np.zeros((n14, n14), dtype=np.int8)
    for i in range(n14):
        for j in range(i + 1, n14):
            d = abs(z14_pts[i] - z14_pts[j]) % 14
            if min(d, 14 - d) < 4:
                adj14[i, j] = adj14[j, i] = 1
    vt_14 = cs.lovasz_vartheta_sdp(adj14)
    assert abs(vt_14 - 3.0) < 1e-6, f"vt_14={vt_14}"

    # 3. Check overlap-1 de Bruijn IS A = {0, 2, 4}^2 <= C_7^2 has |A|=9, row sums <= 3, and rho(T_A) == 3.0
    A_024 = [[u, v] for u in (0, 2, 4) for v in (0, 2, 4)]
    verify_product_is_vectorized(A_024, 2, 0)
    T_A = np.zeros((7, 7), dtype=float)
    for u, v in A_024:
        T_A[u, v] = 1.0
    assert int(T_A.sum(axis=1).max()) <= 3
    rho_A = float(np.max(np.abs(np.linalg.eigvals(T_A))))
    assert abs(rho_A - 3.0) < 1e-12, f"rho_A={rho_A}"
    assert abs(data["c1_torus_and_mackey"]["overlap1_debruijn_c7_2_rho_bound"] - 3.0) < 1e-12

    return {
        "vt_mackey_12pt": round(vt_12, 8),
        "vt_z14_8pt": round(vt_14, 8),
        "debruijn_024_rho": round(rho_A, 8),
        "torus_retraction": "PASS",
    }


def verify_c2_checks() -> dict:
    # 1. DNN SDP on C_7^1 (N=7) and C_7^2 (N=49) matching vartheta_7^d (N <= 49 <= 500)
    A7 = cs.build_cycle(7)
    A7_2 = cs.strong_power(A7, 2)
    u1 = 0.5 / math.cos(math.pi / 7.0)
    th7 = 7.0 / (1.0 + 2.0 * u1)

    dnn_vals = {}
    for d, A in [(1, A7), (2, A7_2)]:
        N = A.shape[0]
        assert N <= 500
        K1 = A.astype(float) + np.eye(N)
        Pmat = np.ones((N, N)) / (N * N)
        h = cp.Variable((N, N), symmetric=True)
        cons = [h >> 0, h >= 0, cp.sum(cp.multiply(Pmat * K1, h)) == 1.0]
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Pmat, h))), cons)
        prob.solve(solver="CLARABEL")
        val = float(prob.value)
        assert abs(val - th7 ** d) < 1e-5, f"d={d}: {val} vs {th7**d}"
        dnn_vals[f"d{d}"] = round(val, 8)

    # 2. Move 96 Sec 5 uniform ceiling check
    c = math.cos(math.pi / 7.0)
    a_u1 = (u1 + c) / (1.0 + c)
    rate_u1 = 7.0 * a_u1 / (1.0 + 2.0 * u1)
    assert abs(rate_u1 - 2.540958) < 1e-5

    # 3. R33-1 (3H)^perp in Z_7^3: 49 vertices, 2-regular (7 disjoint C_7), extract.py -> 21
    ann3 = {p: 1 for p in product(range(7), repeat=3) if (p[0] + 2 * p[1] + 3 * p[2]) % 7 == 0}
    assert len(ann3) == 49
    out = extract(ann3, shift=4)
    assert len(out["code"]) == 21
    verify_product_is_vectorized([list(p) for p in out["code"]], 3, 0)

    return {"dnn_uniform_max": dnn_vals, "move96_u1_rate": round(rate_u1, 6), "r33_1_extract": len(out["code"])}


def verify_c3_checks(data: dict) -> dict:
    # 1. Calibration C_5^4 KF control
    kf = cs.c5_nonlinear_keyed_flat_4d()
    assert len(kf) == 25

    # 2. C_5^2 non-self-complementarity counterexample (Prop 2): (0,0) and (1,2) non-adj in both C_5^2 and bar(C_5)^2
    p, q = (0, 0), (1, 2)
    adj_c5_2 = all(min((p[i] - q[i]) % 5, (q[i] - p[i]) % 5) <= 1 for i in range(2))
    adj_bar_2 = all(min((p[i] - q[i]) % 5, (q[i] - p[i]) % 5) == 2 for i in range(2))
    assert not adj_c5_2 and not adj_bar_2

    # 3. Verify all exported witnesses and run constructive gluing + product checks
    wit = data["c3_gluing_and_covering_towers"]["witnesses"]
    specs = [
        ("C7_2_x_C5_1", 2, 1, 23),
        ("C7_2_x_C5_2", 2, 2, 51),
        ("C7_3_x_C5_1", 3, 1, 70),
        ("C7_3_x_C5_2", 3, 2, 166),
        ("C7_2_IS_10", 2, 0, 10),
        ("C7_3_IS_33", 3, 0, 33),
    ]
    verified = {}
    for name, d7, d5, expected in specs:
        pts = wit[name]
        assert len(pts) == expected, f"{name}: {len(pts)} != {expected}"
        verify_product_is_vectorized(pts, d7, d5)
        verified[name] = len(pts)

    # Construct and verify explicit 230 = 23 * 10 (C_7^4 x C_5) and 759 = 23 * 33 (C_7^5 x C_5) witnesses
    prod_230 = [[a[0], a[1], b[0], b[1], a[2]] for a in wit["C7_2_x_C5_1"] for b in wit["C7_2_IS_10"]]
    assert len(prod_230) == 230
    verify_product_is_vectorized(prod_230, 4, 1)
    verified["C7_4_x_C5_1_product"] = len(prod_230)

    prod_759 = [[a[0], a[1], b[0], b[1], b[2], a[2]] for a in wit["C7_2_x_C5_1"] for b in wit["C7_3_IS_33"]]
    assert len(prod_759) == 759
    verify_product_is_vectorized(prod_759, 5, 1)
    verified["C7_5_x_C5_1_product"] = len(prod_759)

    g21 = glue_last_c5(wit["C7_2_x_C5_1"], 2, 1)
    assert len(g21) >= math.ceil(23 * 23 / 5)
    verify_product_is_vectorized(g21, 4, 0)

    g22 = glue_last_c5(wit["C7_2_x_C5_2"], 2, 2)
    assert len(g22) >= math.ceil(51 * 51 / 5)
    verify_product_is_vectorized(g22, 4, 2)

    g32 = glue_last_c5(wit["C7_3_x_C5_2"], 3, 2)
    assert len(g32) >= math.ceil(166 * 166 / 5)
    verify_product_is_vectorized(g32, 6, 2)

    # 4. Verify k=2 fixed-point recurrence numeric check: a(2^t d, 2) >= 5 (M/5)^{2^t}
    rate_32 = (166.0 / 5.0) ** (1.0 / 3.0)
    assert rate_32 > 33.0 ** (1.0 / 3.0)

    return {
        "c5_4d_kf": len(kf),
        "witnesses": verified,
        "glued_C7_4": len(g21),
        "glued_C7_4_x_C5_2": len(g22),
        "glued_C7_6_x_C5_2": len(g32),
        "k2_fixed_point_rate_d3": round(rate_32, 8),
    }


def main() -> int:
    data = json.loads(DATA_PATH.read_text())
    c1 = verify_c1_checks(data)
    c2 = verify_c2_checks()
    c3 = verify_c3_checks(data)
    out = {"status": "PASS", "C1": c1, "C2": c2, "C3": c3}
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
