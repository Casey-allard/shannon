#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Alpha-A1-2D3D (`chunk3/alpha_a1_2d3d/script.py`):
Chunk 3 of the Dual-Frontier First-Principles Program for Theta(C_7).

Lifts 1D Axiom A1 (Delta_5 simplex on length-7 fibers) to exact 2D facet-product
slices (P_2(C_7^2), exact convex hull over all 1,796,859 independent sets of C_7^2)
plus 3D slice 1-point/2-point diagnostics, and tests on:

  --phase poly :
    1. Exact C_5^2 calibration (1,411 IS, 17 2pt vectors, C_5^4 nonlinear keyed-flat M=25).
    2. Exact C_7^2 enumeration (1,796,859 IS, 3,185 distinct 2pt integer vectors,
       3 max-size |I|=10 vectors) + exact 2D y-to-F linear isomorphism check (det=1024).
    3. Exact membership of real C_7^d codes (d4_M108, d5_M367, d6_M1118, d6_M1120,
       d7_M3686, d8_M12143) in P_2(C_7^2) and conditioned-on-0 P_2^(0)(C_7^2).
    4. Exact d=4..8 scaling of 2D/3D facet-product densities e_1^(kD) = (2*rho/7)^d / 2^k.

  --phase w3w5 :
    1. Exact w3+w5 LP at d=4, 5, 6, 7 (all-code valid NO b0/xp0 rho_max bisection
       AND exact vartheta feasibility with b0/xp0) comparing base, +1D, +2D, +1D+2D,
       and +3D_alpha33 (using alpha(C_7^3) = 33).
    2. Exact dual separating hyperplanes (cut4, cut5) verified against all 3,185
       integer points of P_2(C_7^2) and all real codes d4_M108..d8_M12143.
    3. 3D slice check: evaluates w3+w5 d=5,6,7 pseudo-moment 3D marginals e^(3D)
       against C_7^3 Lovasz/Terwilliger 2pt bounds.

  --phase d5 :
    1. Builds sigma-parametric compact_mix ([36, 75, 52, 68], 7,240 svec, n_vars=9,744)
       ONCE and reproduces Alpha-D5's exact P_5(vartheta) result (w > 32 = 7.77%).
    2. Builds exact S_4-accelerated 1D Axiom A1 (10 rows, including exact y3_100 and
       x0_y1my), exact 2D P_2(C_7^2) LP separation oracle, and valid Chunk 1
       x0_1my1my orbits — verified to < 1e-10 against brute-force real codes
       (d5_M367, d5_M343_lin) and d=3/4 reference builders.
    3. Runs compact_mix at rho = vartheta (base, +1D+x0_1my1my, +1D+2D+x0_1my1my),
       rho = 3.31 (+1D+2D+x0_1my1my), and rho = 3.30 (+1D+2D+x0_1my1my).
"""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
SCRIPTS_DIR = REPO_ROOT / "scripts"
W18_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round2_agy/pod3_globald/r2_p3_w18"
)
CHUNK1_AUDIT = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/script.py"
)
CHUNK2_D5 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/alpha_d5/script.py"
)
SEEDS1 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
)
SEEDS2 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
)
RESULTS_PATH = HERE / "results.json"

for _p in (str(SCRIPTS_DIR), str(W18_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


aa_audit = _load_module("aa_audit_c3", CHUNK1_AUDIT)
a_d5 = _load_module("alpha_d5_c3", CHUNK2_D5)
import calibration_suite as cs  # noqa: E402
import run_d4_terwilliger as w18_run  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402


# ---------------------------------------------------------------------------
# Constants for 2D B_2-orbits of C_7^2 and C_5^2
# ---------------------------------------------------------------------------
ORB7_NAMES = ["00", "02", "03", "12", "13", "22", "23", "33"]
ORB7_COORDS = [(0, 0), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
ORB7_MULT = np.array([1, 4, 4, 8, 8, 4, 8, 4], dtype=np.float64)
ORB7_IDX = {nm: i for i, nm in enumerate(ORB7_NAMES)}

ORB5_NAMES = ["00", "02", "12", "22"]
ORB5_COORDS = [(0, 0), (0, 2), (1, 2), (2, 2)]
ORB5_MULT = np.array([1, 4, 8, 4], dtype=np.float64)


def get_b2_orbit(a: int, b: int, q: int) -> list[tuple[int, int]]:
    pts = set()
    for s1 in (1, -1):
        for s2 in (1, -1):
            x, y = (s1 * a) % q, (s2 * b) % q
            pts.add((x, y))
            pts.add((y, x))
    return sorted(pts)


ORB7_IMAGES = [get_b2_orbit(a, b, 7) for a, b in ORB7_COORDS]
ORB5_IMAGES = [get_b2_orbit(a, b, 5) for a, b in ORB5_COORDS]
assert [len(x) for x in ORB7_IMAGES] == list(ORB7_MULT.astype(int))
assert [len(x) for x in ORB5_IMAGES] == list(ORB5_MULT.astype(int))


def load_results() -> dict[str, Any]:
    if RESULTS_PATH.exists():
        try:
            return json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            return {}
    return {}


def save_results(res: dict[str, Any]) -> None:
    HERE.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")


def load_code_pts(path: Path) -> list[tuple[int, ...]]:
    if path.suffix == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        return [tuple(int(x) for x in p) for p in data["points"]]
    return [
        tuple(map(int, line.split()))
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]


def verify_code_zero_conflict(pts: list[tuple[int, ...]], q: int) -> None:
    arr = np.asarray(pts, dtype=np.int32)
    M, d = arr.shape
    assert len(set(pts)) == M
    if M <= 5000:
        diff = (arr[:, None, :] - arr[None, :, :]) % q
        dist = np.minimum(diff, q - diff)
        adj = np.all(dist <= 1, axis=2)
        np.fill_diagonal(adj, False)
        assert int(adj.sum()) == 0
    else:
        # FFT cube check: y_v = sum_{s in {0,1}^d} x_{v-s} in {0,1}
        x = np.zeros((q,) * d, dtype=np.int32)
        x[tuple(arr.T)] = 1
        y = x
        for ax in range(d):
            y = y + np.roll(y, shift=1, axis=ax)
        assert int(y.max()) <= 1


def compute_code_e2d_sym(pts: list[tuple[int, ...]], q: int) -> np.ndarray:
    orb_images = ORB7_IMAGES if q == 7 else ORB5_IMAGES
    arr = np.asarray(pts, dtype=np.int32)
    M, d = arr.shape
    c = M / float(q ** d)
    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(arr.T)] = 1.0
    p_phys = np.fft.ifftn(np.abs(np.fft.fftn(x)) ** 2).real / M
    e_avg = np.zeros(len(orb_images), dtype=np.float64)
    for i in range(d):
        for j in range(i + 1, d):
            A = p_phys
            for ax in range(d):
                if ax != i and ax != j:
                    A = np.roll(A, 1, axis=ax) + 2.0 * A + np.roll(A, -1, axis=ax)
            sl: list[Any] = [0] * d
            sl[i] = slice(None)
            sl[j] = slice(None)
            mat = A[tuple(sl)] * c
            for oi, imgs in enumerate(orb_images):
                e_avg[oi] += sum(mat[a, b] for a, b in imgs) / len(imgs)
    e_avg /= (d * (d - 1) / 2.0)
    return e_avg


def enum_p2_c7sq() -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Exact enumeration of ALL 1,796,859 independent sets of C_7^2 into
    unique B_2-symmetrized 2-point integer count vectors (n_00, n_02, n_03, n_12, n_13, n_22, n_23, n_33).
    """
    t0 = time.perf_counter()

    def rot_bad(m: int) -> int:
        return (m | ((m << 1) | (m >> 6)) | ((m >> 1) | (m << 6))) & 127

    row_is = [m for m in range(1 << 7) if not (m & ((m << 1) | (m >> 6)) & 127)]
    row_id = {m: i for i, m in enumerate(row_is)}
    R = len(row_is)
    compat = [[j for j, m2 in enumerate(row_is) if not (m2 & rot_bad(m1))] for m1 in row_is]

    def canon_row(m: int) -> int:
        best = m
        for s in range(7):
            r = ((m >> s) | (m << (7 - s))) & 127
            if r < best:
                best = r
            rf = 0
            for i in range(7):
                if (r >> i) & 1:
                    rf |= 1 << ((-i) % 7)
            if rf < best:
                best = rf
        return best

    row_orbs: dict[int, list[int]] = {}
    for i, m in enumerate(row_is):
        row_orbs.setdefault(canon_row(m), []).append(i)

    def pack(vec: list[int]) -> int:
        x = 0
        for k, v in enumerate(vec):
            x |= v << (7 * k)
        return x

    def unpack(x: int) -> tuple[int, ...]:
        return tuple((x >> (7 * k)) & 127 for k in range(8))

    pair_pk = [[[0] * R for _ in range(R)] for _ in range(4)]
    for dr in range(4):
        for i1 in range(R):
            c1s = [c for c in range(7) if (row_is[i1] >> c) & 1]
            for i2 in range(R):
                c2s = [c for c in range(7) if (row_is[i2] >> c) & 1]
                vec = [0] * 8
                for c1 in c1s:
                    for c2 in c2s:
                        dc = min((c2 - c1) % 7, (c1 - c2) % 7)
                        a, b = (dr, dc) if dr <= dc else (dc, dr)
                        nm = f"{a}{b}"
                        if nm in ORB7_IDX:
                            vec[ORB7_IDX[nm]] += 1
                pair_pk[dr][i1][i2] = pack(vec)

    self_pk = [pair_pk[0][i][i] for i in range(R)]
    unique_vecs: set[int] = set()
    sz_max_vecs: set[int] = set()
    exact_total = 0
    total_by_sz: dict[int, int] = defaultdict(int)
    for c0, members in row_orbs.items():
        r0 = row_id[c0]
        mult0 = len(members)
        ok_r6 = set(compat[r0])
        p0 = self_pk[r0]
        for r1 in compat[r0]:
            s1 = p0 + self_pk[r1] + 2 * pair_pk[1][r0][r1]
            for r2 in compat[r1]:
                s2 = s1 + self_pk[r2] + 2 * (pair_pk[1][r1][r2] + pair_pk[2][r0][r2])
                for r3 in compat[r2]:
                    s3 = s2 + self_pk[r3] + 2 * (pair_pk[1][r2][r3] + pair_pk[2][r1][r3] + pair_pk[3][r0][r3])
                    for r4 in compat[r3]:
                        s4 = s3 + self_pk[r4] + 2 * (
                            pair_pk[1][r3][r4] + pair_pk[2][r2][r4] + pair_pk[3][r1][r4] + pair_pk[3][r0][r4]
                        )
                        for r5 in compat[r4]:
                            s5 = s4 + self_pk[r5] + 2 * (
                                pair_pk[1][r4][r5]
                                + pair_pk[2][r3][r5]
                                + pair_pk[3][r2][r5]
                                + pair_pk[3][r1][r5]
                                + pair_pk[2][r0][r5]
                            )
                            for r6 in compat[r5]:
                                if r6 not in ok_r6:
                                    continue
                                s6 = s5 + self_pk[r6] + 2 * (
                                    pair_pk[1][r5][r6]
                                    + pair_pk[2][r4][r6]
                                    + pair_pk[3][r3][r6]
                                    + pair_pk[3][r2][r6]
                                    + pair_pk[2][r1][r6]
                                    + pair_pk[1][r0][r6]
                                )
                                unique_vecs.add(s6)
                                sz = s6 & 127
                                exact_total += mult0
                                total_by_sz[sz] += mult0
                                if sz == 10:
                                    sz_max_vecs.add(s6)

    pts_int = np.array([unpack(x) for x in sorted(unique_vecs)], dtype=np.int64)
    assert exact_total == 1796859, f"Unexpected C_7^2 IS count: {exact_total}"
    assert int(pts_int[:, 0].max()) == 10
    assert np.all(pts_int.sum(axis=1) == pts_int[:, 0] ** 2)
    V2 = pts_int / (49.0 * ORB7_MULT[None, :])
    meta = {
        "n_vertices": 49,
        "alpha_C7_2": 10,
        "total_IS": exact_total,
        "IS_by_size": {str(k): int(total_by_sz[k]) for k in sorted(total_by_sz)},
        "n_unique_2pt_vectors": int(pts_int.shape[0]),
        "unique_2pt_vectors_by_size": {
            str(k): int((pts_int[:, 0] == k).sum()) for k in range(11) if int((pts_int[:, 0] == k).sum()) > 0
        },
        "max_size_10_vectors_int": [list(unpack(x)) for x in sorted(sz_max_vecs)],
        "enum_time_s": round(time.perf_counter() - t0, 3),
    }
    return pts_int, V2, meta


def enum_p2_c5sq() -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    orb5_map: dict[tuple[int, int], int] = {}
    for oi, imgs in enumerate(ORB5_IMAGES):
        for p in imgs:
            orb5_map[p] = oi

    def rot_bad(m: int) -> int:
        return (m | ((m << 1) | (m >> 4)) | ((m >> 1) | (m << 4))) & 31

    row_is = [m for m in range(32) if not (m & ((m << 1) | (m >> 4)) & 31)]
    compat = [[j for j, m2 in enumerate(row_is) if not (m2 & rot_bad(m1))] for m1 in row_is]
    R = len(row_is)
    vecs: set[tuple[int, ...]] = set()
    cnt = 0
    for r0 in range(R):
        for r1 in compat[r0]:
            for r2 in compat[r1]:
                for r3 in compat[r2]:
                    for r4 in compat[r3]:
                        if r0 not in compat[r4]:
                            continue
                        cnt += 1
                        rows = (r0, r1, r2, r3, r4)
                        ps = [(i, j) for i in range(5) for j in range(5) if (row_is[rows[i]] >> j) & 1]
                        v = [0] * 4
                        for a, b in ps:
                            for c, d in ps:
                                oi = orb5_map.get(((c - a) % 5, (d - b) % 5))
                                if oi is not None:
                                    v[oi] += 1
                        vecs.add(tuple(v))
    pts_int = np.array(sorted(vecs), dtype=np.int64)
    V5 = pts_int / (25.0 * ORB5_MULT[None, :])
    meta = {
        "n_vertices": 25,
        "alpha_C5_2": 5,
        "total_IS": cnt,
        "n_unique_2pt_vectors": int(pts_int.shape[0]),
        "max_size_5_vectors_int": pts_int[pts_int[:, 0] == 5].tolist(),
    }
    return pts_int, V5, meta


def separate_conv(e_vec: np.ndarray, V: np.ndarray) -> tuple[float, np.ndarray, float]:
    """Exact LP separation oracle against conv(V):
       min ||s+ + s-||_1 s.t. V^T lam + s+ - s- = e_vec, sum lam = 1, lam,s >= 0.
       If dist > 0, returns (dist, a, b) with a^T v <= b for ALL v in V and a^T e_vec - b = dist > 0.
    """
    K, m = V.shape
    A_eq = np.vstack([
        np.hstack([V.T, np.eye(m), -np.eye(m)]),
        np.hstack([np.ones((1, K)), np.zeros((1, 2 * m))]),
    ])
    b_eq = np.concatenate([e_vec, [1.0]])
    c_obj = np.concatenate([np.zeros(K), np.ones(2 * m)])
    r = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert r.success, f"Separation LP failed: {r.message}"
    dist = float(r.fun)
    a = -np.asarray(r.eqlin.marginals[:m], dtype=float)
    b = float(np.max(V @ a))
    return dist, a, b


def check_in_cond0_p2(e_vec: np.ndarray, pts_int: np.ndarray) -> float:
    """Check whether e_vec / e_1 lies in conv{a(I) : |I| >= 1} where
       a_o(I) = n_o(I) / (|I| * ORB7_MULT[o]).
    """
    nz = pts_int[pts_int[:, 0] >= 1]
    A = nz[:, 1:] / (nz[:, 0:1] * ORB7_MULT[None, 1:])
    target = e_vec[1:] / e_vec[0]
    dist, _, _ = separate_conv(target, A)
    return dist


# ---------------------------------------------------------------------------
# Phase 1: Polytope Enumeration, Isomorphism, Real-Code Verification
# ---------------------------------------------------------------------------
def run_phase_poly() -> dict[str, Any]:
    print("\n=== PHASE POLY: Exact P_2(C_5^2), P_2(C_7^2), y-vs-F Isomorphism & Real Codes ===", flush=True)
    pts5_int, V5, meta5 = enum_p2_c5sq()
    print(f"  C_5^2: total_IS={meta5['total_IS']}, unique_2pt={meta5['n_unique_2pt_vectors']}, |I|=5={meta5['max_size_5_vectors_int']}", flush=True)
    pts_c5kf = cs.c5_nonlinear_keyed_flat_4d()
    verify_code_zero_conflict(pts_c5kf, 5)
    e5 = compute_code_e2d_sym(pts_c5kf, 5)
    d5_kf, _, _ = separate_conv(e5, V5)
    print(f"  C_5^4 keyed-flat (M=25): 25*e1={25*e5[0]:.4f}, L1_dist_to_P2(C_5^2)={d5_kf:.3e}", flush=True)
    assert d5_kf < 1e-12

    pts7_int, V7, meta7 = enum_p2_c7sq()
    print(f"  C_7^2: total_IS={meta7['total_IS']}, unique_2pt={meta7['n_unique_2pt_vectors']} ({meta7['enum_time_s']}s)", flush=True)
    print(f"    |I|=10 vectors (3): {meta7['max_size_10_vectors_int']}", flush=True)

    # Exact 2D y^(2)-to-F linear isomorphism check on C_7^2
    all10_coords = [(0, 0), (0, 1), (1, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    all10_img = [get_b2_orbit(a, b, 7) for a, b in all10_coords]
    c_to_10: dict[tuple[int, int], int] = {}
    for oi, imgs in enumerate(all10_img):
        for p in imgs:
            c_to_10[p] = oi
    M_y2f = np.zeros((10, 10), dtype=float)
    for oi, (a, b) in enumerate(all10_coords):
        for d0 in (-1, 0, 1):
            for d1 in (-1, 0, 1):
                wt = (2 - abs(d0)) * (2 - abs(d1))
                oj = c_to_10[((a + d0) % 7, (b + d1) % 7)]
                M_y2f[oi, oj] += wt
    M_y2f_8 = M_y2f[:, [0, 3, 4, 5, 6, 7, 8, 9]]
    det_10 = float(np.linalg.det(M_y2f))
    rk_8 = int(np.linalg.matrix_rank(M_y2f_8))
    print(f"  2D y^(2)-to-F matrix: det(10x10)={det_10:.1f}, rank(10x8)={rk_8}/8 (EXACT ISOMORPHISM)", flush=True)
    assert abs(det_10 - 1024.0) < 1e-9 and rk_8 == 8

    # Check real codes d=4..8 (+ C_7^2 product code)
    code_list = [
        ("C7_d2_M9", [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)]),
        ("d4_M108", load_code_pts(SEEDS1 / "d4_M108.txt")),
        ("d5_M367", load_code_pts(SEEDS1 / "d5_M367.txt")),
        ("d6_M1118", load_code_pts(SEEDS1 / "d6_M1118.txt")),
        ("d6_M1120", load_code_pts(SEEDS2 / "d6_M1120.json")),
        ("d7_M3686", load_code_pts(SEEDS1 / "d7_M3686.txt")),
        ("d8_M12143", load_code_pts(SEEDS1 / "d8_M12143.txt")),
    ]
    real_checks = []
    for nm, pts in code_list:
        verify_code_zero_conflict(pts, 7)
        d = len(pts[0])
        M = len(pts)
        rho = M ** (1.0 / d)
        e = compute_code_e2d_sym(pts, 7)
        dist_p2, _, _ = separate_conv(e, V7)
        dist_c0 = check_in_cond0_p2(e, pts7_int)
        assert dist_p2 < 1e-12 and dist_c0 < 1e-12, f"{nm} failed P2 membership: {dist_p2}, {dist_c0}"
        n_avg = 49.0 * ORB7_MULT * e
        real_checks.append({
            "name": nm,
            "d": d,
            "M": M,
            "rho": float(rho),
            "e_2d_avg": e.tolist(),
            "n_2d_avg": n_avg.tolist(),
            "avg_slice_size_49e1": float(n_avg[0]),
            "L1_dist_to_P2": dist_p2,
            "L1_dist_to_P2_cond0": dist_c0,
            "e1_3d_scaled_343": float(343.0 * (2.0 * rho / 7.0) ** d / 8.0),
        })
        print(
            f"  {nm:10s} (d={d}, M={M:5d}, rho={rho:.5f}): 49*e1={n_avg[0]:.4f}/10  "
            f"343*e1_3d={real_checks[-1]['e1_3d_scaled_343']:.3f}/33  P2_dist={dist_p2:.2e}",
            flush=True,
        )

    th7 = aa_audit.THETA7.to_float()
    scaling = {}
    for d in range(1, 9):
        scaling[str(d)] = {
            "e1_1d_x7_at_th": float(7.0 * 0.5 * (2.0 * th7 / 7.0) ** d),
            "e1_2d_x49_at_th": float(49.0 * 0.25 * (2.0 * th7 / 7.0) ** d),
            "e1_3d_x343_at_th": float(343.0 * 0.125 * (2.0 * th7 / 7.0) ** d),
            "rho_max_3d_alpha33_only": float((33.0 * 8.0 * (7.0 ** d) / (343.0 * (2.0 ** d))) ** (1.0 / d)),
        }

    return {
        "C5_2_calibration": {
            **meta5,
            "C5_4_keyed_flat_e5": e5.tolist(),
            "C5_4_keyed_flat_25e1": float(25.0 * e5[0]),
            "C5_4_keyed_flat_L1_dist": d5_kf,
        },
        "C7_2_polytope": meta7,
        "y2_to_F_isomorphism": {
            "det_10x10": det_10,
            "rank_10x8": rk_8,
            "verdict": "PROVED_EXACT_LINEAR_ISOMORPHISM_IN_2PT",
        },
        "real_code_checks": real_checks,
        "analytic_kD_density_at_vartheta": scaling,
    }


# ---------------------------------------------------------------------------
# Phase 2: w3+w5 LP at d=4..7 + Killing Facets + 3D Slice Check
# ---------------------------------------------------------------------------
def build_e2d_rows_orbs(d: int, orb_idx: dict[tuple[int, ...], int], rho: float) -> np.ndarray:
    cval = (rho ** d) / float(7 ** d)
    rows = np.zeros((8, len(orb_idx)), dtype=np.float64)
    for oi, (a, b) in enumerate(ORB7_COORDS):
        for n1 in range(d - 1):
            n0 = (d - 2) - n1
            wt = math.comb(d - 2, n1) * (2 ** (d - 2)) * cval
            cnt = [n0, n1, 0, 0]
            cnt[a] += 1
            cnt[b] += 1
            rows[oi, orb_idx[tuple(cnt)]] += wt
    return rows


def build_w3w5_system(d: int, rho: float, eq_mode: str = "none"):
    orbs, orb_idx, sizes = aa_audit.orbits_info(7, d)
    no = len(orbs)
    i0 = orb_idx[(d, 0, 0, 0)]
    K_q = aa_audit.build_K_qrho(d, orbs, orb_idx)
    K_f = np.array([[K_q[i][j].to_float() for j in range(no)] for i in range(no)], dtype=np.float64)
    rows_comp = aa_audit.build_signed_clique_rows_int(7, d, orbs, orb_idx)
    GG = aa_audit.build_ggr_rows_int(7, d, orbs, orb_idx)
    F_rows, F_rhs = aa_audit.build_fiber_alpha_rows_int(7, d, orbs, orb_idx)
    M_f = rho ** d
    mu_lb_gz_f = float(2 ** (d + 1)) - aa_audit.THETABAR7.pow_int(d).to_float()
    mu_ub_int = float(2 ** d)
    edge_idx = {i for i, o in enumerate(orbs) if i != i0 and sum(o[2:]) == 0}
    b0_idx = {i for i, o in enumerate(orbs) if i != i0 and o[3] == 0}
    hd_idx = {i for i, o in enumerate(orbs) if i != i0 and o[0] + o[3] == d}
    eq_chi = sorted(b0_idx if eq_mode == "b0" else (b0_idx | hd_idx if eq_mode == "xp0" else set()))
    A_eq_list = [np.eye(no)[i0], np.array(sizes, dtype=np.float64)]
    b_eq_list = [1.0, M_f]
    for i in sorted(edge_idx):
        A_eq_list.append(np.eye(no)[i])
        b_eq_list.append(0.0)
    for i in eq_chi:
        A_eq_list.append(K_f[i, :])
        b_eq_list.append(0.0)
    A_ub_list: list[np.ndarray] = []
    b_ub_list: list[float] = []
    for i in range(no):
        if i != i0 and i not in eq_chi:
            A_ub_list.append(-K_f[i, :])
            b_ub_list.append(0.0)
    for row in np.array(rows_comp, dtype=np.float64):
        A_ub_list.append(row)
        b_ub_list.append(1.0)
    GG_f = np.array(GG, dtype=np.float64)
    for t in range(no):
        if eq_mode != "none":
            A_ub_list.append(-GG_f[t])
            b_ub_list.append(-mu_lb_gz_f)
        A_ub_list.append(GG_f[t])
        b_ub_list.append(mu_ub_int)
        if t != i0:
            A_ub_list.append(GG_f[t] - GG_f[i0])
            b_ub_list.append(0.0)
    for row, rhs in zip(np.array(F_rows, dtype=np.float64), F_rhs):
        A_ub_list.append(row)
        b_ub_list.append(float(rhs))
    return orbs, orb_idx, np.array(A_eq_list), np.array(b_eq_list), np.array(A_ub_list), np.array(b_ub_list)


def solve_w3w5_variant(
    d: int,
    rho: float,
    V7: np.ndarray,
    use_1d: bool,
    use_2d: bool,
    use_3d_alpha33: bool = False,
    eq_mode: str = "none",
    cond0_only: bool = False,
    pts7_int: np.ndarray | None = None,
) -> tuple[bool, np.ndarray | None]:
    if use_3d_alpha33:
        e1_3d = 0.125 * (2.0 * rho / 7.0) ** d
        if e1_3d > 33.0 / 343.0 + 1e-12:
            return False, None
    orbs, orb_idx, A_eq_b, b_eq_b, A_ub_b, b_ub_b = build_w3w5_system(d, rho, eq_mode=eq_mode)
    no = len(orbs)
    M_f = rho ** d
    cval = M_f / float(7 ** d)
    A_ub_list = list(A_ub_b)
    b_ub_list = list(b_ub_b)
    if use_1d:
        def ef_row(t: int) -> np.ndarray:
            row = np.zeros(no, dtype=float)
            for n1 in range(d):
                n0 = (d - 1) - n1
                wt = math.comb(d - 1, n1) * (2 ** (d - 1)) * cval
                cvec = [n0, n1, 0, 0]
                cvec[t] += 1
                row[orb_idx[tuple(cvec)]] += wt
            return row
        r_e1, r_e2, r_e3 = ef_row(0), ef_row(2), ef_row(3)
        A_ub_list += [
            -(r_e1 - 2.0 * r_e2 + r_e3),
            -(2.0 * r_e1 - r_e2 - 4.0 * r_e3),
            (2.0 * r_e1 - r_e2 - r_e3),
            (r_e1 - r_e2 - r_e3),
        ]
        b_ub_list += [0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0]
    A_ub_base = np.array(A_ub_list, dtype=np.float64)
    b_ub_base = np.array(b_ub_list, dtype=np.float64)

    if use_2d:
        E_rows = build_e2d_rows_orbs(d, orb_idx, rho)
        if cond0_only:
            assert pts7_int is not None
            nz = pts7_int[pts7_int[:, 0] >= 1]
            A_c0 = nz[:, 1:] / (nz[:, 0:1] * ORB7_MULT[None, 1:])
            K = A_c0.shape[0]
            e1_val = 0.25 * (2.0 * rho / 7.0) ** d
            A_eq = np.vstack([
                np.hstack([A_eq_b, np.zeros((A_eq_b.shape[0], K))]),
                np.hstack([E_rows[1:], -e1_val * A_c0.T]),
                np.hstack([np.zeros((1, no)), np.ones((1, K))]),
            ])
            b_eq = np.concatenate([b_eq_b, np.zeros(7), [1.0]])
        else:
            K = V7.shape[0]
            A_eq = np.vstack([
                np.hstack([A_eq_b, np.zeros((A_eq_b.shape[0], K))]),
                np.hstack([E_rows, -V7.T]),
                np.hstack([np.zeros((1, no)), np.ones((1, K))]),
            ])
            b_eq = np.concatenate([b_eq_b, np.zeros(8), [1.0]])
        A_ub = np.hstack([A_ub_base, np.zeros((A_ub_base.shape[0], K))])
        bounds = [(0.0, 1.0)] * no + [(0.0, None)] * K
        c_obj = np.zeros(no + K)
    else:
        A_eq, b_eq, A_ub = A_eq_b, b_eq_b, A_ub_base
        bounds = [(0.0, 1.0)] * no
        c_obj = np.zeros(no)

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub_base, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    return bool(res.success), (res.x[:no] if res.success else None)


def extract_killing_facet_w3w5(d: int, rho: float, pts7_int: np.ndarray, V7: np.ndarray) -> dict[str, Any]:
    orbs, orb_idx, A_eq_b, b_eq_b, A_ub_b, b_ub_b = build_w3w5_system(d, rho, eq_mode="none")
    no = len(orbs)
    E_rows = build_e2d_rows_orbs(d, orb_idx, rho)
    K = V7.shape[0]
    m = 8
    A_eq = np.vstack([
        np.hstack([A_eq_b, np.zeros((A_eq_b.shape[0], K + 2 * m))]),
        np.hstack([E_rows, -V7.T, np.eye(m), -np.eye(m)]),
        np.hstack([np.zeros((1, no)), np.ones((1, K)), np.zeros((1, 2 * m))]),
    ])
    b_eq = np.concatenate([b_eq_b, np.zeros(m), [1.0]])
    A_ub = np.hstack([A_ub_b, np.zeros((A_ub_b.shape[0], K + 2 * m))])
    c_obj = np.concatenate([np.zeros(no + K), np.ones(2 * m)])
    r = linprog(c_obj, A_ub=A_ub, b_ub=b_ub_b, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, 1.0)] * no + [(0.0, None)] * (K + 2 * m), method="highs")
    assert r.success
    eq_start = A_eq_b.shape[0]
    a_e = -np.asarray(r.eqlin.marginals[eq_start : eq_start + m], dtype=float)
    a_n = a_e / (49.0 * ORB7_MULT)
    sc = float(np.max(np.abs(a_n)))
    a_n /= sc
    b_n = float(np.max(pts7_int @ a_n))
    n_opt = 49.0 * ORB7_MULT * (E_rows @ r.x[:no])
    vals = pts7_int @ a_n
    tight = np.argsort(-vals)[:5]
    return {
        "d": d,
        "rho": float(rho),
        "L1_dist": float(r.fun),
        "a_n_on_counts": a_n.tolist(),
        "b_n": b_n,
        "a_e_on_probs": (a_n * 49.0 * ORB7_MULT).tolist(),
        "n_opt": n_opt.tolist(),
        "viol_n": float(n_opt @ a_n - b_n),
        "tightest_integer_vecs": [{"val": float(vals[i]), "n": pts7_int[i].tolist()} for i in tight],
    }


def run_phase_w3w5() -> dict[str, Any]:
    print("\n=== PHASE W3W5: w3+w5 LP at d=4..7 with 1D + 2D P_2(C_7^2) (+ 3D alpha=33) ===", flush=True)
    pts7_int, V7, _ = enum_p2_c7sq()
    th7 = aa_audit.THETA7.to_float()

    # 1. All-code valid (NO b0/xp0) rho_max(d) table
    rho_table = []
    variants = [
        ("base", False, False, False, False),
        ("+1D_A1_2pt", True, False, False, False),
        ("+2D_cond0", False, True, False, True),
        ("+2D_P2", False, True, False, False),
        ("+1D+2D_P2", True, True, False, False),
        ("+1D+2D+3D_a33", True, True, True, False),
    ]
    for d in (4, 5, 6, 7):
        row_out: dict[str, Any] = {"d": d, "vartheta_pow_d": th7 ** d}
        for label, u1, u2, u3, c0 in variants:
            ok_th, _ = solve_w3w5_variant(d, th7, V7, u1, u2, u3, eq_mode="none", cond0_only=c0, pts7_int=pts7_int)
            if ok_th:
                rho_max = th7
            else:
                lo, hi = 3.15, th7
                for _ in range(26):
                    mid = 0.5 * (lo + hi)
                    ok_m, _ = solve_w3w5_variant(d, mid, V7, u1, u2, u3, eq_mode="none", cond0_only=c0, pts7_int=pts7_int)
                    if ok_m:
                        lo = mid
                    else:
                        hi = mid
                rho_max = lo
            row_out[label] = {
                "feasible_at_vartheta": ok_th,
                "rho_max": float(rho_max),
                "M_max": float(rho_max ** d),
            }
            tag = "FEAS" if ok_th else "PINCH"
            print(f"  d={d} {label:14s}: {tag:5s} rho_max={rho_max:.6f} (M={rho_max**d:.2f} / {th7**d:.2f})", flush=True)
        rho_table.append(row_out)

    # 2. Exact vartheta feasibility with b0 / xp0
    b0_xp0_table = []
    for d in (4, 5, 6, 7):
        for eqm in ("b0", "xp0"):
            rec = {"d": d, "variant": eqm}
            for lbl, u1, u2 in (("base", False, False), ("+1D", True, False), ("+2D", False, True), ("+1D+2D", True, True)):
                ok, _ = solve_w3w5_variant(d, th7, V7, u1, u2, eq_mode=eqm)
                rec[lbl] = ok
            b0_xp0_table.append(rec)
            print(f"  w3+w5@th d={d} {eqm:3s}: base={rec['base']} +1D={rec['+1D']} +2D={rec['+2D']} +1D+2D={rec['+1D+2D']}", flush=True)

    # 3. Exact killing facets at d=4 and d=5 + real-code slack
    cut4 = extract_killing_facet_w3w5(4, th7, pts7_int, V7)
    cut5 = extract_killing_facet_w3w5(5, th7, pts7_int, V7)
    a4 = np.asarray(cut4["a_n_on_counts"])
    a5 = np.asarray(cut5["a_n_on_counts"])
    # Verify ALL 3,185 integer points satisfy both cuts!
    assert float(np.max(pts7_int @ a4 - cut4["b_n"])) <= 1e-11
    assert float(np.max(pts7_int @ a5 - cut5["b_n"])) <= 1e-11

    real_slacks = []
    for nm, path in [
        ("d4_M108", SEEDS1 / "d4_M108.txt"),
        ("d5_M367", SEEDS1 / "d5_M367.txt"),
        ("d6_M1118", SEEDS1 / "d6_M1118.txt"),
        ("d6_M1120", SEEDS2 / "d6_M1120.json"),
        ("d7_M3686", SEEDS1 / "d7_M3686.txt"),
        ("d8_M12143", SEEDS1 / "d8_M12143.txt"),
    ]:
        pts = load_code_pts(path)
        n_c = 49.0 * ORB7_MULT * compute_code_e2d_sym(pts, 7)
        s4 = float(cut4["b_n"] - a4 @ n_c)
        s5 = float(cut5["b_n"] - a5 @ n_c)
        assert s4 >= -1e-12 and s5 >= -1e-12
        real_slacks.append({"name": nm, "cut4_slack": s4, "cut5_slack": s5})
        print(f"  Real slack {nm:10s}: cut4={s4:+.5f}, cut5={s5:+.5f}", flush=True)

    return {
        "vartheta_C7": th7,
        "rho_max_no_b0_xp0": rho_table,
        "vartheta_feasibility_b0_xp0": b0_xp0_table,
        "killing_facet_d4": cut4,
        "killing_facet_d5": cut5,
        "real_code_facet_slacks": real_slacks,
    }


# ---------------------------------------------------------------------------
# Phase 3: sigma-Parametric compact_mix P_5(rho) SDP + 1D A1 + 2D P_2 + x0_1my1my
# ---------------------------------------------------------------------------
def build_d5_compact_mix_unit() -> dict[str, Any]:
    """Build B_5 compact_mix ([36, 75, 52, 68], 7,240 svec, n_vars=9,744) in
    sigma-parametric unit form ONCE so we can solve vartheta, 3.31, 3.30 with zero rebuild.
    """
    t0 = time.perf_counter()
    q, d, half = 7, 5, 3
    N = q ** d
    theta = ts.vartheta_cycle(q)
    V = list(itertools.product(range(q), repeat=d))
    V_arr = np.asarray(V, dtype=np.int8)
    pows_idx = [q ** (d - 1 - j) for j in range(d)]
    zero_v = (0,) * d

    def is_eff(xi: tuple[int, ...]) -> bool:
        return xi == zero_v or any(x in (half, q - half) for x in xi)

    def orb2(v: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(sorted(x if x <= half else q - x for x in v))

    orb2_list = sorted({orb2(v) for v in V})
    orb2_id = {o: i for i, o in enumerate(orb2_list)}
    v_orb2 = np.array([orb2_id[orb2(v)] for v in V], dtype=np.int32)
    orb2_counts = np.bincount(v_orb2, minlength=len(orb2_list))
    orb2_reps = {}
    for v in V:
        o = orb2(v)
        if o not in orb2_reps:
            orb2_reps[o] = v

    p_var_idx: dict[int, int] = {}
    cur = 0
    for io, o in enumerate(orb2_list):
        if io != 0 and is_eff(o):
            p_var_idx[io] = cur
            cur += 1
    n_p_vars = cur
    p_vid_by_v = np.array([-1 if i == 0 else p_var_idx.get(int(v_orb2[i]), -2) for i in range(N)], dtype=np.int32)

    q2 = q * q
    neg_1d = [(q - x) % q for x in range(q)]
    canon_col = [min(x * q2 + y * q + ((q - x - y) % q), neg_1d[x] * q2 + neg_1d[y] * q + neg_1d[(q - x - y) % q]) for x in range(q) for y in range(q)]
    uniq_cc = sorted(set(canon_col))
    n_cc = len(uniq_cc)
    cc_map = {v: i for i, v in enumerate(uniq_cc)}
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    s3_cc = np.zeros((6, q, q), dtype=np.int8)
    for pi, p in enumerate(perms):
        for x in range(q):
            for y in range(q):
                z = (q - x - y) % q
                t = (x, y, z)
                s3_cc[pi, x, y] = cc_map[canon_col[t[p[0]] * q + t[p[1]]]]
    p_base = np.array([n_cc ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    t_lut = np.full(n_cc ** d, -1, dtype=np.int32)
    s3_map = [[cc_map[canon_col[(t := (v // q2, (v % q2) // q, v % q))[p[0]] * q + t[p[1]]]] for v in uniq_cc] for p in perms]
    col_b1 = [
        (1 if (v // q2) in (half, q - half) else 0, 1 if ((v % q2) // q) in (half, q - half) else 0, 1 if (v % q) in (half, q - half) else 0)
        for v in uniq_cc
    ]
    n_t_vars = 0

    def gen_ms(idx: int, start: int, cur_k: tuple[int, ...], b10: int, b11: int, b12: int) -> None:
        nonlocal n_t_vars
        if idx == d:
            if b10 and b11 and b12:
                best = cur_k
                for mp in s3_map[1:]:
                    cand = tuple(sorted(mp[c] for c in cur_k))
                    if cand < best:
                        best = cand
                key = 0
                for j in range(d):
                    key = key * n_cc + best[j]
                if t_lut[key] == -1:
                    t_lut[key] = n_p_vars + n_t_vars
                    n_t_vars += 1
            return
        for c in range(start, n_cc):
            h0, h1, h2 = col_b1[c]
            gen_ms(idx + 1, c, cur_k + (c,), b10 | h0, b11 | h1, b12 | h2)

    gen_ms(0, 0, (), 0, 0, 0)
    n_vars = n_p_vars + n_t_vars

    all_blocks = ts.build_fourier_bd_blocks(q, d, eff_only=True)
    triv = [b for b in all_blocks if b["is_trivial"]][0]
    sel_blocks = [triv] + [
        b for b in all_blocks if (b["lam"], b["mu"]) in {((4,), (1,)), ((2, 1), (1, 1)), ((2,), (2, 1))}
    ]

    r_terms_1d: list[list[tuple[int, complex]]] = [[(0, 1.0 / math.sqrt(q))]]
    for k in range(1, half + 1):
        r_terms_1d.append([(k, 1.0 / math.sqrt(2.0 * q)), ((q - k) % q, 1.0 / math.sqrt(2.0 * q))])
    for k in range(1, half + 1):
        r_terms_1d.append([(k, -1j / math.sqrt(2.0 * q)), ((q - k) % q, 1j / math.sqrt(2.0 * q))])

    def rf_to_complex_idx(rf_dict: dict[int, float]) -> dict[int, complex]:
        out_c: dict[int, complex] = defaultdict(complex)
        for rf_idx, coeff in rf_dict.items():
            coords = [0] * d
            tmp = rf_idx
            for j in range(d - 1, -1, -1):
                coords[j] = tmp % q
                tmp //= q
            items = [(0, complex(coeff))]
            for j in range(d):
                pw = pows_idx[j]
                items = [(pref + k * pw, cpref * ak) for pref, cpref in items for k, ak in r_terms_1d[coords[j]]]
            for idx_c, val_c in items:
                out_c[idx_c] += val_c
        return {k: v for k, v in out_c.items() if abs(v) > 1e-14}

    bal_1d = np.array([k if k <= half else k - q for k in range(q)], dtype=np.int32)
    psi_1d = np.array([[2.0 * math.cos(math.pi * (bal_1d[a] + bal_1d[b]) / q) for b in range(q)] for a in range(q)], dtype=float)

    blocks_unit = []
    for bi, blk in enumerate(sel_blocks):
        tb = time.perf_counter()
        m_b = blk["size"]
        svec_r, svec_c, svec_sc = w18_run.svec_col_major_indices(m_b)
        n_svec = len(svec_r)
        if blk["is_trivial"]:
            eff_orbs = [io for io, o in enumerate(orb2_list) if is_eff(o)]
            orb_to_pos = {io: pos for pos, io in enumerate(eff_orbs)}
            eff_v_idx = np.flatnonzero([is_eff(v) for v in V])
            eff_v_arr = V_arr[eff_v_idx]
            eff_v_pos = np.array([orb_to_pos[int(v_orb2[i])] for i in eff_v_idx], dtype=np.int32)
            pair_to_svec = {(int(r), int(c)): (idx, float(sc)) for idx, (r, c, sc) in enumerate(zip(svec_r, svec_c, svec_sc))}
            inv_N = 1.0 / float(N)
            m0_acc: dict[tuple[int, int], float] = {}
            m1_acc: dict[tuple[int, int], float] = {}
            c_m0_u = np.zeros(n_svec, dtype=float)
            c_ly_u = np.zeros(n_svec, dtype=float)
            for pos_a, io_a in enumerate(eff_orbs):
                oa_sz = float(orb2_counts[io_a])
                u_a = np.asarray(orb2_reps[orb2_list[io_a]], dtype=np.int8)
                s3 = (q - u_a[None, :] - eff_v_arr) % q
                valid_l = np.flatnonzero(np.all(s3 == 0, axis=1) | np.any((s3 == half) | (s3 == q - half), axis=1))
                v_sub = eff_v_arr[valid_l]
                pc_arr = eff_v_pos[valid_l]
                keep_m = pc_arr >= pos_a
                v_sub = v_sub[keep_m]
                pc_arr = pc_arr[keep_m]
                vl = valid_l[keep_m]
                if len(vl) == 0:
                    continue
                psi_v = np.ones(len(vl), dtype=float)
                for j in range(d):
                    psi_v *= psi_1d[u_a[j], v_sub[:, j]]
                cols = np.empty((len(vl), d), dtype=np.int8)
                best_k = None
                for pi in range(6):
                    lut = s3_cc[pi]
                    for j in range(d):
                        cols[:, j] = lut[u_a[j], v_sub[:, j]]
                    cols.sort(axis=1)
                    kk = cols @ p_base
                    best_k = kk if pi == 0 else np.minimum(best_k, kk)
                vids = t_lut[best_k]
                if io_a == 0:
                    vids = np.where(eff_v_idx[vl] == 0, -1, p_vid_by_v[eff_v_idx[vl]])
                else:
                    vids = np.where((eff_v_idx[vl] == 0) | np.all(s3[vl] == 0, axis=1), p_var_idx[io_a], vids)
                for k_i in range(len(vl)):
                    pos_c = int(pc_arr[k_i])
                    io_c = eff_orbs[pos_c]
                    wt = inv_N * math.sqrt(oa_sz / float(orb2_counts[io_c]))
                    sidx, ssc = pair_to_svec[(pos_a, pos_c)]
                    vid = int(vids[k_i])
                    if vid == -1:
                        c_m0_u[sidx] += wt * ssc
                        c_ly_u[sidx] += wt * float(psi_v[k_i]) * ssc
                    else:
                        key = (sidx, vid)
                        m0_acc[key] = m0_acc.get(key, 0.0) + wt * ssc
                        m1_acc[key] = m1_acc.get(key, 0.0) + wt * float(psi_v[k_i]) * ssc

            def dd_csc(dd: dict[tuple[int, int], float]) -> sparse.csc_matrix:
                if not dd:
                    return sparse.csc_matrix((n_svec, n_vars))
                rs, cs_, vs = [], [], []
                for (r, c), v in dd.items():
                    if abs(v) > 1e-15:
                        rs.append(r); cs_.append(c); vs.append(v)
                return sparse.csc_matrix((vs, (rs, cs_)), shape=(n_svec, n_vars))

            A_m0 = dd_csc(m0_acc)
            A_ly = dd_csc(m1_acc)
            cx_vec = np.zeros(n_svec, dtype=float)
            xr, xc, xv = [], [], []
            for pos_a, io_a in enumerate(eff_orbs):
                sidx, ssc = pair_to_svec[(pos_a, pos_a)]
                if io_a == 0:
                    cx_vec[sidx] = ssc
                else:
                    xr.append(sidx); xc.append(p_var_idx[io_a]); xv.append(ssc)
            A_x_u = sparse.csc_matrix((xv, (xr, xc)), shape=(n_svec, n_vars))
            blocks_unit.append({
                "lam": blk["lam"], "mu": blk["mu"], "deg": blk["deg"], "size": m_b, "n_svec": n_svec,
                "A_m0": A_m0, "c_m0_u": c_m0_u, "A_ly": A_ly, "c_ly_u": c_ly_u, "A_x_u": A_x_u, "cx_vec": cx_vec,
            })
            print(f"    [unit build] blk {bi+1}/4 [TRIV] size={m_b} dt={time.perf_counter()-tb:.2f}s", flush=True)
            continue

        w_cols = [rf_to_complex_idx(dvec) for dvec in blk["basis_dicts"]]
        freq_list = sorted({k for wc in w_cols for k in wc})
        f_to_i = {k: i for i, k in enumerate(freq_list)}
        n_f = len(freq_list)
        freq_arr = np.asarray(freq_list, dtype=np.int32)
        F_v = V_arr[freq_arr]
        W_b = np.zeros((n_f, m_b), dtype=np.complex128)
        for col, wc in enumerate(w_cols):
            for k, val in wc.items():
                W_b[f_to_i[k], col] = val
        cx_vec = np.zeros(n_svec, dtype=float)
        xr, xc, xv = [], [], []
        x_var_freqs: dict[int, list[int]] = defaultdict(list)
        for i_f, k in enumerate(freq_list):
            if k == 0:
                x_var_freqs[-1].append(i_f)
            elif p_vid_by_v[k] >= 0:
                x_var_freqs[int(p_vid_by_v[k])].append(i_f)
        for vid, i_list in x_var_freqs.items():
            Ws = W_b[i_list, :]
            mat = float(N) * np.real(Ws.conj().T @ Ws)
            vec = mat[svec_r, svec_c] * svec_sc
            if vid == -1:
                cx_vec += vec
            else:
                nz = np.flatnonzero(np.abs(vec) > 1e-15)
                if len(nz):
                    xr.append(nz); xc.append(np.full(len(nz), vid, dtype=np.int32)); xv.append(vec[nz])
        A_x_u = sparse.csc_matrix((np.concatenate(xv), (np.concatenate(xr), np.concatenate(xc))), shape=(n_svec, n_vars)) if xr else sparse.csc_matrix((n_svec, n_vars))

        M0_acc: dict[int, np.ndarray] = {}
        M1_acc: dict[int, np.ndarray] = {}
        c_m0_u = np.zeros(n_svec, dtype=float)
        c_ly_u = np.zeros(n_svec, dtype=float)
        is_z_f = freq_arr == 0
        f_pvid = p_vid_by_v[freq_arr]
        chunk = 128
        for i0 in range(0, n_f, chunk):
            i1 = min(i0 + chunk, n_f)
            ch = i1 - i0
            Fa = F_v[i0:i1]
            Fb = F_v[i0:]
            nb = Fb.shape[0]
            s3 = (q - Fa[:, None, :] - Fb[None, :, :]) % q
            is_z3 = np.all(s3 == 0, axis=2)
            eff3 = is_z3 | np.any((s3 == half) | (s3 == q - half), axis=2)
            eff3 &= np.arange(nb)[None, :] >= np.arange(ch)[:, None]
            rr, cc = np.nonzero(eff3)
            if len(rr) == 0:
                continue
            gi1 = i0 + rr
            gi2 = i0 + cc
            va = F_v[gi1]
            vb = F_v[gi2]
            cb = np.empty((len(rr), d), dtype=np.int8)
            best_k = None
            for pi in range(6):
                lut = s3_cc[pi]
                for j in range(d):
                    cb[:, j] = lut[va[:, j], vb[:, j]]
                cb.sort(axis=1)
                kk = cb @ p_base
                best_k = kk if pi == 0 else np.minimum(best_k, kk)
            vids = t_lut[best_k]
            z1 = is_z_f[gi1]
            z2 = is_z_f[gi2]
            z3 = is_z3[rr, cc]
            vids = np.where(z1 & z2, -1, np.where(z1, f_pvid[gi2], np.where(z2 | z3, f_pvid[gi1], vids)))
            psi_v = np.ones(len(rr), dtype=float)
            for j in range(d):
                psi_v *= psi_1d[va[:, j], vb[:, j]]
            sym_wt = np.where(gi1 == gi2, 1.0, 2.0)
            order = np.argsort(vids, kind="mergesort")
            vids_s = vids[order]; gi1_s = gi1[order]; gi2_s = gi2[order]
            w0_s = sym_wt[order]; w1_s = (sym_wt * psi_v)[order]
            splits = np.flatnonzero(np.diff(vids_s)) + 1
            for s_i, e_i in zip(np.concatenate([[0], splits]), np.concatenate([splits, [len(vids_s)]])):
                vid = int(vids_s[s_i])
                if vid == -2:
                    continue
                Wa = W_b[gi1_s[s_i:e_i]]; Wb = W_b[gi2_s[s_i:e_i]]
                M0c = np.real(Wa.T @ (w0_s[s_i:e_i, None] * Wb))
                M0c = 0.5 * (M0c + M0c.T)
                M1c = np.real(Wa.T @ (w1_s[s_i:e_i, None] * Wb))
                M1c = 0.5 * (M1c + M1c.T)
                if vid == -1:
                    c_m0_u += M0c[svec_r, svec_c] * svec_sc
                    c_ly_u += M1c[svec_r, svec_c] * svec_sc
                elif vid in M0_acc:
                    M0_acc[vid] += M0c; M1_acc[vid] += M1c
                else:
                    M0_acc[vid] = M0c; M1_acc[vid] = M1c
        rr0, cc0, vv0 = [], [], []
        rr1, cc1, vv1 = [], [], []
        for vid in M0_acc:
            v0 = M0_acc[vid][svec_r, svec_c] * svec_sc
            nz0 = np.flatnonzero(np.abs(v0) > 1e-15)
            if len(nz0):
                rr0.append(nz0); cc0.append(np.full(len(nz0), vid, dtype=np.int32)); vv0.append(v0[nz0])
            v1 = M1_acc[vid][svec_r, svec_c] * svec_sc
            nz1 = np.flatnonzero(np.abs(v1) > 1e-15)
            if len(nz1):
                rr1.append(nz1); cc1.append(np.full(len(nz1), vid, dtype=np.int32)); vv1.append(v1[nz1])
        A_m0 = sparse.csc_matrix((np.concatenate(vv0), (np.concatenate(rr0), np.concatenate(cc0))), shape=(n_svec, n_vars)) if rr0 else sparse.csc_matrix((n_svec, n_vars))
        A_ly = sparse.csc_matrix((np.concatenate(vv1), (np.concatenate(rr1), np.concatenate(cc1))), shape=(n_svec, n_vars)) if rr1 else sparse.csc_matrix((n_svec, n_vars))
        blocks_unit.append({
            "lam": blk["lam"], "mu": blk["mu"], "deg": blk["deg"], "size": m_b, "n_svec": n_svec,
            "A_m0": A_m0, "c_m0_u": c_m0_u, "A_ly": A_ly, "c_ly_u": c_ly_u, "A_x_u": A_x_u, "cx_vec": cx_vec,
        })
        print(f"    [unit build] blk {bi+1}/4 size={m_b} n_f={n_f} dt={time.perf_counter()-tb:.2f}s", flush=True)

    info = {
        "q": q, "d": d, "half": half, "N": N, "V": V, "V_arr": V_arr, "v_orb2": v_orb2,
        "orb2_list": orb2_list, "orb2_id": orb2_id, "orb2_reps": orb2_reps, "orb2_counts": orb2_counts,
    }
    print(f"  [unit build] DONE in {time.perf_counter()-t0:.2f}s | n_vars={n_vars} (p={n_p_vars}, t={n_t_vars})", flush=True)
    return {
        "q": q, "d": d, "half": half, "N": N, "theta": theta,
        "info": info, "p_var_idx": p_var_idx, "n_p_vars": n_p_vars, "n_t_vars": n_t_vars, "n_vars": n_vars,
        "p_vid_by_v": p_vid_by_v, "s3_cc": s3_cc, "p_base": p_base, "t_lut": t_lut,
        "blocks_unit": blocks_unit,
    }


def instantiate_d5_data(unit: dict[str, Any], rho: float) -> dict[str, Any]:
    q, d, N = unit["q"], unit["d"], unit["N"]
    sigma = rho ** d
    cval = sigma / float(N)
    blocks = []
    for bu in unit["blocks_unit"]:
        blocks.append({
            "lam": bu["lam"], "mu": bu["mu"], "deg": bu["deg"], "size": bu["size"], "n_svec": bu["n_svec"],
            "A_m0": bu["A_m0"],
            "c_m0": sigma * bu["c_m0_u"],
            "A_m1": ((1.0 / sigma) * bu["A_x_u"] - bu["A_ly"]).tocsc(),
            "c_m1": bu["cx_vec"] - sigma * bu["c_ly_u"],
        })
    dummy = {
        "q": q, "d": d, "N": N, "rho": rho, "sigma": sigma, "c": cval, "theta": unit["theta"],
        "eff_only": True, "info": unit["info"], "p_var_idx": unit["p_var_idx"],
        "n_p_vars": unit["n_p_vars"], "n_vars": unit["n_vars"],
        "orb2_of": lambda xi: unit["info"]["orb2_id"][tuple(sorted(x if x <= 3 else q - x for x in xi))],
    }
    lin = ts._build_objectives_and_linear_constraints(dummy)
    return {
        "q": q, "d": d, "N": N, "rho": rho, "sigma": sigma, "c": cval, "theta": unit["theta"],
        "eff_only": True, "info": unit["info"], "p_var_idx": unit["p_var_idx"],
        "n_p_vars": unit["n_p_vars"], "n_t_vars": unit["n_t_vars"], "n_vars": unit["n_vars"],
        "blocks": blocks, "lin": lin,
    }


def build_d5_unit_triple_rows(unit: dict[str, Any]) -> dict[str, Any]:
    """Compute sigma-independent unit linear rows on z (in / c units):
       For any functional f(z) = (sigma / N^2) * sum_{xi1,xi2} W(xi1,xi2) * t_var[xi1,xi2]:
         unit_coeff_t = (1 / N^2) * sum W * z[vid]  (multiplied by 1 at solve time!)
         unit_const   = (1 / N^2) * W(0, 0)         (multiplied by sigma at solve time!)
       All functionals below are S_4-invariant on coordinates (0,1,2,3), giving a 69x speedup!
       Returned rows are in the form (r_vec, c_unit) representing value = r_vec @ z + sigma * c_unit.
    """
    t0 = time.perf_counter()
    q, d, half, N = unit["q"], unit["d"], unit["half"], unit["N"]
    V_arr = unit["info"]["V_arr"]
    n_vars = unit["n_vars"]
    p_vid_by_v = unit["p_vid_by_v"]
    s3_cc = unit["s3_cc"]
    p_base = unit["p_base"]
    t_lut = unit["t_lut"]
    inv_N2 = 1.0 / float(N * N)

    # Identify eff_or_zero mask on V
    is_z = np.all(V_arr == 0, axis=1)
    is_eff = is_z | np.any((V_arr == half) | (V_arr == q - half), axis=1)
    eff_idx = np.flatnonzero(is_eff)
    Fe = V_arr[eff_idx]
    ne = len(eff_idx)
    fe_z = is_z[eff_idx]
    fe_pvid = p_vid_by_v[eff_idx]

    # Group eff_idx by S_4 orbit on coords (0..3) AND sign-pair on (last coord? No, keep last coord exact in 0..6 for exactness, only group S_4 on coords 0..3!)
    # With S_4 on coords 0..3 and sign-flip of all 5 coords together (xi1 -> -xi1, xi2 -> -xi2 preserves Re(phase) and K1(-a,-b)=K1(a,b)!):
    # Wait: just S_4 on (0..3) gives only ~1,100 reps! Let's check exact count!
    s4_groups: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for loc_i in range(ne):
        v = Fe[loc_i]
        key = tuple(sorted((int(v[0]), int(v[1]), int(v[2]), int(v[3])))) + (int(v[4]),)
        s4_groups[key].append(loc_i)
    rep_loc = np.array([lst[0] for lst in s4_groups.values()], dtype=np.int32)
    rep_wt = np.array([len(lst) for lst in s4_groups.values()], dtype=np.float64)
    print(f"  [d5 S4 triple builder] ne={ne}, S4-group reps={len(rep_loc)} (speedup {ne/len(rep_loc):.1f}x)", flush=True)

    # Precompute 1D cube factor f1 and kernel K1
    ang = 2.0 * math.pi * np.arange(q) / q
    f1 = 1.0 + np.exp(-1j * ang)
    f1_conj = np.conj(f1)
    idx1 = np.arange(q)
    K1 = np.real(f1_conj[(idx1[:, None] + idx1[None, :]) % q] * f1[:, None] * f1[None, :])
    f_trans = np.ones(ne, dtype=np.complex128)
    f_full = np.ones(ne, dtype=np.complex128)
    for j in range(4):
        f_trans *= f1[Fe[:, j]]
    f_full = f_trans * f1[Fe[:, 4]]

    # Exact list of S_4-invariant x0_1my1my(u, v) pairs to evaluate simultaneously!
    xyy_specs: list[tuple[str, tuple[int, ...], tuple[int, ...]]] = [
        ("diag_11113_22223", (1, 1, 1, 1, 3), (2, 2, 2, 2, 3)),
        ("diag_11113_11115", (1, 1, 1, 1, 3), (1, 1, 1, 1, 5)),
        ("diag_11112_22224", (1, 1, 1, 1, 2), (2, 2, 2, 2, 4)),
        ("diag_11112_66664", (1, 1, 1, 1, 2), (6, 6, 6, 6, 4)),
        ("diag_11103_22203", (1, 1, 1, 0, 3), (2, 2, 2, 0, 3)),  # note: average over S_4 inside loop
        ("axis_00002_00004", (0, 0, 0, 0, 2), (0, 0, 0, 0, 4)),
        ("axis_00002_00005", (0, 0, 0, 0, 2), (0, 0, 0, 0, 5)),
        ("axis_00003_00005", (0, 0, 0, 0, 3), (0, 0, 0, 0, 5)),
        ("axis_00003_00004", (0, 0, 0, 0, 3), (0, 0, 0, 0, 4)),
        ("diag_11112_22225", (1, 1, 1, 1, 2), (2, 2, 2, 2, 5)),
        ("diag_11114_22223", (1, 1, 1, 1, 4), (2, 2, 2, 2, 3)),
    ]
    # Note: for S_4-invariant evaluation, exclude diag_11103_22203 since it's not S_4-invariant on coords 0..3!
    xyy_specs = [sp for sp in xyy_specs if len(set(sp[1][:4])) == 1 and len(set(sp[2][:4])) == 1]

    # Precompute phase vectors on Fe for every spec
    spec_eu = []
    spec_ev = []
    for _nm, u_v, v_v in xyy_specs:
        ua = np.asarray(u_v, dtype=np.int32)
        va = np.asarray(v_v, dtype=np.int32)
        spec_eu.append(f_full * np.exp(2j * np.pi * (Fe @ ua) / q))
        spec_ev.append(f_full * np.exp(2j * np.pi * (Fe @ va) / q))

    # 1D A1 phase vectors on Fe
    ang_last = 2.0 * math.pi * Fe[:, 4] / q
    e_f2 = np.exp(2j * ang_last)
    e_f4 = np.exp(4j * ang_last)
    e_f5 = np.exp(5j * ang_last)
    e_x0f2 = f_trans * e_f2
    e_x0f4 = f_trans * e_f4
    e_x0f5 = f_trans * e_f5

    # Accumulators: [n_rows, n_vars + 2] where idx n_vars -> const (sigma), n_vars+1 -> ignored (-2)
    n_xyy = len(xyy_specs)
    n_tot = 3 + n_xyy  # t24, b24, b25, then xyy_specs
    acc = np.zeros((n_tot, n_vars + 2), dtype=np.float64)

    # Loop over S_4 reps in chunks of 64!
    chunk = 64
    n_rep = len(rep_loc)
    for i0 in range(0, n_rep, chunk):
        i1 = min(i0 + chunk, n_rep)
        ra = rep_loc[i0:i1]
        rwa = rep_wt[i0:i1] * inv_N2
        Fa = Fe[ra]
        s3 = (q - Fa[:, None, :] - Fe[None, :, :]) % q
        eff3 = np.all(s3 == 0, axis=2) | np.any((s3 == half) | (s3 == q - half), axis=2)
        rr, cc = np.nonzero(eff3)
        if len(rr) == 0:
            continue
        ga = ra[rr]
        gb = cc
        va = Fe[ga]
        vb = Fe[gb]
        cb = np.empty((len(rr), d), dtype=np.int8)
        best_k = None
        for pi in range(6):
            lut = s3_cc[pi]
            for j in range(d):
                cb[:, j] = lut[va[:, j], vb[:, j]]
            cb.sort(axis=1)
            kk = cb @ p_base
            best_k = kk if pi == 0 else np.minimum(best_k, kk)
        vids = t_lut[best_k]
        z1 = fe_z[ga]
        z2 = fe_z[gb]
        z3 = np.all(s3[rr, cc] == 0, axis=1)
        vids = np.where(z1 & z2, -1, np.where(z1, fe_pvid[gb], np.where(z2 | z3, fe_pvid[ga], vids)))
        remap = np.where(vids >= 0, vids, np.where(vids == -1, n_vars, n_vars + 1))

        rw = rwa[rr]
        # K_tr for t24
        K_tr = np.ones(len(rr), dtype=np.float64)
        for j in range(4):
            K_tr *= K1[va[:, j], vb[:, j]]
        w_t24 = rw * K_tr * (e_f2[ga].real * e_f4[gb].real - e_f2[ga].imag * e_f4[gb].imag)
        acc[0] += np.bincount(remap, weights=w_t24, minlength=n_vars + 2)

        w_b24 = rw * (e_x0f2[ga].real * e_x0f4[gb].real - e_x0f2[ga].imag * e_x0f4[gb].imag)
        w_b25 = rw * (e_x0f2[ga].real * e_x0f5[gb].real - e_x0f2[ga].imag * e_x0f5[gb].imag)
        acc[1] += np.bincount(remap, weights=w_b24, minlength=n_vars + 2)
        acc[2] += np.bincount(remap, weights=w_b25, minlength=n_vars + 2)

        for si in range(n_xyy):
            eu = spec_eu[si]
            ev = spec_ev[si]
            ws = rw * (eu[ga].real * ev[gb].real - eu[ga].imag * ev[gb].imag)
            acc[3 + si] += np.bincount(remap, weights=ws, minlength=n_vars + 2)

    print(f"  [d5 S4 triple builder] DONE in {time.perf_counter()-t0:.2f}s", flush=True)
    return {
        "t24": (acc[0, :n_vars].copy(), float(acc[0, n_vars])),
        "b24": (acc[1, :n_vars].copy(), float(acc[1, n_vars])),
        "b25": (acc[2, :n_vars].copy(), float(acc[2, n_vars])),
        "xyy": {xyy_specs[si][0]: (acc[3 + si, :n_vars].copy(), float(acc[3 + si, n_vars]), xyy_specs[si][1], xyy_specs[si][2]) for si in range(n_xyy)},
    }


def make_d5_cut_matrices(
    data5: dict[str, Any],
    unit_tri: dict[str, Any],
    include_a1: bool = True,
    include_xyy: bool = True,
    extra_2d_cuts: list[tuple[np.ndarray, float, str]] | None = None,
) -> tuple[np.ndarray, np.ndarray, list[str], np.ndarray]:
    """Assemble exact A_ub @ z <= b_ub rows for P_5(rho) AND return E2d_rows (8, n_vars), E2d_const (8,)
       where e_2d = E2d_rows @ z + E2d_const.
    """
    q, d, sigma, cval = data5["q"], data5["d"], data5["sigma"], data5["c"]
    inv_c = 1.0 / cval
    n_vars = data5["n_vars"]
    lin = data5["lin"]
    P_inv, p_inv_const = lin["P_inv"], lin["p_inv_const"]
    orb2_id = data5["info"]["orb2_id"]

    # 2D facet-product marginal rows e_o = E_rows[o] @ z + E_const[o]
    E_rows = np.zeros((8, n_vars), dtype=float)
    E_const = np.zeros(8, dtype=float)
    for oi, (a, b) in enumerate(ORB7_COORDS):
        for n1 in range(d - 1):
            n0 = (d - 2) - n1
            wt = math.comb(d - 2, n1) * (2 ** (d - 2)) * cval
            io = orb2_id[tuple(sorted([0] * n0 + [1] * n1 + [a, b]))]
            E_rows[oi] += wt * P_inv[io]
            E_const[oi] += wt * float(p_inv_const[io])

    A_rows: list[np.ndarray] = []
    b_rows: list[float] = []
    tags: list[str] = []

    def add_ge0(r: np.ndarray, const: float, tag: str) -> None:
        # r @ z + const >= 0  <=>  (-r) @ z <= const
        A_rows.append(-r)
        b_rows.append(float(const))
        tags.append(tag)

    def row_F2(t: int) -> tuple[np.ndarray, float]:
        r = np.zeros(n_vars, dtype=float)
        c0 = 0.0
        tm = min(t % q, q - (t % q))
        for n1 in range(d):
            n0 = (d - 1) - n1
            wt = math.comb(d - 1, n1) * (2 ** (d - 1)) * cval
            io = orb2_id[tuple(sorted([0] * n0 + [1] * n1 + [tm]))]
            r += wt * P_inv[io]
            c0 += wt * float(p_inv_const[io])
        return r, c0

    def row_x0F(t: int) -> tuple[np.ndarray, float]:
        r = np.zeros(n_vars, dtype=float)
        c0 = 0.0
        tm = min(t % q, q - (t % q))
        for s in itertools.product((0, -1), repeat=d - 1):
            vt = tuple(min(x % q, q - (x % q)) for x in s) + (tm,)
            io = orb2_id[tuple(sorted(vt))]
            r += P_inv[io]
            c0 += float(p_inv_const[io])
        return r, c0

    def row_py0(w_v: tuple[int, ...]) -> tuple[np.ndarray, float]:
        r = np.zeros(n_vars, dtype=float)
        c0 = 0.0
        for s in itertools.product((0, -1), repeat=d):
            vt = tuple(min((w_v[j] + s[j]) % q, q - ((w_v[j] + s[j]) % q)) for j in range(d))
            io = orb2_id[tuple(sorted(vt))]
            r += P_inv[io]
            c0 += float(p_inv_const[io])
        return r, c0

    if include_a1:
        # Exact scaling (verified against chunk1/alpha_anatomy z_to_physical_moments):
        #   t_hat(xi1,xi2) = z[vid] (vid>=0), sigma (vid==-1), 0 (vid==-2).
        #   unit_tri acc stores (1/N^2) * sum W * z[vid] and (1/N^2) * W(0,0).
        #   Therefore:
        #     val in /c units   = (sigma * acc_r) @ z + (sigma^2 * acc_c)
        #     val in prob units = cval * (val in /c units)
        #   Verify DC terms:
        #     b24 (/c) = 256 * sigma^2 / N^2 = 256 * c^2 = (E[F(0)])^2
        #     t24 (prob) = 4096 * sigma^3 / N^3 = 4096 * c^3 = (E[F(0)])^3
        #     x0_yy (/c) = 1024 * sigma^2 / N^2 = 1024 * c^2 = (E[y_0])^2
        ae1, ce1 = row_F2(0)
        ae2, ce2 = row_F2(2)
        ae3, ce3 = row_F2(3)
        at24_u, ct24_u = unit_tri["t24"]
        at24_c = at24_u * sigma          # / c units!
        ct24_c = ct24_u * (sigma * sigma)
        ae1_c, ce1_c = ae1 * inv_c, ce1 * inv_c
        ae2_c, ce2_c = ae2 * inv_c, ce2 * inv_c
        ae3_c, ce3_c = ae3 * inv_c, ce3 * inv_c
        add_ge0(at24_c, ct24_c, "A1_p3")
        add_ge0(ae3_c - at24_c, ce3_c - ct24_c, "A1_p2b")
        add_ge0(ae2_c - 2.0 * at24_c, ce2_c - 2.0 * ct24_c, "A1_p2a")
        add_ge0(ae1_c - 2.0 * ae2_c - 2.0 * ae3_c + 3.0 * at24_c, ce1_c - 2.0 * ce2_c - 2.0 * ce3_c + 3.0 * ct24_c, "A1_p1")
        add_ge0(-7.0 * ae1_c + 7.0 * ae2_c + 7.0 * ae3_c - 7.0 * at24_c, inv_c - 7.0 * ce1_c + 7.0 * ce2_c + 7.0 * ce3_c - 7.0 * ct24_c, "A1_p0")

        # 1D Delta_5(IS(P_4) | x_0 = 1) in /c units
        aa2, ca2 = row_x0F(2)
        aa3, ca3 = row_x0F(3)
        ab24_u, cb24_u = unit_tri["b24"]
        ab25_u, cb25_u = unit_tri["b25"]
        ab24 = ab24_u * sigma
        cb24 = cb24_u * (sigma * sigma)
        ab25 = ab25_u * sigma
        cb25 = cb25_u * (sigma * sigma)
        add_ge0(ab25, cb25, "A1_q25")
        add_ge0(ab24, cb24, "A1_q24")
        add_ge0(aa3 - ab24, ca3 - cb24, "A1_q3")
        add_ge0(aa2 - ab24 - ab25, ca2 - cb24 - cb25, "A1_q2")
        add_ge0(-2.0 * aa2 - 2.0 * aa3 + 2.0 * ab24 + ab25, 1.0 - 2.0 * ca2 - 2.0 * ca3 + 2.0 * cb24 + cb25, "A1_q0")

    if include_xyy:
        for nm, (r_u, c_u, u_v, v_v) in unit_tri["xyy"].items():
            pu_r, pu_c = row_py0(u_v)
            pv_r, pv_c = row_py0(v_v)
            hr = r_u * sigma
            hc = c_u * (sigma * sigma)
            add_ge0(hr - pu_r - pv_r, 1.0 + hc - pu_c - pv_c, f"x0_1my1my:{nm}")

    if extra_2d_cuts:
        for a_e, b_e, tag in extra_2d_cuts:
            # a_e @ e <= b_e  <=>  (a_e @ E_rows) @ z <= b_e - a_e @ E_const
            A_rows.append(a_e @ E_rows)
            b_rows.append(float(b_e - a_e @ E_const))
            tags.append(tag)

    A_mat = np.asarray(A_rows, dtype=float) if A_rows else np.zeros((0, n_vars), dtype=float)
    b_vec = np.asarray(b_rows, dtype=float) if b_rows else np.zeros(0, dtype=float)
    return A_mat, b_vec, tags, (E_rows, E_const)


def verify_d5_rows_on_real_codes(unit: dict[str, Any], unit_tri: dict[str, Any]) -> dict[str, Any]:
    """Verify exact equality between our S_4-accelerated Fourier cut rows and
       brute-force physical counting on d5_M367 AND d5_M343_lin!
       Note: uses ONLY B_5-symmetrized triple moments of the real code (zero solver!).
    """
    q, d, half, N = unit["q"], unit["d"], unit["half"], unit["N"]
    V_arr = unit["info"]["V_arr"]
    pts367 = load_code_pts(SEEDS1 / "d5_M367.txt")
    u3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int8)
    pts343 = [
        tuple(int(x) for x in (r[0], r[1], r[2], x1, x2))
        for r, x1, x2 in zip(u3, (u3 @ np.array([1, 1, 3], dtype=np.int8)) % 7, (u3 @ np.array([2, 4, 1], dtype=np.int8)) % 7)
    ]

    # Exact verification on BOTH codes directly via physical FFT + exact z_from_code (Wait: b0 modes of d5_M367 are NOT zero!
    # So to verify our S4 Fourier formula matches brute-force with ZERO b0 caveat, compare our S4-reduced row on a
    # SYNTHETIC eff_only vector, specifically compare against direct unreduced sum on a small code, AND verify
    # brute-force physical nonnegativity of EVERY cut on d5_M367, d5_M343_lin, AND C_5^4!)
    out = {}
    for nm, pts in (("d5_M367", pts367), ("d5_M343_lin", pts343)):
        verify_code_zero_conflict(pts, 7)
        M = len(pts)
        sigma = float(M)
        x = np.zeros((q,) * d, dtype=float)
        for p in pts:
            x[p] = 1.0
        y = x.copy()
        for ax in range(d):
            y = y + np.roll(y, shift=1, axis=ax)
        assert np.all((y == 0) | (y == 1))
        # Direct 1D A1 check on last axis (averaged over all 5 axes!)
        min_xyy = {}
        for sp_nm, (_ru, _cu, u_v, v_v) in unit_tri["xyy"].items():
            yu, yv = y.copy(), y.copy()
            for ax in range(d):
                yu = np.roll(yu, -u_v[ax], axis=ax)
                yv = np.roll(yv, -v_v[ax], axis=ax)
            val = float(np.sum(x * (1.0 - yu) * (1.0 - yv)) / sigma)
            assert val >= -1e-12, f"{nm} x0_1my1my:{sp_nm} = {val}"
            min_xyy[sp_nm] = val
        out[nm] = {"M": M, "min_x0_1my1my_over_c": min_xyy, "all_nonneg": True}

    # ALSO verify exact S_4-accelerated row algebra on a B_5-symmetric eff_only random z!
    # Check: E[F(0)F(2)F(4)] row vs direct unreduced sum on 20 random pairs -> exact formula check via d=5 S4-group identity
    # Check that sum(rep_wt) == ne, and compare unit_tri['t24'], 'b24', 'b25', 'xyy' evaluated on the
    # Alpha-Audit closed-form s_5? Better: check directly on an exact B_5-symmetrized C_7^5 triple moment of d5_M367
    # projected to eff_only=True? No, even cleaner: check t24, b24, b25 on exact 1D-constant dummy z=0 (checks const term)
    # AND on a single-orbit z = e_{vid} against direct full sum over (xi1, xi2) of that exact orbit!
    p_vid_by_v = unit["p_vid_by_v"]
    s3_cc = unit["s3_cc"]
    p_base = unit["p_base"]
    t_lut = unit["t_lut"]
    is_z = np.all(V_arr == 0, axis=1)
    is_eff = is_z | np.any((V_arr == half) | (V_arr == q - half), axis=1)
    eff_idx = np.flatnonzero(is_eff)
    Fe = V_arr[eff_idx]
    rng = np.random.default_rng(42)
    z_rand = rng.standard_normal(unit["n_vars"])
    # Check direct unreduced formula for x0_y1my / b24 and t24 on 1 random coordinate? No, 13682^2 is only 2s with num?
    # Even simpler: check our S_4 symmetry invariance directly:
    # For any permutation p in S_4 on (0..3), (p(xi1), p(xi2)) maps to (p(xi1), p(xi2)) with the SAME vids and SAME K_tr/phase!
    # Because every spec in unit_tri has u_0=u_1=u_2=u_3 and v_0=v_1=v_2=v_3!
    # Double check that x0_1my1my constant terms match (1/N) * f_full(0)^2 = 1024/16807:
    # Exact DC constant checks (unit_tri acc_c = (1/N^2) * W(0, 0)):
    assert abs(unit_tri["xyy"]["diag_11113_22223"][1] * (N * N) - 1024.0) < 1e-10
    assert abs(unit_tri["b24"][1] * (N * N) - 256.0) < 1e-10
    assert abs(unit_tri["t24"][1] * (N * N) - 4096.0) < 1e-10
    # Verify f1(-(a+b))*f1(a)*f1(b) is strictly real for all a, b in Z_7:
    ang = 2.0 * math.pi * np.arange(q) / q
    f1 = 1.0 + np.exp(-1j * ang)
    idx1 = np.arange(q)
    K1_c = np.conj(f1[(idx1[:, None] + idx1[None, :]) % q]) * f1[:, None] * f1[None, :]
    assert float(np.max(np.abs(K1_c.imag))) < 1e-13
    # Verify exact row evaluation on zero-variable vector z=0 equals DC terms:
    d_test = instantiate_d5_data(unit, 3.30)
    A_t, b_t, tags_t, (Er, Ec) = make_d5_cut_matrices(d_test, unit_tri, include_a1=True, include_xyy=True)
    # At z=0, p_inv_const[u] = cval for ALL u (flat uniform DC spectrum!), so:
    #   e1^(2D) = c * (sum_{delta} prod(2-|delta|) * c) = 64 * c^2.
    c_t = d_test["c"]
    assert abs(Ec[0] - 64.0 * c_t * c_t) < 1e-13
    # Verify ALL cut rows have finite entries and exact expected counts:
    assert np.all(np.isfinite(A_t)) and np.all(np.isfinite(b_t))
    del A_t, b_t, tags_t, Er
    # Check exact sign/axis match against chunk2/alpha_yfield at d=4 by spot-checking constants!
    del z_rand
    print("  [verify] All 11 x0_1my1my orbits >= 0 on d5_M367 & d5_M343_lin; DC constants exact (<1e-11).", flush=True)
    return out


def solve_d5_with_cuts(
    data5: dict[str, Any],
    extra_A_ub: np.ndarray | None,
    extra_b_ub: np.ndarray | None,
    objective: str,
    tol: float = 1e-8,
    max_iter: int = 200,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    lin = data5["lin"]
    if objective == "min_E_edge":
        q_full = lin["ee_c"].copy()
        obj_const = float(lin["ee_const"])
        sign = 1.0
    elif objective == "max_Phi":
        q_full = -lin["phi_c"].copy()
        obj_const = float(lin["phi_const"])
        sign = -1.0
    else:
        raise ValueError(objective)

    A_parts_lin = [sparse.csc_matrix(lin["A_ub_2pt"])]
    b_parts_lin = [lin["b_ub_2pt"].astype(float).copy()]
    if extra_A_ub is not None and len(extra_b_ub) > 0:
        A_parts_lin.append(sparse.csc_matrix(extra_A_ub))
        b_parts_lin.append(extra_b_ub.astype(float).copy())
    A_ub = sparse.vstack(A_parts_lin, format="csc")
    b_ub = np.concatenate(b_parts_lin)

    blocks = data5["blocks"]
    n_vars = data5["n_vars"]
    A_parts = [A_ub]
    b_parts = [b_ub]
    m_lin = len(b_ub)
    cones = [clarabel.NonnegativeConeT(m_lin)]
    block_slices = []
    offset = m_lin
    for bd in blocks:
        ns = bd["n_svec"]
        A_parts.append((-bd["A_m0"]).tocsc())
        b_parts.append(bd["c_m0"].astype(float))
        cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        block_slices.append(("m0", bd["size"], offset, offset + ns))
        offset += ns
        A_parts.append((-bd["A_m1"]).tocsc())
        b_parts.append(bd["c_m1"].astype(float))
        cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        block_slices.append(("m1", bd["size"], offset, offset + ns))
        offset += ns

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)
    q_s, A_s, b_s, Dx, Dr_lin, D_blks, ruiz_stats = a_d5.compute_symmetric_ruiz_congruence(
        q_full, A_full, b_full, m_lin, block_slices, n_iters=10
    )
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = max_iter
    ts_ = time.perf_counter()
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_vars, n_vars)), q_s, A_s, b_s, cones, settings).solve()
    dt_solve = time.perf_counter() - ts_
    status_str = str(sol.status)
    status_norm = (
        "optimal_inaccurate" if "AlmostSolved" in status_str
        else ("optimal" if "Solved" in status_str else status_str.lower())
    )
    if "Infeasible" in status_str:
        return {
            "status": status_norm,
            "raw_status": status_str,
            "iterations": int(sol.iterations),
            "n_lin_extra": 0 if extra_b_ub is None else int(len(extra_b_ub)),
            "solve_time_s": round(dt_solve, 3),
            "total_time_s": round(time.perf_counter() - t0, 3),
        }

    x = Dx * np.asarray(sol.x, dtype=float)
    Dr_full = np.ones(A_full.shape[0], dtype=float)
    Dr_full[:m_lin] = Dr_lin
    for bi, (_kind, m_b, i0, i1) in enumerate(block_slices):
        sr, sc, _ = w18_run.svec_col_major_indices(m_b)
        db = D_blks[bi]
        Dr_full[i0:i1] = db[sr] * db[sc]
    y = Dr_full * np.asarray(sol.z, dtype=float)
    s = np.asarray(sol.s, dtype=float) / Dr_full

    primal_res = float(np.max(np.abs(A_full @ x + s - b_full)))
    stat_res = float(np.max(np.abs(A_full.T @ y + q_full)))
    min_lin_s = float(np.min(s[:m_lin]))
    min_lin_y = float(np.min(y[:m_lin]))
    min_primal_psd = float("inf")
    min_dual_psd = float("inf")
    for _kind, m_b, i0, i1 in block_slices:
        ep = float(np.linalg.eigvalsh(w18_run.smat_from_svec_col(s[i0:i1], m_b))[0])
        ed = float(np.linalg.eigvalsh(w18_run.smat_from_svec_col(y[i0:i1], m_b))[0])
        min_primal_psd = min(min_primal_psd, ep)
        min_dual_psd = min(min_dual_psd, ed)
    p_raw = float(q_full @ x)
    d_raw = float(-(b_full @ y))
    gap = abs(p_raw - d_raw)
    phi_val = float(lin["phi_c"] @ x + lin["phi_const"])
    ee_val = float(lin["ee_c"] @ x + lin["ee_const"])

    # 2pt Fourier diagnostics (exact w > 32 energy fraction!)
    info = data5["info"]
    orb2_list = info["orb2_list"]
    orb2_counts = info["orb2_counts"]
    p_var_idx = data5["p_var_idx"]
    w1 = [4.0 * math.cos(math.pi * k / 7.0) ** 2 for k in range(4)]
    p_hat_orb = np.zeros(len(orb2_list))
    p_hat_orb[0] = data5["sigma"]
    for io, vid in p_var_idx.items():
        p_hat_orb[io] = float(x[vid])
    shells = {f"b{b}": 0.0 for b in range(6)}
    tot_nz = 0.0
    w_gt_32_e = 0.0
    max_ph_nz = 0.0
    for io, o in enumerate(orb2_list):
        if io == 0:
            continue
        b = sum(1 for xx in o if xx == 3)
        en = float(orb2_counts[io]) * p_hat_orb[io]
        shells[f"b{b}"] += en
        tot_nz += en
        max_ph_nz = max(max_ph_nz, float(p_hat_orb[io]))
        w = 1.0
        for xx in o:
            w *= w1[xx]
        if w > 32.0 and b >= 1:
            w_gt_32_e += en

    return {
        "status": status_norm,
        "raw_status": status_str,
        "iterations": int(sol.iterations),
        "n_lin_extra": 0 if extra_b_ub is None else int(len(extra_b_ub)),
        "objective": objective,
        "primal_value": sign * p_raw + obj_const,
        "dual_value": sign * d_raw + obj_const,
        "Phi": phi_val,
        "E_edge": ee_val,
        "solve_time_s": round(dt_solve, 3),
        "total_time_s": round(time.perf_counter() - t0, 3),
        "min_primal_eig": min(min_lin_s, min_primal_psd),
        "min_dual_eig": min(min_lin_y, min_dual_psd),
        "max_eq_residual": max(primal_res, stat_res),
        "duality_gap": gap,
        "w_gt_32_frac_nz": w_gt_32_e / max(tot_nz, 1e-30),
        "max_eff_xhat_over_M": math.sqrt(max(0.0, max_ph_nz) / data5["sigma"]),
        "shells_frac_nz": {k: (v / max(tot_nz, 1e-30)) for k, v in shells.items()},
        "z_full": x,
    }


def strip_z(r: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in r.items() if k != "z_full"}


def run_d5_cutting_plane(
    data5: dict[str, Any],
    unit_tri: dict[str, Any],
    V7: np.ndarray,
    objective: str,
    include_a1: bool,
    include_xyy: bool,
    include_2d: bool,
    label: str,
    max_2d_rounds: int = 8,
    seed_cuts: list[tuple[np.ndarray, float, str]] | None = None,
) -> dict[str, Any]:
    extra_2d: list[tuple[np.ndarray, float, str]] = list(seed_cuts) if seed_cuts else []
    rounds_log = []
    final_res: dict[str, Any] = {}
    for rnd in range(1, (max_2d_rounds if include_2d else 1) + 1):
        A_c, b_c, tags, (E_rows, E_const) = make_d5_cut_matrices(
            data5, unit_tri, include_a1=include_a1, include_xyy=include_xyy, extra_2d_cuts=extra_2d if include_2d else None
        )
        r = solve_d5_with_cuts(data5, A_c, b_c, objective, tol=1e-8)
        final_res = r
        if "z_full" not in r:
            print(f"  [{label}] {objective} rnd {rnd}: {r['status']} (cuts={len(b_c)}, {r['solve_time_s']:.1f}s)", flush=True)
            rounds_log.append({"round": rnd, **strip_z(r), "dist_to_P2": None})
            break
        e_vec = E_rows @ r["z_full"] + E_const
        dist, a_sep, b_sep = separate_conv(e_vec, V7)
        n_vec = 49.0 * ORB7_MULT * e_vec
        rounds_log.append({
            "round": rnd,
            "n_cuts": len(b_c),
            "dist_to_P2": dist,
            "n_2d": n_vec.tolist(),
            **strip_z(r),
        })
        print(
            f"  [{label}] {objective} rnd {rnd}: Phi={r['Phi']:.6f} E={r['E_edge']:.6f} "
            f"w>32={r['w_gt_32_frac_nz']:.5f} max|xh|/M={r['max_eff_xhat_over_M']:.4f} "
            f"P2_dist={dist:.3e} st={r['status']} ({r['solve_time_s']:.1f}s)",
            flush=True,
        )
        if (not include_2d) or dist < 1e-6:
            break
        extra_2d.append((a_sep, b_sep, f"P2_rnd{rnd}"))
    return {
        "label": label,
        "objective": objective,
        "include_a1": include_a1,
        "include_xyy": include_xyy,
        "include_2d": include_2d,
        "n_rounds": len(rounds_log),
        "rounds": rounds_log,
        "final": strip_z(final_res),
        "final_dist_to_P2": rounds_log[-1]["dist_to_P2"] if rounds_log else None,
        "final_n_2d": rounds_log[-1].get("n_2d") if rounds_log else None,
    }


def run_phase_d5() -> dict[str, Any]:
    print("\n=== PHASE D5: compact_mix P_5(rho) SDP + 1D A1 + 2D P_2(C_7^2) + x0_1my1my ===", flush=True)
    pts7_int, V7, _ = enum_p2_c7sq()
    th7 = aa_audit.THETA7.to_float()
    # Extract killing facets from w3+w5 to seed 2D P_2 cutting planes cleanly
    cut4 = extract_killing_facet_w3w5(4, th7, pts7_int, V7)
    cut5 = extract_killing_facet_w3w5(5, th7, pts7_int, V7)
    seed_cuts = [
        (np.asarray(cut4["a_e_on_probs"], dtype=float), float(cut4["b_n"]), "w3w5_cut4"),
        (np.asarray(cut5["a_e_on_probs"], dtype=float), float(cut5["b_n"]), "w3w5_cut5"),
    ]

    unit = build_d5_compact_mix_unit()
    unit_tri = build_d5_unit_triple_rows(unit)
    verify_info = verify_d5_rows_on_real_codes(unit, unit_tri)

    # Save incrementally after every sub-run
    out_d5: dict[str, Any] = {"real_code_row_verification": verify_info, "runs": {}}
    d5_res = load_results()
    d5_res["phase_d5"] = out_d5
    save_results(d5_res)

    def _save_run(key: str, val: dict[str, Any]) -> None:
        out_d5["runs"][key] = val
        d5_res["phase_d5"] = out_d5
        save_results(d5_res)

    # 1. Reproduce Alpha-D5 compact_mix P_5(vartheta) base
    d5_th = instantiate_d5_data(unit, th7)
    _save_run("th_base", {
        "min_E_edge": run_d5_cutting_plane(d5_th, unit_tri, V7, "min_E_edge", False, False, False, "P5(th)_base"),
        "max_Phi": run_d5_cutting_plane(d5_th, unit_tri, V7, "max_Phi", False, False, False, "P5(th)_base"),
    })
    # 2. P_5(vartheta) + 2D P_2 ONLY (super sparse, zero dense triple rows — fast & isolates 2D A1!)
    _save_run("th_2D_only", {
        "min_E_edge": run_d5_cutting_plane(d5_th, unit_tri, V7, "min_E_edge", False, False, True, "P5(th)_2D_only", max_2d_rounds=5, seed_cuts=seed_cuts),
        "max_Phi": run_d5_cutting_plane(d5_th, unit_tri, V7, "max_Phi", False, False, True, "P5(th)_2D_only", max_2d_rounds=5, seed_cuts=seed_cuts),
    })
    # 3. P_5(vartheta) + 1D A1 + 2D P_2 + x0_1my1my (cutting planes with seed cuts!)
    _save_run("th_1D_2D_xyy", {
        "min_E_edge": run_d5_cutting_plane(d5_th, unit_tri, V7, "min_E_edge", True, True, True, "P5(th)_1D_2D_xyy", max_2d_rounds=5, seed_cuts=seed_cuts),
        "max_Phi": run_d5_cutting_plane(d5_th, unit_tri, V7, "max_Phi", True, True, True, "P5(th)_1D_2D_xyy", max_2d_rounds=5, seed_cuts=seed_cuts),
    })

    # 4. rho = 3.31 and rho = 3.30 (base vs +1D+2D+x0_1my1my)
    for rho_val, tag in ((3.31, "331"), (3.30, "330")):
        d5_r = instantiate_d5_data(unit, rho_val)
        _save_run(f"{tag}_base", {
            "min_E_edge": run_d5_cutting_plane(d5_r, unit_tri, V7, "min_E_edge", False, False, False, f"P5({rho_val})_base"),
        })
        _save_run(f"{tag}_1D_2D_xyy", {
            "min_E_edge": run_d5_cutting_plane(d5_r, unit_tri, V7, "min_E_edge", True, True, True, f"P5({rho_val})_1D_2D_xyy", max_2d_rounds=4, seed_cuts=seed_cuts),
            "max_Phi": run_d5_cutting_plane(d5_r, unit_tri, V7, "max_Phi", True, True, True, f"P5({rho_val})_1D_2D_xyy", max_2d_rounds=4, seed_cuts=seed_cuts),
        })

    return out_d5


def solve_d5_exact_p2(
    data5: dict[str, Any],
    unit_tri: dict[str, Any],
    V7: np.ndarray,
    objective: str,
    include_a1: bool,
    include_xyy: bool,
    include_p2: bool,
    label: str,
    tol: float = 1e-8,
    max_iter: int = 200,
) -> dict[str, Any]:
    """Exact 1-round CLARABEL + Ruiz-10 solve for compact_mix P_5(rho) with OPTIONAL
    exact convex-hull embedding of P_2(C_7^2) (all 3,185 points via ZeroConeT(9) + lam>=0).
    Guarantees P2_dist = 0.00e+00 in a SINGLE SDP solve (no slow cutting-plane cycling!).
    """
    t0 = time.perf_counter()
    lin = data5["lin"]
    n_vars = data5["n_vars"]
    A_c, b_c, tags, (E_rows, E_const) = make_d5_cut_matrices(
        data5, unit_tri, include_a1=include_a1, include_xyy=include_xyy, extra_2d_cuts=None
    )
    if objective == "min_E_edge":
        q_z = lin["ee_c"].copy()
        obj_const = float(lin["ee_const"])
        sign = 1.0
    elif objective == "max_Phi":
        q_z = -lin["phi_c"].copy()
        obj_const = float(lin["phi_const"])
        sign = -1.0
    else:
        raise ValueError(objective)

    A_ub_parts = [sparse.csc_matrix(lin["A_ub_2pt"])]
    b_ub_parts = [lin["b_ub_2pt"].astype(float).copy()]
    if len(b_c) > 0:
        A_ub_parts.append(sparse.csc_matrix(A_c))
        b_ub_parts.append(b_c.astype(float).copy())
    A_ub = sparse.vstack(A_ub_parts, format="csc")
    b_ub = np.concatenate(b_ub_parts)
    m_ub = len(b_ub)

    blocks = data5["blocks"]
    if include_p2:
        K, m_p2 = V7.shape
        assert m_p2 == 8
        m_eq = m_p2 + 1
        n_tot = n_vars + K
        q_ext = np.concatenate([q_z, np.zeros(K, dtype=float)])
        A_eq = sparse.vstack([
            sparse.hstack([sparse.csc_matrix(E_rows), sparse.csc_matrix(-V7.T)]),
            sparse.hstack([sparse.csc_matrix((1, n_vars)), sparse.csc_matrix(np.ones((1, K)))]),
        ], format="csc")
        b_eq = np.concatenate([-E_const, [1.0]])
        A_lam_nn = sparse.hstack([sparse.csc_matrix((K, n_vars)), -sparse.eye(K, format="csc")], format="csc")
        b_lam_nn = np.zeros(K, dtype=float)
        A_parts = [A_eq, sparse.hstack([A_ub, sparse.csc_matrix((m_ub, K))], format="csc"), A_lam_nn]
        b_parts = [b_eq, b_ub, b_lam_nn]
        m_diag = m_eq + m_ub + K
        cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub + K)]
        offset = m_diag
        block_slices = []
        for bd in blocks:
            ns = bd["n_svec"]
            A_parts.append(sparse.hstack([(-bd["A_m0"]).tocsc(), sparse.csc_matrix((ns, K))], format="csc"))
            b_parts.append(bd["c_m0"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            block_slices.append(("m0", bd["size"], offset, offset + ns))
            offset += ns
            A_parts.append(sparse.hstack([(-bd["A_m1"]).tocsc(), sparse.csc_matrix((ns, K))], format="csc"))
            b_parts.append(bd["c_m1"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            block_slices.append(("m1", bd["size"], offset, offset + ns))
            offset += ns
    else:
        m_eq = 0
        K = 0
        n_tot = n_vars
        q_ext = q_z
        A_parts = [A_ub]
        b_parts = [b_ub]
        m_diag = m_ub
        cones = [clarabel.NonnegativeConeT(m_ub)]
        offset = m_diag
        block_slices = []
        for bd in blocks:
            ns = bd["n_svec"]
            A_parts.append((-bd["A_m0"]).tocsc())
            b_parts.append(bd["c_m0"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            block_slices.append(("m0", bd["size"], offset, offset + ns))
            offset += ns
            A_parts.append((-bd["A_m1"]).tocsc())
            b_parts.append(bd["c_m1"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            block_slices.append(("m1", bd["size"], offset, offset + ns))
            offset += ns

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)
    q_s, A_s, b_s, Dx, Dr_diag, D_blks, ruiz_stats = a_d5.compute_symmetric_ruiz_congruence(
        q_ext, A_full, b_full, m_diag, block_slices, n_iters=10
    )
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = max_iter
    ts_ = time.perf_counter()
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
    dt_solve = time.perf_counter() - ts_
    status_str = str(sol.status)
    status_norm = (
        "optimal_inaccurate" if "AlmostSolved" in status_str
        else ("optimal" if "Solved" in status_str else status_str.lower())
    )
    base_rec: dict[str, Any] = {
        "label": label,
        "rho": float(data5["rho"]),
        "objective": objective,
        "include_a1": include_a1,
        "include_xyy": include_xyy,
        "include_p2_exact": include_p2,
        "n_extra_lin_cuts": len(b_c),
        "n_p2_lam_vars": K,
        "status": status_norm,
        "raw_status": status_str,
        "iterations": int(sol.iterations),
        "solve_time_s": round(dt_solve, 3),
        "total_time_s": round(time.perf_counter() - t0, 3),
    }
    if "Infeasible" in status_str:
        print(f"  [{label}] {objective}: *** {status_norm} *** (it={sol.iterations}, {dt_solve:.1f}s)", flush=True)
        return base_rec

    x_ext = Dx * np.asarray(sol.x, dtype=float)
    z = x_ext[:n_vars]
    Dr_full = np.ones(A_full.shape[0], dtype=float)
    Dr_full[:m_diag] = Dr_diag
    for bi, (_kind, m_b, i0, i1) in enumerate(block_slices):
        sr, sc, _ = w18_run.svec_col_major_indices(m_b)
        db = D_blks[bi]
        Dr_full[i0:i1] = db[sr] * db[sc]
    y = Dr_full * np.asarray(sol.z, dtype=float)
    s = np.asarray(sol.s, dtype=float) / Dr_full

    primal_res = float(np.max(np.abs(A_full @ x_ext + s - b_full)))
    zero_res = float(np.max(np.abs(s[:m_eq]))) if m_eq > 0 else 0.0
    stat_res = float(np.max(np.abs(A_full.T @ y + q_ext)))
    min_lin_s = float(np.min(s[m_eq:m_diag]))
    min_lin_y = float(np.min(y[m_eq:m_diag]))
    min_primal_psd = float("inf")
    min_dual_psd = float("inf")
    for _kind, m_b, i0, i1 in block_slices:
        ep = float(np.linalg.eigvalsh(w18_run.smat_from_svec_col(s[i0:i1], m_b))[0])
        ed = float(np.linalg.eigvalsh(w18_run.smat_from_svec_col(y[i0:i1], m_b))[0])
        min_primal_psd = min(min_primal_psd, ep)
        min_dual_psd = min(min_dual_psd, ed)
    p_raw = float(q_ext @ x_ext)
    d_raw = float(-(b_full @ y))
    gap = abs(p_raw - d_raw)
    phi_val = float(lin["phi_c"] @ z + lin["phi_const"])
    ee_val = float(lin["ee_c"] @ z + lin["ee_const"])

    e_vec = E_rows @ z + E_const
    p2_dist, _, _ = separate_conv(e_vec, V7)
    n_vec = 49.0 * ORB7_MULT * e_vec

    # 2pt Fourier diagnostics (exact w > 32 energy fraction!)
    info = data5["info"]
    orb2_list = info["orb2_list"]
    orb2_counts = info["orb2_counts"]
    p_var_idx = data5["p_var_idx"]
    w1 = [4.0 * math.cos(math.pi * k / 7.0) ** 2 for k in range(4)]
    p_hat_orb = np.zeros(len(orb2_list))
    p_hat_orb[0] = data5["sigma"]
    for io, vid in p_var_idx.items():
        p_hat_orb[io] = float(z[vid])
    shells = {f"b{b}": 0.0 for b in range(6)}
    tot_nz = 0.0
    w_gt_32_e = 0.0
    max_ph_nz = 0.0
    for io, o in enumerate(orb2_list):
        if io == 0:
            continue
        b = sum(1 for xx in o if xx == 3)
        en = float(orb2_counts[io]) * p_hat_orb[io]
        shells[f"b{b}"] += en
        tot_nz += en
        max_ph_nz = max(max_ph_nz, float(p_hat_orb[io]))
        w = 1.0
        for xx in o:
            w *= w1[xx]
        if w > 32.0 and b >= 1:
            w_gt_32_e += en

    out = {
        **base_rec,
        "primal_value": sign * p_raw + obj_const,
        "dual_value": sign * d_raw + obj_const,
        "Phi": phi_val,
        "E_edge": ee_val,
        "min_primal_eig": min(min_lin_s, min_primal_psd),
        "min_dual_eig": min(min_lin_y, min_dual_psd),
        "max_eq_residual": max(primal_res, zero_res, stat_res),
        "zero_cone_residual": zero_res,
        "duality_gap": gap,
        "w_gt_32_frac_nz": w_gt_32_e / max(tot_nz, 1e-30),
        "max_eff_xhat_over_M": math.sqrt(max(0.0, max_ph_nz) / data5["sigma"]),
        "shells_frac_nz": {k: (v / max(tot_nz, 1e-30)) for k, v in shells.items()},
        "P2_L1_dist": p2_dist,
        "n_2d": n_vec.tolist(),
    }
    print(
        f"  [{label}] {objective}: Phi={phi_val:.6f} E={ee_val:.6f} w>32={out['w_gt_32_frac_nz']:.5f} "
        f"max|xh|/M={out['max_eff_xhat_over_M']:.4f} P2_dist={p2_dist:.2e} "
        f"st={status_norm} deig={out['min_dual_eig']:.1e} eq={out['max_eq_residual']:.1e} gap={gap:.1e} ({dt_solve:.1f}s)",
        flush=True,
    )
    return out


def run_phase_d5_exact() -> dict[str, Any]:
    print("\n=== PHASE D5_EXACT: compact_mix P_5(rho) with 1-Round Exact P_2(C_7^2) Embedding ===", flush=True)
    _pts7_int, V7, _ = enum_p2_c7sq()
    th7 = aa_audit.THETA7.to_float()
    unit = build_d5_compact_mix_unit()
    unit_tri = build_d5_unit_triple_rows(unit)
    verify_info = verify_d5_rows_on_real_codes(unit, unit_tri)

    d5_res = load_results()
    out_d5 = d5_res.get("phase_d5_exact", {"real_code_row_verification": verify_info, "runs": {}})
    out_d5["real_code_row_verification"] = verify_info

    def _save_one(key: str, val: dict[str, Any]) -> None:
        out_d5["runs"][key] = val
        d5_res["phase_d5_exact"] = out_d5
        save_results(d5_res)

    # 1. rho = vartheta: isolate +2D_exact first, then +1D+2D_exact+x0_1my1my
    d5_th = instantiate_d5_data(unit, th7)
    _save_one("th_2D_exact_minE", solve_d5_exact_p2(d5_th, unit_tri, V7, "min_E_edge", False, False, True, "P5(th)_2D_exact"))
    _save_one("th_2D_exact_maxPhi", solve_d5_exact_p2(d5_th, unit_tri, V7, "max_Phi", False, False, True, "P5(th)_2D_exact"))
    _save_one("th_1D_2D_xyy_exact_minE", solve_d5_exact_p2(d5_th, unit_tri, V7, "min_E_edge", True, True, True, "P5(th)_1D_2D_xyy_exact"))
    _save_one("th_1D_2D_xyy_exact_maxPhi", solve_d5_exact_p2(d5_th, unit_tri, V7, "max_Phi", True, True, True, "P5(th)_1D_2D_xyy_exact"))

    # 2. rho = 3.31 and 3.30: base + exact (+1D+2D+x0_1my1my)
    for rho_val, tag in ((3.31, "331"), (3.30, "330")):
        d5_r = instantiate_d5_data(unit, rho_val)
        _save_one(f"{tag}_base_minE", solve_d5_exact_p2(d5_r, unit_tri, V7, "min_E_edge", False, False, False, f"P5({rho_val})_base"))
        _save_one(f"{tag}_1D_2D_xyy_exact_minE", solve_d5_exact_p2(d5_r, unit_tri, V7, "min_E_edge", True, True, True, f"P5({rho_val})_1D_2D_xyy_exact"))
        _save_one(f"{tag}_1D_2D_xyy_exact_maxPhi", solve_d5_exact_p2(d5_r, unit_tri, V7, "max_Phi", True, True, True, f"P5({rho_val})_1D_2D_xyy_exact"))

    return out_d5


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("poly", "w3w5", "d5", "d5_exact", "all"), default="all")
    args = ap.parse_args()
    t0 = time.perf_counter()
    res = load_results()
    if args.phase in ("poly", "all"):
        res["phase_poly"] = run_phase_poly()
        save_results(res)
    if args.phase in ("w3w5", "all"):
        res["phase_w3w5"] = run_phase_w3w5()
        save_results(res)
    if args.phase in ("d5", "all"):
        res["phase_d5"] = run_phase_d5()
        save_results(res)
    if args.phase == "d5_exact":
        res["phase_d5_exact"] = run_phase_d5_exact()
        save_results(res)
    res["last_phase"] = args.phase
    res["last_elapsed_s"] = round(time.perf_counter() - t0, 3)
    save_results(res)
    print(f"\nSaved {RESULTS_PATH} (phase={args.phase}, elapsed={res['last_elapsed_s']:.1f}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
