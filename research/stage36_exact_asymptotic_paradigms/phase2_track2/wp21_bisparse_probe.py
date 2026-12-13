#!/usr/bin/env python3
"""
Stage 36 Phase 2 — Track 36-T2 (WP2.1 Part 3):
Bi-Sparse Dual-Bohr Family Probe (G_n = Y_n^{-1} = 2I_n + s1*S^a + s2*S^b) across d=4, 5, 6, 7
+ Exact max_2d_clq Diagnostics + Deep d=5 Y_367 Optimum Check (366 vs 367 vs 368!).

Strict Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS <= 6, PYTHONDONTWRITEBYTECODE=1.
"""
from __future__ import annotations

import itertools
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np

REPO = Path("/home/callard/shannon")
BIN = REPO / "research/stage26_theta_c7/scratch/wp21_bohr_search"
OUT_DIR = REPO / "research/stage36_exact_asymptotic_paradigms/phase2_track2"
OUT_JSON = OUT_DIR / "wp21_bisparse_out.json"

M_TAB = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
W0_TAB = np.array([3, 2, 1, 0, 0, 1, 2], dtype=np.int64)


def gf7_inv(mat: np.ndarray) -> np.ndarray:
    n = mat.shape[0]
    A = np.hstack([(mat % 7).astype(np.int64), np.eye(n, dtype=np.int64)])
    for c in range(n):
        piv = next((i for i in range(c, n) if A[i, c] % 7 != 0), None)
        assert piv is not None, "Singular"
        A[[c, piv]] = A[[piv, c]]
        A[c] = (A[c] * pow(int(A[c, c]), 5, 7)) % 7
        for i in range(n):
            if i != c and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[c]) % 7
    return (A[:, n:] % 7).astype(np.int8)


def circ(row: list[int]) -> np.ndarray:
    n = len(row)
    return np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=np.int8) % 7


def negacyc(row: list[int]) -> np.ndarray:
    n = len(row)
    M = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            v = row[(j - i) % n]
            if j - i < 0:
                v = (-v) % 7
            M[i, j] = v % 7
    return M


def block_diag(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n1, n2 = A.shape[0], B.shape[0]
    M = np.zeros((n1 + n2, n1 + n2), dtype=np.int8)
    M[:n1, :n1] = A % 7
    M[n1:, n1:] = B % 7
    return M


def max_2d_clq(Y: np.ndarray) -> int:
    d = Y.shape[0]
    allx = np.array(np.unravel_index(np.arange(7 ** d), (7,) * d), dtype=np.int64).T
    Yx = (allx @ Y.T.astype(np.int64)) % 7
    mask = np.all((Yx <= 2) | (Yx >= 5), axis=1).reshape((7,) * d)
    clq = np.zeros((7,) * d, dtype=np.int32)
    for e in itertools.product((0, 1), repeat=d):
        clq += np.roll(mask, shift=tuple(-b for b in e), axis=tuple(range(d)))
    return int(clq.max())


def fast_metrics(Y: np.ndarray) -> tuple[int, int]:
    d = Y.shape[0]
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    offs = offs[np.any(offs != 0, axis=1)]
    Ye = (offs @ Y.T.astype(np.int64)) % 7
    eb = int(np.prod(M_TAB[Ye], axis=1).sum()) // 2
    ei = int(np.prod(W0_TAB[Ye], axis=1).sum()) // 2
    return ei, eb


def run_cpp(Y: np.ndarray, r_cap: int = 99, l1_cap: int = 99, secs: float = 10.0, seed: int = 42, out_w: str | None = None) -> dict:
    n = Y.shape[0]
    y_str = ",".join(str(int(v) % 7) for v in Y.ravel())
    cmd = [
        str(BIN), "--n", str(n), "--Y", y_str,
        "--rcap", str(r_cap), "--l1cap", str(l1_cap),
        "--secs", str(secs), "--threads", "6", "--seed", str(seed),
    ]
    if out_w:
        cmd += ["--out", out_w]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    data = json.loads(res.stdout.strip().splitlines()[-1])
    assert data["verified_c7_bitsliced"] is True
    data["Y"] = (Y % 7).tolist()
    data["G_inv"] = gf7_inv(Y).tolist()
    return data


def main() -> None:
    t0 = time.time()
    out: dict = {}

    Y2 = negacyc([3, 1])
    Y3 = circ([3, 1, 6])
    Y4_108 = np.array([[6, 6, 0, 4], [4, 6, 1, 1], [6, 0, 4, 6], [0, 3, 1, 6]], dtype=np.int8)
    Y5_367 = negacyc([3, 6, 6, 0, 6])
    Y6_1118 = np.array([
        [0, 3, 6, 6, 0, 6],
        [0, 0, 6, 4, 1, 1],
        [0, 6, 6, 0, 6, 4],
        [0, 1, 3, 6, 6, 0],
        [6, 1, 0, 1, 3, 6],
        [0, 1, 2, 0, 1, 3],
    ], dtype=np.int8)

    # 1. d=4 Bi-Sparse Gems
    print("=== [d=4] Bi-Sparse Polynomial Family G_4 = 2I + s1*S^a + s2*S^b ===", flush=True)
    d4_cases = [
        ("d4_G=cyc_[2,1,0,6]", gf7_inv(circ([2, 1, 0, 6])), 5.0),
        ("d4_G=neg_[2,0,6,1]", gf7_inv(negacyc([2, 0, 6, 1])), 5.0),
        ("d4_G=neg_[2,1,1,0]", gf7_inv(negacyc([2, 1, 1, 0])), 5.0),
    ]
    out["d4_bisparse"] = {}
    for nm, Y, sc in d4_cases:
        ei, eb = fast_metrics(Y)
        mc = max_2d_clq(Y)
        r = run_cpp(Y, secs=sc)
        r.update({"E_int": ei, "E_box": eb, "max_2d_clq": mc})
        out["d4_bisparse"][nm] = r
        print(f"  {nm:28s}: Ei={ei:3d} Eb={eb:6d} maxClq={mc:2d} -> alpha={r['alpha']:3d} root={r['root']:.6f} /th^4={r['alpha_over_th7n']:.5f}", flush=True)

    # 2. d=5 Deep multi-seed probe on Y_367 (25s) + other d=5 bi-sparse hits!
    print("\n=== [d=5] Deep Probe of Y_367 (25s) & Other Bi-Sparse G_5 ===", flush=True)
    d5_cases = [
        ("d5_Y367_deep25s_seed101", Y5_367, 25.0, 101),
        ("d5_G=neg_[2,0,0,6,1]", gf7_inv(negacyc([2, 0, 0, 6, 1])), 8.0, 42),
        ("d5_G=neg_[2,0,1,0,1]", gf7_inv(negacyc([2, 0, 1, 0, 1])), 8.0, 42),
        ("d5_G=cyc_[2,0,1,1,6]", gf7_inv(circ([2, 0, 1, 1, 6])), 8.0, 42),
    ]
    out["d5_bisparse"] = {}
    for nm, Y, sc, sd in d5_cases:
        ei, eb = fast_metrics(Y)
        mc = max_2d_clq(Y)
        wout = str(OUT_DIR / "best_d5_deep_witness.json") if "deep25s" in nm else None
        r = run_cpp(Y, secs=sc, seed=sd, out_w=wout)
        r.update({"E_int": ei, "E_box": eb, "max_2d_clq": mc})
        out["d5_bisparse"][nm] = r
        print(f"  {nm:28s}: Ei={ei:3d} Eb={eb:6d} maxClq={mc:2d} -> alpha={r['alpha']:3d} root={r['root']:.6f} /th^5={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)

    # 3. d=6 Bi-Sparse Gems + Record Y6_1118 + Y5+[3] + Y4+Y2!
    print("\n=== [d=6] Bi-Sparse G_6 = 2I + B, Record Y6_1118, & Product Baselines ===", flush=True)
    d6_cases = [
        ("d6_G=neg_[2,0,0,1,1,0]", gf7_inv(negacyc([2, 0, 0, 1, 1, 0])), 15.0),
        ("d6_G=neg_[2,0,0,6,1,0]", gf7_inv(negacyc([2, 0, 0, 6, 1, 0])), 15.0),
        ("d6_G=neg_[2,0,6,1,0,0]", gf7_inv(negacyc([2, 0, 6, 1, 0, 0])), 15.0),
        ("d6_G=neg_[2,0,1,1,6,6]", gf7_inv(negacyc([2, 0, 1, 1, 6, 6])), 15.0),
        ("d6_G=cyc_[2,1,1,0,6,6]", gf7_inv(circ([2, 1, 1, 0, 6, 6])), 12.0),
        ("d6_Y6_from_NL_d6_1118", Y6_1118, 12.0),
        ("d6_Y5_oplus_3I1", block_diag(Y5_367, np.array([[3]], dtype=np.int8)), 12.0),
        ("d6_Y4_108_oplus_Y2", block_diag(Y4_108, Y2), 12.0),
    ]
    out["d6_bisparse"] = {}
    best6 = (0, "", None)
    for nm, Y, sc in d6_cases:
        ei, eb = fast_metrics(Y)
        mc = max_2d_clq(Y)
        r = run_cpp(Y, secs=sc)
        r.update({"E_int": ei, "E_box": eb, "max_2d_clq": mc})
        out["d6_bisparse"][nm] = r
        if r["alpha"] > best6[0]:
            best6 = (r["alpha"], nm, Y)
        print(f"  {nm:28s}: Ei={ei:4d} Eb={eb:7d} maxClq={mc:2d} -> alpha={r['alpha']:4d} root={r['root']:.6f} /th^6={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)
    if best6[2] is not None:
        print(f"  [d=6 BI-SPARSE BEST] {best6[1]} -> alpha = {best6[0]}", flush=True)

    # 4. d=7 Bi-Sparse Gems + Y3+Y4_108 + Y2+Y5 fullbox!
    print("\n=== [d=7] Bi-Sparse G_7 = 2I + B & Product Baselines ===", flush=True)
    d7_cases = [
        ("d7_G=cyc_[2,0,0,0,1,6,0]_r<=2", gf7_inv(circ([2, 0, 0, 0, 1, 6, 0])), 2, 15.0),
        ("d7_G=cyc_[2,0,0,0,1,6,0]_full", gf7_inv(circ([2, 0, 0, 0, 1, 6, 0])), 99, 15.0),
        ("d7_G=neg_[2,0,0,0,1,1,0]_r<=2", gf7_inv(negacyc([2, 0, 0, 0, 1, 1, 0])), 2, 15.0),
        ("d7_G=neg_[2,0,0,0,6,0,1]_r<=2", gf7_inv(negacyc([2, 0, 0, 0, 6, 0, 1])), 2, 15.0),
        ("d7_Y3_oplus_Y4_108_r<=2", block_diag(Y3, Y4_108), 2, 12.0),
    ]
    out["d7_bisparse"] = {}
    for nm, Y, rc, sc in d7_cases:
        ei, eb = fast_metrics(Y)
        r = run_cpp(Y, r_cap=rc, secs=sc)
        r.update({"E_int": ei, "E_box": eb})
        out["d7_bisparse"][nm] = r
        print(f"  {nm:32s}: V={r['V']:5d} Ei={ei:4d} Eb={eb:8d} -> alpha={r['alpha']:4d} root={r['root']:.6f} /th^7={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)

    out["total_elapsed_s"] = round(time.time() - t0, 2)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[DONE] Saved {OUT_JSON} in {out['total_elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
