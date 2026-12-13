#!/usr/bin/env python3
"""
Stage 36 Phase 2 — Track 36-T2 (WP2.1 Part 2):
Scalable All-n Stop-Band Matrix Family Constructor & Multi-Dimension (n = 4..10) C++ Bit-Sliced DLS Engine.
Families tested natively across n = 4..10:
  A. Optimal Ternary Circulants / Negacyclics (Y = 3I_n + A, A_ij in {-1,0,1})
  B. Complete Skew-Tournaments & Quadratic-Residue Paley Tournaments (Y = 3I_n + T_n, T_n^T = -T_n)
  C. Y_4 / Y_5 Skew-Entangled Block-Coupled Chains (breaking block-diagonal Y_2 + Y_5!)
  D. Non-Circulant Perturbations of Y_367 at d=5 (specifically probing 367/368!)
  E. Analytic All-n E_int = 0 Bidiagonal Baseline (3I_n + S)

Every witness is 100% pairwise-verified in full C_7^{boxtimes n} by the bit-sliced AVX/POPCOUNT verifier!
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
OUT_JSON = OUT_DIR / "wp21_all_n_results.json"

M_TAB = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
W0_TAB = np.array([3, 2, 1, 0, 0, 1, 2], dtype=np.int64)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def gf7_rank(mat: np.ndarray) -> int:
    M = (mat.copy() % 7).astype(np.int64)
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
    return r


def circ(row: list[int]) -> np.ndarray:
    n = len(row)
    return np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=np.int8) % 7


def negacyc(row: list[int]) -> np.ndarray:
    n = len(row)
    M = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            idx = j - i
            val = row[idx % n]
            if idx < 0:
                val = (-val) % 7
            M[i, j] = val % 7
    return M


def skew_tourn(n: int) -> np.ndarray:
    """Canonical all-n complete skew-tournament 3I_n + T_n (circulant for odd n, negacyclic for even n)."""
    if n % 2 == 1:
        half = (n - 1) // 2
        return circ([3] + [1] * half + [6] * half)
    return negacyc([3] + [1] * (n - 1))


def paley_tourn(p: int) -> np.ndarray:
    """Quadratic-residue Paley skew-tournament 3I_p + T_p for prime p == 3 (mod 4)."""
    qrs = {(x * x) % p for x in range(1, p)}
    row = [3] + [1 if d in qrs else 6 for d in range(1, p)]
    return circ(row)


def bidiag_eint0(n: int) -> np.ndarray:
    """Analytic all-n E_int = 0 bidiagonal family (circulant odd n, negacyclic even n)."""
    row = [3, 1] + [0] * (n - 2)
    return circ(row) if (n % 2 == 1) else negacyc(row)


def block_diag(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n1, n2 = A.shape[0], B.shape[0]
    M = np.zeros((n1 + n2, n1 + n2), dtype=np.int8)
    M[:n1, :n1] = A % 7
    M[n1:, n1:] = B % 7
    return M


def fast_metrics(Y: np.ndarray, offs: np.ndarray) -> tuple[int, int, int]:
    """Return (E_int, E_box, k3_min) for d <= 8."""
    Ye = (offs @ Y.T.astype(np.int64)) % 7
    e_box = int(np.prod(M_TAB[Ye], axis=1).sum()) // 2
    e_int = int(np.prod(W0_TAB[Ye], axis=1).sum()) // 2
    k3_min = int(np.sum((Ye == 3) | (Ye == 4), axis=1).min())
    return e_int, e_box, k3_min


def run_cpp(
    Y: np.ndarray,
    r_cap: int = 99,
    l1_cap: int = 99,
    secs: float = 5.0,
    threads: int = 6,
    seed: int = 42,
    out_witness: str | None = None,
) -> dict:
    n = Y.shape[0]
    y_str = ",".join(str(int(v) % 7) for v in Y.ravel())
    cmd = [
        str(BIN),
        "--n", str(n),
        "--Y", y_str,
        "--rcap", str(r_cap),
        "--l1cap", str(l1_cap),
        "--secs", str(secs),
        "--threads", str(threads),
        "--seed", str(seed),
    ]
    if out_witness:
        cmd += ["--out", out_witness]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    line = res.stdout.strip().splitlines()[-1]
    data = json.loads(line)
    assert data["verified_c7_bitsliced"] is True
    data["Y"] = (Y % 7).tolist()
    return data


def screen_ternary_circ_neg(d: int, max_wt: int | None = None) -> list[tuple[int, int, int, str, np.ndarray]]:
    """Exhaustively screen ternary (3I + {-1,0,1}) circulants & negacyclics of dimension d."""
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    offs = offs[np.any(offs != 0, axis=1)]
    cands = []
    seen = set()
    for kind, fn in [("cyc", circ), ("neg", negacyc)]:
        for tail in itertools.product((0, 1, 6), repeat=d - 1):
            wt = sum(1 for x in tail if x != 0)
            if wt == 0:
                continue
            if max_wt is not None and wt > max_wt:
                continue
            row = [3] + list(tail)
            Y = fn(row)
            if gf7_rank(Y) < d:
                continue
            ei, eb, k3m = fast_metrics(Y, offs)
            key = (ei, eb)
            if key not in seen:
                seen.add(key)
                cands.append((eb, ei, k3m, f"d{d}_{kind}_{row}", Y))
    return cands


def main() -> None:
    t0 = time.time()
    assert BIN.exists(), f"Compile {BIN} first!"
    results: dict = {"theta_c7": THETA_C7, "runs": {}}

    Y2 = negacyc([3, 1])
    Y3 = circ([3, 1, 6])
    Y4_108 = np.array([[6, 6, 0, 4], [4, 6, 1, 1], [6, 0, 4, 6], [0, 3, 1, 6]], dtype=np.int8)
    Y5_367 = negacyc([3, 6, 6, 0, 6])

    # =========================================================================
    # d = 4: Verify C++ engine against OPTIMAL 108 + solve skew_tourn & minEbox
    # =========================================================================
    print("=== [d=4] C++ Bit-Sliced DLS Verification & True Optima ===", flush=True)
    d4_list = [
        ("d4_Y4_108", Y4_108, 99, 99, 3.0),
        ("d4_skew_tourn_neg_[3,1,1,1]", skew_tourn(4), 99, 99, 4.0),
        ("d4_minEbox_neg_[3,1,0,1]", negacyc([3, 1, 0, 1]), 99, 99, 3.0),
        ("d4_Y4_108_L1<=4", Y4_108, 99, 4, 3.0),
    ]
    results["runs"]["d4"] = {}
    for nm, Y, rc, lc, sc in d4_list:
        r = run_cpp(Y, r_cap=rc, l1_cap=lc, secs=sc, threads=6)
        results["runs"]["d4"][nm] = r
        print(f"  {nm:30s}: V={r['V']:5d} E={r['E']:7d} -> alpha={r['alpha']:4d} root={r['root']:.6f} /th^4={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)

    # =========================================================================
    # d = 5: Deep probe of Y_367 (can it hit 367 or 368?!), top circ/neg, & 1-entry perturbations of Y_367!
    # =========================================================================
    print("\n=== [d=5] C++ Bit-Sliced DLS: Y_367, Top Circ/Neg, & Non-Circulant Perturbations ===", flush=True)
    offs5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    offs5 = offs5[np.any(offs5 != 0, axis=1)]

    # Generate all 1-entry ternary perturbations of Y5_367 and pick best 6 by (E_int, E_box)!
    pert5 = []
    seen_p5 = set()
    for i in range(5):
        for j in range(5):
            if i == j:
                continue
            for val in (0, 1, 6):
                if val == int(Y5_367[i, j]):
                    continue
                Yp = Y5_367.copy()
                Yp[i, j] = val
                if gf7_rank(Yp) < 5:
                    continue
                ei, eb, k3m = fast_metrics(Yp, offs5)
                if (ei, eb) not in seen_p5:
                    seen_p5.add((ei, eb))
                    pert5.append((ei, eb, k3m, f"d5_Y367_pert_{i}_{j}_to_{val}", Yp))
    pert5.sort(key=lambda x: (x[0] * 40 + x[1]))  # combined low E_int + low E_box score!

    d5_list = [
        ("d5_Y367_fullbox", Y5_367, 99, 99, 10.0),
        ("d5_Y367_L1<=5_subrank", Y5_367, 99, 5, 5.0),
        ("d5_Y367_L1<=6", Y5_367, 99, 6, 5.0),
        ("d5_Y367_L1<=7", Y5_367, 99, 7, 5.0),
        ("d5_Y367_r<=2", Y5_367, 2, 99, 5.0),
        ("d5_lowEint_cyc_[3,0,0,1,1]", circ([3, 0, 0, 1, 1]), 99, 99, 6.0),
        ("d5_minEbox_cyc_[3,0,1,6,0]", circ([3, 0, 1, 6, 0]), 99, 99, 6.0),
        ("d5_skew_tourn_cyc_[3,1,1,6,6]", skew_tourn(5), 99, 99, 6.0),
        ("d5_cyc_[3,0,0,6,1]", circ([3, 0, 0, 6, 1]), 99, 99, 5.0),
        ("d5_cyc_[3,0,0,1,6]", circ([3, 0, 0, 1, 6]), 99, 99, 5.0),
    ]
    for ei, eb, k3m, nm, Yp in pert5[:6]:
        d5_list.append((nm, Yp, 99, 99, 6.0))

    results["runs"]["d5"] = {}
    best_d5 = (0, "")
    for nm, Y, rc, lc, sc in d5_list:
        wpath = str(OUT_DIR / "best_d5_witness.json") if nm == "d5_Y367_fullbox" else None
        r = run_cpp(Y, r_cap=rc, l1_cap=lc, secs=sc, threads=6, out_witness=wpath)
        ei, eb, k3m = fast_metrics(Y, offs5)
        r.update({"E_int": ei, "E_box": eb, "k3_min": k3m})
        results["runs"]["d5"][nm] = r
        if r["alpha"] > best_d5[0]:
            best_d5 = (r["alpha"], nm)
        print(f"  {nm:32s}: V={r['V']:5d} Ei={ei:3d} Eb={eb:6d} -> alpha={r['alpha']:4d} root={r['root']:.6f} /th^5={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)
    print(f"  [d=5 BEST] {best_d5[1]} -> alpha = {best_d5[0]}", flush=True)

    # =========================================================================
    # d = 6: Exhaustive ternary circ/neg screening + Y_5-entangled + Y_3+Y_3!
    # =========================================================================
    print("\n=== [d=6] Exhaustive Ternary Circ/Neg Screening & C++ Bit-Sliced DLS ===", flush=True)
    cands6 = screen_ternary_circ_neg(6)
    cands6_eb = sorted(cands6, key=lambda x: (x[0], x[1]))
    cands6_ei = sorted(cands6, key=lambda x: (x[1], x[0]))
    cands6_comb = sorted(cands6, key=lambda x: (x[1] * 80 + x[0]))
    print(f"  d=6 unique ternary spectra: {len(cands6)}; min E_box={cands6_eb[0][0]} ({cands6_eb[0][3]}), min E_int={cands6_ei[0][1]} ({cands6_ei[0][3]})", flush=True)

    # Construct skew-entangled Y5 + [3] (coupling 6th coord symmetrically to Y5!)
    Y6_ent1 = block_diag(Y5_367, np.array([[3]], dtype=np.int8))
    Y6_ent1[0, 5] = 1; Y6_ent1[5, 0] = 6
    Y6_ent1[1, 5] = 1; Y6_ent1[5, 1] = 6
    Y6_ent1[2, 5] = 6; Y6_ent1[5, 2] = 1
    Y6_ent2 = block_diag(Y3, Y3)
    Y6_ent2[0, 3] = 1; Y6_ent2[3, 0] = 6
    Y6_ent2[1, 4] = 1; Y6_ent2[4, 1] = 6
    Y6_ent2[2, 5] = 1; Y6_ent2[5, 2] = 6

    offs6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
    offs6 = offs6[np.any(offs6 != 0, axis=1)]

    d6_suite: list[tuple[str, np.ndarray, int, int, float]] = [
        ("d6_Y3_oplus_Y3", block_diag(Y3, Y3), 99, 99, 6.0),
        ("d6_Y3_oplus_Y3_skew_ent", Y6_ent2, 99, 99, 8.0),
        ("d6_Y5_oplus_3_skew_ent", Y6_ent1, 99, 99, 8.0),
        ("d6_skew_tourn_neg_[3,1,1,1,1,1]", skew_tourn(6), 99, 99, 8.0),
        ("d6_bidiag_Eint0", bidiag_eint0(6), 99, 99, 5.0),
    ]
    seen6_nm = set()
    for item in cands6_comb[:5] + cands6_eb[:3] + cands6_ei[:3]:
        if item[3] not in seen6_nm:
            seen6_nm.add(item[3])
            d6_suite.append((item[3], item[4], 99, 99, 10.0))

    results["runs"]["d6"] = {}
    best_d6 = (0, "", None)
    for nm, Y, rc, lc, sc in d6_suite:
        if gf7_rank(Y) < 6:
            continue
        r = run_cpp(Y, r_cap=rc, l1_cap=lc, secs=sc, threads=6)
        ei, eb, k3m = fast_metrics(Y, offs6)
        r.update({"E_int": ei, "E_box": eb, "k3_min": k3m})
        results["runs"]["d6"][nm] = r
        if r["alpha"] > best_d6[0]:
            best_d6 = (r["alpha"], nm, Y)
        print(f"  {nm:34s}: V={r['V']:5d} Ei={ei:4d} Eb={eb:7d} -> alpha={r['alpha']:4d} root={r['root']:.6f} /th^6={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)
    # Also test sub-rank L1-Bohr ball (L1 <= 6, |B|=4,681 < 4.3318^6=6,603!) on best d=6 matrix!
    if best_d6[2] is not None:
        r_sr6 = run_cpp(best_d6[2], r_cap=99, l1_cap=6, secs=6.0, threads=6)
        results["runs"]["d6"][f"{best_d6[1]}_L1<=6_subrank"] = r_sr6
        print(f"  [d=6 BEST] {best_d6[1]} -> alpha = {best_d6[0]} (subrank L1<=6: V={r_sr6['V']} -> alpha={r_sr6['alpha']})", flush=True)

    # =========================================================================
    # d = 7: Paley-7 + Ternary Circ/Neg + Y2+Y5 + Skew-Entangled Y2+Y5!
    # =========================================================================
    print("\n=== [d=7] Paley-7, Ternary Circ/Neg Screening & C++ Bit-Sliced DLS ===", flush=True)
    cands7 = screen_ternary_circ_neg(7, max_wt=5)
    cands7_comb = sorted(cands7, key=lambda x: (x[1] * 120 + x[0]))
    cands7_eb = sorted(cands7, key=lambda x: (x[0], x[1]))
    cands7_ei = sorted(cands7, key=lambda x: (x[1], x[0]))
    print(f"  d=7 (wt<=5) unique ternary spectra: {len(cands7)}; best comb={cands7_comb[0][3]} (Ei={cands7_comb[0][1]}, Eb={cands7_comb[0][0]})", flush=True)

    offs7 = np.array(list(itertools.product((-1, 0, 1), repeat=7)), dtype=np.int64)
    offs7 = offs7[np.any(offs7 != 0, axis=1)]

    Y7_paley = paley_tourn(7)
    Y7_y2y5 = block_diag(Y2, Y5_367)
    Y7_ent = Y7_y2y5.copy()
    Y7_ent[0, 2] = 1; Y7_ent[2, 0] = 6
    Y7_ent[1, 3] = 1; Y7_ent[3, 1] = 6
    Y7_ent[0, 4] = 6; Y7_ent[4, 0] = 1

    d7_suite: list[tuple[str, np.ndarray, int, int, float]] = [
        ("d7_Paley7_r<=2", Y7_paley, 2, 99, 10.0),
        ("d7_Paley7_fullbox", Y7_paley, 99, 99, 12.0),
        ("d7_skew_tourn_r<=2", skew_tourn(7), 2, 99, 10.0),
        ("d7_Y2_oplus_Y5_r<=2", Y7_y2y5, 2, 99, 10.0),
        ("d7_Y2_oplus_Y5_skew_ent_r<=2", Y7_ent, 2, 99, 10.0),
        ("d7_bidiag_Eint0_r<=2", bidiag_eint0(7), 2, 99, 6.0),
    ]
    seen7 = set()
    for item in cands7_comb[:3] + cands7_eb[:2] + cands7_ei[:1]:
        if item[3] not in seen7:
            seen7.add(item[3])
            d7_suite.append((f"{item[3]}_r<=2", item[4], 2, 99, 10.0))

    results["runs"]["d7"] = {}
    best_d7 = (0, "", None)
    for nm, Y, rc, lc, sc in d7_suite:
        if gf7_rank(Y) < 7:
            continue
        r = run_cpp(Y, r_cap=rc, l1_cap=lc, secs=sc, threads=6)
        ei, eb, k3m = fast_metrics(Y, offs7)
        r.update({"E_int": ei, "E_box": eb, "k3_min": k3m})
        results["runs"]["d7"][nm] = r
        if r["alpha"] > best_d7[0]:
            best_d7 = (r["alpha"], nm, Y)
        print(f"  {nm:36s}: V={r['V']:5d} Ei={ei:5d} Eb={eb:8d} -> alpha={r['alpha']:4d} root={r['root']:.6f} /th^7={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)
    # Run fullbox (15s) + sub-rank L1<=7 (|B|=22,229 < 4.3318^7=28,604!) on top d=7 champion!
    if best_d7[2] is not None:
        r_full7 = run_cpp(best_d7[2], r_cap=99, l1_cap=99, secs=15.0, threads=6)
        r_sr7 = run_cpp(best_d7[2], r_cap=99, l1_cap=7, secs=8.0, threads=6)
        results["runs"]["d7"][f"{best_d7[1]}_FULLBOX"] = r_full7
        results["runs"]["d7"][f"{best_d7[1]}_L1<=7_subrank"] = r_sr7
        print(f"  [d=7 CHAMP FULLBOX] {best_d7[1]} -> alpha={r_full7['alpha']} (root={r_full7['root']:.6f}, /th^7={r_full7['alpha_over_th7n']:.5f})", flush=True)
        print(f"  [d=7 CHAMP SUBRANK L1<=7] V={r_sr7['V']} -> alpha={r_sr7['alpha']} (root={r_sr7['root']:.6f})", flush=True)

    # =========================================================================
    # d = 8, 9, 10: Scalable All-n Families on r<=2 / L1-Bohr Balls!
    # =========================================================================
    print("\n=== [d=8, 9, 10] All-n Scaling Trajectory (L1-Bohr & r<=2 Shells) ===", flush=True)
    # d=8 families: Y3+Y5, Y4+Y4, skew_tourn(8), Y5-like sparse circ [3,0,1,6,6,0,0,0], bidiag(8)
    Y8_y3y5 = block_diag(Y3, Y5_367)
    Y8_y4y4 = block_diag(Y4_108, Y4_108)
    Y8_ent = Y8_y3y5.copy()
    Y8_ent[0, 3] = 1; Y8_ent[3, 0] = 6
    Y8_ent[1, 4] = 1; Y8_ent[4, 1] = 6
    Y8_ent[2, 5] = 6; Y8_ent[5, 2] = 1
    d8_suite = [
        ("d8_Y3_oplus_Y5_L1<=8_subrank", Y8_y3y5, 99, 8, 10.0),
        ("d8_Y3_oplus_Y5_r<=2", Y8_y3y5, 2, 99, 12.0),
        ("d8_Y3_oplus_Y5_skew_ent_r<=2", Y8_ent, 2, 99, 12.0),
        ("d8_Y4_oplus_Y4_r<=2", Y8_y4y4, 2, 99, 12.0),
        ("d8_skew_tourn_L1<=8", skew_tourn(8), 99, 8, 10.0),
        ("d8_neg_[3,6,6,0,6,0,0,0]_r<=2", negacyc([3, 6, 6, 0, 6, 0, 0, 0]), 2, 99, 10.0),
        ("d8_bidiag_Eint0_r<=1", bidiag_eint0(8), 1, 99, 5.0),
    ]
    results["runs"]["d8"] = {}
    for nm, Y, rc, lc, sc in d8_suite:
        if gf7_rank(Y) < 8:
            continue
        r = run_cpp(Y, r_cap=rc, l1_cap=lc, secs=sc, threads=6)
        results["runs"]["d8"][nm] = r
        print(f"  {nm:36s}: V={r['V']:6d} E={r['E']:9d} -> alpha={r['alpha']:5d} root={r['root']:.6f} /th^8={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)

    # d=9: Y4+Y5, Y3+Y3+Y3, skew_tourn(9), bidiag(9) on L1<=8 (sub-rank!) and L1<=9
    Y9_y4y5 = block_diag(Y4_108, Y5_367)
    Y9_y333 = block_diag(block_diag(Y3, Y3), Y3)
    d9_suite = [
        ("d9_Y4_oplus_Y5_L1<=8", Y9_y4y5, 99, 8, 12.0),
        ("d9_Y4_oplus_Y5_L1<=9_subrank", Y9_y4y5, 99, 9, 15.0),
        ("d9_Y3x3_L1<=8", Y9_y333, 99, 8, 10.0),
        ("d9_skew_tourn_L1<=8", skew_tourn(9), 99, 8, 10.0),
        ("d9_bidiag_Eint0_r<=1", bidiag_eint0(9), 1, 99, 5.0),
    ]
    results["runs"]["d9"] = {}
    for nm, Y, rc, lc, sc in d9_suite:
        if gf7_rank(Y) < 9:
            continue
        r = run_cpp(Y, r_cap=rc, l1_cap=lc, secs=sc, threads=6)
        results["runs"]["d9"][nm] = r
        print(f"  {nm:36s}: V={r['V']:6d} E={r['E']:9d} -> alpha={r['alpha']:5d} root={r['root']:.6f} /th^9={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)

    # d=10: Y5+Y5, skew-entangled Y5+Y5, skew_tourn(10) on L1<=8 (V=195k -> clean fast!)
    Y10_y5y5 = block_diag(Y5_367, Y5_367)
    Y10_ent = Y10_y5y5.copy()
    for k in range(5):
        Y10_ent[k, 5 + k] = 1
        Y10_ent[5 + k, k] = 6
    d10_suite = [
        ("d10_Y5_oplus_Y5_L1<=8", Y10_y5y5, 99, 8, 15.0),
        ("d10_Y5_oplus_Y5_skew_ent_L1<=8", Y10_ent, 99, 8, 15.0),
        ("d10_skew_tourn_L1<=7", skew_tourn(10), 99, 7, 10.0),
    ]
    results["runs"]["d10"] = {}
    for nm, Y, rc, lc, sc in d10_suite:
        if gf7_rank(Y) < 10:
            continue
        r = run_cpp(Y, r_cap=rc, l1_cap=lc, secs=sc, threads=6)
        results["runs"]["d10"][nm] = r
        print(f"  {nm:36s}: V={r['V']:6d} E={r['E']:9d} -> alpha={r['alpha']:5d} root={r['root']:.6f} /th^10={r['alpha_over_th7n']:.5f} sh={r['shell_hist']}", flush=True)

    results["total_elapsed_s"] = round(time.time() - t0, 2)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\n[DONE] Saved {OUT_JSON} in {results['total_elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
