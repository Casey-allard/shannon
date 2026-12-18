#!/usr/bin/env python3
"""Step 14 Track 2B (Part 2):
Hunts specifically for the TRUE 6D analogue of Y5_neg (R2 >= 0.75 AND |det_Z| >= 1,150 AND avgDegB0 <= 86,
non-decomposable in GL_6^{ef}(F_7)), AND exports ALL r=6 candidates (spanning R2 in [0.28, 3.30]) to a text file
for exact C++ B_0(M) MIS extraction & R2-vs-packing correlation!
Strictly -W error clean!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from r6_high_r2_primal_scout import (
    T1_6,
    eval_r6_exact,
    is_block_decomp,
    is_ef_and_fast_r2,
    make_circ,
    make_negacyc,
)

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"


def main():
    t0 = time.time()
    with open(f"{OUT_DIR}/r6_high_r2_scout_out.json") as f:
        base_data = json.load(f)
    mats = list(base_data["r6_spectrum"])

    # Hunt specifically for NON-DECOMPOSABLE GL_6^{ef}(F_7) maximizing R2 SUBJECT TO high |detZ| >= 1150 & low avgDegB0!
    rng = np.random.default_rng(202614)
    w0_lut = np.array([5.0, 4.0, 3.0, 3.0])

    def eval_fast_all(M):
        ok, r2 = is_ef_and_fast_r2(M)
        if not ok:
            return False, 0.0, 0, 999.0
        Ms = np.where(M <= 3, M, M - 7)
        detz = abs(int(round(float(np.linalg.det(Ms)))))
        Mb = (T1_6 @ M.T) % 7
        abs_Mb = np.where(Mb <= 3, Mb, 7 - Mb)
        avg_b0 = float(np.sum(np.prod(w0_lut[abs_Mb], axis=1))) / (5.0**6)
        return True, r2, detz, avg_b0

    Y3 = make_negacyc([3, -1, -1])
    Y5 = make_negacyc([3, -1, -1, 0, -1])
    Y33 = np.zeros((6, 6), dtype=np.int64); Y33[:3, :3] = Y3; Y33[3:, 3:] = Y3
    Y51 = np.zeros((6, 6), dtype=np.int64); Y51[:5, :5] = Y5; Y51[5, 5] = 3

    seeds = [Y33, Y51, make_negacyc([3, -1, -1, 0, -1, 0]), make_circ([3, -1, 0, 0, 0, 1])]
    best_twin = (-1e9, None)
    best_highR2_det1150 = (0.0, None)

    for si, M0 in enumerate(seeds):
        for rep in range(3):
            M = M0.copy() % 7
            # Break decomposability with 1-2 off-block nonzeros
            if is_block_decomp(M):
                for _ in range(40):
                    r_i, c_i = int(rng.integers(0, 6)), int(rng.integers(0, 6))
                    old = M[r_i, c_i]
                    M[r_i, c_i] = int(rng.choice([1, 6]))
                    ok, _, _, _ = eval_fast_all(M)
                    if ok and not is_block_decomp(M):
                        break
                    M[r_i, c_i] = old
            ok, r2, detz, d0 = eval_fast_all(M)
            if not ok:
                continue
            def sc(M_c, r2_v, dz, deg0):
                p_dc = -4.0 if is_block_decomp(M_c) else 0.0
                p_det = -0.004 * max(0, 1180 - dz)
                p_deg = -0.08 * max(0.0, deg0 - 82.0)
                return r2_v * 2.5 + p_dc + p_det + p_deg
            cur = sc(M, r2, detz, d0)
            for step in range(400):
                temp = 0.25 * ((0.005 / 0.25) ** (step / 400.0))
                r_i, c_i = int(rng.integers(0, 6)), int(rng.integers(0, 6))
                old = M[r_i, c_i]
                nv = int(rng.integers(0, 7))
                if nv == old:
                    continue
                M[r_i, c_i] = nv
                ok2, r2_2, dz2, d0_2 = eval_fast_all(M)
                if not ok2:
                    M[r_i, c_i] = old
                    continue
                s2 = sc(M, r2_2, dz2, d0_2)
                if s2 > cur or rng.random() < math.exp((s2 - cur) / temp):
                    cur = s2
                    if not is_block_decomp(M):
                        if s2 > best_twin[0]:
                            best_twin = (s2, M.copy())
                        if dz2 >= 1150 and d0_2 <= 88.0 and r2_2 > best_highR2_det1150[0]:
                            best_highR2_det1150 = (r2_2, M.copy())
                else:
                    M[r_i, c_i] = old

    for lbl, M_cand in [("SA_Y5twin_balanced", best_twin[1]), ("SA_Y5twin_det1150_maxR2", best_highR2_det1150[1])]:
        if M_cand is not None:
            rec = eval_r6_exact(lbl, M_cand, solve_k=True)
            mats.append(rec)
            print(
                f"  {lbl:24s} | R2={rec['R2']:.4f} |Z|={rec['nZ']:5d} w3={rec['n_w3']} "
                f"| K1={str(rec['F1']):7s} K2={str(rec['F2']):7s} (rt={str(rec['F2_root']):7s}) "
                f"| B2={rec['B2_in']:3d} degB0={rec['avgDegB0']:6.2f} |detZ|={rec['det_Z']:4d}",
                flush=True,
            )

    # Also include Y_1210 from Step 12 (non-negacyclic strongly-coupled r_min=1.909!) if edge-free mod 7!
    Y1210 = np.array([
        [ 3,  0,  0,  0,  0,  1],
        [ 0, -3, -1,  0,  1,  0],
        [ 1,  2, -3,  0,  0,  2],
        [ 3,  0,  0,  3,  2, -1],
        [ 3, -2,  3,  1, -3,  1],
        [-1, -3, -1,  0,  1,  3],
    ], dtype=np.int64) % 7
    ok_1210, _ = is_ef_and_fast_r2(Y1210)
    if ok_1210:
        rec = eval_r6_exact("Step12_Y1210_rmin1909", Y1210, solve_k=True)
        mats.append(rec)
        print(
            f"  {'Step12_Y1210_rmin1909':24s} | R2={rec['R2']:.4f} |Z|={rec['nZ']:5d} w3={rec['n_w3']} "
            f"| K1={str(rec['F1']):7s} K2={str(rec['F2']):7s} (rt={str(rec['F2_root']):7s}) "
            f"| B2={rec['B2_in']:3d} degB0={rec['avgDegB0']:6.2f} |detZ|={rec['det_Z']:4d}",
            flush=True,
        )
    else:
        print("  Step12_Y1210_rmin1909: NOT edge-free mod 7", flush=True)

    # Export all matrices to text file for fast C++ B_0(M) MIS evaluation!
    with open(f"{OUT_DIR}/r6_all_candidates.json", "w") as f:
        json.dump(mats, f, indent=2)
    with open(f"{OUT_DIR}/r6_mats_for_cpp.txt", "w") as f:
        f.write(f"{len(mats)}\n")
        for m in mats:
            f.write(f"{m['name']}\n")
            for row in m["M"]:
                f.write(" ".join(map(str, row)) + "\n")
    print(f"Exported {len(mats)} r=6 matrices for C++ B_0(M) MIS sweep ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
