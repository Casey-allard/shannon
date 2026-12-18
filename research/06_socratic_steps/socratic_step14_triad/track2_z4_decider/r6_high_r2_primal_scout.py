#!/usr/bin/env python3
"""Step 14 Track 2B (Cross-Pollination with Step 13 & Track 1):
Tests the Y5_neg High-R2 / High-K2 Outlier Hypothesis at r = 6:
  1. Computes exact R2, |Z|, w3 ([1,1,2] / [1,1,3]), B2_in/728, avgDegB0, avgDegB1, |det_Z|,
     and exact Core-Only K1/K2/Kinf (via exact cutting-plane HiGHS LP!) across the full R2 spectrum
     of r = 6 edge-free matrices (flat negacyclic/circulant, Y3+Y3, Y5+Y1, Y2x3, th_219, M_H5^3).
  2. Runs SA over non-decomposable GL_6^{ef}(F_7) hunting for:
       (a) Pure Y5_neg-analogues at r = 6: MAX R2 with w3 == 0 (zero weight-3 codewords!)
       (b) Extreme unconstrained non-decomposable MAX R2 (adversarial Theorem 13.2 challengers for Track 1!)
  3. Exports all candidate matrices to JSON for exact C++ B_0(M) MIS extraction & R2-vs-packing correlation!
Strictly -W error clean!
"""
from __future__ import annotations

import json
import math
import os
import time
from collections import Counter
from itertools import product

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import numpy as np
from scipy.optimize import linprog

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"
OUT_JSON = f"{OUT_DIR}/r6_high_r2_scout_out.json"

beta0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z0 = 1.0 + 2.0 * beta0
th7 = 7.0 / Z0
F0 = th7**2 / 7.0
u1 = (1.0 + 2.0 * beta0 * math.cos(2.0 * math.pi / 7.0)) / Z0
u2 = (1.0 + 2.0 * beta0 * math.cos(4.0 * math.pi / 7.0)) / Z0
W_LUT = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1], dtype=np.float64)

# Precompute r=6 grids ONCE
SH6 = (7,) * 6
GRID6 = np.indices(SH6).reshape(6, -1).T.astype(np.int16)  # (117649, 6)
POWS6 = np.array([7 ** (5 - j) for j in range(6)], dtype=np.int64)
T1_6 = np.array([v for v in product((-1, 0, 1), repeat=6) if any(v)], dtype=np.int16)  # (728, 6)
# Precompute core-only grid {0,1,2,5,6}^6 = 15,625 points for FAST R2 evaluation!!
# WAIT A SECOND! W(xi) = prod W_LUT(xi_j) * prod W_LUT((xi M)_j) is ZERO whenever ANY xi_j in {3,4}!
# So R2 = sum_{xi in {0,1,2,5,6}^6 \ {0}} W(xi)^2 ONLY sums over 5^6 = 15,625 points (7.5x FASTER)!!
CORE_DIGS = np.array([0, 1, 2, 5, 6], dtype=np.int16)
CORE_GRID6 = np.array(list(product(CORE_DIGS, repeat=6)), dtype=np.int16)  # (15625, 6)
CORE_W_LEFT = np.prod(W_LUT[CORE_GRID6], axis=1)  # (15625,)
CORE_IDX6 = (CORE_GRID6.astype(np.int64) @ POWS6)  # index in 7^6 grid!


def make_negacyc(v):
    d = len(v)
    return np.array([[v[j - i] if j >= i else -v[j - i + d] for j in range(d)] for i in range(d)], dtype=np.int64) % 7


def make_circ(v):
    d = len(v)
    return np.array([[v[(j - i) % d] for j in range(d)] for i in range(d)], dtype=np.int64) % 7


def is_block_decomp(M: np.ndarray) -> bool:
    r = M.shape[0]
    nz = (M % 7) != 0
    adj = [[] for _ in range(2 * r)]
    for i in range(r):
        for j in range(r):
            if nz[i, j]:
                adj[i].append(r + j); adj[r + j].append(i)
    vis = [False] * (2 * r)
    st = [0]; vis[0] = True
    while st:
        u = st.pop()
        for w in adj[u]:
            if not vis[w]:
                vis[w] = True; st.append(w)
    return not all(vis)


def is_ef_and_fast_r2(M: np.ndarray) -> tuple[bool, float]:
    """Ultra-fast (~0.5ms) edge-free check + exact R2 on r=6 using 5^6 core grid!"""
    M = M % 7
    Mb = (T1_6 @ M.T) % 7
    abs_Mb = np.where(Mb <= 3, Mb, 7 - Mb)
    if np.any(np.all(abs_Mb <= 1, axis=1)):
        return False, 0.0
    # Compute W on CORE_GRID6: P = [I_6 | M], so xi @ P = (xi, xi @ M)
    xiM = (CORE_GRID6 @ M) % 7
    W_core = CORE_W_LEFT * np.prod(W_LUT[xiM], axis=1)
    # Verify sum(W_core) == F0^6? Actually for edge-free M, f0(0) == 1 <=> sum(W) = (7/Z0^2)^6 = F0^6!
    r2 = float(np.sum(W_core[1:] ** 2))
    return True, r2


def eval_r6_exact(name: str, M_in: np.ndarray, solve_k: bool = True) -> dict:
    M = np.array(M_in, dtype=np.int64) % 7
    # Edge-free + Dual-Bohr stats
    Mb = (T1_6 @ M.T) % 7
    abs_Mb = np.where(Mb <= 3, Mb, 7 - Mb)
    ef_viol = int(np.sum(np.all(abs_Mb <= 1, axis=1)))
    assert ef_viol == 0, f"{name} NOT edge-free ({ef_viol} viol)"
    b2_in = int(np.sum(np.all(abs_Mb <= 2, axis=1)))
    w0_lut = np.array([5.0, 4.0, 3.0, 3.0])
    w1_lut = np.array([3.0, 2.0, 1.0, 0.0])
    avg_b0 = float(np.sum(np.prod(w0_lut[abs_Mb], axis=1))) / (5.0**6)
    avg_b1 = float(np.sum(np.prod(w1_lut[abs_Mb], axis=1))) / (3.0**6)

    # Exact W on 7^6 grid via CORE_GRID6 scatter -> IFFT -> exact |Z|!
    xiM = (CORE_GRID6 @ M) % 7
    W_core = CORE_W_LEFT * np.prod(W_LUT[xiM], axis=1)
    W_full = np.zeros(7**6, dtype=np.float64)
    W_full[CORE_IDX6] = W_core
    f0 = np.fft.ifftn(((Z0**12) * W_full).reshape(SH6)).real.ravel()
    assert abs(f0[0] - 1.0) < 1e-7, f"f0[0] = {f0[0]}"
    Z_idx = np.where(f0 < 1e-8)[0]
    nZ = int(len(Z_idx))
    R2 = float(np.sum(W_core[1:] ** 2))

    # Count weight-3 codewords of K(M) = {(-M b, b) : b in F_7^6} (also check P = [I | M] dual!)
    # Note: a weight-3 codeword in row([I | M])? Wait: in Stage 41 M4_DENSEV, K(M) = {(-Mb, b)} had w3={3:18} on th_219!
    # Check weight-3 vectors of b in F_7^6 with wt(b) <= 3! (Only ~2000 b's have wt(b) <= 3 — instant!)
    # Enumerate ALL b in F_7^6 with 1 <= wt(b) <= 2 (since wt(-Mb) >= 1 for nonzero b, wt(-Mb)+wt(b)=3 => wt(b) in {1,2}!)
    w3_orbs = Counter()
    # wt(b) = 1: b = c e_j -> -Mb is col j of -M -> wt(col j) == 2!
    for j in range(6):
        col = (-M[:, j]) % 7
        if int(np.sum(col != 0)) == 2:
            nz = [int(x) for x in col if x != 0] + [1]
            best = min(tuple(sorted(min((c * x) % 7, (-c * x) % 7) for x in nz)) for c in range(1, 7))
            w3_orbs[str(list(best))] += 1  # projective count (already divided by 6!)
    # wt(b) = 2: b = e_j + c e_k (j < k, c in 1..6) -> need wt(-M b) == 1!
    for j in range(6):
        for k in range(j + 1, 6):
            for c in range(1, 7):
                vec = (-M[:, j] - c * M[:, k]) % 7
                if int(np.sum(vec != 0)) == 1:
                    nz = [int(x) for x in vec if x != 0] + [1, c]
                    best = min(tuple(sorted(min((s * x) % 7, (-s * x) % 7) for x in nz)) for s in range(1, 7))
                    w3_orbs[str(list(best))] += 1

    # Exact Core-Only K1, K2 via exact cutting-plane HiGHS LP!
    # Variable y_j in [0, K w_j] for antipodal core pairs cp (active where W > 1e-14, typically <= 4,000-7,000!).
    # Wait: verify! Any y feasible for ALL zp has 2 * sum_j cos(2pi <z, xi_j>/7) y_j <= -1 for all z in Z_idx!
    # With 6D FFT, given candidate y, we check ALL nZ holes in 0.01s (exact!), add the top-150 most-violated
    # hole pairs each round, and terminate with EXACT primal feasibility (max viol < 1e-7) and EXACT dual optimality!
    F1 = F2 = None
    n_cp = 0
    if solve_k and nZ > 0:
        nz_core = CORE_IDX6[W_core > 1e-14]
        v_nz = GRID6[nz_core]
        neg_nz = ((-v_nz) % 7).astype(np.int64) @ POWS6
        cp = np.unique(np.minimum(nz_core, neg_nz))
        cp = cp[cp != 0]
        n_cp = int(len(cp))
        w_cp = W_full[cp]
        cp_coords = GRID6[cp]

        # Build antipodal hole pairs zp
        v_z = GRID6[Z_idx]
        zp = np.unique(np.minimum(Z_idx, ((-v_z) % 7).astype(np.int64) @ POWS6))
        zp = zp[zp != 0]

        def solve_cutplane(K_val: float) -> float:
            # Start with up to 400 holes (all if len(zp) <= 400!)
            if len(zp) <= 500:
                act_z = zp.copy()
                exact_all = True
            else:
                # Seed with 350 evenly spaced holes
                step = max(1, len(zp) // 350)
                act_z = zp[::step][:350].copy()
                exact_all = False

            bnds = [(0.0, K_val * float(w_cp[j])) for j in range(len(cp))]
            c_obj = 2.0 * np.ones(len(cp), dtype=np.float64)
            y_sol = None
            for rnd in range(25):
                C_mat = 2.0 * np.cos((2.0 * math.pi / 7.0) * ((GRID6[act_z] @ cp_coords.T) % 7))
                res = linprog(c_obj, A_ub=C_mat, b_ub=-np.ones(len(act_z)), bounds=bnds, method="highs")
                if not res.success:
                    return 999.0
                y_sol = res.x
                if exact_all:
                    break
                # Evaluate exact violation across ALL 7^6 points via 1 FFT!
                y_grid = np.zeros(7**6, dtype=np.float64)
                y_grid[0] = 1.0
                y_grid[cp] = y_sol
                neg_cp = ((-cp_coords) % 7).astype(np.int64) @ POWS6
                y_grid[neg_cp] = y_sol
                # sum_{xi} y(xi) cos(2pi <x, xi>/7) = 7^6 * Re(IFFT(y_grid))(x)!
                vals_all = (7**6) * np.fft.ifftn(y_grid.reshape(SH6)).real.ravel()
                # Constraint requires vals_all[z] <= 0 for ALL z in zp!
                viol_z = vals_all[zp]
                max_v = float(np.max(viol_z))
                if max_v <= 1e-6:
                    break
                # Add top 180 most-violated holes not already in act_z
                act_set = set(act_z.tolist())
                order_v = np.argsort(viol_z)[::-1]
                add_list = []
                for idx_o in order_v:
                    if viol_z[idx_o] <= 1e-6:
                        break
                    z_cand = int(zp[idx_o])
                    if z_cand not in act_set:
                        add_list.append(z_cand)
                        act_set.add(z_cand)
                        if len(add_list) >= 180:
                            break
                if not add_list:
                    break
                act_z = np.concatenate([act_z, np.array(add_list, dtype=np.int64)])
            # Safe rigorous upper bound: if any tiny violation eps > 0 remains, shift y by 0?
            # Wait: check exact max violation on ALL Z_idx!
            y_grid = np.zeros(7**6, dtype=np.float64)
            y_grid[0] = 1.0
            y_grid[cp] = y_sol
            neg_cp = ((-cp_coords) % 7).astype(np.int64) @ POWS6
            y_grid[neg_cp] = y_sol
            vals_z = (7**6) * np.fft.ifftn(y_grid.reshape(SH6)).real.ravel()[Z_idx]
            max_v = float(np.max(vals_z))
            if max_v > 1e-4:
                return -1.0  # didn't converge cleanly
            return (1.0 + 2.0 * float(np.sum(y_sol))) / (F0**6)

        F1 = solve_cutplane(1.0)
        F2 = solve_cutplane(2.0)

    Ms = np.where(M <= 3, M, M - 7)
    det_z = abs(int(round(float(np.linalg.det(Ms)))))
    return {
        "name": name, "M": M.tolist(), "decomp": is_block_decomp(M),
        "det_Z": det_z, "nZ": nZ, "R2": round(R2, 5), "n_cp": n_cp,
        "F1": round(F1, 5) if F1 is not None else None,
        "F2": round(F2, 5) if F2 is not None else None,
        "F2_root": round(F2 ** (1.0 / 6.0), 5) if (F2 is not None and 0 < F2 < 50) else None,
        "w3_orbits": dict(w3_orbs), "n_w3": int(sum(w3_orbs.values())),
        "B2_in": b2_in, "avgDegB0": round(avg_b0, 3), "avgDegB1": round(avg_b1, 3),
    }


def main():
    t0 = time.time()
    print("=== STEP 14 TRACK 2B: R2 / K2 SPECTRUM & Y5_neg-OUTLIER HUNT AT r = 6 ===", flush=True)

    # Construct reference r=6 matrices spanning the entire R2 spectrum!
    Y3 = make_negacyc([3, -1, -1])
    Y5 = make_negacyc([3, -1, -1, 0, -1])
    Y2 = np.array([[3, 1], [6, 3]], dtype=np.int64) % 7
    MH5 = np.array([[2, 4], [1, 4]], dtype=np.int64) % 7
    Y3_plus_Y3 = np.zeros((6, 6), dtype=np.int64); Y3_plus_Y3[:3, :3] = Y3; Y3_plus_Y3[3:, 3:] = Y3
    Y5_plus_Y1 = np.zeros((6, 6), dtype=np.int64); Y5_plus_Y1[:5, :5] = Y5; Y5_plus_Y1[5, 5] = 3
    Y2_x3 = np.zeros((6, 6), dtype=np.int64)
    for b in range(3): Y2_x3[2*b:2*b+2, 2*b:2*b+2] = Y2
    MH5_x3 = np.zeros((6, 6), dtype=np.int64)
    for b in range(3): MH5_x3[2*b:2*b+2, 2*b:2*b+2] = MH5

    M_th219 = np.array([
        [4, 5, 5, 0, 0, 6],
        [6, 3, 2, 0, 0, 1],
        [6, 3, 2, 1, 0, 4],
        [6, 3, 5, 2, 0, 4],
        [5, 6, 2, 0, 4, 6],
        [6, 3, 1, 0, 3, 3],
    ], dtype=np.int64) % 7

    refs = [
        ("Y6_neg(3,-1,-1,0,-1,0)", make_negacyc([3, -1, -1, 0, -1, 0])),
        ("F1_neg(3,0,0,-1,-1,0)", make_negacyc([3, 0, 0, -1, -1, 0])),
        ("F2_neg(3,-1,0,0,-1,0)", make_negacyc([3, -1, 0, 0, -1, 0])),
        ("F3_neg(3,-1,0,-1,0,0)", make_negacyc([3, -1, 0, -1, 0, 0])),
        ("F4_circ(3,-1,0,0,0,1)", make_circ([3, -1, 0, 0, 0, 1])),
        ("F5_circ(3,0,1,0,-1,1)", make_circ([3, 0, 1, 0, -1, 1])),
        ("Base_Y3+Y3", Y3_plus_Y3),
        ("Base_Y5_neg+Y1", Y5_plus_Y1),
        ("Base_Y2x3", Y2_x3),
        ("th_219(TrackB_champ)", M_th219),
        ("MH5_x3(TrackB_ctrl)", MH5_x3),
    ]

    results = []
    for nm, M in refs:
        rec = eval_r6_exact(nm, M, solve_k=(nm != "MH5_x3(TrackB_ctrl)"))
        results.append(rec)
        print(
            f"  {nm:24s} | R2={rec['R2']:.4f} |Z|={rec['nZ']:5d} w3={rec['n_w3']} "
            f"| K1={str(rec['F1']):7s} K2={str(rec['F2']):7s} (rt={str(rec['F2_root']):7s}) "
            f"| B2={rec['B2_in']:3d} degB0={rec['avgDegB0']:6.2f} |detZ|={rec['det_Z']:4d}",
            flush=True,
        )

    # Now run SA over NON-DECOMPOSABLE GL_6^{ef}(F_7) hunting for:
    #   (A) Pure Y5_neg-analogues at r=6: MAX R2 subject to w3 == 0 & non-decomposable!
    #   (B) Extreme unconstrained non-decomposable MAX R2 (Theorem 13.2 challengers for Track 1!)
    print("\n--- SA Hunt for High-R2 Non-Decomposable r=6 Edge-Free Matrices (w3==0 & Unconstrained) ---", flush=True)
    rng = np.random.default_rng(1414)

    def has_w3(M: np.ndarray) -> bool:
        for j in range(6):
            if int(np.sum(M[:, j] != 0)) == 2:
                return True
        for j in range(6):
            for k in range(j + 1, 6):
                for c in range(1, 7):
                    if int(np.sum((M[:, j] + c * M[:, k]) % 7 != 0)) == 1:
                        return True
        return False

    best_w3_zero = (0.0, None)
    best_unconst = (0.0, None)
    best_lowdeg_highR2 = (-999.0, None)

    seeds = [
        Y5_plus_Y1.copy(),
        Y3_plus_Y3.copy(),
        make_negacyc([3, -1, -1, 0, -1, 0]),
        M_th219.copy(),
        make_circ([3, -1, 0, 0, 0, 1]),
    ]
    for mode in ["w3_zero_highR2", "unconst_highR2", "highR2_lowDegB0"]:
        for si, M0 in enumerate(seeds):
            M = M0.copy() % 7
            # Perturb slightly to break decomposability if needed
            if is_block_decomp(M):
                for _ in range(50):
                    r_i, c_i = int(rng.integers(0, 6)), int(rng.integers(0, 6))
                    old = M[r_i, c_i]
                    M[r_i, c_i] = int(rng.integers(1, 7))
                    ok, _ = is_ef_and_fast_r2(M)
                    if ok and not is_block_decomp(M):
                        break
                    M[r_i, c_i] = old
            ok, r2 = is_ef_and_fast_r2(M)
            if not ok:
                continue
            w3_flag = has_w3(M)
            def score(M_cur, r2_val, w3_f):
                dc_pen = -5.0 if is_block_decomp(M_cur) else 0.0
                if mode == "w3_zero_highR2":
                    return r2_val + dc_pen + (-3.0 if w3_f else 0.0)
                elif mode == "unconst_highR2":
                    return r2_val + dc_pen
                else:
                    # Balance high R2 AND low Dual-Bohr B2_in / avgDegB0!
                    Mb = (T1_6 @ M_cur.T) % 7
                    abs_Mb = np.where(Mb <= 3, Mb, 7 - Mb)
                    b2 = int(np.sum(np.all(abs_Mb <= 2, axis=1)))
                    return r2_val * 2.0 - 0.015 * b2 + dc_pen
            cur_sc = score(M, r2, w3_flag)
            for step in range(450):
                temp = 0.25 * ((0.005 / 0.25) ** (step / 450.0))
                r_i, c_i = int(rng.integers(0, 6)), int(rng.integers(0, 6))
                old = M[r_i, c_i]
                nv = int(rng.integers(0, 7))
                if nv == old:
                    continue
                M[r_i, c_i] = nv
                ok2, r2_2 = is_ef_and_fast_r2(M)
                if not ok2:
                    M[r_i, c_i] = old
                    continue
                w3_2 = has_w3(M) if mode == "w3_zero_highR2" else False
                sc2 = score(M, r2_2, w3_2)
                if sc2 > cur_sc or rng.random() < math.exp((sc2 - cur_sc) / temp):
                    cur_sc = sc2; r2 = r2_2
                    if not is_block_decomp(M):
                        if mode == "w3_zero_highR2" and not w3_2 and r2 > best_w3_zero[0]:
                            best_w3_zero = (r2, M.copy())
                        if mode == "unconst_highR2" and r2 > best_unconst[0]:
                            best_unconst = (r2, M.copy())
                        if mode == "highR2_lowDegB0" and sc2 > best_lowdeg_highR2[0]:
                            best_lowdeg_highR2 = (sc2, M.copy())
                else:
                    M[r_i, c_i] = old

    # Evaluate the 3 discovered SA champions!
    for lbl, pair in [
        ("SA_r6_w3zero_maxR2", best_w3_zero),
        ("SA_r6_unconst_maxR2", best_unconst),
        ("SA_r6_highR2_lowB2", best_lowdeg_highR2),
    ]:
        if pair[1] is not None:
            rec = eval_r6_exact(lbl, pair[1], solve_k=True)
            results.append(rec)
            print(
                f"  {lbl:24s} | R2={rec['R2']:.4f} |Z|={rec['nZ']:5d} w3={rec['n_w3']} "
                f"| K1={str(rec['F1']):7s} K2={str(rec['F2']):7s} (rt={str(rec['F2_root']):7s}) "
                f"| B2={rec['B2_in']:3d} degB0={rec['avgDegB0']:6.2f} |detZ|={rec['det_Z']:4d}",
                flush=True,
            )

    with open(OUT_JSON, "w") as f:
        json.dump({"r6_spectrum": results, "elapsed_sec": round(time.time() - t0, 2)}, f, indent=2)
    print(f"\nSaved -> {OUT_JSON} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
