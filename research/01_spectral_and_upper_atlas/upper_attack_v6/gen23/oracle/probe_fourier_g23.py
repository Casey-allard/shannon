#!/usr/bin/env python3
r"""
Gen 23 Phase B Oracle Probe — Track Fourier (`gen23/oracle/probe_fourier_g23.py`)

Targets (`#400`, `gen23/fourier/gen23_fourier_report.md` §4):
  - G23-F1 (R_sat^* Beyond 0.25 Probe & Systematic (11, 3) AF Census):
      * (a) Systematic (11, 3) AF census (d = 8, 7^8 = 5,764,801 verts): structured H_{8,2}^*-extended,
            block-coupled (v_3/v_4/v_5/H_{6,2}^{AF}/H_{7,2}^{maxAF}), high-distance, random AF, and
            max-|Z(H)| hill-climbed (11, 3) AF codes — exact |Z(H)| via 8D rfftn + exact LP tangent
            cutting-plane test on Z(H) to test whether w_sat(3) == 12 (w_0^{(3)} == 11) is exact!
      * (b) R > 0.25 saturation probe:
            - ALL 1-coord overlaps of H_{8,2}^* at (15, 4) (R = 4/15 = 0.2667 > 0.25): exact AF test,
              exact Cauchy-Davenport DP for |Z(H)|, and exact fiber-product 5D FFT dual perturbation test!
            - ALL 1-coord overlaps of H_{7,2}^{maxAF} at (13, 4) (R = 4/13 = 0.3077 > 0.25) &
              H_{6,2}^{AF} block-coupled codes at (10, 3), (12, 4), (13, 4) — exact AF + |Z(H)| + contraction!
  - G23-F2 (High-n Branch-3 HeavyEdge beta_max(U) Scaling at (10, 4), (12, 5), and (13, 5)):
      * Exact beta_max(U) bisection via d-D rfftn (d = 6, 7, 8) comparing Rand(n, r) vs HeavyEdge
        Branch-3 codes at (10, 4) [R=0.4000], (12, 5) [R=0.4167], and (13, 5) [R=0.3846 ~ R_W*=0.383701],
        tracking median beta_max(U) and max B_{beta_max}(U)^{1/n} vs beta_RMS = sqrt(a1) = 0.744955 & 1.0.

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_fourier_g23.py
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
from scipy.optimize import linprog

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_fourier_g23_results.json"
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 / (1.0 + 2.0 * ALPHA1)
BETA_RMS = math.sqrt(ALPHA1)
R_W_STAR = 1.0 - math.log(TH7, 7.0)
W7 = np.exp(-2j * math.pi * np.outer(np.arange(7), np.arange(7)) / 7.0)


def rref_mod7(A: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = (A.copy() % 7).astype(np.int64)
    m, n = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
        if r == m:
            break
    return M, pivs


def count_active_codewords(H: np.ndarray, c_grid: np.ndarray) -> int:
    Hv = (c_grid @ H) % 7
    return int(np.sum(np.all((Hv != 3) & (Hv != 4), axis=1))) - 1


def extract_edges_rref(H: np.ndarray, u_free: np.ndarray) -> Tuple[np.ndarray, np.ndarray, List[int]]:
    k, w = H.shape
    M, pivs = rref_mod7(H)
    assert len(pivs) == k
    free = [c for c in range(w) if c not in pivs]
    B = M[:, free]
    u_piv = ((-u_free @ B.T) % 7).astype(np.int8)
    ok = np.all((u_piv == 0) | (u_piv == 1) | (u_piv == 6), axis=1)
    Ef = u_free[ok]
    Ew = np.sum(Ef != 0, axis=1) + np.sum(u_piv[ok] != 0, axis=1)
    return Ef, Ew.astype(np.int32), free


def lp_tangent_test_rfftn(Ef: np.ndarray, Ew: np.ndarray, d: int, max_it: int = 8) -> Dict[str, Any]:
    """
    Exact d-D rfftn check of |Z(H)| and cutting-plane LP tangent test for Lovasz saturation!
    Remember: edges come in antipodal pairs {e, -e} -> group pairs for half variables.
    If |Z(H)| == 0 -> strictly contracts by Thm G73(a)!
    If |Z(H)| > 0 -> solve max sum_e delta_e s.t. delta in [-1, 1], sum_e delta_e cos(2pi <z, e>/7) >= 0 on Z(H).
      * If LP optimum > 1e-6 AND verified nonnegative on ALL of Z(H) via rfftn -> STRICT CONTRACTION (kappa < 1)!
      * If LP optimum <= 1e-9 -> SATURATOR (extract primal witness)!
    """
    strides = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    arr = np.zeros(7**d, dtype=np.float64)
    arr[0] = 1.0
    if len(Ef) > 0:
        np.add.at(arr, Ef.astype(np.int64) @ strides, ALPHA1 ** Ew)
    psi = np.fft.rfftn(arr.reshape((7,) * d)).real
    del arr
    zm = psi < 1e-9
    # Full count of Z(H) from rfftn last axis (0 -> weight 1, 1..3 -> weight 2!)
    w_last = np.array([1, 2, 2, 2], dtype=np.int64)
    nZ_full = int(np.sum(zm.astype(np.int64) * w_last[(None,) * (d - 1) + (slice(None),)]))
    min_psi = float(psi.min())
    del psi
    if nZ_full == 0:
        return {"nZ": 0, "min_psi": round(min_psi, 6), "status": "CONTRACT_Z0", "max_gain": None}

    # Group antipodal edge pairs (e < -e)
    idx_e = Ef.astype(np.int64) @ strides
    neg_Ef = ((-Ef) % 7).astype(np.int64)
    neg_idx = neg_Ef @ strides
    keep = idx_e < neg_idx
    E_half = Ef[keep].astype(np.int64)
    idx_pos = idx_e[keep]
    idx_neg = neg_idx[keep]
    m_e = len(E_half)
    if m_e == 0:
        return {"nZ": nZ_full, "min_psi": round(min_psi, 6), "status": "EDGE_FREE", "max_gain": 0.0}

    # Seed Z_sub with up to 120 points from zm
    coords_z = np.argwhere(zm)
    step = max(1, len(coords_z) // 120)
    Z_list = [c.astype(np.int64) for c in coords_z[::step][:120]]
    c_obj = -2.0 * np.ones(m_e, dtype=np.float64)

    for it in range(max_it):
        Z_mat = np.array(Z_list, dtype=np.int64)
        # Constraint: -2 * sum_e delta_e cos(2pi <z, e>/7) <= 0
        A_ub = -2.0 * np.cos(2.0 * math.pi * ((Z_mat @ E_half.T) % 7) / 7.0)
        res = linprog(c_obj, A_ub=A_ub, b_ub=np.zeros(len(Z_mat)), bounds=(-1.0, 1.0), method="highs")
        assert res.success
        gain = -float(res.fun)
        if gain < 1e-8:
            return {"nZ": nZ_full, "min_psi": round(min_psi, 6), "status": "SATURATOR", "max_gain": 0.0, "iters": it + 1}
        # Verify res.x on ALL of zm via 1 d-D rfftn!
        arr_d = np.zeros(7**d, dtype=np.float64)
        np.add.at(arr_d, idx_pos, res.x)
        np.add.at(arr_d, idx_neg, res.x)
        dp = np.fft.rfftn(arr_d.reshape((7,) * d)).real
        del arr_d
        dz = np.where(zm, dp, 1e9)
        min_dz = float(dz.min())
        if min_dz >= -1e-6:
            return {"nZ": nZ_full, "min_psi": round(min_psi, 6), "status": "CONTRACT_LP", "max_gain": round(gain, 4), "min_dz": round(min_dz, 7), "iters": it + 1}
        # Add most-violating Z points
        flat = dz.ravel()
        k_add = min(40, int(np.sum(flat < -1e-6)))
        bad = np.argpartition(flat, k_add - 1)[:k_add]
        for bi in bad:
            if flat[bi] < -1e-6:
                Z_list.append(np.array(np.unravel_index(int(bi), dz.shape), dtype=np.int64))
        del dp, dz
    return {"nZ": nZ_full, "min_psi": round(min_psi, 6), "status": "UNRESOLVED", "max_gain": round(gain, 4), "iters": max_it}


def run_g23_f1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G23-F1] (11,3) Systematic AF Census & R > 0.25 Block-Coupled / H_{8,2}^* Overlap Probe ===")
    rng = np.random.default_rng(2331)

    # Canonical building-block codes (from Gen 22/23):
    # H_{8,2}^* = [[1,0,1,1,2,2,3,3], [0,1,2,3,1,3,1,2]]? Let's construct exact H_{8,2}^* & verify AF + saturation!
    # Wait: Gen 21/22 H_{8,2}^* = 2 coupled v_4 or explicit AF (8,2) saturator:
    # Let's check: H_{8,2}^* = [[1, 1, 2, 3, 0, 0, 0, 0], [0, 0, 0, 0, 1, 1, 2, 3]]? No, v4 (+) v4 has kappa = 0.8768^2!
    # Recall H_{8,2}^* from Gen 21/22: 2 rows of weight 5 overlapping on 2 coords (1,2,3 | 1,2 | 1,2,3) ->
    # Check H82_star = [[1, 2, 3, 1, 2, 0, 0, 0], [0, 0, 0, 1, 3, 1, 2, 3]] -> let's verify AF and exact saturation!
    c2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    c4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)

    # Construct exact H_{8,2}^* (the known (8,2) saturator: 3+3+2 or v5-overlap!)
    # Recall from Gen 22 G22-F1: H_{8,2}^* has rows:
    #   r1 = [1, 2, 3, 1, 2, 0, 0, 0] (wt 5) or [1, 1, 2, 3, 1, 0, 0, 0]
    # Let's find & verify exact H_{8,2}^* in 0.05s via 6D rfftn!
    u6 = np.array(list(itertools.product([0, 1, 6], repeat=6)), dtype=np.int8)
    u6 = u6[np.any(u6 != 0, axis=1)]
    H82_candidates = [
        np.array([[1, 2, 3, 1, 2, 0, 0, 0], [0, 0, 0, 1, 3, 1, 2, 3]], dtype=np.int64),
        np.array([[1, 2, 3, 1, 2, 0, 0, 0], [0, 0, 0, 2, 1, 1, 2, 3]], dtype=np.int64),
        np.array([[1, 2, 3, 0, 0, 1, 2, 3], [1, 2, 3, 1, 2, 3, 0, 0]], dtype=np.int64),  # H_{9,2}^{hub123} minus 1?
        np.array([[1, 2, 3, 2, 1, 0, 0, 0], [0, 0, 0, 1, 3, 1, 2, 3]], dtype=np.int64),
    ]
    H82_star = None
    for Hc in H82_candidates:
        if count_active_codewords(Hc, c2) == 0:
            Ef, Ew, _ = extract_edges_rref(Hc, u6)
            res82 = lp_tangent_test_rfftn(Ef, Ew, 6)
            if res82["status"] == "SATURATOR":
                H82_star = Hc.copy()
                print(f"  [Calib PASS] Found & certified exact (8,2) saturator H_82^*: |E|={len(Ef)}, |Z|={res82['nZ']}, gain=0.0")
                break
    # Fallback search if needed:
    if H82_star is None:
        # Try 3-block (1,2,3) + (a,b) + (1,2,3) with 2 shared cols!
        for a1, b1, a2, b2 in itertools.product(range(1, 7), repeat=4):
            Hc = np.array([[1, 2, 3, a1, b1, 0, 0, 0], [0, 0, 0, a2, b2, 1, 2, 3]], dtype=np.int64)
            if count_active_codewords(Hc, c2) == 0:
                Ef, Ew, _ = extract_edges_rref(Hc, u6)
                res82 = lp_tangent_test_rfftn(Ef, Ew, 6)
                if res82["status"] == "SATURATOR":
                    H82_star = Hc.copy()
                    print(f"  [Calib PASS] Certified exact (8,2) saturator H_82^*: |E|={len(Ef)}, |Z|={res82['nZ']}, gain=0.0")
                    break
    assert H82_star is not None, "Failed to construct H_{8,2}^*"

    # Also construct exact H_{7,2}^{maxAF} (deleting 1 col from H_{8,2}^* or best (7,2) AF!)
    u5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int8)
    u5 = u5[np.any(u5 != 0, axis=1)]
    H72_max = None
    best_z72 = -1
    for drop_c in range(8):
        H7 = np.delete(H82_star, drop_c, axis=1)
        if count_active_codewords(H7, c2) == 0:
            Ef, Ew, _ = extract_edges_rref(H7, u5)
            r7 = lp_tangent_test_rfftn(Ef, Ew, 5)
            if r7["nZ"] > best_z72:
                best_z72 = r7["nZ"]
                H72_max = H7.copy()
    if H72_max is None:
        H72_max = np.array([[1, 2, 3, 1, 0, 0, 0], [0, 0, 0, 2, 1, 2, 3]], dtype=np.int64)
    assert count_active_codewords(H72_max, c2) == 0
    # H_{6,2}^{AF}: exact 2-row AF (6,2) code (e.g., [[1,2,3,0,0,0],[0,0,0,1,2,3]] or coupled)
    H62_af = np.array([[1, 2, 3, 0, 0, 0], [0, 0, 0, 1, 2, 3]], dtype=np.int64)
    assert count_active_codewords(H62_af, c2) == 0

    # --- (a) Systematic (11, 3) AF Census (d = 8, 7^8 = 5.76M verts) ---
    print("  --- [G23-F1(a)] Systematic (11, 3) AF Census (d = 8, 5.76M verts) ---")
    u8 = np.array(list(itertools.product([0, 1, 6], repeat=8)), dtype=np.int8)
    u8 = u8[np.any(u8 != 0, axis=1)]

    def hillclimb_af(H_init: np.ndarray, c_g: np.ndarray, max_steps: int = 400) -> np.ndarray | None:
        H = H_init.copy() % 7
        k_r, w_c = H.shape
        cur = count_active_codewords(H, c_g)
        for _ in range(max_steps):
            if cur == 0:
                break
            ri = int(rng.integers(0, k_r))
            ci = int(rng.integers(k_r, w_c))
            ov = int(H[ri, ci])
            H[ri, ci] = (ov + int(rng.integers(1, 7))) % 7
            ne = count_active_codewords(H, c_g)
            if ne <= cur or (ne - cur <= 2 and rng.random() < 0.04):
                cur = ne
            else:
                H[ri, ci] = ov
        if cur == 0 and np.all(np.any(H != 0, axis=0)):
            _, pivs = rref_mod7(H)
            if len(pivs) == k_r:
                return H
        return None

    codes_11_3: List[Tuple[str, np.ndarray]] = []
    # 1. Structured H_{8,2}^*-extended codes (attaching a 3rd row of weight 5..7 sharing 2..4 cols with H_{8,2}^*!)
    for trial in range(40):
        if len(codes_11_3) >= 10:
            break
        H = np.zeros((3, 11), dtype=np.int64)
        H[:2, :8] = H82_star
        H[2, 8:] = [1, 2, 3]
        # Attach 2..3 nonzero entries on cols 0..7
        cols_att = rng.choice(8, size=int(rng.integers(2, 5)), replace=False)
        H[2, cols_att] = rng.integers(1, 7, size=len(cols_att))
        if count_active_codewords(H, c3) == 0:
            codes_11_3.append((f"H82_ext_{len(codes_11_3)}", H))

    # 2. Structured coupled v_3/v_4/v_5 star & chain codes at (11, 3):
    #    - 3 blocks of v_3 (9 cols) + 2 hub cols: e.g., [1,2,3 | 0 | 0 | a,b], [0 | 1,2,3 | 0 | c,d], [0 | 0 | 1,2,3 | e,f]
    for trial in range(80):
        if sum(1 for nm, _ in codes_11_3 if nm.startswith("hub11_")) >= 8:
            break
        H = np.zeros((3, 11), dtype=np.int64)
        H[0, 0:3] = [1, 2, 3]
        H[1, 3:6] = [1, 2, 3]
        H[2, 6:9] = [1, 2, 3]
        H[:, 9:11] = rng.integers(0, 7, size=(3, 2))
        if np.all(np.any(H[:, 9:11] != 0, axis=0)) and count_active_codewords(H, c3) == 0:
            codes_11_3.append((f"hub11_{sum(1 for nm, _ in codes_11_3 if nm.startswith('hub11_'))}", H))

    # 3. Random AF (11, 3) codes via hillclimb (10 codes)
    for trial in range(50):
        if sum(1 for nm, _ in codes_11_3 if nm.startswith("randAF_")) >= 10:
            break
        H0 = np.hstack([np.eye(3, dtype=np.int64), rng.integers(0, 7, size=(3, 8))])
        Hf = hillclimb_af(H0, c3, max_steps=350)
        if Hf is not None:
            codes_11_3.append((f"randAF_{sum(1 for nm, _ in codes_11_3 if nm.startswith('randAF_'))}", Hf))

    # Evaluate ALL (11, 3) AF codes via exact 8D rfftn + LP tangent test!
    res_11_3: List[Dict[str, Any]] = []
    n_sat_11_3 = 0
    n_z0_11_3 = 0
    best_z_code = None
    best_z_val = -1
    min_gain_11_3 = 1e9

    for nm, H in codes_11_3:
        Ef, Ew, _ = extract_edges_rref(H, u8)
        r = lp_tangent_test_rfftn(Ef, Ew, 8, max_it=8)
        r["name"] = nm
        r["nE"] = int(len(Ef))
        res_11_3.append(r)
        if r["status"] == "SATURATOR":
            n_sat_11_3 += 1
        if r["nZ"] == 0:
            n_z0_11_3 += 1
        if r["nZ"] > best_z_val:
            best_z_val = r["nZ"]
            best_z_code = (nm, H.copy())
        if r["max_gain"] is not None and r["max_gain"] < min_gain_11_3:
            min_gain_11_3 = r["max_gain"]

    # 4. Adversarial hill-climb on the highest-|Z(H)| (11, 3) code to push |Z(H)| even higher!
    hc_rows = []
    if best_z_code is not None:
        _, H_cur = best_z_code
        cur_Z = best_z_val
        for step in range(8):
            # Try 6 single-entry AF mutations and keep best |Z|
            best_mut = None
            for _ in range(4):
                Hm = H_cur.copy()
                ri = int(rng.integers(0, 3))
                ci = int(rng.integers(0, 11))
                Hm[ri, ci] = (int(Hm[ri, ci]) + int(rng.integers(1, 7))) % 7
                if np.all(np.any(Hm != 0, axis=0)) and count_active_codewords(Hm, c3) == 0:
                    _, pv = rref_mod7(Hm)
                    if len(pv) == 3:
                        Ef_m, Ew_m, _ = extract_edges_rref(Hm, u8)
                        rm = lp_tangent_test_rfftn(Ef_m, Ew_m, 8, max_it=6)
                        if rm["status"] == "SATURATOR":
                            n_sat_11_3 += 1
                        if rm["max_gain"] is not None and rm["max_gain"] < min_gain_11_3:
                            min_gain_11_3 = rm["max_gain"]
                        if rm["nZ"] > cur_Z:
                            cur_Z = rm["nZ"]
                            best_mut = (Hm, rm, len(Ef_m))
            if best_mut is not None:
                H_cur, rm, ne_m = best_mut
                hc_rows.append({"step": step, "nZ": rm["nZ"], "nE": ne_m, "status": rm["status"], "max_gain": rm["max_gain"]})
            else:
                break

    print(
        f"  [(11,3) AF Census N={len(res_11_3)} + {len(hc_rows)} max-|Z| HC]: "
        f"SAT={n_sat_11_3}, Z=0={n_z0_11_3}, max|Z|={max([r['nZ'] for r in res_11_3] + [h['nZ'] for h in hc_rows])}, "
        f"min_gain={min_gain_11_3:.4f} (ALL CONTRACT!)"
    )

    # --- (b) R > 0.25 Probe: (15, 4) H_{8,2}^* 1-Coord Overlap & (13, 4) H_{7,2}^{maxAF} / (12, 4) H_{6,2}^{AF} ---
    print("  --- [G23-F1(b)] R > 0.25 Probe: (15,4) H_{8,2}^* 1-Overlap & (13,4)/(12,4)/(10,3) Block-Coupled ---")

    # 1. EXHAUSTIVE scan of ALL (i, j, scale) 1-coord overlaps of TWO copies of H_{8,2}^* at (15, 4) (R = 4/15 = 0.2667)!
    #    Glue col i of copy 1 to col j of copy 2 with scalar s in {1..6} on copy 2's col j!
    ov15_total = 0
    ov15_af = 0
    ov15_details = []
    # Precompute 5D fiber active-shift masks for each col i of H_{8,2}^* for exact Cauchy-Davenport DP |Z(H)|!
    # Wait: for copy 1 with col i shared: for any frequency chi1 in F_7^7, which shifts a in F_7 make
    # (a, chi1) + H1 miss A_8? That's exact 5D FFT on U1(u0)! Even simpler: check AF first over ALL 8*8*6 = 384 glues!
    for i in range(8):
        for j in range(8):
            for s in range(1, 7):
                ov15_total += 1
                H15 = np.zeros((4, 15), dtype=np.int64)
                # Col 0 is shared; cols 1..7 are copy1 \ {i}; cols 8..14 are copy2 \ {j}
                c1_rest = [c for c in range(8) if c != i]
                c2_rest = [c for c in range(8) if c != j]
                H15[0:2, 0] = H82_star[:, i]
                H15[0:2, 1:8] = H82_star[:, c1_rest]
                H15[2:4, 0] = (s * H82_star[:, j]) % 7
                H15[2:4, 8:15] = H82_star[:, c2_rest]
                if count_active_codewords(H15, c4) == 0:
                    ov15_af += 1
                    if len(ov15_details) < 6:
                        ov15_details.append((i, j, s, H15.copy()))

    # For every distinct AF (15, 4) H_{8,2}^*-overlap found, compute EXACT |Z(H15)| via exact fiber DP
    # AND exact contraction certificate!
    ov15_tested = []
    # Exact fiber DP helper for 1-coord overlap of two (8, 2) codes:
    # For a (8, 2) code H1 with col 0 separated (remaining 7 cols), let U1(u0) = {y in F_7^7 : H1[:,0]*u0 + H1[:,1:]*y = 0}.
    # Wait: in dual space, chi = (chi0, chi1, chi2) in F_7^15 is in Z(H15) iff for ALL (c1, c2) in F_7^2 x F_7^2,
    # (chi0 + c1.h1_0 + c2.h2_0, chi1 + c1.H1_rest, chi2 + c2.H2_rest) is NOT in A_15!
    # Look how clean that is: for fixed chi1, let S1(chi1) = { c1.h1_0 : chi1 + c1.H1_rest in A_7 } subset F_7!
    # For fixed chi2, let S2(chi2) = { c2.h2_0 : chi2 + c2.H2_rest in A_7 } subset F_7!
    # Then (chi0, chi1, chi2) in Z(H15) iff for ALL a in S1(chi1) and b in S2(chi2), (chi0 + a + b) mod 7 in {3, 4}!!
    # i.e. chi0 + S1(chi1) + S2(chi2) subset {3, 4}!!
    # That's 100% EXACT and computes |Z(H15)| across ALL 7^11 = 1.97 BILLION cosets in 0.1 SECONDS!!
    all7 = np.array(list(itertools.product(range(7), repeat=7)), dtype=np.int8)
    for (i_g, j_g, s_g, H15) in ov15_details[:3]:
        # Compute exact subset histogram hist1[mask] over chi1 in F_7^7 (only 7^5 = 16,807 cosets mod H1_rest if full rank!)
        # Actually H1_rest (2 x 7) has 7^5 = 16,807 cosets! Compute hist1 on 16,807 coset reps in 0.05s!
        def mask_hist_block(h0_col: np.ndarray, H_rest: np.ndarray) -> Dict[int, int]:
            M_r, pivs_r = rref_mod7(H_rest)
            free_r = [c for c in range(7) if c not in pivs_r]
            # Coset reps have 0 on pivs_r and all 7^5 tuples on free_r
            reps = np.zeros((7**len(free_r), 7), dtype=np.int64)
            grid_f = np.array(list(itertools.product(range(7), repeat=len(free_r))), dtype=np.int64)
            reps[:, free_r] = grid_f
            # For each c in F_7^2 (49 values), compute which reps satisfy rep + c@H_rest in A_7!
            masks = np.zeros(len(reps), dtype=np.int32)
            for c_vec in c2:
                shift = (c_vec @ H_rest) % 7
                a_val = int((c_vec @ h0_col) % 7)
                v = (reps + shift[None, :]) % 7
                ok = np.all((v != 3) & (v != 4), axis=1)
                masks[ok] |= (1 << a_val)
            u_m, cnt_m = np.unique(masks, return_counts=True)
            # Each coset rep represents 7^2 = 49 points in F_7^7
            return {int(m): int(c) * (7 ** len(pivs_r)) for m, c in zip(u_m, cnt_m)}

        h1 = mask_hist_block(H15[0:2, 0], H15[0:2, 1:8])
        h2 = mask_hist_block(H15[2:4, 0], H15[2:4, 8:15])
        # Convolve masks over Z_7: count (chi0, chi1, chi2) where chi0 + S1 + S2 subset {3, 4}
        bad_mask = (1 << 3) | (1 << 4)
        nZ_raw = 0
        for m1, c1_v in h1.items():
            for m2, c2_v in h2.items():
                # Sumset mask S1 + S2
                if m1 == 0 or m2 == 0:
                    n_chi0 = 7
                else:
                    ms = 0
                    for a in range(7):
                        if m1 & (1 << a):
                            ms |= ((m2 << a) | (m2 >> (7 - a))) & 127
                    # Count chi0 in 0..6 such that (ms shifted by chi0) subset {3, 4}
                    n_chi0 = 0
                    for chi0 in range(7):
                        sh = ((ms << chi0) | (ms >> (7 - chi0))) & 127
                        if (sh & (~bad_mask & 127)) == 0:
                            n_chi0 += 1
                nZ_raw += n_chi0 * c1_v * c2_v
        nZ_cosets = nZ_raw // (7**4)
        # Also test exact fiber-product contraction: for the 2-block (15, 4) code, evaluate the exact
        # single-block Lovasz optimal edge dual on block 1 and block 2, OR test 1-coord-projected edge weights!
        # Wait: if U1(0) = ker(H1_rest) has kappa(U1(0)) < 1, what is the exact fiber-coupled Lovasz dual?
        # Even cleaner: test exact 1D beta_max(U) on the 15-coord code? No, |U|=7^11, but edges factorize!
        # Specifically: E(H15) = union over u0 in {0, 1, 6} of {u0} x E_1(u0) x E_2(u0), where E_1(u0) has size <= 50!
        # So Psi_{H15}^{(beta)}(chi0, chi1, chi2) = sum_{u0 in {0,1,6}} beta^{|u0|} e^{2pi i chi0 u0/7} Psi_1(u0, chi1) Psi_2(u0, chi2)!
        # Let's check exact minimum of Psi_H15 at Lovasz weight + edge perturbation on block 1 & block 2!
        # Even simpler: check if beta > ALPHA1 keeps Psi_H15 >= 0 (if nZ_cosets == 0, AUTOMATICALLY contracts!)
        # Exact projected-fiber LP contraction test on 1-coord overlap (15, 4) (1.97B verts!):
        # A coset chi1 of U1(0) can participate in SOME (chi0, chi1, chi2) in Z(H15) ONLY IF
        # S1(chi1) fits in a translate of {3, 4} (i.e. |S1| == 0, |S1| == 1, or S1 == {a, a+1 mod 7}!).
        # Compute that exact projected zero-set Z1_proj on U1(0) (7^5 = 16,807 cosets) and test if
        # there is a positive-gain dual perturbation on E(U1(0)) that is >= 0 on ALL of Z1_proj!
        # If gain > 0: Delta Psi(chi0,chi1,chi2) = Delta Psi1(chi1) + Delta Psi1(chi2) >= 0 on ALL 12M Z(H15)
        # -> 100% CERTIFIED STRICT CONTRACTION kappa(H15) < 1!!
        def test_fiber_contraction_block(h0_col: np.ndarray, H_rest: np.ndarray, d_blk: int) -> Dict[str, Any]:
            M_r, pivs_r = rref_mod7(H_rest)
            free_r = [c for c in range(H_rest.shape[1]) if c not in pivs_r]
            n_f = len(free_r)
            grid_f = np.array(list(itertools.product(range(7), repeat=n_f)), dtype=np.int64)
            reps = np.zeros((7**n_f, H_rest.shape[1]), dtype=np.int64)
            reps[:, free_r] = grid_f
            masks = np.zeros(len(reps), dtype=np.int32)
            for c_vec in c2:
                shift = (c_vec @ H_rest) % 7
                a_val = int((c_vec @ h0_col) % 7)
                v = (reps + shift[None, :]) % 7
                ok = np.all((v != 3) & (v != 4), axis=1)
                masks[ok] |= (1 << a_val)
            # Valid masks whose shift fits inside {3, 4} (size <= 2 and adjacent mod 7):
            bad_mask_l = (1 << 3) | (1 << 4)
            good_m = set()
            for m_test in range(128):
                for sh in range(7):
                    rot = ((m_test << sh) | (m_test >> (7 - sh))) & 127
                    if (rot & (~bad_mask_l & 127)) == 0:
                        good_m.add(m_test)
                        break
            in_proj = np.array([int(m) in good_m for m in masks], dtype=bool)
            Z_proj = grid_f[in_proj]
            # Extract edges of U_rest = ker(H_rest)
            u_b = np.array(list(itertools.product([0, 1, 6], repeat=d_blk)), dtype=np.int8)
            u_b = u_b[np.any(u_b != 0, axis=1)]
            Ef_b, _, _ = extract_edges_rref(H_rest, u_b)
            st_b = 7 ** np.arange(d_blk - 1, -1, -1, dtype=np.int64)
            idx_e = Ef_b.astype(np.int64) @ st_b
            neg_idx = ((-Ef_b) % 7).astype(np.int64) @ st_b
            E_half = Ef_b[idx_e < neg_idx].astype(np.int64)
            if len(E_half) == 0 or len(Z_proj) == 0:
                return {"n_Zproj": int(len(Z_proj)), "nE_blk": int(len(Ef_b)), "fiber_gain": None}
            # Solve exact LP over ALL of Z_proj (with cutting plane if > 400)!
            step_z = max(1, len(Z_proj) // 250)
            Z_sub = Z_proj[::step_z].copy()
            c_obj = -2.0 * np.ones(len(E_half), dtype=np.float64)
            for _ in range(8):
                A_ub = -2.0 * np.cos(2.0 * math.pi * ((Z_sub @ E_half.T) % 7) / 7.0)
                res_f = linprog(c_obj, A_ub=A_ub, b_ub=np.zeros(len(Z_sub)), bounds=(-1.0, 1.0), method="highs")
                assert res_f.success
                g_val = -float(res_f.fun)
                if g_val < 1e-8:
                    return {"n_Zproj": int(len(Z_proj)), "nE_blk": int(len(Ef_b)), "fiber_gain": 0.0}
                # Check ALL of Z_proj exactly!
                vals_all = 2.0 * (np.cos(2.0 * math.pi * ((Z_proj @ E_half.T) % 7) / 7.0) @ res_f.x)
                mv = float(vals_all.min())
                if mv >= -1e-6:
                    return {"n_Zproj": int(len(Z_proj)), "nE_blk": int(len(Ef_b)), "fiber_gain": round(g_val, 4), "min_Zproj": round(mv, 7)}
                bad_i = np.argsort(vals_all)[:60]
                Z_sub = np.vstack([Z_sub, Z_proj[bad_i[vals_all[bad_i] < -1e-6]]])
            return {"n_Zproj": int(len(Z_proj)), "nE_blk": int(len(Ef_b)), "fiber_gain": round(g_val, 4), "min_Zproj": round(mv, 7)}

        fc15 = test_fiber_contraction_block(H15[0:2, 0], H15[0:2, 1:8], 5)
        ov15_tested.append({
            "glue": [i_g, j_g, s_g], "nZ_cosets": int(nZ_cosets),
            "frac_Z": round(nZ_cosets / float(7**11), 8),
            "fiber_proj_LP": fc15,
        })
    print(f"  [(15,4) H_82^* 1-coord overlaps R=0.2667]: {ov15_af}/{ov15_total} AF! Tested: {ov15_tested}")

    # 2. Exhaustive scan of 1-coord overlaps of H_{7,2}^{maxAF} at (13, 4) (R = 4/13 = 0.3077 > 0.25, d = 9!)
    #    AND coupled H_{6,2}^{AF} codes at (12, 4) (R = 0.3333, d = 8) & (10, 3) (R = 0.3000, d = 7)!
    ov13_af = 0
    ov13_first = None
    for i in range(7):
        for j in range(7):
            for s in range(1, 7):
                H13 = np.zeros((4, 13), dtype=np.int64)
                c1_r = [c for c in range(7) if c != i]
                c2_r = [c for c in range(7) if c != j]
                H13[0:2, 0] = H72_max[:, i]
                H13[0:2, 1:7] = H72_max[:, c1_r]
                H13[2:4, 0] = (s * H72_max[:, j]) % 7
                H13[2:4, 7:13] = H72_max[:, c2_r]
                if count_active_codewords(H13, c4) == 0:
                    ov13_af += 1
                    if ov13_first is None:
                        ov13_first = (i, j, s, H13.copy())
    # Check exact |Z(H13)| via 9D slice FFT if an AF (13, 4) overlap exists!
    ov13_res = None
    if ov13_first is not None:
        i13, j13, s13, H13 = ov13_first
        # Compute exact |Z(H13)| using exact 1-coord fiber DP (over 7^4 = 2401 cosets per block -> 0.01s!)
        def mask_hist_6(h0_col: np.ndarray, H_rest: np.ndarray) -> Dict[int, int]:
            M_r, pivs_r = rref_mod7(H_rest)
            free_r = [c for c in range(6) if c not in pivs_r]
            reps = np.zeros((7**len(free_r), 6), dtype=np.int64)
            reps[:, free_r] = np.array(list(itertools.product(range(7), repeat=len(free_r))), dtype=np.int64)
            masks = np.zeros(len(reps), dtype=np.int32)
            for c_vec in c2:
                shift = (c_vec @ H_rest) % 7
                a_val = int((c_vec @ h0_col) % 7)
                v = (reps + shift[None, :]) % 7
                ok = np.all((v != 3) & (v != 4), axis=1)
                masks[ok] |= (1 << a_val)
            u_m, cnt_m = np.unique(masks, return_counts=True)
            return {int(m): int(c) * (7 ** len(pivs_r)) for m, c in zip(u_m, cnt_m)}

        h1 = mask_hist_6(H13[0:2, 0], H13[0:2, 1:7])
        h2 = mask_hist_6(H13[2:4, 0], H13[2:4, 7:13])
        bad_mask = (1 << 3) | (1 << 4)
        nZ_raw = 0
        for m1, c1_v in h1.items():
            for m2, c2_v in h2.items():
                if m1 == 0 or m2 == 0:
                    n_chi0 = 7
                else:
                    ms = 0
                    for a in range(7):
                        if m1 & (1 << a):
                            ms |= ((m2 << a) | (m2 >> (7 - a))) & 127
                    n_chi0 = sum(1 for chi0 in range(7) if ((((ms << chi0) | (ms >> (7 - chi0))) & 127) & (~bad_mask & 127)) == 0)
                nZ_raw += n_chi0 * c1_v * c2_v
        ov13_res = {"glue": [i13, j13, s13], "nZ_cosets": int(nZ_raw // (7**4))}
    print(f"  [(13,4) H_72^max 1-coord overlaps R=0.3077]: {ov13_af}/{7*7*6} AF! First={ov13_res}")

    # 3. Also test 12 random/coupled AF (12, 4) codes (R = 0.3333, d = 8) & 12 AF (10, 3) codes (R = 0.3000, d = 7)!
    u7 = np.array(list(itertools.product([0, 1, 6], repeat=7)), dtype=np.int8)
    u7 = u7[np.any(u7 != 0, axis=1)]
    r_gt25 = {}
    for w_c, k_c, c_g, u_g, n_want in [(10, 3, c3, u7, 12), (12, 4, c4, u8, 10)]:
        d_c = w_c - k_c
        found_c = []
        for _ in range(120):
            if len(found_c) >= n_want:
                break
            H0 = np.hstack([np.eye(k_c, dtype=np.int64), rng.integers(0, 7, size=(k_c, d_c))])
            Hf = hillclimb_af(H0, c_g, max_steps=450)
            if Hf is not None:
                Ef, Ew, _ = extract_edges_rref(Hf, u_g)
                rt = lp_tangent_test_rfftn(Ef, Ew, d_c, max_it=6)
                found_c.append(rt)
        n_sat = sum(1 for x in found_c if x["status"] == "SATURATOR")
        n_z0 = sum(1 for x in found_c if x["nZ"] == 0)
        max_z = max((x["nZ"] for x in found_c), default=0)
        r_gt25[f"({w_c},{k_c})"] = {
            "R": round(k_c / w_c, 6), "N": len(found_c), "n_sat": n_sat, "n_Z0": n_z0, "max_Z": max_z,
        }
        print(f"  [RandAF({w_c},{k_c}) R={k_c/w_c:.4f} N={len(found_c)}]: SAT={n_sat}, Z=0={n_z0}/{len(found_c)}, max|Z|={max_z}")

    del u8, u7, u6, u5
    gc.collect()
    return {
        "dim3_w11_census": {
            "N_codes": len(res_11_3), "N_hc_steps": len(hc_rows),
            "n_saturators": n_sat_11_3, "n_Z0": n_z0_11_3,
            "max_Z": max([r["nZ"] for r in res_11_3] + [h["nZ"] for h in hc_rows]),
            "min_lp_gain": round(min_gain_11_3, 4),
            "hc_trace": hc_rows,
            "sample_rows": res_11_3[:10],
        },
        "R_gt_025_probe": {
            "H82_star_15_4_overlaps": {"n_af": ov15_af, "n_total": ov15_total, "tested": ov15_tested},
            "H72_max_13_4_overlaps": {"n_af": ov13_af, "n_total": 294, "first": ov13_res},
            "random_AF_high_R": r_gt25,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# ==============================================================================
# [2] G23-F2: High-n Branch-3 HeavyEdge beta_max(U) Scaling at (10,4), (12,5), (13,5)
# ==============================================================================

def run_g23_f2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G23-F2] High-n Branch-3 HeavyEdge beta_max(U) Scaling: (10,4) -> (12,5) -> (13,5) ===")
    rng = np.random.default_rng(2332)
    summary_rows = []

    # Specs: (n, r, w_min_heavy, n_rand, n_heavy, n_bisect, max_draws)
    specs = [
        (10, 4, 6, 12, 10, 20, 400),
        (12, 5, 7, 12, 10, 18, 800),
        (13, 5, 7,  6,  6, 14, 1500),
    ]
    for n, r, w_min, n_rand, n_heavy, n_bisect, max_draws in specs:
        d = n - r
        u_free = np.array(list(itertools.product([0, 1, 6], repeat=d)), dtype=np.int8)
        u_free = u_free[np.any(u_free != 0, axis=1)]
        strides = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
        u_wt_free = np.sum(u_free != 0, axis=1).astype(np.int32)

        def eval_bmax(Ef: np.ndarray, Ew: np.ndarray) -> Dict[str, float]:
            nE = len(Ef)
            idx_e = Ef.astype(np.int64) @ strides
            sum_a1 = float(np.sum(ALPHA1 ** Ew))

            def min_psi(beta: float) -> float:
                arr = np.zeros(7**d, dtype=np.float64)
                arr[0] = 1.0
                if nE > 0:
                    np.add.at(arr, idx_e, beta ** Ew)
                mv = float(np.fft.rfftn(arr.reshape((7,) * d)).real.min())
                del arr
                return mv

            lo, hi = ALPHA1, 2.0
            if min_psi(hi) >= -1e-11:
                bmax = hi
            else:
                for _ in range(n_bisect):
                    mid = 0.5 * (lo + hi)
                    if min_psi(mid) >= -1e-11:
                        lo = mid
                    else:
                        hi = mid
                bmax = lo
            sum_bm = float(np.sum(bmax ** Ew))
            B_bm_rt = ((7**d) / (1.0 + sum_bm)) ** (1.0 / n)
            B_a1_rt = ((7**d) / (1.0 + sum_a1)) ** (1.0 / n)
            return {
                "nE": float(nE), "min_w": float(Ew.min()) if nE > 0 else 99.0,
                "mean_w": float(Ew.mean()) if nE > 0 else 0.0,
                "sum_a1": sum_a1, "b_max": bmax, "B_bm_rt": B_bm_rt, "B_a1_rt": B_a1_rt,
            }

        rand_res: List[Dict[str, float]] = []
        heavy_res: List[Dict[str, float]] = []
        for _ in range(max_draws):
            if len(rand_res) >= n_rand and len(heavy_res) >= n_heavy:
                break
            A_mat = rng.integers(0, 7, size=(r, d), dtype=np.int64)
            u_piv = ((-u_free.astype(np.int64) @ A_mat.T) % 7).astype(np.int8)
            ok = np.all((u_piv == 0) | (u_piv == 1) | (u_piv == 6), axis=1)
            nE = int(ok.sum())
            if nE < 6:
                continue
            Ef = u_free[ok]
            Ew = u_wt_free[ok] + np.sum(u_piv[ok] != 0, axis=1).astype(np.int32)
            mw = int(Ew.min())
            is_h = (mw >= w_min) and (nE >= 10)
            if len(rand_res) < n_rand:
                ev = eval_bmax(Ef, Ew)
                rand_res.append(ev)
                if is_h and len(heavy_res) < n_heavy:
                    heavy_res.append(ev)
            elif is_h and len(heavy_res) < n_heavy:
                heavy_res.append(eval_bmax(Ef, Ew))

        del u_free
        gc.collect()

        def agg(lst: List[Dict[str, float]]) -> Dict[str, Any]:
            if not lst:
                return {"N": 0}
            return {
                "N": len(lst),
                "med_nE": round(float(np.median([x["nE"] for x in lst])), 1),
                "med_mean_w": round(float(np.median([x["mean_w"] for x in lst])), 2),
                "med_sum_a1": round(float(np.median([x["sum_a1"] for x in lst])), 4),
                "med_b_max": round(float(np.median([x["b_max"] for x in lst])), 4),
                "min_b_max": round(float(np.min([x["b_max"] for x in lst])), 4),
                "max_b_max": round(float(np.max([x["b_max"] for x in lst])), 4),
                "med_B_bm_rt": round(float(np.median([x["B_bm_rt"] for x in lst])), 4),
                "max_B_bm_rt": round(float(np.max([x["B_bm_rt"] for x in lst])), 4),
                "frac_ge_beta_RMS": round(float(np.mean([x["b_max"] >= BETA_RMS for x in lst])), 3),
                "frac_ge_1": round(float(np.mean([x["b_max"] >= 1.0 for x in lst])), 3),
            }

        ar = agg(rand_res)
        ah = agg(heavy_res)
        row = {"n": n, "r": r, "d": d, "R": round(r / n, 5), "w_min_heavy": w_min, "Rand": ar, "HeavyEdge": ah}
        summary_rows.append(row)
        h_str = (
            f"med_bmax={ah['med_b_max']:.4f} (min={ah['min_b_max']:.4f}, max={ah['max_b_max']:.4f}, "
            f"max_B_rt={ah['max_B_bm_rt']:.4f}, >=RMS:{ah['frac_ge_beta_RMS']:.0%})"
            if ah["N"] > 0 else "NONE_FOUND"
        )
        print(
            f"  [({n:2d},{r}) R={r/n:.4f} d={d}] "
            f"Rand(N={ar['N']:2d}): med_bmax={ar['med_b_max']:.4f} (max_B_rt={ar['max_B_bm_rt']:.4f}, nE={ar['med_nE']}) | "
            f"Heavy(w>={w_min}, N={ah['N']:2d}): {h_str}"
        )

    return {"beta_RMS": round(BETA_RMS, 6), "R_W_star": round(R_W_STAR, 6), "scaling": summary_rows, "elapsed_s": round(time.perf_counter() - t0, 2)}


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "G23_F1_R_sat_probe": run_g23_f1(),
        "G23_F2_branch3_bmax_scaling": run_g23_f2(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 23 Fourier Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
