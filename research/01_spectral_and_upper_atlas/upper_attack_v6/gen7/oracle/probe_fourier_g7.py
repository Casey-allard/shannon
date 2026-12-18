#!/usr/bin/env python3
"""
Gen 7 Phase B — Probes G7-F1, G7-F2, G7-F3 for `@theorist-fourier` (#93):
  - G7-F1: Exact 2q = 2, 4, 6, 8 central moments |U| * M_{2q}^{(5)}(U) of Y_unif vs 1.0
           on 20 random subspaces each of (8,3), (10,4), (11,4), plus exact |Z(W)|!
           (Uses exact dual Poisson FFT on U = W^perp, asserting exact integrality of counts!)
  - G7-F2: Exact |B_tau| / lambda(0), optimal water-filling threshold tau*, and Thm G11(a)/S10
           Schrijver ratios on 20 random subspaces each of (8,3) and (11,4)!
  - G7-F3: Multi-restart adversarial hill-climbing minimizing c(W) in (8,3) and (11,4)
           vs exact Bose-Burton active-vector floor ((7^{r-floor(n/3)}-1)/3 == 2)
           + exact Thm G25 minimum-weight edge peeling check (L <= 7 => 3r_B - |B| > 3r - n)!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/oracle")
import probe_spectrum_g6 as ps6

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))
G1 = 2.0 * C1 - C1 * C1
G2 = 1.0 - G1 * G1

# Exact 1D DFT of h_unif = 1_{0,1,2,5,6} / 5 on Z_7:
H1_HAT = np.array([
    float(np.sum([math.cos(2.0 * PI * u * x / 7.0) for x in (0, 1, 2, 5, 6)])) / 5.0
    for u in range(7)
], dtype=np.float64)


# =============================================================================
# Probe G7-F1: Exact 2q = 2, 4, 6, 8 Moments |U| * M_{2q}^{(5)}(U) via Dual FFT
# =============================================================================

def eval_5cube_moments(P: np.ndarray) -> Dict[str, Any]:
    r, k = P.shape
    n = r + k
    N = 7 ** k
    # Enumerate all g in F_7^k (N <= 823,543 -> fast!)
    G = np.indices((7,) * k).reshape(k, -1).T  # (N, k)
    Y = (-G @ P.T) % 7                        # (N, r)
    # Dual product f(u) = prod_j H1_HAT[u_j]
    f_u = np.prod(H1_HAT[Y], axis=1) * np.prod(H1_HAT[G], axis=1)
    # Exact Poisson summation: Y_unif(xi) = FFT(f_u)(xi) = (7^k / 5^n) * |(xi + W) \cap A_n|!
    Y_unif = np.fft.fftn(f_u.reshape((7,) * k)).real.ravel()
    # Sanity assert: counts = Y_unif * (5^n / 7^k) MUST be nonnegative integers!
    scale_int = float(5 ** n) / float(N)
    cnts = Y_unif * scale_int
    int_err = float(np.max(np.abs(cnts - np.round(cnts))))
    assert int_err < 1e-4, f"5-cube integrality failed: {int_err}"
    nz_exact = int(np.sum(np.round(cnts) == 0))

    diff = Y_unif - 1.0
    d2 = diff * diff
    m2 = float(np.mean(d2))
    d4 = d2 * d2
    m4 = float(np.mean(d4))
    m6 = float(np.mean(d4 * d2))
    m8 = float(np.mean(d4 * d4))
    return {
        "nz_exact": nz_exact,
        "N_M2": N * m2, "N_M4": N * m4, "N_M6": N * m6, "N_M8": N * m8,
        "int_err": int_err,
    }


def run_g7_f1() -> List[Dict[str, Any]]:
    print("=== Probe G7-F1: Exact 2q=2,4,6,8 Central Moments |U|*M_{2q}^{(5)}(U) vs 1.0 ===")
    rng = np.random.default_rng(7878)
    out = []
    for label, n, r, n_samp in [("rand(8,3)", 8, 3, 25), ("rand(10,4)", 10, 4, 20), ("rand(11,4)", 11, 4, 15)]:
        tc = time.perf_counter()
        k = n - r
        recs = []
        for _ in range(n_samp):
            P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
            recs.append(eval_5cube_moments(P))
        entry = {
            "label": label, "n": n, "r": r, "kappa": round(r / n, 4), "n_samp": n_samp,
            "frac_Z_empty": sum(1 for x in recs if x["nz_exact"] == 0) / n_samp,
            "N_M2_med": float(np.median([x["N_M2"] for x in recs])),
            "N_M4_med": float(np.median([x["N_M4"] for x in recs])),
            "N_M6_med": float(np.median([x["N_M6"] for x in recs])),
            "N_M8_med": float(np.median([x["N_M8"] for x in recs])),
            "frac_NM6_lt1": sum(1 for x in recs if x["N_M6"] < 1.0) / n_samp,
            "frac_NM8_lt1": sum(1 for x in recs if x["N_M8"] < 1.0) / n_samp,
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(entry)
        print(
            f"  {label:10s} (k={r/n:.4f}, n={n_samp:2d}, Z=0:{100*entry['frac_Z_empty']:4.0f}%): "
            f"|U|*M2={entry['N_M2_med']:8.2f}, M4={entry['N_M4_med']:7.3f}, "
            f"M6={entry['N_M6_med']:6.3f} (<1:{100*entry['frac_NM6_lt1']:3.0f}%), "
            f"M8={entry['N_M8_med']:6.3f} (<1:{100*entry['frac_NM8_lt1']:3.0f}%) ({entry['elapsed_s']:.2f}s)"
        )
    return out


# =============================================================================
# Probe G7-F2: Exact |B_tau|/l0, tau*, and Thm G11(a) Schrijver Ratios on (8,3) & (11,4)
# =============================================================================

def run_g7_f2() -> List[Dict[str, Any]]:
    print("\n=== Probe G7-F2: Exact |B_tau|/lambda(0), tau*, & Thm G11(a) Schrijver Ratios on (8,3) & (11,4) ===")
    rng = np.random.default_rng(7979)
    out = []
    for label, n, r, n_samp in [("rand(8,3)", 8, 3, 25), ("rand(11,4)", 11, 4, 20)]:
        tc = time.perf_counter()
        k = n - r
        N = 7 ** k
        th_n = THETA7 ** n
        wf_rats, tau_stars, btau_over_l0, l0s = [], [], [], []
        for _ in range(n_samp):
            P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
            G_ok, _, wt, _ = ps6.get_edges_and_tau1(P)
            idx_flat = np.zeros(len(G_ok), dtype=np.int64)
            for col in range(k):
                idx_flat = idx_flat * 7 + G_ok[:, col]
            arr = np.zeros(N, dtype=np.float64)
            np.add.at(arr, idx_flat, C1 ** wt)
            ev = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
            l0 = float(ev[0])
            wf_rat, m_fill, tau_s = ps6.exact_schrijver_waterfill(l0, ev[1:], N, th_n)
            cnt_btau = int(np.sum(ev[1:] <= tau_s + 1e-12))
            wf_rats.append(wf_rat)
            tau_stars.append(tau_s)
            btau_over_l0.append(cnt_btau / l0)
            l0s.append(l0)
        rec = {
            "label": label, "n": n, "r": r, "n_samp": n_samp,
            "l0_med": float(np.median(l0s)),
            "tau_star_min_med_max": [round(min(tau_stars), 4), round(float(np.median(tau_stars)), 4), round(max(tau_stars), 4)],
            "B_taustar_over_l0_med": round(float(np.median(btau_over_l0)), 4),
            "G11_wf_rat_min_med_max": [round(min(wf_rats), 5), round(float(np.median(wf_rats)), 5), round(max(wf_rats), 5)],
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(rec)
        print(
            f"  {label:10s} (n={n_samp:2d}, l0={rec['l0_med']:.3f}): tau*={rec['tau_star_min_med_max']} | "
            f"|B_{{tau*}}|/l0 med={rec['B_taustar_over_l0_med']:.4f} | G11 WF rat={rec['G11_wf_rat_min_med_max']} ({rec['elapsed_s']:.2f}s)"
        )
    return out


# =============================================================================
# Probe G7-F3: Adversarial Hill-Climb min c(W) vs Bose-Burton Floor + Thm G25 Peeling
# =============================================================================

def run_g7_f3() -> List[Dict[str, Any]]:
    print("\n=== Probe G7-F3: Adversarial Hill-Climb min c(W) vs Bose-Burton Floor & Thm G25 Peeling ===")
    rng = np.random.default_rng(8080)
    out = []
    for label, n, r, n_restarts in [("adv(8,3)", 8, 3, 25), ("adv(11,4)", 11, 4, 10)]:
        tc = time.perf_counter()
        k = n - r
        bb_floor = (7 ** (r - (n // 3)) - 1) // 3  # == 2 for both (8,3) and (11,4)!
        coeffs = np.indices((7,) * r).reshape(r, -1).T
        # Exclude 0
        coeffs = coeffs[np.any(coeffs != 0, axis=1)]

        def eval_cW(P: np.ndarray) -> Tuple[float, int]:
            W = np.hstack([np.eye(r, dtype=np.int64), P])
            vecs = (coeffs @ W) % 7
            act = vecs[~np.any((vecs == 3) | (vecs == 4), axis=1)]
            if len(act) == 0:
                return 0.0, 0
            n1 = np.sum((act == 1) | (act == 6), axis=1)
            n2 = np.sum((act == 2) | (act == 5), axis=1)
            c_val = float(np.sum((G1 ** n1) * (G2 ** n2)))
            return c_val, len(act)

        best_c = float("inf")
        best_act = 10 ** 9
        best_P = None
        for _ in range(n_restarts):
            P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
            c_cur, act_cur = eval_cW(P)
            for _step in range(3):
                imp = False
                for i in range(r):
                    for j in range(k):
                        old = P[i, j]
                        b_v, b_c, b_a = old, c_cur, act_cur
                        for cand in range(7):
                            if cand == old: continue
                            P[i, j] = cand
                            cc, aa = eval_cW(P)
                            if cc < b_c - 1e-12:
                                b_v, b_c, b_a = cand, cc, aa
                        P[i, j] = b_v
                        if b_c < c_cur - 1e-12:
                            c_cur, act_cur, imp = b_c, b_a, True
                if not imp:
                    break
            if c_cur < best_c:
                best_c, best_act, best_P = c_cur, act_cur, P.copy()

        # Check Thm G25 min-weight edge L in U = best_P^perp & verify peeling amplification!
        G_ok, U_full, wt, _ = ps6.get_edges_and_tau1(best_P)
        nz_wt = wt[wt > 0]
        min_edge_L = int(np.min(nz_wt)) if len(nz_wt) > 0 else n + 1
        # Check rank of W projected to complement B = [n] \ supp(e_min)
        peel_amp = None
        if len(nz_wt) > 0:
            idx_min = int(np.where(wt == min_edge_L)[0][0])
            supp_e = (U_full[idx_min] != 0)
            W_full = np.hstack([np.eye(r, dtype=np.int64), best_P])
            W_B = W_full[:, ~supp_e]
            # Compute rank mod 7 of W_B (rows = r, cols = n - L) -> wait: in Thm G25, W_B is restriction of W to B,
            # or subspace of W vanishing on supp(e) (dim r_B = dim(W \cap F_7^B) = r - rank(W|_{supp(e)}))!
            # Actually r_B = dim(W|_{B})? Wait: for U_B = {u in U : u|_{supp(e)} = 0}, U_B^perp = pi_B(W) of dim r_B = rank(W_B)!
            # Let's check BOTH rank(W_B) (for pi_B(W)) and r - rank(W_{supp}) (for ker(pi_{supp}))!
            # Wait: for an edge e supported on S (|S| = L), U_e = U projected onto B has dual W \cap F_7^B, wait:
            # in Thm G12'/G25, peeling an edge e in U restricts to the complement coordinates B = [n] \ S (|B| = n - L),
            # where the projected dual code pi_B(W) has dimension r_B = rank(W_B) >= r - (L - 1) (since e in U => sum_{j in S} w_j e_j = 0,
            # so W|_S has rank <= L - 1, wait: for W_B = W \cap F_7^B, dim(W_B) = r - rank(W|_S) >= r - (L - 1) => 3 r_B - (n - L) >= 3r - n + (3 - 2L)??
            # NO! If e in U, peeling coordinates S = supp(e) gives dual code W_B = pi_B(W) of dim r_B >= r - (L - 1)? Wait:
            # Wait: let's just measure exact rank(W_B) AND exact 3*r_B - (n - L) directly!)
            def rank_mod7(M):
                A = (M % 7).copy()
                m_r, m_c = A.shape
                row = 0
                for col in range(m_c):
                    if row >= m_r: break
                    piv = -1
                    for rr in range(row, m_r):
                        if A[rr, col] != 0: piv = rr; break
                    if piv == -1: continue
                    if piv != row: A[[row, piv]] = A[[piv, row]]
                    inv = pow(int(A[row, col]), 5, 7)
                    A[row] = (A[row] * inv) % 7
                    for rr in range(m_r):
                        if rr != row and A[rr, col] != 0:
                            A[rr] = (A[rr] - A[rr, col] * A[row]) % 7
                    row += 1
                return row
            r_piB = rank_mod7(W_B)
            peel_amp = {"min_edge_L": min_edge_L, "B_size": n - min_edge_L, "r_piB": r_piB,
                        "3rB_minus_B": 3 * r_piB - (n - min_edge_L), "orig_3r_minus_n": 3 * r - n}

        assert best_act >= bb_floor, f"Bose-Burton violated: {best_act} < {bb_floor}"
        rec = {
            "label": label, "n": n, "r": r, "bb_floor": bb_floor,
            "best_min_cW": best_c, "best_act_cnt": best_act, "peel": peel_amp,
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(rec)
        print(
            f"  {label:10s}: min c(W)={best_c:.6f}, |act|={best_act:3d} (BB floor={bb_floor}) | "
            f"min_edge L={peel_amp['min_edge_L'] if peel_amp else None}, peel={peel_amp} ({rec['elapsed_s']:.2f}s)"
        )
    return out


def main() -> None:
    t0 = time.perf_counter()
    f1 = run_g7_f1()
    f2 = run_g7_f2()
    f3 = run_g7_f3()
    out = {"elapsed_s": time.perf_counter() - t0, "G7_F1": f1, "G7_F2": f2, "G7_F3": f3}
    out_path = Path(__file__).with_name("probe_fourier_g7_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G7-F1/F2/F3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
